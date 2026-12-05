"""Reproduce the M01 finite-phase joint torque diagnosis without changing V2.0."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256 as hash_bytes
from itertools import product
import json
from math import radians, sin
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.common import sha256
from src.biomechanics import GaitReference, JOINTS, assist_basis, power_coefficients, safe_interval
from src.model import common, config

OUT = ROOT / "results/validation/joint_feasibility"
BIO = ROOT / "results/biomechanics"
E07 = ROOT / "results/baseline/integrated/E07_certificates.csv"
SPEC_BASE = "c602cd527eea5905e69025af2bbb547a3bac2ff4"
MAIN_BASE = "b7330b00a315dbbfee70c59fd5d626fccf23a294"
LIMIT = common["joint_net_torque_limit_Nm"]
TOL = 1e-7
ZERO = 1e-12  # safe_interval's zero-basis definition
PHASE = 0.
PACE = 1.  # V2.0 default, task_pace=False; no reference speed is implied.
MASSES = (1., 2.5, 4.)
ALPHAS = (0., .5, .75, 1., 1.25, 1.5)
LAYOUTS = ("hip", "hip_knee")
CONTROLLER = (.10, .40, .30, .20)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (OUT / f"{name}.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(name, value):
    (OUT / f"{name}.json").write_text(
        json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")


def artifact_sha256(path):
    """Hash Git text independent of checkout line endings, other files as stored."""
    if path.suffix.lower() in {".csv", ".json", ".md", ".py", ".svg", ".txt"}:
        return hash_bytes(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return sha256(path)


@dataclass(eq=False)
class Segment:
    route: str
    index: int
    geometry: dict
    curves: np.ndarray | None
    mapping: dict

    @property
    def terrain(self):
        return self.geometry["terrain"]

    def columns(self):
        return dict(route=self.route, segment=self.index, terrain=self.terrain,
                    slope_deg=self.geometry["slope_deg"],
                    step_height_m=self.geometry["step_height_m"],
                    length_m=self.geometry["length_m"], **self.mapping)


def prepare_segment(reference, route, index, geometry):
    stairs = geometry["terrain"] == "stairs"
    activity = "stairascent" if stairs else "rampascent"
    raw = geometry["step_height_m"] if stairs else geometry["slope_deg"]
    curves, status = reference.segment(geometry["terrain"], geometry["slope_deg"],
                                       geometry["step_height_m"])
    conditions = sorted(x for act, x, joint in reference.data if act == activity and joint == "hip")
    mapping = dict(activity=activity, requested_condition=raw, condition_unit="m" if stairs else "deg",
                   reference_status=status, boundary_approximation=status == "boundary",
                   exact_measured_condition=False)
    if conditions:
        clipped = float(np.clip(raw, conditions[0], conditions[-1]))
        lo = max(x for x in conditions if x <= clipped)
        hi = min(x for x in conditions if x >= clipped)
        mapping.update(measured_range_min=conditions[0], measured_range_max=conditions[-1],
                       raw_range_position=("below" if raw < conditions[0] else
                                           "above" if raw > conditions[-1] else "within"),
                       nearest_condition_gap=abs(raw - clipped))
        if status != "unsupported":
            mapping.update(reference_condition=clipped, condition_lo=lo, condition_hi=hi,
                           condition_hi_weight=(clipped-lo)/(hi-lo) if hi != lo else 0.,
                           exact_measured_condition=raw == clipped == lo == hi)
        if status == "missing_phase":
            missing = []
            for condition, joint in product(sorted({lo, hi}), JOINTS):
                source = reference.data.get((activity, condition, joint))
                if source is None:
                    missing.append(f"{condition:g}/{joint}/missing_curve")
                    continue
                for signal, nodes in zip(("q", "omega"), source):
                    invalid = np.flatnonzero(~np.isfinite(nodes))
                    if len(invalid):
                        missing.append(f"{condition:g}/{joint}/{signal}/" + ":".join(map(str, invalid)))
            mapping["missing_anchor_phases_pct"] = "|".join(missing)
    return Segment(route, index, geometry, curves, mapping)


def effective_mass(body, payload, device, alpha_load, alpha_device):
    if not np.isfinite((body, payload, device, alpha_load, alpha_device)).all() or min(
            body, payload, device, alpha_load, alpha_device) < 0:
        raise ValueError("masses and load coefficients must be finite and nonnegative")
    return body + alpha_load * payload + alpha_device * device


def critical_alpha(q_peak, body, external):
    """Return the upper alpha boundary and its physical domain status."""
    if q_peak == 0:
        return None, "all_nonnegative"
    if external == 0:
        return None, "all_nonnegative" if q_peak * body <= LIMIT else "none_nonnegative"
    bound = (LIMIT / q_peak - body) / external
    return bound, "bounded" if bound >= 0 else "none_nonnegative"


def physical_caps(body, external, slope, demand, basis, omega):
    """Mirror simulate_coupled's nominal positive-power and peak caps."""
    gravity = (body + external) * common["g_m_s2"] * PACE * sin(radians(slope))
    max_power = common["assist_avg_power_cap_W_kg"] * body
    demand_plus, _ = power_coefficients(demand, omega)
    power_limit = min(max(0., min(max_power, gravity)), demand_plus)
    pos, neg = power_coefficients(basis, omega)
    peaks = np.max(abs(basis), axis=1)
    actuated = peaks > 0
    hardware = float(np.min(common["assist_peak_torque_cap_Nm"] / peaks[actuated])) if actuated.any() else 0.
    power = power_limit / pos if pos > 0 else None
    upper = min(hardware, power) if power is not None else hardware
    binding = "fixed_zero" if not actuated.any() else (
        "positive_power" if power is not None and power < hardware else "hardware")
    return dict(hardware_amplitude_upper_Nm=hardware, positive_power_amplitude_upper_Nm=power,
                positive_power_cap_W=power_limit, gravity_power_W=gravity,
                demand_positive_power_W=demand_plus, positive_W_per_Nm=pos,
                negative_W_per_Nm=neg, amplitude_cap_Nm=upper, amplitude_cap_binding=binding)


def constraint_details(demand, basis, cap):
    mask = abs(basis) > ZERO
    violation = ~mask & (abs(demand) > LIMIT)
    unactuated = ~mask.any(axis=1)
    flags = []
    if violation[unactuated].any():
        flags.append("unactuated_joint")
    if violation[~unactuated].any():
        flags.append("zero_basis_phase")
    a = (demand[mask] - LIMIT) / basis[mask]
    b = (demand[mask] + LIMIT) / basis[mask]
    lo = max(0., float(np.max(np.minimum(a, b)))) if mask.any() else 0.
    hi = float(np.min(np.maximum(a, b))) if mask.any() else None
    if hi is not None and lo > hi:
        flags.append("interval_conflict")
    if lo > cap:
        flags.append("cap_conflict")
    interval = safe_interval(demand, basis, LIMIT, cap)
    return dict(safety_lower_Nm=lo, safety_upper_before_cap_Nm=hi,
                safety_upper_Nm=min(cap, hi) if hi is not None else cap,
                failure_reasons="|".join(flags), amplitude_interval_pass=interval is not None), violation, interval


def signed_peak(values):
    index = int(np.argmax(abs(values)))
    return index, float(values[index])


def minimax_residual(demand, basis, cap):
    """Minimize the phase-resolved absolute residual over the physical cap."""
    d, b = demand.ravel(), basis.ravel()
    matrix = np.column_stack((np.r_[-b, b], -np.ones(2 * len(b))))
    result = linprog((0., 1.), A_ub=matrix, b_ub=np.r_[-d, d],
                     bounds=((0., cap), (0., None)), method="highs",
                     options=dict(primal_feasibility_tolerance=1e-9,
                                  dual_feasibility_tolerance=1e-9))
    if not result.success:
        return dict(lp_status=f"unknown_highs_{result.status}", lp_message=result.message)
    amplitude, z = map(float, result.x)
    residual = demand - amplitude * basis
    joint, phase = np.unravel_index(np.argmax(abs(residual)), demand.shape)
    value = float(residual[joint, phase])
    if abs(abs(value) - z) > TOL or not -TOL <= amplitude <= cap + TOL:
        return dict(lp_status="unknown_solution_check", lp_message="LP residual or cap check failed")
    return dict(lp_status="solved", lp_amplitude_Nm=amplitude, lp_peak_abs_Nm=abs(value),
                lp_limiting_joint=JOINTS[joint], lp_limiting_phase_pct=int(phase),
                lp_limiting_demand_signed_Nm=float(demand[joint, phase]),
                lp_limiting_assist_signed_Nm=float(amplitude * basis[joint, phase]),
                lp_limiting_residual_signed_Nm=value)


@lru_cache(maxsize=None)
def joint_state(segment, body, physical_external, scaled_mass, layout):
    if segment.curves is None:
        return dict(amplitude_interval_pass=None, failure_reasons=segment.mapping["reference_status"],
                    lp_status="unknown_reference"), None
    q, omega = segment.curves[:, 0], segment.curves[:, 1]
    demand = q * scaled_mass
    basis = assist_basis(segment.curves, segment.terrain, PHASE, layout) if layout else np.zeros_like(q)
    outputs = physical_caps(body, physical_external, segment.geometry["slope_deg"], demand, basis, omega)
    details, violations, interval = constraint_details(demand, basis, outputs["amplitude_cap_Nm"])
    outputs.update(details)
    if layout:
        outputs.update(minimax_residual(demand, basis, outputs["amplitude_cap_Nm"]))
        if outputs["lp_status"] == "solved":
            peak = outputs["lp_peak_abs_Nm"]
            agrees = peak <= LIMIT + TOL if interval is not None else peak >= LIMIT - TOL
            if not agrees:
                raise AssertionError(f"LP/interval mismatch for {segment.route} {segment.index}: {peak}")
            outputs["lp_interval_check"] = "threshold_tolerance" if abs(peak - LIMIT) <= TOL else "agree"
    else:
        outputs["lp_status"] = "fixed_A_zero"
        outputs["lp_amplitude_Nm"] = 0.
        outputs["lp_peak_abs_Nm"] = float(np.max(abs(demand)))
    outputs["ankle_necessary_pass"] = bool(np.max(abs(demand[2])) <= LIMIT)
    return outputs, (demand, basis, violations, interval)


def nominal_command(segment, mode, user, outputs, interval):
    """At scenario entry only: SOC=1, configured initial fatigue, unit gain."""
    body_power = common["assist_avg_power_cap_W_kg"] * config["users"][user]["body_mass_kg"]
    a0, grade, fatigue, soc = CONTROLLER
    slope = segment.geometry["slope_deg"]
    gain = .5 if mode == "C" else (a0 + grade * (slope-5)/25
                                  + fatigue * config["users"][user]["initial_fatigue"] + soc)
    pos = outputs["positive_W_per_Nm"]
    requested = min(body_power * np.clip(gain, 0., 1.), outputs["positive_power_cap_W"]) / pos if pos else 0.
    proposal = min(requested, outputs["amplitude_cap_Nm"])
    projected = float(np.clip(requested, *interval)) if interval is not None else None
    return proposal, projected


def segment_rows(segment, user, scenario, case, payload, device, outputs, state, mass_scale):
    mode, mass, alpha, layout = scenario
    row = dict(user=user, **segment.columns(), mode=mode, battery_mass_kg=mass, layout=layout,
               alpha=alpha, alpha_is_mechanism_check=alpha == 0, mass_case=case, payload_kg=payload,
               device_kg=device, effective_mass_kg=mass_scale, phase_offset_cycles=PHASE, **outputs)
    if state is None:
        return [dict(row, joint=joint) for joint in JOINTS]
    demand, basis, violations, interval = state
    proposed, projected = nominal_command(segment, mode, user, outputs, interval)
    residual = demand - proposed * basis
    row.update(nominal_proposal_A_Nm=proposed, safety_projected_A_Nm=projected,
               nominal_proposal_pass=bool(np.max(abs(residual)) <= LIMIT),
               fixed_zero_assist_pass=bool(np.max(abs(demand)) <= LIMIT))
    rows = []
    for j, joint in enumerate(JOINTS):
        phase, peak = signed_peak(demand[j])
        res_phase, res_peak = signed_peak(residual[j])
        rows.append(dict(row, joint=joint, demand_peak_abs_Nm=abs(peak), demand_peak_signed_Nm=peak,
                         demand_peak_phase_pct=phase, joint_actuated=bool(np.any(abs(basis[j]) > ZERO)),
                         zero_basis_violation_count=int(violations[j].sum()),
                         zero_basis_violation_phases_pct="|".join(map(str, np.flatnonzero(violations[j]))),
                         proposal_assist_at_demand_peak_signed_Nm=float(proposed * basis[j, phase]),
                         projected_assist_at_demand_peak_signed_Nm=(
                             float(projected * basis[j, phase]) if projected is not None else None),
                         proposal_residual_peak_phase_pct=res_phase, proposal_residual_peak_signed_Nm=res_peak,
                         proposal_assist_at_residual_peak_signed_Nm=float(proposed * basis[j, res_phase])))
    return rows


def thresholds(segment, user, mode, mass, case, body, payload, device):
    row = dict(user=user, **segment.columns(), mode=mode, battery_mass_kg=mass, mass_case=case,
               body_kg=body, payload_kg=payload, device_kg=device, nominal_alpha=1.)
    if segment.curves is None:
        return [dict(row, joint=joint, alpha_domain="unknown_reference") for joint in JOINTS]
    scale = effective_mass(body, payload, device, 1., 1.)
    rows = []
    for joint, q in zip(JOINTS, segment.curves[:, 0]):
        phase, signed_q = signed_peak(q)
        peak_q = abs(signed_q)
        critical, status = critical_alpha(peak_q, body, payload+device)
        _, direct_signed = signed_peak(q * scale)
        direct_peak, analytic = abs(direct_signed), peak_q * scale
        eq_peak = None if critical is None else float(np.max(abs(q * (body + critical*(payload+device)))))
        if abs(direct_peak - analytic) > 1e-8 or (eq_peak is not None and abs(eq_peak-LIMIT) > 1e-8):
            raise AssertionError("Direct and analytic thresholds disagree")
        rows.append(dict(row, joint=joint, interpretation=("ankle_necessary_bound" if joint == "ankle"
                         else "no_assistance_joint_bound"), q_peak_abs_Nm_kg=peak_q, q_peak_phase_pct=phase,
                         critical_alpha=critical, alpha_domain=status, critical_alpha_direct_peak_Nm=eq_peak,
                         alpha_1_peak_direct_Nm=direct_peak, alpha_1_peak_analytic_Nm=analytic,
                         required_reduction_Nm=max(0., direct_peak-LIMIT),
                         required_reduction_fraction=max(0., 1.-LIMIT/direct_peak) if direct_peak else 0.,
                         critical_uniform_s=LIMIT/direct_peak if direct_peak else None,
                         uniform_s_domain="bounded" if direct_peak else "all_nonnegative"))
    return rows


def route_result(rows, field):
    failures = [row for row in rows if row.get(field) is False]
    unknown = [row for row in rows if row.get(field) is None]
    reasons = {"ankle_necessary_pass": "unactuated_ankle_over_limit",
               "nominal_proposal_pass": "nominal_proposal_residual_over_limit"}
    first = failures[0] if failures else None
    return dict(status="fail" if failures else "unknown" if unknown else "necessary_pass",
                first_failed_segment=first["segment"] if first else None,
                first_failure_reasons=reasons.get(field, first["failure_reasons"]) if first else None,
                first_unknown_segment=unknown[0]["segment"] if unknown else None,
                first_unknown_reason=unknown[0]["failure_reasons"] if unknown else None,
                n_failed_segments=len(failures), n_unknown_segments=len(unknown))


def run_segments(segments):
    diagnostic, critical, sensitivity = [], [], []
    routes = defaultdict(list)
    for segment, (user, person) in product(segments, config["users"].items()):
        body, load = person["body_mass_kg"], person["carried_load_kg"]
        for mode in "NPCD":
            layouts = LAYOUTS if mode in "CD" else ("",)
            for mass in ((None,) if mode == "N" else MASSES):
                device = common["exo_mass_kg"] + mass if mass is not None else 0.
                cases = [("as_configured", load, device), ("no_payload", 0., device)]
                if device:
                    cases.extend((("no_device_mass", load, 0.), ("body_only", 0., 0.)))
                for case, payload, worn in cases:
                    critical.extend(thresholds(segment, user, mode, mass, case, body, payload, worn))
                    for alpha, layout in product(ALPHAS, layouts):
                        scale = effective_mass(body, payload, worn, alpha, alpha)
                        out, state = joint_state(segment, body, payload+worn, scale, layout)
                        scenario = mode, mass, alpha, layout
                        rows = segment_rows(segment, user, scenario, case, payload, worn, out, state, scale)
                        diagnostic.extend(rows)
                        if case == "as_configured":
                            routes[(user, segment.route, *scenario)].append(rows[0])
                for alpha_l, alpha_e, layout in product(ALPHAS[1:], ALPHAS[1:], layouts):
                    scale = effective_mass(body, load, device, alpha_l, alpha_e)
                    out, state = joint_state(segment, body, load+device, scale, layout)
                    row = dict(user=user, **segment.columns(), mode=mode, battery_mass_kg=mass,
                               layout=layout, alpha_L=alpha_l, alpha_e=alpha_e, payload_kg=load,
                               device_kg=device, effective_mass_kg=scale, **out)
                    if state is not None:
                        demand = state[0]
                        for j, joint in enumerate(JOINTS):
                            peak = np.max(abs(demand[j]))
                            row[f"{joint}_demand_peak_abs_Nm"] = float(peak)
                            row[f"{joint}_critical_uniform_s_no_assist"] = LIMIT / peak if peak else None
                    sensitivity.append(row)
    route_rows = []
    for (user, route, mode, mass, alpha, layout), rows in routes.items():
        row = dict(user=user, route=route, mode=mode, battery_mass_kg=mass, alpha=alpha,
                   layout=layout, n_segments=len(rows),
                   n_boundary_segments=sum(item["boundary_approximation"] for item in rows))
        for label, field in (("ankle", "ankle_necessary_pass"),
                             ("nominal_proposal", "nominal_proposal_pass"),
                             ("bounded_interval", "amplitude_interval_pass")):
            row.update({f"{label}_{k}": v for k, v in route_result(rows, field).items()})
        route_rows.append(row)
    return diagnostic, critical, sensitivity, route_rows


def baseline_comparison(segments):
    index = {segment.route: segment for segment in segments if segment.index == 1}
    comparisons = []
    for frozen in read_csv(E07):
        user, route, mass = frozen["user"], frozen["route"], float(frozen["minimum_mass"])
        segment, person = index[route], config["users"][user]
        body = person["body_mass_kg"]
        load = person["carried_load_kg"] + common["exo_mass_kg"] + mass
        expected = float(frozen["minimum_demand_Nm"])
        candidate, arrays = joint_state(segment, body, load, body+load, "hip")
        hip_knee, second = joint_state(segment, body, load, body+load, "hip_knee")
        demand, basis, _, _ = arrays
        observed = float(np.max(abs(demand[2])))
        matches = (abs(expected-observed) <= .01 and
                   segment.mapping["reference_status"] == frozen["reference_status"] and
                   not basis[2].any() and not second[1][2].any() and
                   candidate["amplitude_interval_pass"] is False and hip_knee["amplitude_interval_pass"] is False and
                   observed > LIMIT)
        comparisons.append(dict(user=user, route=route, soc=float(frozen["soc"]), battery_mass_kg=mass,
                                frozen_ankle_peak_Nm=expected, reproduced_ankle_peak_Nm=observed,
                                delta_Nm=observed-expected, reference_status=segment.mapping["reference_status"],
                                passes=matches))
    if len(comparisons) != 12 or not all(row["passes"] for row in comparisons):
        raise AssertionError("Frozen E07 comparison failed")
    return comparisons


def reference_waveforms(segments):
    for segment in segments:
        if segment.curves is None:
            continue
        hip, hip_knee = [assist_basis(segment.curves, segment.terrain, PHASE, layout) for layout in LAYOUTS]
        for j, joint in enumerate(JOINTS):
            for phase, (moment, omega) in enumerate(segment.curves[j].T):
                yield dict(route=segment.route, segment=segment.index, joint=joint, phase_pct=phase,
                           q_signed_Nm_kg=moment, omega_signed_rad_s=omega,
                           basis_hip=hip[j, phase], basis_hip_knee=hip_knee[j, phase])


def main():
    from experiments import joint_evidence as m01_evidence

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subject-profiles", type=Path, default=BIO / "subject_profiles.csv")
    parser.add_argument("--raw", type=Path, default=ROOT / "data/biomechanics/raw")
    args = parser.parse_args()
    if LIMIT != 120.:
        raise ValueError("M01 requires the frozen 120 N m per-joint threshold")
    OUT.mkdir(parents=True, exist_ok=True)
    reference = GaitReference()
    segments = [prepare_segment(reference, route, i, geometry)
                for route, data in config["routes"].items()
                for i, geometry in enumerate(data["segments"], 1)]
    baseline = baseline_comparison(segments)
    diagnostics, critical, sensitivity, routes = run_segments(segments)
    for name, rows in (("segment_diagnostics", diagnostics), ("critical_thresholds", critical),
                       ("mass_sensitivity", sensitivity), ("route_status", routes), ("E07_regression", baseline),
                       ("reference_waveforms", list(reference_waveforms(segments)))):
        write_csv(name, rows)
        print(f"{name}: {len(rows)} rows", flush=True)
    evidence, inputs = m01_evidence.run(reference, segments, args.subject_profiles, args.raw, diagnostics)
    m01_evidence.figures(segments, diagnostics, critical)
    nominal = [r for r in diagnostics if r["mass_case"] == "as_configured" and r["joint"] == "ankle"]
    active_rows = [r for r in diagnostics if r["layout"] and r["joint"] == "ankle"]
    lp_counts = Counter(row["lp_status"] for row in active_rows +
                        [row for row in sensitivity if row["layout"]])
    write_json("summary", dict(
        limit_Nm=LIMIT, E07_passed=len(baseline), E07_max_abs_delta_Nm=max(abs(r["delta_Nm"]) for r in baseline),
        route_geometry=dict(Counter(s.mapping["reference_status"] for s in segments)),
        D01_cases=len(nominal), D01_total_with_counterfactuals=len(diagnostics)//3,
        D02_mass_sensitivity_cases=len(sensitivity), active_LP_status_counts=dict(lp_counts),
        active_LP_checks=dict(Counter(row.get("lp_interval_check", "unknown") for row in active_rows +
                                      [row for row in sensitivity if row["layout"]])),
        full_route_results={key: dict(Counter(row[key] for row in routes)) for key in
                            ("ankle_status", "nominal_proposal_status", "bounded_interval_status")},
        D03_D04=evidence))
    sources = [E07, BIO / "group_profiles.csv", BIO / "condition_summary.csv",
               ROOT / "configs/scenarios.json", ROOT / "docs/joint_feasibility.md",
               ROOT / "src/coupled_model.py", ROOT / "src/biomechanics.py", ROOT / "src/model.py",
               ROOT / "scripts/camargo_tables.py", ROOT / "scripts/preprocess_biomechanics.py",
               Path(__file__).resolve(), Path(m01_evidence.__file__).resolve(),
               ROOT / "tests/test_joint_feasibility.py", *inputs]
    input_hashes = {}
    raw = args.raw.resolve()
    for source in sources:
        path = source.resolve()
        if path.is_relative_to(ROOT):
            key = path.relative_to(ROOT).as_posix()
        elif path.is_relative_to(raw):
            key = "external_raw/" + path.relative_to(raw).as_posix()
        else:
            key = "external/" + path.name
        input_hashes[key] = artifact_sha256(path)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    write_json("manifest", dict(
        main_baseline_commit=MAIN_BASE, specification_model_commit=SPEC_BASE, generation_head=head,
        versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                      matplotlib=m01_evidence.matplotlib.__version__),
        settings=dict(limit_Nm=LIMIT, masses_kg=MASSES, alphas=ALPHAS, layouts=LAYOUTS, modes=list("NPCD"),
                      phase_cycles=PHASE, scenario_power_speed_m_s=PACE, task_pace=False,
                      nominal_entry_soc=1., nominal_gain=1., controller=CONTROLLER,
                      actuator_peak_cap_Nm=common["assist_peak_torque_cap_Nm"],
                      negative_power_cap="unbounded", lp_tolerance_Nm=TOL, phase_nodes=[100, 200, 400]),
        sha256_convention="CSV, JSON, Markdown, Python, SVG and TXT with LF line endings; other files as stored",
        input_sha256=input_hashes,
        output_sha256={path.relative_to(OUT).as_posix(): artifact_sha256(path) for path in sorted(OUT.rglob("*"))
                       if path.is_file() and path.name != "manifest.json"}))
    print(f"M01: {len(baseline)} E07 rows matched; {dict(lp_counts)}", flush=True)


if __name__ == "__main__":
    main()
