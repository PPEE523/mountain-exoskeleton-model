"""M02 diagnostics on the frozen M01 experiment and V2.0 dynamics."""

import argparse
from collections import Counter, defaultdict
import csv
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.coupled_model import Drive, simulate_coupled
from experiments import joint_feasibility as m01
from experiments import speed_evidence as speed
from src.biomechanics import GaitReference, JOINTS, assist_basis, power_coefficients, safe_interval
from src.model import common, config

BASE = "e29ac0460ae9301969dc2aa71f55d07cda40b56e"
SPEC = "586cf8ac8b45d465432a15aa287bce8acfab2d80"
OUT = ROOT / "results/validation/reference_speed"
OLD = ROOT / "results/validation/joint_feasibility"
BIO = ROOT / "results/biomechanics"
LIMIT = m01.LIMIT
SIGNALS = ("q_Nm_kg", "omega_rad_s")
NODES = (100, 200, 400)
RANGE = (.5, 1.5)
CORNERS = tuple(product(RANGE, repeat=2))
DYNAMIC_ALPHA = (0., .5, .6, .7, .75, 1., 1.5)


def write_csv(name, rows):
    rows = list(rows)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (OUT / (name + ".csv")).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(name, value):
    (OUT / (name + ".json")).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)
                                        + "\n", encoding="utf-8", newline="\n")


def close_endpoint(curves):
    """Fill NaNs at 100% only when every interior sample of the anchor is finite."""
    copy = curves.copy()
    endpoint_missing = np.isnan(curves[..., 100])
    if np.isfinite(curves[..., :100]).all() and (np.isfinite(curves[..., 100]) | endpoint_missing).all():
        copy[..., 100] = np.where(endpoint_missing, curves[..., 0], curves[..., 100])
    return copy


class PeriodicReference(GaitReference):
    """P1 keeps every observed point and delegates all geometry rules to V2.0."""

    def __init__(self, strict):
        self.data = {key: values.copy() for key, values in strict.data.items()}
        self.repaired = set()
        self.audit = []
        for activity, condition in sorted({key[:2] for key in strict.data}):
            keys = [(activity, condition, joint) for joint in JOINTS]
            present = all(key in strict.data for key in keys)
            anchor = np.stack([strict.data[key] if key in strict.data else np.full((2, 101), np.nan)
                               for key in keys])
            repaired = close_endpoint(anchor) if present else anchor
            for key, original, candidate in zip(keys, anchor, repaired):
                if key in self.data:
                    self.data[key] = candidate.copy()
                for signal, old, new in zip(SIGNALS, original, candidate):
                    mask = np.flatnonzero(~np.isfinite(old))
                    assumed = bool(not np.isfinite(old[100]) and np.isfinite(new[100]))
                    if assumed:
                        self.repaired.add((activity, condition))
                    self.audit.append(dict(activity=activity, condition=condition, joint=key[2],
                        signal=signal, anchor_has_all_joints=present,
                        missing_phase_pct="|".join(map(str, mask)),
                        original_0=finite(old[0]), observed_100=finite(old[100]),
                        observed_delta_100_minus_0=finite(old[100]-old[0]),
                        P1_100=finite(new[100]), periodic_closure_assumed=assumed,
                        status=("periodic_closure_assumed" if assumed else
                                "unresolved" if len(mask) else "observed_endpoint")))


def finite(value):
    return float(value) if np.isfinite(value) else None


def all_segments(ref):
    return [m01.prepare_segment(ref, route, index, geometry)
            for route, data in config["routes"].items()
            for index, geometry in enumerate(data["segments"], 1)]


def closure_anchors(segment, ref):
    m = segment.mapping
    return sorted({m[key] for key in ("condition_lo", "condition_hi") if key in m
                   and (m["activity"], m[key]) in ref.repaired})


def coverage_comparison(p0, p1, periodic):
    rows = []
    for strict, adjusted in zip(p0, p1, strict=True):
        anchors = closure_anchors(adjusted, periodic)
        both = strict.curves is not None and adjusted.curves is not None
        if both:
            np.testing.assert_array_equal(strict.curves, adjusted.curves)
        if strict.mapping["reference_status"] == "unsupported" and adjusted.curves is not None:
            raise AssertionError("P1 expanded the geometry domain")
        rows.append(dict(**strict.columns(), P0_status=strict.mapping["reference_status"],
                         P1_status=adjusted.mapping["reference_status"],
                         P1_available=adjusted.curves is not None,
                         P1_policy_label="periodic_closure_assumed" if anchors and adjusted.curves is not None else "",
                         P1_closure_anchors="|".join(map(str, anchors)),
                         shared_waveforms_identical=both if both else None))
    return rows


def interpolate_phase(values, n):
    grid = np.arange(n) * (100. / n)
    curves = [np.interp(grid, np.arange(101), view) for view in values.reshape(-1, 101)]
    return np.array(curves).reshape(*values.shape[:-1], n)


def interval_fields(prefix, interval):
    return {f"{prefix}_pass": interval is not None,
            f"{prefix}_lo_Nm": interval[0] if interval is not None else None,
            f"{prefix}_hi_Nm": interval[1] if interval is not None else None}


def fixed_corner_interval(demands, basis, caps):
    stacked = np.concatenate(demands, axis=1)
    repeated = np.tile(basis, (1, len(demands)))
    common_cap = min(caps)
    return stacked, repeated, common_cap, safe_interval(stacked, repeated, LIMIT, common_cap)


def sample_masking(curves, terrain, slope, who, activity, grade):
    masked = curves.copy()
    masked[..., 100] = np.nan
    closed = close_endpoint(masked)
    body, load = 65., 2. + common["exo_mass_kg"] + 1.
    for layout, nodes in product(m01.LAYOUTS, (100, 400)):
        # The frozen template is generated on its native grid for both branches.
        template = assist_basis(curves[..., :100], terrain, 0., layout)
        basis = interpolate_phase(np.c_[template, template[:, 0]], nodes)
        pair = [interpolate_phase(c, nodes) for c in (curves, closed)]
        intervals, works, caps, peaks = [], [], [], []
        for q_omega in pair:
            demand = q_omega[:, 0] * (body+load)
            omega = q_omega[:, 1]
            cap = m01.physical_caps(body, load, slope, demand, basis, omega)["amplitude_cap_Nm"]
            caps.append(cap)
            intervals.append(safe_interval(demand, basis, LIMIT, cap))
            works.append(power_coefficients(demand, omega))
            peaks.append(np.max(abs(demand), axis=1))
        for j, joint in enumerate(JOINTS):
            yield dict(sample=who, activity=activity, condition=grade, joint=joint,
                       layout=layout, phase_nodes=nodes, trial_scaling="T_alpha1_battery1kg",
                       q_closure_signed_error_Nm_kg=closed[j, 0, 100]-curves[j, 0, 100],
                       omega_closure_signed_error_rad_s=closed[j, 1, 100]-curves[j, 1, 100],
                       measured_endpoint_peak_Nm=peaks[0][j], closure_peak_Nm=peaks[1][j],
                       peak_delta_Nm=peaks[1][j]-peaks[0][j],
                       bilateral_demand_positive_delta_W=works[1][0]-works[0][0],
                       bilateral_demand_negative_delta_W=works[1][1]-works[0][1],
                       amplitude_cap_delta_Nm=caps[1]-caps[0],
                       interval_changed=intervals[0] != intervals[1],
                       **interval_fields("measured_endpoint", intervals[0]),
                       **interval_fields("masked_endpoint_assumed", intervals[1]))


def load_subject_curves(path):
    groups = defaultdict(dict)
    if not path.is_file():
        return groups
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["activity"] not in ("rampascent", "stairascent"):
                continue
            key = row["activity"], float(row["condition_value"]), row["subject"]
            if row["joint"] not in groups[key]:
                groups[key][row["joint"]] = np.full((2, 101), np.nan)
            pair = groups[key][row["joint"]]
            phase = round(float(row["phase_pct"]))
            pair[:, phase] = (float(row["moment_mean_Nm_kg"] or "nan"),
                              float(row["angular_velocity_mean_rad_s"] or "nan"))
    return groups


def phase_evidence(strict, path):
    people = load_subject_curves(path)
    groups = {(activity, condition, "group_mean"): {
                joint: strict.data[activity, condition, joint]
                for joint in JOINTS if (activity, condition, joint) in strict.data}
              for activity, condition in sorted({key[:2] for key in strict.data})}
    masks = []
    availability = defaultdict(dict)
    for (activity, condition, name), joints in (groups | people).items():
        waveform = np.stack([joints.get(joint, np.full((2, 101), np.nan)) for joint in JOINTS])
        # Masking only known complete original paired q/omega samples.
        if np.isfinite(waveform).all():
            terrain = "stairs" if activity == "stairascent" else "ramp"
            # Actual stair anchors record only height. Geometry-specific power caps
            # use the configured stair runs with the closest *height* for this audit.
            if terrain == "stairs":
                stairs = [s for route in config["routes"].values() for s in route["segments"]
                          if s["terrain"] == "stairs"]
                slope = min(stairs, key=lambda s: abs(s["step_height_m"]-condition))["slope_deg"]
            else:
                slope = condition
            masks.extend(dict(row, diagnostic_gravity_slope_deg=slope,
                              gravity_geometry="matched_ramp" if terrain == "ramp" else "nearest_route_stair_height")
                         for row in sample_masking(waveform, terrain, slope, name, activity, condition))
        if name != "group_mean":
            closure = close_endpoint(waveform)
            for j, joint in enumerate(JOINTS):
                if joint in joints:
                    availability[activity, condition, joint][name] = waveform[j], closure[j]
    rows = []
    for (activity, condition, joint), subjects in sorted(availability.items()):
        # Fixed complete cohort across both policies and all grids. No imputed
        # endpoints enter the paired comparison cohort.
        shared = {name for name, (strict, _) in subjects.items() if np.isfinite(strict).all()}
        for (policy_index, policy), n in product(enumerate(("P0", "P1")), NODES):
            arrays = {name: interpolate_phase(curves[policy_index], n) for name, curves in subjects.items()}
            valid = {name for name, values in arrays.items() if np.isfinite(values).all()}
            q = np.array([arrays[name][0] for name in sorted(shared)])
            for user, person in config["users"].items():
                mass = person["body_mass_kg"] + person["carried_load_kg"] + common["exo_mass_kg"] + 1.
                profile = dict(activity=activity, condition=condition, joint=joint, endpoint_policy=policy,
                               phase_nodes=n, user=user, effective_mass_kg=mass, n_curves=len(subjects),
                               n_complete_available=len(valid), n_missing=len(subjects)-len(valid),
                               n_common_complete=len(shared), status="ok" if shared else "no_common_complete_subjects")
                if shared:
                    peaks = np.max(abs(q), axis=1)*mass
                    p05, median, p95 = np.quantile(peaks, (.05, .5, .95))
                    profile.update(paired_equal_subject_mean_abs_peak_Nm=np.max(abs(q.mean(axis=0)))*mass,
                                   paired_peak_min_Nm=peaks.min(), paired_peak_p05_Nm=p05,
                                   paired_peak_median_Nm=median, paired_peak_p95_Nm=p95,
                                   paired_peak_max_Nm=peaks.max(), paired_n_over_120=int(np.sum(peaks > LIMIT)))
                rows.append(profile)
    return masks, rows or [dict(status="missing_release_subject_profiles")]


def robust_scenarios(segment, body, payload, device, layout):
    q, omega = segment.curves[:, 0], segment.curves[:, 1]
    basis = assist_basis(segment.curves, segment.terrain, 0., layout) if layout else np.zeros_like(q)
    demand, caps, corner = [], [], {}
    for alpha_l, alpha_e in CORNERS:
        scaled = m01.effective_mass(body, payload, device, alpha_l, alpha_e)
        d = q * scaled
        cap = m01.physical_caps(body, payload+device, segment.geometry["slope_deg"], d,
                                basis, omega)["amplitude_cap_Nm"]
        interval = safe_interval(d, basis, LIMIT, cap)
        result = m01.minimax_residual(d, basis, cap) if layout else dict(
            lp_status="solved", lp_peak_abs_Nm=float(np.max(abs(d))), lp_amplitude_Nm=0.)
        corner[alpha_l, alpha_e] = dict(result, interval=interval, cap=cap)
        demand.append(d)
        caps.append(cap)
    stacked, repeated, common_cap, fixed = fixed_corner_interval(demand, basis, caps)
    fixed_lp = m01.minimax_residual(stacked, repeated, common_cap) if layout else dict(
        lp_status="solved", lp_peak_abs_Nm=float(np.max(abs(stacked))), lp_amplitude_Nm=0.)
    result = dict(fixed_common_cap_Nm=common_cap, **interval_fields("fixed_amplitude", fixed),
                  adaptive_all_scenarios_pass=all(item["interval"] is not None for item in corner.values()),
                  adaptive_any_scenario_pass=any(item["interval"] is not None for item in corner.values()),
                  status="solved" if all(item["lp_status"] == "solved" for item in (*corner.values(), fixed_lp))
                  else "unknown_solver")
    q_ankle = float(np.max(abs(q[2])))
    result.update(ankle_q_peak_abs_Nm_kg=q_ankle,
                  ankle_alpha_L_times_L_plus_alpha_e_times_device_ceiling_kg=(
                      LIMIT/q_ankle-body if q_ankle else None))
    if fixed is not None and not result["adaptive_all_scenarios_pass"]:
        raise AssertionError("A common feasible amplitude must be feasible at every corner")
    if result["status"] == "solved":
        best, worst = [corner[key] for key in ((RANGE[0],)*2, (RANGE[1],)*2)]
        result.update(adaptive_best_peak_Nm=best["lp_peak_abs_Nm"], adaptive_best_A_Nm=best["lp_amplitude_Nm"],
                      adaptive_worst_peak_Nm=worst["lp_peak_abs_Nm"], adaptive_worst_A_Nm=worst["lp_amplitude_Nm"],
                      fixed_minimax_peak_Nm=fixed_lp["lp_peak_abs_Nm"],
                      fixed_minimax_A_Nm=fixed_lp["lp_amplitude_Nm"],
                      fixed_minimax_margin_Nm=LIMIT-fixed_lp["lp_peak_abs_Nm"])
        if layout:
            phase = fixed_lp["lp_limiting_phase_pct"]
            result.update(fixed_limiting_joint=fixed_lp["lp_limiting_joint"],
                          fixed_limiting_phase_pct=phase % 100,
                          fixed_limiting_alpha_L=CORNERS[phase//100][0],
                          fixed_limiting_alpha_e=CORNERS[phase//100][1])
        for values in corner.values():
            peak = values["lp_peak_abs_Nm"]
            if not best["lp_peak_abs_Nm"]-m01.TOL <= peak <= worst["lp_peak_abs_Nm"]+m01.TOL:
                raise AssertionError("Expected monotone minimax demand under uniform positive mass scaling")
        if fixed_lp["lp_peak_abs_Nm"] < worst["lp_peak_abs_Nm"]-m01.TOL:
            raise AssertionError("One fixed amplitude cannot improve on worst adaptive optimum")
        fixed_residual = fixed_lp["lp_peak_abs_Nm"]
        if ((fixed is None and fixed_residual < LIMIT-m01.TOL)
                or (fixed is not None and fixed_residual > LIMIT+m01.TOL)):
            raise AssertionError("The fixed-amplitude LP and interval disagree")
    for (a_l, a_e), item in corner.items():
        prefix = f"corner_L{a_l:g}_e{a_e:g}"
        result.update(interval_fields(prefix, item["interval"]))
        result.update({f"{prefix}_peak_Nm":item.get("lp_peak_abs_Nm"), f"{prefix}_cap_Nm":item["cap"]})
    return result


def robust_bounds(policy_segments, periodic):
    outcomes = []
    for policy, segments in policy_segments.items():
        for segment, (user, person) in product(segments, config["users"].items()):
            for mode in ("N", "P", "powered"):
                masses = (None,) if mode == "N" else m01.MASSES
                for mass, layout in product(masses, m01.LAYOUTS if mode == "powered" else ("",)):
                    device = common["exo_mass_kg"] + mass if mass is not None else 0.
                    payload = person["carried_load_kg"]
                    row = dict(endpoint_policy=policy, user=user, **segment.columns(), mode=mode,
                               layout=layout, battery_mass_kg=mass, payload_kg=payload, device_kg=device,
                               alpha_L_min=RANGE[0], alpha_L_max=RANGE[1],
                               alpha_e_min=RANGE[0], alpha_e_max=RANGE[1],
                               periodic_closure_assumed=policy == "P1" and bool(closure_anchors(segment, periodic)))
                    if segment.curves is None:
                        row.update(status="unknown_reference")
                    else:
                        row.update(robust_scenarios(segment, person["body_mass_kg"], payload, device, layout))
                    outcomes.append(row)
    return outcomes


def compare_full_task(trip, control):
    return bool("arrival" in trip["event"].split("+") and "arrival" in control["event"].split("+")
                and trip["task_identity"] == control["task_identity"]
                and abs(trip["distance"]-control["distance"]) < 1e-6)


def dynamic_grid(reference, segments):
    active_configs = {(r["mode"], r["layout"]) for r in m01.read_csv(OLD / "route_status.csv")
                      if r["user"] == "T" and r["route"] == "S1" and r["alpha"] == "0.5"
                      and r["battery_mass_kg"] == "1.0" and r["bounded_interval_status"] == "necessary_pass"
                      and r["mode"] in ("C", "D")}
    if active_configs != set(product("CD", m01.LAYOUTS)):
        raise ValueError("M01 did not identify the expected four active configurations")
    drive = Drive()
    assert drive.kappa_minus == 0. and drive.charge_limit_W == 0.
    payload = config["users"]["T"]["carried_load_kg"]
    body = config["users"]["T"]["body_mass_kg"]
    route = [s for s in segments if s.route == "S1"]
    rows, trace = [], []
    for alpha in DYNAMIC_ALPHA:
        controls = {mode: simulate_coupled(reference, "T", "S1", mode, 1., alpha=alpha,
                                           safe=True, drive=drive, record=True) for mode in "NP"}
        cases = [(mode, "", None, None, False, trip) for mode, trip in controls.items()]
        for (mode, layout), soc, reserve, budget in product(sorted(active_configs), (.25, 1.), (0., .15),
                                                           (False, True)):
            trip = simulate_coupled(reference, "T", "S1", mode, 1., soc=soc, alpha=alpha, safe=True,
                                    layout=layout, reserve=reserve, budget=budget, drive=drive, record=True)
            cases.append((mode, layout, soc, reserve, budget, trip))
        for mode, layout, soc, reserve, budget, trip in cases:
            case = f"T-S1-{alpha:g}-{mode}-{layout or 'passive'}-{soc}-{reserve}-{int(budget)}"
            external = payload + (common["exo_mass_kg"] + 1. if mode != "N" else 0.)
            static = [m01.joint_state(segment, body, external, body+alpha*external, layout)[0]
                      for segment in route]
            known_peaks = [r["lp_peak_abs_Nm"] for r in static if "lp_peak_abs_Nm" in r]
            arrival = "arrival" in trip["event"].split("+")
            peak = finite(trip["peak_Nm"])
            row = dict(case=case, user="T", route="S1", mode=mode, battery_mass_kg=1.,
                       modeled_initial_soc=soc, reserve_fraction=reserve, budget=budget, safe=True,
                       task_pace=False, reference_policy="P0", drive="non_regenerative",
                       alpha=alpha, alpha_scope="mechanism_only" if alpha == 0. else "assumed",
                       layout=layout, event=trip["event"], arrival=arrival,
                       static_all_segment_interval_pass=all(s["amplitude_interval_pass"] is True for s in static),
                       static_first_infeasible_segment=next((i for i, s in enumerate(static, 1)
                                                            if s["amplitude_interval_pass"] is False), None),
                       static_worst_minimax_margin_Nm=LIMIT-max(known_peaks) if len(known_peaks) == len(route) else None,
                       actual_torque_peak_Nm=peak, actual_torque_margin_Nm=LIMIT-peak if peak is not None else None,
                       raw_stop_segment_zero_based=trip["stop_segment"],
                       stop_segment=trip["stop_segment"]+1 if trip["stop_segment"] is not None else None)
            for key in ("distance", "ascent", "minutes", "route_distance", "fatigue", "remaining_Wh",
                        "minimum_Wh", "used_Wh", "human_Wh", "human_net_Wh", "coverage", "boundary_m",
                        "proposal_peak_Nm", "infeasible_min_excess", "positive_Wh", "negative_Wh",
                        "discharged_Wh", "recovered_Wh", "overload_minutes", "joint_excess_minutes"):
                row[key] = finite(trip[key])
            if mode in "CD":
                for baseline, control in controls.items():
                    row[f"{baseline}_matched_full_task"] = compare_full_task(trip, control)
                    row[f"{baseline}_event"] = control["event"]
                    row[f"{baseline}_distance_m"] = control["distance"]
                    if row[f"{baseline}_matched_full_task"]:
                        row[f"{baseline}_minus_active_human_Wh"] = control["human_Wh"]-trip["human_Wh"]
                        row[f"{baseline}_minus_active_net_Wh"] = control["human_net_Wh"]-trip["human_net_Wh"]
            rows.append(row)
            for t in trip["trajectory"]:
                trace.append(dict(case=case, **{k: finite(value) if isinstance(value, float) else value
                                               for k, value in t.items()}))
    return rows, trace


def verify_p0(segments):
    reference_names = ("segment_diagnostics", "critical_thresholds", "mass_sensitivity", "route_status",
                       "E07_regression", "reference_waveforms")
    replays = (*m01.run_segments(segments), m01.baseline_comparison(segments),
               list(m01.reference_waveforms(segments)))
    records = []
    for name, replay in zip(reference_names, replays):
        path = OLD / f"{name}.csv"
        expected = m01.read_csv(path)
        if len(replay) != len(expected):
            raise AssertionError(f"P0 replay length changed for {name}")
        max_error, exact_numeric = 0., True
        for i, (left, right) in enumerate(zip(replay, expected), 1):
            for key, wanted in right.items():
                observed = left.get(key)
                if observed is None:
                    agrees = wanted == ""
                elif isinstance(observed, (float, np.floating)):
                    try:
                        delta = abs(float(observed) - float(wanted))
                        max_error = max(max_error, delta)
                        exact_numeric &= delta == 0.
                        agrees = delta <= 1e-10
                    except ValueError:
                        agrees = False
                else:
                    agrees = str(observed) == wanted
                if not agrees:
                    raise AssertionError(f"P0 replay mismatch {name}:{i}:{key} {observed!r} != {wanted!r}")
        records.append(dict(file=path.name, rows=len(replay), max_abs_numeric_delta=max_error,
                            exact_numeric=exact_numeric, status="pass"))
    return records


def run(args):
    if LIMIT != 120.:
        raise ValueError("The frozen single-joint threshold must be 120 N m")
    OUT.mkdir(parents=True, exist_ok=True)
    strict = GaitReference()
    periodic = PeriodicReference(strict)
    p0, p1 = all_segments(strict), all_segments(periodic)
    cover = coverage_comparison(p0, p1, periodic)
    write_csv("coverage_policy_comparison", cover)
    write_csv("endpoint_anchor_audit", periodic.audit)
    mask, subjects = phase_evidence(strict, args.subject_profiles)
    write_csv("endpoint_masking_validation", mask)
    write_csv("subject_completeness", subjects)
    print("M02.1 coverage, masking and paired cohorts", flush=True)
    external = speed.ExternalPeaks(OLD / "sources/rsos2018_moment_peaks.csv")
    sensitivity = speed.external_sensitivity(external, p0)
    write_csv("speed_peak_sensitivity", sensitivity)
    speed_results, speed_inputs = speed.evaluate(args.cache)
    for name, values in speed_results["tables"].items():
        write_csv(name, values)
    write_json("speed_model_status", speed_results["status"])
    print("M02.2 speed support and held-out validation", flush=True)
    robust = robust_bounds({"P0": p0, "P1": p1}, periodic)
    write_csv("robust_load_bounds", robust)
    print("M02.3 load bounds", flush=True)
    if not all(r["shared_waveforms_identical"] for r in cover if r["route"] == "S1"):
        raise AssertionError("S1 dynamics require unchanged P0/P1 waveforms")
    dynamic, trace = dynamic_grid(strict, p0)
    write_csv("targeted_dynamic", dynamic)
    write_csv("targeted_trajectory", trace)
    print("M02.4 targeted dynamic runs", flush=True)
    p0_results = verify_p0(p0)
    write_csv("P0_regression", p0_results)
    active = [r for r in dynamic if r["mode"] in "CD"]
    summary = dict(
        limit_Nm=LIMIT, P0_status_counts=dict(Counter(r["P0_status"] for r in cover)),
        P1_status_counts=dict(Counter(r["P1_status"] for r in cover)),
        P1_recovered=[f'{r["route"]}.{r["segment"]}' for r in cover if r["P1_policy_label"]],
        original_P0_replayed_tables=len(p0_results), endpoint_masking_rows=len(mask),
        endpoint_native_change_count=sum(r["interval_changed"] for r in mask if r["phase_nodes"] == 100),
        endpoint_dense_interval_changes=sum(r["interval_changed"] for r in mask
                                            if r["phase_nodes"] == 400 and r["joint"] == "hip"),
        endpoint_dense_feasibility_changes=sum(r["measured_endpoint_pass"] != r["masked_endpoint_assumed_pass"]
                                               for r in mask if r["phase_nodes"] == 400 and r["joint"] == "hip"),
        subject_completeness_rows=len(subjects), speed=speed_results["status"],
        robust_rows=len(robust), robust_solver_status=dict(Counter(r["status"] for r in robust)),
        robust_fixed_pass=sum(r.get("fixed_amplitude_pass", False) for r in robust),
        robust_adaptive_pass=sum(r.get("adaptive_all_scenarios_pass", False) for r in robust),
        dynamic_rows=len(dynamic), dynamic_active=len(active), dynamic_active_events=dict(Counter(r["event"] for r in active)),
        dynamic_alpha_0_5_events=dict(Counter(r["event"] for r in active if r["alpha"] == .5)),
        dynamic_alpha_1_events=dict(Counter(r["event"] for r in active if r["alpha"] == 1.)),
        dynamic_full_task_N=sum(r["N_matched_full_task"] for r in active),
        dynamic_full_task_P=sum(r["P_matched_full_task"] for r in active))
    write_json("reference_speed_summary", summary)
    files = [ROOT / name for name in ("src/biomechanics.py", "src/coupled_model.py", "src/model.py", "src/energy_accounting.py",
             "configs/scenarios.json", "docs/reference_speed.md",
             "experiments/joint_feasibility.py", "experiments/reference_speed.py",
             "experiments/speed_evidence.py", "tests/test_reference_speed.py")]
    files += [BIO / f for f in ("group_profiles.csv", "release_assets.json", "file_manifest.csv")]
    files += [OLD / row["file"] for row in p0_results]
    files += [OLD / "manifest.json", OLD / "sources/rsos2018_moment_peaks.csv",
              ROOT / "results/baseline/integrated/E07_certificates.csv"]
    if args.subject_profiles.is_file():
        files.append(args.subject_profiles)
    files.extend(speed_inputs)
    manifest = dict(experiment_base=BASE, specification_origin_main=SPEC,
                    execution_head=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                    versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__),
                    settings=dict(limit_Nm=LIMIT, phase_nodes=NODES, alpha_range=RANGE, dynamic_alpha=DYNAMIC_ALPHA,
                                  battery_kg=1., initial_soc=[.25, 1.], reserve=[0., .15], safe=True,
                                  budget=[False, True], drive="non_regenerative", phase_offset_cycles=0.),
                    sha256_convention="Git text normalized to LF; Camargo raw inputs and binary files as stored",
                    input_sha256={key: m01.artifact_sha256(path) for key, path in
                                  ((p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else
                                    "release/" + p.name, p) for p in files)},
                    output_sha256={p.relative_to(OUT).as_posix(): m01.artifact_sha256(p)
                                   for p in sorted(OUT.rglob("*")) if p.is_file() and p.name != "reference_speed_manifest.json"})
    write_json("reference_speed_manifest", manifest)
    print(f"M02 completed; {len(p0_results)} P0 tables replayed and {len(dynamic)} dynamic cases", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path,
                        default=Path(os.environ.get("TEMP", os.environ.get("TMPDIR", "."))) / "mountain-exoskeleton-m02")
    parser.add_argument("--subject-profiles", type=Path, default=BIO / "subject_profiles.csv")
    options = parser.parse_args()
    options.cache, options.subject_profiles = options.cache.resolve(), options.subject_profiles.resolve()
    run(options)
