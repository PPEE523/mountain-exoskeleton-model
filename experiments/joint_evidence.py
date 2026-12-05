"""Participant-level and source-data checks used by the M01 experiment."""

from collections import Counter, defaultdict
from csv import DictReader
from itertools import product
from math import atan2, cos, degrees, radians, sin
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np

from experiments.joint_feasibility import BIO, JOINTS, LIMIT, OUT, ROOT, read_csv, write_csv
from src.model import common, config

sys.path.insert(0, str(ROOT / "scripts"))
from camargo_tables import read_subjects, read_table
from preprocess_biomechanics import JOINTS as RAW_JOINTS, RULES, SIGNS, sample_at

NODES = (100, 200, 400)
CAMARGO = "https://www.epic.gatech.edu/opensource-biomechanics-camargo-et-al/"
RAW_SOURCE = "https://doi.org/10.17632/fcgm3chfff.2"
STURDY = "https://pubmed.ncbi.nlm.nih.gov/40305925/"
RSOS_PEAKS = OUT / "sources/rsos2018_moment_peaks.csv"


def phase_grid(values, n):
    """Interpolate the recorded 0–100% endpoint grid, excluding duplicate 100%."""
    values = np.asarray(values)
    grid = np.arange(n) * (100. / n)
    return np.interp(grid, np.arange(101), values)


def participant_curves(path):
    curves = defaultdict(dict)
    if not path.is_file():
        return curves
    # Stream (~44 MB), retaining only the two ascent activities.
    with path.open(encoding="utf-8", newline="") as stream:
        for row in DictReader(stream):
            if row["activity"] not in ("rampascent", "stairascent"):
                continue
            key = row["activity"], float(row["condition_value"]), row["joint"]
            result = curves[key].setdefault(row["subject"], np.full(101, np.nan))
            result[round(float(row["phase_pct"]))] = float(row["moment_mean_Nm_kg"] or "nan")
    return curves


def subject_statistics(matrix, mass_scale):
    """One peak per subject. Unknown phases cannot establish a complete peak."""
    matrix = np.asarray(matrix) * np.asarray(mass_scale)[..., None]
    valid = np.isfinite(matrix).all(axis=1)
    peaks = np.max(abs(matrix[valid]), axis=1)
    stats = dict(n_complete=len(peaks), n_incomplete=len(matrix)-len(peaks))
    if len(peaks):
        p05, median, p95 = np.quantile(peaks, [.05, .5, .95])
        exceed = peaks > LIMIT
        stats.update(equal_subject_complete_mean_peak_Nm=float(np.max(abs(matrix[valid].mean(axis=0)))),
                     subject_peak_min_Nm=float(peaks.min()), subject_peak_p05_Nm=float(p05),
                     subject_peak_median_Nm=float(median), subject_peak_p95_Nm=float(p95),
                     subject_peak_max_Nm=float(peaks.max()), n_peak_over_120=int(exceed.sum()),
                     n_peak_within_1_Nm_of_limit=int(np.sum(abs(peaks-LIMIT) <= 1.)),
                     percent_sample_over_120=float(exceed.mean()*100))
    return stats


def study_conditions(reference):
    source = read_csv(BIO / "condition_summary.csv")
    accepted = defaultdict(list)
    for row in source:
        key = row["activity"], float(row["condition_value"]), row["joint"]
        if int(row["n_subjects_accepted"]):
            accepted[key].append(row)
    rows = []
    for (activity, condition, joint), matches in sorted(accepted.items()):
        # Preserve the full counts for ramp/stair anchors and for each exact retained belt-speed value.
        if activity not in ("rampascent", "stairascent", "treadmill"):
            continue
        if len(matches) != 1:
            raise ValueError(f"Duplicated condition in condition_summary: {activity}, {condition}, {joint}")
        match = matches[0]
        treadmill = activity == "treadmill"
        rows.append(dict(activity=activity, condition=condition, joint=joint,
                         condition_unit="m/s" if treadmill else ("deg" if activity == "rampascent" else "m"),
                         n_subjects_observed=int(match["n_subjects_observed"]),
                         n_subjects_accepted=int(match["n_subjects_accepted"]),
                         n_joint_strides_accepted=int(match["joint_strides_accepted"]),
                         model_anchor=(activity, condition, joint) in reference.data,
                         q_speed_metadata="raw_belt_Speed" if treadmill else "unknown_overground",
                         omega_speed_metadata="raw_belt_Speed" if treadmill else "unknown_overground",
                         condition_support=("retained_belt_speed_not_factorial_grade" if treadmill else
                                            "unassisted_measured_geometry")))
    return rows


def d03(reference, segments, path, diagnostics):
    all_people = participant_curves(path)
    masses = {r["subject"]: float(r["mass_kg"]) for r in read_csv(BIO / "subjects.csv")}
    scenarios = {"Camargo_subject_body_only": None}
    for user, person in config["users"].items():
        scenarios[f"{user}_alpha1_battery1kg"] = (person["body_mass_kg"] + person["carried_load_kg"]
                                                 + common["exo_mass_kg"] + 1.)
    rows = []
    largest_rebuild_error = 0.
    for (activity, condition, joint), curve in sorted(reference.data.items()):
        people = all_people.get((activity, condition, joint), {})
        names = sorted(people)
        if not names:
            rows.append(dict(activity=activity, condition=condition, joint=joint,
                             status="missing_release_subject_profiles" if not path.is_file()
                             else "missing_subject_condition"))
            continue
        matrix = np.stack([people[name] for name in names])
        baseline_complete = np.isfinite(matrix[:, :100]).all(axis=1)
        available = np.isfinite(curve[0]) & np.isfinite(matrix).any(axis=0)
        if available.any():
            rebuilt = np.nanmean(matrix[:, available], axis=0)
            error = float(np.max(abs(rebuilt - curve[0, available])))
            largest_rebuild_error = max(largest_rebuild_error, error)
            if error > 1e-10:
                raise ValueError("Release subject means disagree with main group_profiles.csv")
        for (label, scale), nodes in product(scenarios.items(), NODES):
            if scale is None:
                scale = np.asarray([masses[name] for name in names])
            nodes_matrix = np.stack([phase_grid(v, nodes) for v in matrix])
            shared = baseline_complete & np.isfinite(nodes_matrix).all(axis=1)
            comparison_scale = scale if np.ndim(scale) == 0 else scale[shared]
            old_peaks = np.max(abs(matrix[shared, :100]), axis=1) * comparison_scale
            new_peaks = np.max(abs(nodes_matrix[shared]), axis=1) * comparison_scale
            group = phase_grid(curve[0], nodes)
            group_peak = float(np.max(abs(group))) if np.isfinite(group).all() else None
            rows.append(dict(activity=activity, condition=condition, joint=joint, status="available",
                             n_subject_curves=len(names), mass_scaling=label,
                             fixed_effective_mass_kg=float(scale) if np.ndim(scale) == 0 else None,
                             phase_nodes=nodes, frozen_group_peak_Nm_kg=group_peak,
                             n_same_complete_as_100=int(shared.sum()),
                             n_paired_threshold_changes=int(np.sum((old_peaks > LIMIT) != (new_peaks > LIMIT))),
                             frozen_group_peak_at_fixed_mass_Nm=(
                                 float(group_peak * scale) if np.ndim(scale) == 0 and group_peak is not None else None),
                             interpretation="empirical_unassisted_reference_sample_with_scenario_scaling",
                             **subject_statistics(nodes_matrix, scale)))
    write_csv("subject_peaks", rows)

    resolution = []
    peaks_by_segment = {}
    for segment, (user, person), joint in product(segments, config["users"].items(), JOINTS):
        row = dict(user=user, **segment.columns(), joint=joint, battery_mass_kg=1., alpha=1.)
        if segment.curves is not None:
            j = JOINTS.index(joint)
            m = segment.mapping
            lo = reference.data[m["activity"], m["condition_lo"], joint][0]
            hi = reference.data[m["activity"], m["condition_hi"], joint][0]
            weight = m["condition_hi_weight"]
            q = (1-weight) * lo + weight * hi
            mass = person["body_mass_kg"] + person["carried_load_kg"] + common["exo_mass_kg"] + 1.
            peaks = [float(np.max(abs(phase_grid(q, n)))) for n in NODES]
            peaks_by_segment[segment.route, segment.index, joint] = peaks
            observed = [peak * mass for peak in peaks]
            np.testing.assert_allclose(observed[0], np.max(abs(segment.curves[j, 0])) * mass,
                                       rtol=0, atol=1e-10)
            row.update({f"peak_{n}_Nm": value for n, value in zip(NODES, observed)})
            row.update(delta_max_Nm=max(observed)-min(observed),
                       distance_from_limit_100_Nm=observed[0]-LIMIT,
                       threshold_class_changed=len({peak > LIMIT for peak in observed}) > 1)
        resolution.append(row)
    write_csv("phase_resolution", resolution)
    available = [r for r in resolution if "peak_100_Nm" in r]
    near = []
    grid_checked = 0
    for r in diagnostics:
        if r["mass_case"] != "as_configured" or "demand_peak_abs_Nm" not in r:
            continue
        peaks = [peak * r["effective_mass_kg"] for peak in peaks_by_segment[r["route"], r["segment"], r["joint"]]]
        changed = len({peak > LIMIT for peak in peaks}) > 1
        grid_checked += 1
        if abs(peaks[0]-LIMIT) <= 1. or changed:
            near.append({k: r[k] for k in ("user", "route", "segment", "joint", "mode", "layout",
                                           "battery_mass_kg", "alpha", "reference_status")})
            near[-1].update({f"peak_{n}_Nm": value for n, value in zip(NODES, peaks)})
            near[-1].update(threshold_class_changed=changed)
    write_csv("phase_near_threshold", near or [dict(status="no_cases_within_1_Nm_or_reclassified")])
    participant_resolution = defaultdict(list)
    for row in rows:
        if row["status"] == "available":
            key = (row["activity"], row["condition"], row["joint"], row["mass_scaling"])
            participant_resolution[key].append((row["n_complete"], row.get("n_peak_over_120")))
    return dict(subject_profiles="available" if all_people else "missing", subject_peak_rows=len(rows),
                subject_comparison_sets_with_count_changes=sum(
                    len(set(values)) > 1 for values in participant_resolution.values()),
                subject_paired_threshold_changes=sum(r.get("n_paired_threshold_changes", 0) for r in rows),
                subject_group_rebuild_max_abs_error_Nm_kg=largest_rebuild_error if all_people else None,
                phase_resolution_rows=len(resolution),
                near_limit_within_1_Nm=sum(abs(r["distance_from_limit_100_Nm"]) <= 1 for r in available),
                max_peak_change_Nm=max((r["delta_max_Nm"] for r in available), default=None),
                threshold_changes=sum(r["threshold_class_changed"] for r in available),
                D01_supported_joint_rows_rechecked=grid_checked, D01_phase_near_threshold_rows=len(near),
                D01_phase_threshold_changes=sum(r["threshold_class_changed"] for r in near))


def progression_estimate(time, position, grade_deg):
    """Signed average pelvic progression along the grade over one full stride."""
    if (len(time) < 2 or not np.isfinite(time).all() or not np.isfinite(position).all()
            or np.any(np.diff(time) <= 0)):
        return None
    duration = time[-1] - time[0]
    displacement = position[-1] - position[0]
    horizontal = float(np.linalg.norm(displacement[[0, 2]]))
    if horizontal <= 0:
        return None
    vertical = float(displacement[1])
    angle = radians(grade_deg)
    return dict(stride_duration_s=float(duration), horizontal_displacement_m=horizontal,
                vertical_displacement_m=vertical,
                pelvis_observed_ascent_angle_deg=degrees(atan2(vertical, horizontal)),
                horizontal_speed_m_s=horizontal/duration,
                along_slope_progression_m_s=(horizontal*cos(angle)+vertical*sin(angle))/duration)


def raw_audit(raw):
    support = raw / "SubjectInfo.mat"
    if not support.is_file():
        return [dict(status="missing_original_subject_metadata")], [], []
    subjects = read_subjects(support)
    unit_rows, speed_rows, inputs = [], [], [support]
    if (raw / "STRIDES.m").is_file():
        inputs.append(raw / "STRIDES.m")
    for source in sorted(raw.glob("*/*/ramp/id/*.mat")):
        folder, name = source.parent.parent, source.name
        subject = source.relative_to(raw).parts[0]
        mass = subjects[subject]["mass_kg"]
        required = {sensor: folder / sensor / name for sensor in ("id", "ik", "jp", "conditions", "gcLeft")}
        if missing := [sensor for sensor, file in required.items() if not file.is_file()]:
            unit_rows.append(dict(status="missing_paired_raw", source=source.relative_to(raw).as_posix(),
                                  missing="|".join(missing)))
            continue
        inputs.extend(required.values())
        tables = {key: read_table(file) for key, file in required.items()}
        moments, angles, powers = [tables[key][1] for key in ("id", "ik", "jp")]
        time = moments["Header"].astype(float)
        if np.any(np.diff(time) <= 0) or any(
                not np.array_equal(time, table["Header"]) for table in (angles, powers)):
            unit_rows.append(dict(status="unaligned_raw_timestamps", source=source.relative_to(raw).as_posix()))
            continue
        relpath = source.relative_to(raw).as_posix()
        for (joint, coordinate), side in product(RAW_JOINTS.items(), "rl"):
            key = f"{coordinate}_{side}"
            torque = moments[key+"_moment"].astype(float)
            omega = np.deg2rad(np.gradient(angles[key].astype(float), time))
            original = powers[key+"_power"].astype(float)
            aligned = np.isfinite(torque*omega) & np.isfinite(original)
            if not aligned.any():
                unit_rows.append(dict(status="no_aligned_finite_power", source=relpath, joint=joint, side=side))
                continue
            reconstructed = torque[aligned]*omega[aligned]
            ref_power = original[aligned]
            torque_norm = torque*SIGNS[joint]/mass
            unit_rows.append(dict(status="checked", subject=subject, source=relpath, joint=joint, side=side,
                                  n_aligned=int(aligned.sum()), mass_kg=mass, raw_to_model_sign=SIGNS[joint],
                                  raw_peak_abs_Nm=float(np.nanmax(abs(torque))),
                                  output_peak_abs_Nm_kg=float(np.nanmax(abs(torque_norm))),
                                  output_min_signed_Nm_kg=float(np.nanmin(torque_norm)),
                                  output_max_signed_Nm_kg=float(np.nanmax(torque_norm)),
                                  torque_roundtrip_max_error_Nm=float(np.nanmax(abs(torque_norm*SIGNS[joint]*mass-torque))),
                                  signed_power_invariance_max_error_W=float(np.max(abs(
                                      torque_norm[aligned]*(SIGNS[joint]*omega[aligned])*mass-reconstructed))),
                                  power_sign_agreement_fraction=float(np.mean(np.sign(reconstructed) == np.sign(ref_power))),
                                  power_relative_rmse=float(np.sqrt(np.mean((reconstructed-ref_power)**2))
                                                            / max(np.sqrt(np.mean(ref_power**2)), 1.))))
        conditions, meta = tables["conditions"][1:]
        gait = tables["gcLeft"][1]
        grade = float(meta["rampIncline"])
        speed_rows.append(dict(source="Camargo v2 raw", doi="10.17632/fcgm3chfff.2", url=RAW_SOURCE,
                               evidence_type="raw_condition_fields", status="verified_fields",
                               locator=required["conditions"].relative_to(raw).as_posix(), activity="ramp",
                               slope_deg=grade, condition_fields="|".join(conditions),
                               scope="rampIncline metadata; no recorded speed field"))
        labels = sample_at(conditions["Header"], conditions["Label"], time)
        phase = sample_at(gait["Header"], gait["HeelStrike"], time)
        bounds = np.flatnonzero(np.diff(phase) < -50) + 1
        coords = ("pelvis_tx", "pelvis_ty", "pelvis_tz")
        if not all(key in angles for key in coords):
            continue
        positions = np.column_stack([angles[key].astype(float) for key in coords])
        for a, b in zip(bounds[:-1], bounds[1:]):
            duration = time[b] - time[a]
            lo, hi = RULES["allowed_stride_duration_s"]
            if not lo <= duration <= hi or not np.all(labels[a:b+1] == "rampascent"):
                continue
            estimate = progression_estimate(time[a:b+1], positions[a:b+1], grade)
            if estimate is not None:
                speed_rows.append(dict(source="Camargo v2 raw", doi="10.17632/fcgm3chfff.2", url=RAW_SOURCE,
                                       evidence_type="single_subject_pelvis_progression", status="candidate_estimate",
                                       locator=required["ik"].relative_to(raw).as_posix(), subject=subject, n_subjects=1,
                                       activity="rampascent", slope_deg=grade, side="l",
                                       stride_start_s=float(time[a]), stride_end_s=float(time[b]),
                                       **estimate, scope="pelvis endpoint projection; no matched model reference speed"))
    for mode in ("stair", "treadmill"):
        for file in sorted(raw.glob(f"*/*/{mode}/conditions/*.mat")):
            _, table, meta = read_table(file)
            inputs.append(file)
            speed_rows.append(dict(source="Camargo v2 raw", doi="10.17632/fcgm3chfff.2", url=RAW_SOURCE,
                                   evidence_type="raw_condition_fields", status="verified_fields",
                                   locator=file.relative_to(raw).as_posix(), activity=mode,
                                   condition_fields="|".join(table),
                                   raw_stair_height_in=float(meta["stairHeight"]) if "stairHeight" in meta else None,
                                   speed_field="Speed" if "Speed" in table else None,
                                   scope="treadmill belt speed only" if "Speed" in table else "no recorded speed field"))
    return unit_rows or [dict(status="missing_complete_raw_ramp_trial")], speed_rows, inputs


def external_evidence():
    rows = read_csv(RSOS_PEAKS)
    rows.extend([
        dict(source="Camargo et al. (2021)", doi="10.1016/j.jbiomech.2021.110320", url=CAMARGO,
             evidence_type="protocol", status="verified", n_subjects=22, activity="treadmill|ramp|stair",
             scope="treadmill 0.50–1.85 m/s; six grades and four stair heights in separate overground trials"),
        dict(source="Camargo group reference", url="https://doi.org/10.17632/fcgm3chfff.2",
             evidence_type="q_and_omega_reference_speed", status="unknown", activity="rampascent|stairascent",
             scope="moment and angular velocity retain geometry labels only; no pooled speed or valid v_ref"),
        *[dict(source="Montgomery & Grabowski (2018)", doi="10.1098/rsos.180550",
               url=f"https://doi.org/10.6084/m9.figshare.{identifier}.v2",
               evidence_type="supplement_figure", status="downloaded",
               locator=f"Figure S{i}, moment panel B", n_subjects=20, source_sha256=digest,
               scope="stance-phase ensemble graphic; numerical peaks from tables; no waveform fit")
          for i, (identifier, digest) in enumerate((
              (6973967, "dc2246cbcb00449807f9056aa64dae6835b75e70d1cefff55e7e92a1797fc98d"),
              (6973952, "2d18abc335a50c7e97e52bb44b7470ea0937a0440ec30b564395bd74ce8e2111"),
              (6973976, "100d7be1781c2660f9f5b5a228fc4d904c1d66fa830d9fea0e319f1fe8e0eb27")), 1)],
        dict(source="Sturdy et al. (2025)", doi="10.1016/j.gaitpost.2025.04.007", url=STURDY,
             evidence_type="slope_by_pack_protocol", status="abstract_verified", n_subjects=14,
             locator="Abstract Methods and Results",
             scope="6 treadmill conditions; added-pack effect greatest uphill for ankle plantarflexion and hip extension"),
        dict(source="Sturdy et al. (2025)", doi="10.1016/j.gaitpost.2025.04.007",
             url="https://www.sciencedirect.com/science/article/pii/S0966636225001705",
             evidence_type="quantitative_load_moments", status="access_limited",
             locator="Publisher HTML 403, API metadata only, supplementary probe 404; SSRN 403 in download environment",
             scope="No verifiable numeric peaks or waveform file recovered from attempted endpoints"),
    ])
    return rows


def run(reference, segments, path, raw, diagnostics):
    conditions = study_conditions(reference)
    write_csv("condition_support", conditions)
    summary = d03(reference, segments, path, diagnostics)
    units, speeds, raw_inputs = raw_audit(raw)
    write_csv("raw_unit_checks", units)
    write_csv("speed_evidence", [*external_evidence(), *speeds])
    estimated = [r for r in speeds if r["status"] == "candidate_estimate"]
    unique = {k: len({r["condition"] for r in conditions if r["activity"] == k})
              for k in ("rampascent", "stairascent", "treadmill")}
    summary.update(raw_unit_checks=dict(Counter(r["status"] for r in units)),
                   raw_candidate_speed_strides=len(estimated),
                   raw_candidate_speed_subjects=len({r["subject"] for r in estimated}),
                   condition_values_with_accepted_data=unique,
                   external_speed_peak_records=len(read_csv(RSOS_PEAKS)),
                   sturdy_quantitative_status="access_limited",
                   loaded_device_mass_calibration="unidentified",
                   matched_reference_speed="unknown")
    inputs = [BIO / "subjects.csv", BIO / "release_assets.json",
              ROOT / "data/biomechanics/assumptions.json", RSOS_PEAKS, *raw_inputs]
    if path.is_file():
        inputs.append(path)
    return summary, inputs


def save_plot(fig, directory, name):
    fig.savefig(directory / f"{name}.png", dpi=300)
    fig.savefig(directory / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    svg = directory / f"{name}.svg"
    fig.savefig(svg, metadata={"Date": None})
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8", newline="\n")
    plt.close(fig)


def figures(segments, diagnostics, critical):
    directory = OUT / "figures"
    directory.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none",
                         "svg.hashsalt": "M01", "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(7.2, 4.4), layout="constrained")
    first = {(r["user"], r["route"]): r for r in critical if r["mode"] == "P" and
             r["segment"] == 1 and r["mass_case"] == "as_configured" and
             r["battery_mass_kg"] == 1. and r["joint"] == "ankle"}
    x = np.linspace(1, 4, 120)
    for user, color in (("T", "#137484"), ("R", "#963b54")):
        for route, label, style in (("S1", "S1/S2 · 5° → 5.2°", "--"), ("S3", "S3 · interpolated", "-")):
            row = first[user, route]
            y = (LIMIT/row["q_peak_abs_Nm_kg"]-row["body_kg"])/(row["payload_kg"]+common["exo_mass_kg"]+x)
            ax.plot(x, y, style, color=color, label=f"{user} · {label}", linewidth=1.75)
    ax.axhspan(.5, 1.5, facecolor="#edf3f6", edgecolor="none", linewidth=0, zorder=-4)
    ax.axhline(0, color="#646a72", linewidth=.75, zorder=-2)
    ax.set(xlabel="Battery mass (kg)", ylabel="Critical load coefficient α",
           title="Ankle-only necessary bound on the first segment", ylim=(-.4, 1.52))
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.19), ncols=2, frameon=False, fontsize=8)
    fig.supxlabel("Shading marks the exploratory range. The model requires 0 ≤ α at or below the curve.",
                  fontsize=8)
    save_plot(fig, directory, "ankle_mass_alpha_boundary")

    meta = {(s.route, s.index): s.mapping["reference_status"] for s in segments}
    baseline = {(r["user"], r["route"], r["layout"], r["segment"]): r for r in diagnostics
                if r["mode"] == "D" and r["mass_case"] == "as_configured" and r["alpha"] == 1
                and r["battery_mass_kg"] == 2.5 and r["joint"] == "ankle"}
    ids = list(product("TR", config["routes"], ("hip", "hip_knee")))
    n = max(s.index for s in segments)
    colors = ["#ffffff", "#707986", "#cde6e7", "#9e395c", "#765c9a", "#b77530", "#374e68", "#c4c9d0"]
    grid = np.zeros((len(ids), n))
    fig, ax = plt.subplots(figsize=(8.5, 5.2), layout="constrained")
    markers = []
    for i, (user, route, layout) in enumerate(ids):
        for j in range(1, n+1):
            row = baseline.get((user, route, layout, j))
            if row is None:
                continue
            if row["reference_status"] == "unsupported":
                code = 1
            elif row["reference_status"] == "missing_phase":
                code = 7
            elif not row["ankle_necessary_pass"]:
                code = 3
            elif row["amplitude_interval_pass"]:
                code = 2
            elif "unactuated_joint" in row["failure_reasons"] or "zero_basis_phase" in row["failure_reasons"]:
                code = 4
            elif "interval_conflict" in row["failure_reasons"]:
                code = 6
            else:
                code = 5
            grid[i, j-1] = code
            if meta[route, j] == "boundary":
                markers.append((j, i))
    ax.imshow(grid, cmap=ListedColormap(colors),
              norm=BoundaryNorm(np.arange(len(colors)+1)-.5, len(colors)), aspect="auto",
              interpolation="nearest", extent=(.5, n+.5, len(ids)-.5, -.5))
    if markers:
        xy = np.array(markers)
        ax.scatter(xy[:, 0], xy[:, 1], c="white", edgecolors="#202531", marker="D", s=20, linewidth=.6)
    ax.set(xticks=range(1, n+1), yticks=range(len(ids)),
           yticklabels=[f"{u} {r}  {layout.replace('_', '+')}" for u, r, layout in ids],
           xlabel="Actual route segment (1-based)", title="Bounded-amplitude failure modes by segment")
    ax.set_xticks(np.arange(.5, n+1, 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ids), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1)
    ax.tick_params(which="both", length=0)
    labels = ["Outside route", "Unsupported terrain", "Torque check passes", "Ankle over limit",
              "Other zero basis", "Physical cap", "Interval conflict", "Missing phase"]
    handles = [Patch(facecolor=colors[i], edgecolor="#c8cad0", label=labels[i])
               for i in sorted(np.unique(grid).astype(int))]
    ax.legend(handles=handles, ncols=3, loc="upper center", bbox_to_anchor=(.5, -.16),
              frameon=False, fontsize=8)
    fig.supxlabel("Model diagnosis for D, 2.5 kg, α = 1. Diamond markers indicate boundary approximation.",
                  fontsize=8)
    save_plot(fig, directory, "segment_failure_modes")
