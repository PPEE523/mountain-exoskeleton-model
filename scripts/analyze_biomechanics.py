"""Create data handoff tables, participant-held-out checks, and publication figures."""
from collections import defaultdict
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from preprocess_biomechanics import RESULTS, ROOT, RULES, write_csv


def read_csv(name):
    with (RESULTS / name).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main():
    qc = read_csv("stride_qc.csv")
    groups = defaultdict(list)
    for r in qc:
        groups[r["activity"], float(r["condition_value"]), r["joint"]].append(r)
    summary, participant_peaks = [], []
    for (activity, condition, joint), items in sorted(groups.items()):
        accepted = [r for r in items if r["accepted"] == "True"]
        peaks = np.array([float(r["observed_peak_abs_Nm_kg"]) for r in accepted])
        by_participant = defaultdict(list)
        for row in accepted:
            by_participant[row["subject"]].append(float(row["observed_peak_abs_Nm_kg"]))
        participant_medians = np.array([np.median(values) for values in by_participant.values()])
        for subject, values in sorted(by_participant.items()):
            participant_peaks.append(dict(subject=subject, activity=activity,
                condition_value=condition, joint=joint, n_strides=len(values),
                observed_peak_median_Nm_kg=float(np.median(values)),
                observed_peak_mean_Nm_kg=float(np.mean(values)),
                observed_peak_max_Nm_kg=float(np.max(values))))
        summary.append(dict(activity=activity, condition_value=condition, joint=joint,
            n_subjects_observed=len(set(r["subject"] for r in items)),
            n_subjects_accepted=len(set(r["subject"] for r in accepted)),
            joint_strides_total=len(items), joint_strides_accepted=len(accepted),
            peak_median_Nm_kg=float(np.median(peaks)) if len(peaks) else "",
            peak_p05_Nm_kg=float(np.percentile(peaks, 5)) if len(peaks) else "",
            peak_p95_Nm_kg=float(np.percentile(peaks, 95)) if len(peaks) else "",
            participant_peak_median_mean_Nm_kg=float(np.mean(participant_medians)) if len(participant_medians) else "",
            participant_peak_median_p05_Nm_kg=float(np.percentile(participant_medians, 5)) if len(participant_medians) else "",
            participant_peak_median_p95_Nm_kg=float(np.percentile(participant_medians, 95)) if len(participant_medians) else "",
            power_identity_warnings=sum(r["power_identity_warning"] == "True" for r in accepted),
            moment_review_flags=sum(r["moment_review_flag"] == "True" for r in accepted)))
    write_csv(RESULTS / "condition_summary.csv", summary)
    write_csv(RESULTS / "participant_peak_summary.csv", participant_peaks)

    subject_rows = read_csv("subject_profiles.csv")
    profiles = defaultdict(dict)
    for r in subject_rows:
        key = r["activity"], float(r["condition_value"]), r["joint"]
        subject = r["subject"]
        if subject not in profiles[key]:
            profiles[key][subject] = np.full(101, np.nan)
        profiles[key][subject][round(float(r["phase_pct"]))] = (
            float(r["moment_mean_Nm_kg"]) if r["moment_mean_Nm_kg"] else np.nan)
    validation = []
    for (activity, condition, joint), subject_profiles in sorted(profiles.items()):
        for held_out, actual in sorted(subject_profiles.items()):
            other = [v for s, v in subject_profiles.items() if s != held_out]
            if not other:
                continue
            matrix = np.array(other)
            count = np.isfinite(matrix).sum(axis=0)
            prediction = np.divide(np.nansum(matrix, axis=0), count,
                out=np.full(101, np.nan), where=count>0)
            usable = np.isfinite(prediction) & np.isfinite(actual)
            if not usable.any():
                continue
            error = actual[usable]-prediction[usable]
            validation.append(dict(held_out_subject=held_out, activity=activity,
                condition_value=condition, joint=joint, training_subjects=len(other),
                phases_compared=int(usable.sum()), rmse_Nm_kg=float(np.sqrt(np.mean(error**2))),
                mae_Nm_kg=float(np.mean(np.abs(error))),
                observed_peak_error_Nm_kg=float(abs(np.max(abs(actual[usable]))-np.max(abs(prediction[usable]))))))
    write_csv(RESULTS / "validation_loso.csv", validation)

    group_rows = read_csv("group_profiles.csv")
    curves = defaultdict(list)
    for r in group_rows:
        curves[r["activity"], float(r["condition_value"]), r["joint"]].append(r)
    figures = RESULTS / "figures"
    figures.mkdir(exist_ok=True)
    for activity, title, unit in (("rampascent", "Ramp ascent", "deg"),
                                  ("stairascent", "Stair ascent", "m")):
        fig, axes = plt.subplots(1, 3, figsize=(12, 3.7), sharex=True, layout="constrained")
        for ax, joint in zip(axes, ("hip", "knee", "ankle")):
            keys = sorted(k for k in curves if k[0] == activity and k[2] == joint)
            for key in keys:
                rows = sorted(curves[key], key=lambda r: float(r["phase_pct"]))
                x = np.array([float(r["phase_pct"]) for r in rows])
                y = np.array([float(r["moment_mean_Nm_kg"]) if r["moment_mean_Nm_kg"] else np.nan for r in rows])
                ax.plot(x, y, label=f"{key[1]:g} {unit}", linewidth=1.4)
            ax.axhline(0, color="gray", linewidth=.6)
            ax.set(title=joint.capitalize(), xlabel="Gait cycle (%)", ylabel="Moment (N m/kg)")
            ax.grid(alpha=.2)
        if keys:
            axes[-1].legend(fontsize=8)
        fig.suptitle(f"{title}: equal-weight participant mean; unassisted source trials", fontsize=11)
        fig.savefig(figures / f"{activity}_moments.pdf")
        fig.savefig(figures / f"{activity}_moments.png", dpi=160)
        plt.close(fig)

    source_conditions = {
        "ramp": sorted(set(float(r["condition_value"]) for r in group_rows if r["activity"] == "rampascent")),
        "stairs": sorted(set(float(r["condition_value"]) for r in group_rows if r["activity"] == "stairascent"))}
    config = json.loads((ROOT / "configs/scenarios.json").read_text(encoding="utf-8"))
    coverage = []
    for route, value in config["routes"].items():
        for idx, seg in enumerate(value["segments"], start=1):
            terrain = seg["terrain"]
            value = seg["slope_deg"] if terrain == "ramp" else seg["step_height_m"]
            support = source_conditions[terrain]
            if not support:
                status, lo, hi = "no_data", "", ""
            elif value < min(support)-1e-9:
                status, lo, hi = "below_measured_range", min(support), min(support)
            elif value > max(support)+1e-9:
                status, lo, hi = "above_measured_range", max(support), max(support)
            else:
                lo, hi = max(v for v in support if v <= value+1e-9), min(v for v in support if v >= value-1e-9)
                status = "measured_condition" if abs(lo-hi)<1e-9 else "interpolation_supported"
            tolerance = RULES["boundary_approximation_tolerance"]["ramp_deg" if terrain == "ramp" else "stair_height_m"]
            small_difference = bool(support and "range" in status and abs(value-lo) <= tolerance)
            coverage.append(dict(route=route, segment=idx, terrain=terrain,
                requested_value=value, unit="deg" if terrain == "ramp" else "m",
                support_status=status, lower_condition=lo, upper_condition=hi,
                practical_mapping="optional_nearest_boundary_approximation" if small_difference else status,
                additional_limit="unloaded source; slope and speed not jointly controlled" if terrain == "ramp"
                                 else "height matching only; tread, slope and speed not independently matched"))
    write_csv(RESULTS / "route_data_coverage.csv", coverage)
    print(f"Wrote {len(summary)} condition summaries, {len(validation)} held-out checks, {len(coverage)} route mappings")


if __name__ == "__main__":
    main()
