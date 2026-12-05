"""Convert original Camargo trials to audited strides and subject-balanced curves."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from camargo_tables import read_subjects, read_table

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/biomechanics"
RESULTS = ROOT / "results/biomechanics"
RULES = json.loads((DATA / "assumptions.json").read_text(encoding="utf-8"))
JOINTS = {"hip": "hip_flexion", "knee": "knee_angle", "ankle": "ankle_angle"}
SIGNS = RULES["raw_to_output_sign"]
PHASE = np.linspace(0, 1, RULES["phase_samples"])


def write_csv(path, records):
    if not records:
        path.unlink(missing_ok=True)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def sample_at(source_time, values, target_time):
    """Align labels/conditions by preceding timestamp, without numeric averaging."""
    idx = np.searchsorted(source_time, target_time, side="right") - 1
    if idx.min() < 0 or target_time[-1] > source_time[-1] + 0.01:
        raise ValueError("Condition/gait data do not cover the kinetic time axis")
    return values[np.clip(idx, 0, len(values)-1)]


def missing_duration(time, values):
    invalid = ~np.isfinite(values)
    edges = np.diff(np.r_[False, invalid, False].astype(int))
    runs = list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))
    dt = np.median(np.diff(time))
    return max((time[b-1]-time[a]+dt for a, b in runs), default=0.0)


def resample_observed(time, values, grid):
    """Interpolate inside observed contiguous runs; never bridge missing regions."""
    result = np.full(len(grid), np.nan)
    valid = np.isfinite(values)
    edges = np.diff(np.r_[False, valid, False].astype(int))
    for a, b in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)):
        if b-a < 2:
            continue
        inside = (grid >= time[a]-1e-10) & (grid <= time[b-1]+1e-10)
        result[inside] = np.interp(grid[inside], time[a:b], values[a:b])
    return result


def process_trial(path, subjects):
    relative = path.relative_to(DATA / "raw")
    subject, date, mode, _, trial = relative.parts
    base = path.parent.parent
    required = {s: base / s / trial for s in ("id", "ik", "jp", "conditions", "gcLeft", "gcRight")}
    absent = [s for s, p in required.items() if not p.exists()]
    if absent:
        raise ValueError("Missing paired files: " + ",".join(absent))
    tables = {s: read_table(p) for s, p in required.items()}
    moments, angles, powers = (tables[s][1] for s in ("id", "ik", "jp"))
    time = moments["Header"].astype(float)
    if not np.all(np.isfinite(time)) or np.any(np.diff(time) <= 0):
        raise ValueError("Kinetic timestamps must increase strictly")
    for table in (angles, powers):
        if table["Header"].shape != time.shape or not np.allclose(table["Header"], time, atol=1e-8, rtol=0):
            raise ValueError("Kinematic/kinetic/power timestamps differ")
    ct, meta = tables["conditions"][1:]
    if mode == "treadmill":
        speed = sample_at(ct["Header"], ct["Speed"].astype(float), time)
        labels = np.full(len(time), "treadmill", dtype=object)
        grade, height = 0.0, 0.0
    else:
        speed = None
        labels = sample_at(ct["Header"], ct["Label"], time)
        grade = float(meta.get("rampIncline", 0))
        # The ORIGINAL condition field stairHeight is inches, not metres.
        raw_height = float(meta.get("stairHeight", 0))
        if mode == "stair" and raw_height not in (4, 5, 6, 7):
            raise ValueError(f"Unexpected raw stair height: {raw_height}; verify units")
        height = raw_height * 0.0254
    mass = subjects[subject]["mass_kg"]
    records, curves = [], []
    for side, sensor in (("r", "gcRight"), ("l", "gcLeft")):
        gc = tables[sensor][1]
        phase = sample_at(gc["Header"], gc["HeelStrike"].astype(float), time)
        bounds = np.flatnonzero(np.diff(phase) < -50) + 1
        for index, (a, b) in enumerate(zip(bounds[:-1], bounds[1:])):
            ts = time[a:b+1]
            duration = float(ts[-1]-ts[0])
            label, count = Counter(labels[a:b]).most_common(1)[0]
            purity = count / (b-a)
            reasons = []
            if not RULES["allowed_stride_duration_s"][0] <= duration <= RULES["allowed_stride_duration_s"][1]:
                reasons.append("duration_outside_0.4_3_s")
            if mode == "treadmill":
                local_speed = speed[a:b]
                walking_speed = float(np.median(local_speed))
                if walking_speed < 0.5 or np.ptp(local_speed) > 0.01:
                    reasons.append("speed_transition_or_stopped")
                condition = walking_speed
            else:
                walking_speed = ""
                if label not in ("rampascent", "rampdescent", "stairascent", "stairdescent") or purity < RULES["minimum_terrain_purity"]:
                    reasons.append("transition_or_idle")
                condition = grade if mode == "ramp" else height
            stride = f"{subject}/{date}/{mode}/{trial}/{side}/{index:04d}"
            for joint, coordinate in JOINTS.items():
                coordinate = f"{coordinate}_{side}"
                moment = moments[coordinate + "_moment"][a:b+1].astype(float)
                angle = angles[coordinate][a:b+1].astype(float)
                power = powers[coordinate + "_power"][a:b+1].astype(float)
                coverage = float(np.isfinite(moment).mean())
                gap = float(missing_duration(ts, moment))
                # Permit small edge gaps but preserve them as NaN in curves.
                complete = (coverage >= RULES["minimum_observed_kinetics_fraction"]
                            and gap <= RULES["maximum_missing_run_s"])
                if not np.isfinite(angle).all():
                    complete = False
                valid = np.isfinite(moment)
                peak = float(np.max(np.abs(moment[valid]))) if valid.any() else ""
                reason = list(reasons)
                if not complete:
                    reason.append("incomplete_kinetics")
                accepted = not reason
                # Identity check uses original measured joint power and a numerical
                # derivative; it diagnoses units/sign, not physiological validity.
                angular_velocity = np.deg2rad(np.gradient(angle, ts))
                predicted_power = moment * angular_velocity
                check = np.isfinite(predicted_power) & np.isfinite(power)
                power_rel_error = (float(np.sqrt(np.mean((predicted_power[check]-power[check])**2)) /
                                   max(np.sqrt(np.mean(power[check]**2)), 1.0)) if check.any() else "")
                record = dict(stride_id=stride, subject=subject, side=side, joint=joint,
                    mode=mode, activity=str(label), condition_value=condition,
                    slope_deg=(-grade if "descent" in str(label) else grade) if mode == "ramp" else 0.0,
                    step_height_m=height, speed_m_s=walking_speed, mass_kg=mass,
                    start_s=float(ts[0]), duration_s=duration, terrain_purity=purity,
                    observed_fraction=coverage, max_missing_s=gap,
                    observed_peak_abs_Nm=peak,
                    observed_peak_abs_Nm_kg=peak/mass if peak != "" else "",
                    power_identity_relative_rmse=power_rel_error,
                    power_identity_warning=power_rel_error != "" and power_rel_error > RULES["power_identity_relative_rmse_warning"],
                    moment_review_flag=peak != "" and peak/mass > RULES["moment_review_flag_Nm_kg"],
                    accepted=accepted, exclusion_reason=";".join(reason))
                records.append(record)
                if accepted:
                    grid = ts[0] + PHASE * duration
                    curve = dict(record)
                    curve["moment"] = resample_observed(ts, SIGNS[joint]*moment/mass, grid)
                    curve["angle"] = resample_observed(ts, SIGNS[joint]*np.deg2rad(angle), grid)
                    curve["power"] = resample_observed(ts, power/mass, grid)
                    curve["power_reconstructed"] = resample_observed(ts, predicted_power/mass, grid)
                    curve["angular_velocity"] = resample_observed(ts, SIGNS[joint]*angular_velocity, grid)
                    curves.append(curve)
    return records, curves


def summarize(curves):
    grouped = defaultdict(list)
    for c in curves:
        grouped[c["subject"], c["activity"], c["condition_value"], c["joint"]].append(c)
    subject_rows, group_rows = [], []
    across = defaultdict(list)
    for (subject, activity, condition, joint), items in sorted(grouped.items()):
        for idx, phase in enumerate(PHASE):
            row = dict(subject=subject, activity=activity, condition_value=condition,
                       joint=joint, phase_pct=phase*100, n_strides=len(items))
            for signal, unit in (("moment", "Nm_kg"), ("angle", "rad"), ("power", "W_kg"), ("power_reconstructed", "W_kg"), ("angular_velocity", "rad_s")):
                values = np.array([c[signal][idx] for c in items])
                row[f"{signal}_mean_{unit}"] = float(np.nanmean(values)) if np.isfinite(values).any() else ""
            row["moment_n_observed"] = sum(np.isfinite(c["moment"][idx]) for c in items)
            subject_rows.append(row)
            across[activity, condition, joint, idx].append(row)
    for (activity, condition, joint, idx), items in sorted(across.items()):
        row = dict(activity=activity, condition_value=condition, joint=joint,
                   phase_pct=PHASE[idx]*100, n_subjects_total=len(items))
        for signal, unit in (("moment", "Nm_kg"), ("angle", "rad"), ("power", "W_kg"), ("power_reconstructed", "W_kg"), ("angular_velocity", "rad_s")):
            values = np.array([r[f"{signal}_mean_{unit}"] for r in items
                               if r[f"{signal}_mean_{unit}"] != ""], dtype=float)
            row[f"{signal}_n_subjects"] = len(values)
            row[f"{signal}_mean_{unit}"] = float(np.mean(values)) if len(values) else ""
            row[f"{signal}_sd_{unit}"] = float(np.std(values, ddof=1)) if len(values)>1 else ""
        group_rows.append(row)
    return subject_rows, group_rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--subjects", default="all")
    args = p.parse_args()
    subjects = read_subjects(DATA / "raw/SubjectInfo.mat")
    write_csv(RESULTS / "subjects.csv", [dict(subject=k, **v) for k, v in subjects.items()])
    records, curves, errors = [], [], []
    paths = sorted((DATA / "raw").glob("AB*/*/*/id/*.mat"))
    if args.subjects != "all":
        paths = [p for p in paths if p.relative_to(DATA / "raw").parts[0] in args.subjects.split(",")]
    for n, path in enumerate(paths):
        subject = path.relative_to(DATA / "raw").parts[0]
        if args.subjects != "all" and subject not in args.subjects.split(","):
            continue
        try:
            r, c = process_trial(path, subjects)
            records.extend(r)
            curves.extend(c)
        except (ValueError, KeyError, OSError) as exc:
            errors.append(dict(file=str(path.relative_to(DATA)), error=str(exc)))
        if (n+1) % 100 == 0:
            print(f"Processed {n+1}/{len(paths)} trials; {len(curves)} accepted joint-strides", flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    write_csv(RESULTS / "stride_qc.csv", records)
    write_csv(RESULTS / "trial_errors.csv", errors)
    if not errors:
        (RESULTS / "trial_errors.csv").write_text("file,error\n")
    subject_rows, group_rows = summarize(curves)
    write_csv(RESULTS / "subject_profiles.csv", subject_rows)
    write_csv(RESULTS / "group_profiles.csv", group_rows)
    # A compact binary retains every accepted stride; CSV summaries stay reviewable.
    processed = DATA / "processed"
    processed.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(processed / "normalized_strides.npz",
        phase_pct=PHASE*100,
        stride_id=np.array([c["stride_id"] for c in curves]),
        joint=np.array([c["joint"] for c in curves]),
        moment_Nm_kg=np.array([c["moment"] for c in curves]),
        angle_rad=np.array([c["angle"] for c in curves]),
        angular_velocity_rad_s=np.array([c["angular_velocity"] for c in curves]),
        power_W_kg=np.array([c["power"] for c in curves]),
        power_reconstructed_W_kg=np.array([c["power_reconstructed"] for c in curves]))
    report = dict(trials_found=len(paths), trial_errors=len(errors),
        subjects_processed=sorted(set(r["subject"] for r in records)),
        joint_stride_records=len(records), accepted_joint_strides=len(curves),
        accepted_unique_strides=len(set(c["stride_id"] for c in curves)),
        accepted_by_activity=dict(Counter(c["activity"] for c in curves)),
        rejection_reasons=dict(Counter(reason for r in records for reason in r["exclusion_reason"].split(";") if reason)),
        power_identity_warnings_accepted=sum(bool(c["power_identity_warning"]) for c in curves),
        moment_review_flags_accepted=sum(bool(c["moment_review_flag"]) for c in curves),
        phases_per_stride=len(PHASE),
        moment_units_raw="Nm; original STRIDES.m divides id by subjectMass",
        condition_stair_height_raw_units="inches; converted with factor 0.0254",
        output_positive_direction="hip flexion, knee flexion, ankle dorsiflexion; knee angle and moment negated together",
        aggregation="within subject first; equal weight to subjects at each phase; SD is descriptive, not CI")
    (RESULTS / "processing_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    if errors:
        raise SystemExit("Some trials failed; inspect trial_errors.csv")
    if not curves:
        raise SystemExit("No usable strides")


if __name__ == "__main__":
    main()
