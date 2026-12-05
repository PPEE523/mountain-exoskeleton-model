"""External signed peak sensitivity and held-out Camargo ramp speed diagnostics."""

from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import file_digest
from itertools import product
import json
from math import atan2, cos, degrees, radians, sin
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from src.biomechanics import JOINTS

ROOT = Path(__file__).resolve().parents[1]
BIO = ROOT / "results/biomechanics"
sys.path.insert(0, str(ROOT / "scripts"))
from camargo_tables import read_table
from preprocess_biomechanics import JOINTS as RAW_JOINTS, SIGNS, sample_at

EXT_SPEEDS = (1., 1.25, 1.5)
EXT_GRADES = (-9., -6., -3., 0., 3., 6., 9.)
RATIO_FLOOR = .05  # Numerical/interpretive screen in N m/kg, not a measurement limit.
MIN_SPEED_SPAN = .10
MIN_TRIALS = 3
MIN_SUBJECTS = 5
MIN_OVERLAP_WIDTH = .02
PHASE_SMOOTH = .25
TIME_ATOL = 1e-8
MAX_HEADING_RATIO = .2
MAX_RISE_DEG_ERROR = 8.
SPEED_QC_RANGE = (.3, 2.5)
OMEGA_ATOL = 5e-5
PHASE_SCOPES = {"full_cycle_0_99": 100, "observed_phase_0_97_only": 98}


class ExternalPeaks:
    def __init__(self, path):
        self.rows = defaultdict(dict)
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                key = row["joint"], row["locator"]
                self.rows[key][float(row["slope_deg"]), float(row["speed_m_s"])] = row
        self.models = {}
        for key, table in self.rows.items():
            matrix = np.array([[[float(table[g, v][field]) for field in ("peak_mean", "peak_sd")]
                                for v in EXT_SPEEDS] for g in EXT_GRADES])
            self.models[key] = RegularGridInterpolator((EXT_GRADES, EXT_SPEEDS), matrix,
                                                       bounds_error=False, fill_value=np.nan)

    def peak(self, key, slope, speed):
        if key not in self.models or not np.isfinite((slope, speed)).all():
            return None
        values = self.models[key]((slope, speed))
        return tuple(map(float, values)) if np.isfinite(values).all() else None


def peak_ratio(target, reference):
    if not np.isfinite((target, reference)).all() or min(abs(target), abs(reference)) < RATIO_FLOOR:
        return None, "near_zero_review"
    if np.sign(target) != np.sign(reference):
        return None, "opposite_published_signs"
    return abs(target)/abs(reference), "ok"


def external_sensitivity(external, segments):
    scenarios = [("", None, "ramp", g) for g in EXT_GRADES]
    scenarios += [(seg.route, seg.index, seg.terrain, seg.geometry["slope_deg"]) for seg in segments]
    for route, seg, terrain, grade in scenarios:
        for key, v, v0 in product(sorted(external.rows), EXT_SPEEDS, EXT_SPEEDS):
            joint, locator = key
            grid_source = external.rows[key][0., 1.]
            row = dict(route=route, segment=seg, terrain=terrain, grade_deg=grade,
                       joint=joint, source_peak_type=locator, target_speed_m_s=v,
                       conditional_reference_speed_m_s=v0, source_subjects=20,
                       source_doi=grid_source["doi"], supplement_url=grid_source["url"],
                       source_sha256=grid_source["source_sha256"], unit="N m/kg",
                       interpretation="external_unloaded_peak_sensitivity_only",
                       knee_extension_check=("21 table S2 extension means negative; Fig S2B stance trough negative"
                                             if joint == "knee" and "Extension" in locator else ""))
            target = external.peak(key, grade, v) if terrain == "ramp" else None
            original = external.peak(key, grade, v0) if terrain == "ramp" else None
            if target is None or original is None:
                yield dict(row, status="unknown_terrain" if terrain != "ramp" else "unknown_outside_support")
                continue
            ratio, status = peak_ratio(target[0], original[0])
            yield dict(row, status=status, interpolation="tabulated" if grade in EXT_GRADES else "linear_in_grade",
                       target_signed_peak_Nm_kg=target[0], target_reported_or_interpolated_SD=target[1],
                       reference_signed_peak_Nm_kg=original[0], reference_reported_or_interpolated_SD=original[1],
                       signed_difference_Nm_kg=target[0]-original[0], abs_peak_ratio=ratio)


def raw_member(stride_id, sensor="ik"):
    subject, date, motion, trial, _, _ = stride_id.split("/")
    return f"{subject}/{date}/{motion}/{sensor}/{trial}"


def raw_sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def matches_release_inputs(cache, files):
    package = cache / "data/biomechanics/processed/bundle_manifest.json"
    if not package.is_file() or not all(path.is_file() for path in files):
        return False
    records = {r["path"]: r for r in json.loads(package.read_text(encoding="utf-8"))["files"]}
    for path in files:
        expected = records[path.relative_to(cache).as_posix()]
        if path.stat().st_size != expected["bytes"] or raw_sha(path) != expected["sha256"]:
            raise ValueError(f"Processed release hash mismatch for {path.name}")
    return True


def align_stride(time, start, duration):
    indices = np.searchsorted(time, (start-TIME_ATOL, start+duration-TIME_ATOL))
    if indices[-1] >= len(time) or indices[0] >= indices[-1]:
        return None
    if not np.allclose(time[indices], [start, start+duration], atol=TIME_ATOL, rtol=0):
        return None
    return tuple(indices)


def project_stride(positions, duration, heading, grade):
    delta = positions[-1] - positions[0]
    horizontal = delta[[0, 2]]
    along = float(horizontal @ heading)
    transverse_axis = np.array([-heading[1], heading[0]])
    cross = float(horizontal @ transverse_axis)
    excursion = float(np.ptp(positions[:, [0, 2]] @ transverse_axis))
    incline = radians(grade)
    return dict(speed_m_s=(along*cos(incline)+delta[1]*sin(incline))/duration,
                horizontal_speed_m_s=along/duration, along_horizontal_m=along,
                cross_track_m=cross, cross_track_excursion_m=excursion, vertical_rise_m=float(delta[1]),
                cross_along_ratio=abs(cross)/along if along > 0 else None,
                lateral_excursion_along_ratio=excursion/along if along > 0 else None,
                pelvis_rise_angle_deg=degrees(atan2(delta[1], along)))


def ascent_epochs(time, pelvis, labels):
    """Fit a horizontal progression heading over each continuous ascent epoch."""
    ascent = labels == "rampascent"
    gaps = np.diff(np.r_[False, ascent, False].astype(int))
    for start, end in zip(np.flatnonzero(gaps == 1), np.flatnonzero(gaps == -1)):
        positions = pelvis[start:end]
        if end-start < 3 or not np.isfinite(positions).all():
            continue
        elapsed = time[start:end]-np.mean(time[start:end])
        displacement = elapsed @ positions[:, [0, 2]]
        norm = np.linalg.norm(displacement)
        if norm > 1e-8:
            yield start, end, displacement/norm


@dataclass
class Trial:
    subject: str
    grade: float
    joint: str
    v: float
    q: np.ndarray
    n_strides: int


def align_trials(qc_path, arrays_path, raw_dir):
    rows = defaultdict(list)
    with qc_path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            if row["activity"] == "rampascent" and row["accepted"] == "True":
                rows[raw_member(row["stride_id"])].append(row)
    with (BIO / "file_manifest.csv").open(encoding="utf-8", newline="") as file:
        raw_manifest = {row["member"]: row for row in csv.DictReader(file)}
    keys = {(row["stride_id"], row["joint"]) for trial in rows.values() for row in trial}
    with np.load(arrays_path) as d:
        if not np.allclose(d["phase_pct"], np.arange(101), atol=1e-8, rtol=0.):
            raise ValueError("Unexpected release phase grid")
        idx = {key: i for i,key in enumerate(zip(d["stride_id"], d["joint"])) if key in keys}
        moments, omegas = d["moment_Nm_kg"], d["angular_velocity_rad_s"]
    audit, files = [], []
    accepted = defaultdict(list)
    for member, trial in sorted(rows.items()):
        condition_member = raw_member(trial[0]["stride_id"], "conditions")
        receipts = [raw_manifest.get(key) for key in (member, condition_member)]
        raw, condition_raw = [raw_dir / key for key in (member, condition_member)]
        grade_values = {float(row["slope_deg"]) for row in trial}
        if len(grade_values) != 1:
            raise ValueError(f"Ramp trial has inconsistent frozen grade labels: {member}")
        grade = grade_values.pop()
        source = dict(raw_member=member, conditions_member=condition_member, grade_deg=grade,
                      subject=trial[0]["subject"], expected_joint_strides=len(trial),
                      archive=receipts[0]["archive"] if receipts[0] else None)
        if not raw.is_file() or not condition_raw.is_file() or any(r is None for r in receipts):
            files.append(dict(source, status="missing_original_file_or_receipt"))
            for r in trial:
                audit.append(dict(source, stride_id=r["stride_id"], joint=r["joint"], status="missing_original_files"))
            continue
        digests = [raw_sha(path) for path in (raw, condition_raw)]
        if any(digest != receipt["sha256"] for digest, receipt in zip(digests, receipts)):
            raise ValueError(f"Raw SHA-256 disagrees with frozen byte receipt: {member}")
        _, ik, _ = read_table(raw)
        _, conditions, geometry = read_table(condition_raw)
        if not np.isclose(float(geometry["rampIncline"]), grade, atol=1e-8, rtol=0.):
            raise ValueError(f"Original grade disagrees with stride quality table: {member}")
        time = ik["Header"].astype(float)
        pelvis = np.column_stack([ik[f"pelvis_t{d}"].astype(float) for d in "xyz"])
        dt = float(np.median(np.diff(time)))
        if not np.isfinite(time).all() or np.any(np.diff(time) <= 0) or not .004 <= dt <= .006:
            raise ValueError(f"Invalid raw IK time base: {member}")
        labels = sample_at(conditions["Header"], conditions["Label"], time)
        epochs = list(ascent_epochs(time, pelvis, labels))
        files.append(dict(source, status="sha256_verified", raw_ik_sha256=digests[0],
                          source_crc32=receipts[0]["crc32"], raw_conditions_sha256=digests[1],
                          conditions_crc32=receipts[1]["crc32"], raw_time_step_s=dt,
                          observed_ascent_epochs=len(epochs)))
        bounds = {r["stride_id"]: align_stride(time, float(r["start_s"]), float(r["duration_s"]))
                  for r in trial}
        matched = defaultdict(list)
        for r in trial:
            key = (r["stride_id"], r["joint"])
            a_b = bounds[r["stride_id"]]
            duration, purity = float(r["duration_s"]), float(r["terrain_purity"])
            record = dict(source, stride_id=key[0], side=r["side"], joint=key[1],
                          t0_s=float(r["start_s"]), duration_s=duration,
                          legacy_ascent_purity=purity, raw_time_step_s=dt)
            reasons = []
            if key not in idx:
                reasons.append("missing_paired_release_array")
            if a_b is None:
                reasons.append("raw_timestamps_no_match")
            if purity < 1.-1e-12:
                reasons.append("nonpure_ascent_label")
            if a_b is not None:
                a, b = a_b
                coords = pelvis[a:b+1]
                epoch = next(((start, end, direction) for start,end,direction in epochs
                              if start <= a and b <= end), None)
                if not np.isfinite(coords).all():
                    reasons.append("nonfinite_pelvis")
                elif epoch is None:
                    reasons.append("no_matching_pure_raw_ascent_epoch")
                else:
                    start, end, heading = epoch
                    path = pelvis[start:end]
                    span = float(np.ptp(path[:, [0, 2]] @ heading))
                    geometry = project_stride(coords, duration, heading, grade)
                    record.update(geometry, heading_x=float(heading[0]), heading_z=float(heading[1]),
                                  raw_ascent_epoch_start_s=float(time[start]),
                                  raw_ascent_epoch_duration_s=float(time[end-1]-time[start]),
                                  raw_ascent_epoch_horizontal_span_m=span)
                    ratio = geometry["lateral_excursion_along_ratio"]
                    if ratio is None or ratio > MAX_HEADING_RATIO:
                        reasons.append("off_axis_or_backward")
                    if geometry["along_horizontal_m"] > span + .05:
                        reasons.append("stride_progression_exceeds_raw_epoch")
                    if abs(geometry["pelvis_rise_angle_deg"]-grade) > MAX_RISE_DEG_ERROR:
                        reasons.append("rise_disagrees_with_grade")
                    if not SPEED_QC_RANGE[0] <= geometry["speed_m_s"] <= SPEED_QC_RANGE[1]:
                        reasons.append("speed_outside_qc_envelope")
            if key in idx and a_b is not None:
                q = moments[idx[key], :100]
                omega = omegas[idx[key], :100]
                coordinate = f"{RAW_JOINTS[key[1]]}_{r['side']}"
                t = time[a:b+1]
                angle = ik[coordinate][a:b+1].astype(float)
                original = SIGNS[key[1]] * np.deg2rad(np.gradient(angle, t))
                recalc = np.interp(t[0]+np.arange(100)*duration/100., t, original)
                common_nodes = min(PHASE_SCOPES.values())
                complete = np.isfinite(q) & np.isfinite(omega) & np.isfinite(recalc)
                record["missing_paired_phase_pct"] = "|".join(map(str, np.flatnonzero(~complete)))
                record["full_cycle_q_omega_complete"] = bool(complete.all())
                if not complete[:common_nodes].all():
                    reasons.append("incomplete_paired_q_omega")
                else:
                    error = float(np.max(abs(omega[complete]-recalc[complete])))
                    record["omega_recheck_max_abs_rad_s"] = error
                    if error > OMEGA_ATOL:
                        reasons.append("omega_recheck_mismatch")
            record.update(status="accepted" if not reasons else "excluded",
                          reasons="|".join(reasons))
            audit.append(record)
            if not reasons:
                for scope, nodes in PHASE_SCOPES.items():
                    if complete[:nodes].all():
                        matched[scope, key[1]].append((record["speed_m_s"], q[:nodes]))
        for (scope, joint), values in sorted(matched.items()):
            accepted[scope].append(Trial(trial[0]["subject"], grade, joint, float(np.mean([v for v,_ in values])),
                                         np.mean([q for _,q in values], axis=0), len(values)))
    return audit, files, accepted


def by_subject(trials):
    groups = defaultdict(list)
    for row in trials:
        groups[row.subject].append(row)
    return groups


def informative_support(trials):
    v = [r.v for r in trials]
    return len(v) >= MIN_TRIALS and np.ptp(v) >= MIN_SPEED_SPAN


def overlap_interval(groups):
    spans = [(min(r.v for r in rows), max(r.v for r in rows))
             for rows in groups.values() if informative_support(rows)]
    edges = sorted({value for span in spans for value in span})
    merged = []
    for lo, hi in zip(edges, edges[1:]):
        if sum(a <= lo and hi <= b for a, b in spans) >= MIN_SUBJECTS:
            if merged and merged[-1][1] == lo:
                merged[-1] = merged[-1][0], hi
            else:
                merged.append((lo, hi))
    longest = max(merged, key=lambda b: b[1]-b[0], default=None)
    return longest if longest and longest[1]-longest[0] >= MIN_OVERLAP_WIDTH else None


def support_table(trials, audit):
    accepted = defaultdict(list)
    for row in trials:
        accepted[row.grade, row.joint, row.subject].append(row)
    candidate = Counter((r["grade_deg"], r["joint"], r["subject"]) for r in audit)
    rows = []
    for (grade, joint, subject), count in sorted(candidate.items()):
        sample = accepted[grade, joint, subject]
        v = [t.v for t in sample]
        rows.append(dict(level="subject_grade_joint", subject=subject, grade_deg=grade, joint=joint,
                         candidate_joint_strides=count, accepted_joint_strides=sum(r.n_strides for r in sample),
                         accepted_trials=len(sample), speed_min_m_s=min(v, default=None),
                         speed_max_m_s=max(v, default=None), informative_subject=informative_support(sample)))
    for grade, joint in sorted({key[:2] for key in candidate}):
        sample = [t for t in trials if t.grade == grade and t.joint == joint]
        groups = by_subject(sample)
        overlap = overlap_interval(groups)
        rows.append(dict(level="grade_joint", grade_deg=grade, joint=joint,
                         candidate_joint_strides=sum(n for key,n in candidate.items() if key[:2] == (grade,joint)),
                         accepted_joint_strides=sum(t.n_strides for t in sample), accepted_trials=len(sample),
                         available_subjects=len(groups), informative_subjects=sum(map(informative_support, groups.values())),
                         speed_min_m_s=min((t.v for t in sample), default=None),
                         speed_max_m_s=max((t.v for t in sample), default=None),
                         overlap_lo_m_s=overlap[0] if overlap else None,
                         overlap_hi_m_s=overlap[1] if overlap else None,
                         identification_status="within_grade_observational_support" if overlap else "unknown_support"))
    return rows


def fit_pair(trials):
    subjects = by_subject(trials)
    overlap = overlap_interval(subjects)
    if overlap is None:
        return None
    means, centers, cross, var = [], [], [], []
    for rows in subjects.values():
        q = np.stack([r.q for r in rows])
        v = np.array([r.v for r in rows])
        means.append(q.mean(axis=0))
        centers.append(v.mean())
        if informative_support(rows):
            centered_v = v-v.mean()
            cross.append(np.mean(centered_v[:, None]*(q-means[-1]), axis=0))
            var.append(np.mean(centered_v**2))
    if not var or np.mean(var) <= 1e-12:
        return None
    raw_slope = np.mean(cross, axis=0)/np.mean(var)
    n = len(raw_slope)
    identity = np.eye(n)
    if n == PHASE_SCOPES["full_cycle_0_99"]:
        second_diff = np.roll(identity, -1, axis=1)-2*identity+np.roll(identity, 1, axis=1)
    else:
        second_diff = np.diff(identity, n=2, axis=0)
    smooth_slope = np.linalg.solve(identity+PHASE_SMOOTH*(second_diff.T@second_diff), raw_slope)
    return (np.mean(means, axis=0), float(np.mean(centers)), smooth_slope, overlap,
            len(subjects), len(var))


def prediction_at(fit, v):
    mean, v0, slope, support, *_ = fit
    if not support[0] <= v <= support[1]:
        return None
    return mean, mean+slope*(v-v0)


def errors(predictions):
    target = np.stack([item[0] for item in predictions])
    out = {}
    for i, model in enumerate(("geometry", "speed"), 1):
        fit = np.stack([item[i] for item in predictions])
        out[f"{model}_MAE_Nm_kg"] = float(np.mean(abs(fit-target)))
        out[f"{model}_RMSE_Nm_kg"] = float(np.sqrt(np.mean((fit-target)**2)))
        out[f"{model}_peak_MAE_Nm_kg"] = float(np.mean(abs(np.max(abs(fit), axis=1)-np.max(abs(target), axis=1))))
    return out


def validation(trials):
    samples = defaultdict(list)
    for r in trials:
        samples[r.joint, r.grade].append(r)
    folds, fits = [], []
    for (joint, grade), selected in sorted(samples.items()):
        all_fit = fit_pair(selected)
        if all_fit is not None:
            mean, center, slopes, domain, n, informative = all_fit
            for phase, (intercept, slope) in enumerate(zip(mean, slopes)):
                fits.append(dict(joint=joint, grade_deg=grade, phase_pct=phase, reference_speed_m_s=center,
                                 q_at_reference_Nm_kg=intercept, dq_dv_Nm_kg_per_m_s=slope,
                                 training_subjects=n, informative_subjects=informative,
                                 overlapping_speed_min_m_s=domain[0], overlapping_speed_max_m_s=domain[1],
                                 interpretation="unloaded_observational_candidate_for_review_only"))
        grades = sorted(g for j,g in samples if j == joint)
        i = grades.index(grade)
        for subject, test in sorted(by_subject(selected).items()):
            for scheme in ("LOSO_same_grade", "LOSO_and_hold_out_grade"):
                desc = dict(scheme=scheme, held_out_subject=subject, grade_deg=grade, joint=joint,
                            n_test_trials=len(test))
                if scheme == "LOSO_same_grade":
                    anchor = (grade,)
                elif i == 0 or i == len(grades)-1:
                    folds.append(dict(desc, status="unknown_outside_grade_bracket", n_evaluated=0))
                    continue
                else:
                    anchor = grades[i-1], grades[i+1]
                training = [[r for r in samples[joint, g] if r.subject != subject] for g in anchor]
                estimates = [fit_pair(data) for data in training]
                if any(fit is None for fit in estimates):
                    folds.append(dict(desc, status="unknown_training_speed_support", n_evaluated=0))
                    continue
                run = []
                weight = (grade-anchor[0])/(anchor[-1]-anchor[0]) if len(anchor) == 2 else 0.
                for row in test:
                    p = [prediction_at(fit, row.v) for fit in estimates]
                    if all(value is not None for value in p):
                        predictions = [(1.-weight)*a+weight*b for a,b in zip(p[0],p[-1])]
                        run.append((row.q, *predictions))
                desc.update(train_grade_lo=anchor[0], train_grade_hi=anchor[-1],
                            train_ref_lo_m_s=estimates[0][1], train_ref_hi_m_s=estimates[-1][1],
                            n_training_subjects=len({r.subject for rows in training for r in rows}),
                            n_evaluated=len(run), n_speed_outside_overlap=len(test)-len(run),
                            status="evaluated" if run else "unknown_test_speed_outside_overlap")
                if run:
                    desc.update(errors(run))
                folds.append(desc)
    aggregate = []
    for key in sorted({(r["scheme"], r["grade_deg"], r["joint"]) for r in folds}):
        group = [row for row in folds if tuple(row[k] for k in ("scheme", "grade_deg", "joint")) == key]
        compared = [row for row in group if row["status"] == "evaluated"]
        result = dict(scheme=key[0], grade_deg=key[1], joint=key[2], n_subject_folds=len(group),
                      n_subject_folds_evaluated=len(compared), n_test_trials=sum(r["n_test_trials"] for r in group),
                      n_evaluated=sum(r["n_evaluated"] for r in compared))
        if compared:
            for col in ("MAE_Nm_kg", "RMSE_Nm_kg", "peak_MAE_Nm_kg"):
                for model in ("geometry", "speed"):
                    name = f"{model}_{col}"
                    result[name] = float(np.mean([r[name] for r in compared]))
        aggregate.append(result)
    validated_keys = {(r["joint"], r["grade_deg"]) for r in folds
                      if r["scheme"] == "LOSO_same_grade" and r["status"] == "evaluated"}
    return folds, aggregate, [r for r in fits if (r["joint"],r["grade_deg"]) in validated_keys]


def evaluate(cache):
    qc = cache / "results/biomechanics/stride_qc.csv"
    arrays = cache / "data/biomechanics/processed/normalized_strides.npz"
    bundle = cache / "data/biomechanics/processed/bundle_manifest.json"
    if not matches_release_inputs(cache, (qc, arrays)):
        absent = [p.name for p in (qc, arrays, bundle) if not p.is_file()]
        missing = "unknown_missing_processed_release"
        tables = {name: [dict(status=missing)] for name in (
            "speed_support", "paired_stride_audit", "raw_IK_receipt", "speed_model_validation",
            "speed_model_validation_summary", "speed_candidate_curves")}
        return dict(status=dict(status=missing, required_missing=absent,
                                legacy_reference_speed="unknown"),
                    tables=tables), []
    pairs, files, samples = align_trials(qc, arrays, cache / "raw_ik")
    support, folds, aggregate, fits = [], [], [], []
    statuses = {}
    for scope, nodes in PHASE_SCOPES.items():
        trials = samples[scope]
        local_support = support_table(trials, pairs)
        local_folds, local_aggregate, local_fits = validation(trials)
        for overall, selected in ((support, local_support), (folds, local_folds),
                                  (aggregate, local_aggregate), (fits, local_fits)):
            overall.extend(dict(phase_scope=scope, phase_nodes=nodes, **r) for r in selected)
        eligible = [r for r in local_support if
                    r.get("identification_status") == "within_grade_observational_support"]
        statuses[scope] = dict(status="candidate_LOSO_evaluated" if local_fits else
                              "unknown_insufficient_matched_speed_support",
                              paired_subjects=len({t.subject for t in trials}),
                              paired_grades=sorted({t.grade for t in trials}),
                              accepted_joint_strides=sum(t.n_strides for t in trials),
                              joint_trial_aggregates=len(trials),
                              supported_grade_joint_cells=len(eligible),
                              validated_grade_joint_cells=len(local_fits)//nodes,
                              LOSO_same_grade_subject_folds_evaluated=sum(r["status"] == "evaluated" and
                                  r["scheme"] == "LOSO_same_grade" for r in local_folds),
                              LOSO_and_grade_subject_folds_evaluated=sum(r["status"] == "evaluated" and
                                  r["scheme"] == "LOSO_and_hold_out_grade" for r in local_folds))
    flags = Counter(reason for r in pairs for reason in r.get("reasons", "").split("|") if reason)
    status = dict(status=("phase_scope_candidates_evaluated" if fits else "unknown_insufficient_matched_speed_support"),
                  original_IK_trials_expected=len(files),
                  original_IK_trials_sha256_verified=sum(r["status"] == "sha256_verified" for r in files),
                  original_conditions_sha256_verified=sum(r["status"] == "sha256_verified" for r in files),
                  candidate_joint_strides=len(pairs),
                  paired_accepted_unique_strides=len({r["stride_id"] for r in pairs if r["status"] == "accepted"}),
                  exclusion_flags=dict(flags), phase_scope_results=statuses,
                  legacy_reference_speed="unknown",
                  calibration_status="observational_candidate_only" if fits else "unknown",
                  angular_velocity_paired=any(samples.values()), speed_corrected_power_computed=False,
                  published_load_calibration="unknown_Sturdy_full_text_not_available_in_M01",
                  speed_QC=dict(allowed_m_s=SPEED_QC_RANGE, max_cross_track_ratio=MAX_HEADING_RATIO,
                                max_pelvis_rise_angle_difference_deg=MAX_RISE_DEG_ERROR,
                                angular_velocity_recheck_atol_rad_s=OMEGA_ATOL),
                  support_rule=dict(min_trials_per_subject=MIN_TRIALS, min_speed_span_m_s=MIN_SPEED_SPAN,
                                    simultaneous_subject_overlap=MIN_SUBJECTS,
                                    min_contiguous_overlap_m_s=MIN_OVERLAP_WIDTH, phase_smoothing=PHASE_SMOOTH))
    tables = dict(speed_support=support, paired_stride_audit=pairs, raw_IK_receipt=files,
                  speed_model_validation=folds or [dict(status="unknown_no_paired_training_data")],
                  speed_model_validation_summary=aggregate or [dict(status="unknown_no_paired_training_data")],
                  speed_candidate_curves=fits or [dict(status="unknown_no_supported_model")])
    return dict(status=status, tables=tables), [qc, arrays, bundle]
