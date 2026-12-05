"""E1/E2/E4 checks and independently traceable plot inputs."""
from collections import defaultdict
from contextlib import contextmanager
import csv
from itertools import product
from math import radians, sin, tan
import numpy as np

from experiments.common import ROOT, OUT, SETTINGS, write, save_json
import gait_coupling as gait
from src.biomechanics import GaitReference, JOINTS, assist_basis, power_coefficients, safe_interval
from src.coupled_model import Drive, simulate_coupled
from src.model import config, common


@contextmanager
def phase_grid(n, reference):
    """Resample the represented periodic curve, not new experimental samples."""
    original = gait.PHASE
    target = np.arange(n)/n

    class ResampledReference:
        def segment(self, *args):
            curves, status = reference.segment(*args)
            if curves is None:
                return curves, status
            return np.array([[np.interp(target, np.arange(100)/100, signal, period=1)
                              for signal in joint] for joint in curves]), status

    gait.PHASE = target
    try:
        yield ResampledReference()
    finally:
        gait.PHASE = original


def pandolf(body, load, speed, degrees):
    return (1.5*body+2*(body+load)*(load/body)**2
            +(body+load)*(1.5*speed**2+35*speed*tan(radians(degrees))))


def minetti(grade):
    return 280.5*grade**5-58.7*grade**4-76.8*grade**3+51.9*grade**2+19.6*grade+2.5


def metabolic():
    observations = list(csv.DictReader((ROOT/"data/literature/metabolic_observations.csv").open()))
    for row in observations:
        row["predicted_reduction_W_kg"] = 2*float(row["positive_bilateral_W_kg"])
        row["error_W_kg"] = row["predicted_reduction_W_kg"]-float(row["metabolic_reduction_W_kg"])
        row["relative_error"] = row["error_W_kg"]/float(row["metabolic_reduction_W_kg"])
    write("E02_assistance_literature", observations)
    rows = []
    for angle in np.linspace(0, 30, 121):
        grade = tan(radians(angle))
        rows.append(dict(slope_deg=angle, grade=grade,
                         pandolf_net_cost_J_kg_m=(pandolf(65, 0, 1, angle)-1.2*65)/65,
                         minetti_minimum_cost_J_kg_m=minetti(grade),
                         within_minetti_range=grade <= .45,
                         interpretation="model_structure_comparison_not_matched_speed_validation"))
    write("E02_model_comparison", rows)
    rows = []
    for user, angle in product("TR", np.linspace(0, 30, 121)):
        person = config["users"][user]; body = person["body_mass_kg"]
        payload = person["carried_load_kg"]; device = common["exo_mass_kg"]+2.5
        penalty = (pandolf(body, payload+device, 1, angle)-pandolf(body, payload, 1, angle))*1.015
        rows.append(dict(user=user, slope_deg=angle, load_penalty_W=penalty,
                         critical_fraction=penalty/(.4*body*2),
                         interpretation="historical_average_power_break_even_not_torque_feasibility"))
    write("E02_break_even", rows)
    anchors = []
    for row in csv.DictReader((ROOT/"data/literature/minetti_uphill.csv").open()):
        if row["speed_m_s_when_explicit"]:
            speed = float(row["speed_m_s_when_explicit"])
            grade = float(row["grade_fraction"])
            predicted = (pandolf(61.2, 0., speed, np.rad2deg(np.arctan(grade)))-1.2*61.2)/(61.2*speed)
            anchors.append(dict(**row, pandolf_net_cost_J_kg_m=predicted,
                                error_J_kg_m=predicted-float(row["walking_cost_J_kg_m"]),
                                interpretation="group_mean_anchor_check_not_population_validation"))
    write("E02_explicit_speed_anchors", anchors)


def numerical(reference):
    rows = []
    cases = [("T", "S1", "D", 1.), ("R", "S2", "C", 1.), ("T", "S1", "C", .05)]
    for user, route, mode, soc in cases:
        for tolerance in (1e-5, 1e-7, 1e-9, 1e-11):
            trip = simulate_coupled(reference, user, route, mode, soc=soc, rtol=tolerance,
                                    phase_error=.085)
            residual = trip["used_Wh"]-trip["discharged_Wh"]+trip["recovered_Wh"]
            rows.append(dict(axis="rtol", value=tolerance, user=user, route=route, mode=mode,
                             soc=soc, event=trip["event"], ascent=trip["ascent"],
                             human_Wh=trip["human_Wh"], used_Wh=trip["used_Wh"],
                             peak_Nm=trip["peak_Nm"], energy_residual_Wh=residual))
    for n in (50, 100, 200, 400):
        with phase_grid(n, reference) as sampled:
            for user, route in (("T", "S1"), ("R", "S2")):
                trip = simulate_coupled(sampled, user, route, "D", phase_error=.085, rtol=1e-9)
                rows.append(dict(axis="phase_nodes", value=n, user=user, route=route, mode="D", soc=1.,
                                 event=trip["event"], ascent=trip["ascent"], human_Wh=trip["human_Wh"],
                                 used_Wh=trip["used_Wh"], peak_Nm=trip["peak_Nm"],
                                 energy_residual_Wh=trip["used_Wh"]-trip["discharged_Wh"]+trip["recovered_Wh"]))
    # Explicit supported-segment fixture; it is not a fourth real hiking route.
    fixture = "E01_supported_segment"
    segment = dict(config["routes"]["S1"]["segments"][0], length_m=1860.)
    config["routes"][fixture] = dict(length_m=1860., segments=[segment])
    try:
        for step in (1., .5, .25, .125, .0625):
            trip = simulate_coupled(reference,"T",fixture,"C",mass=1.,soc=.21,reserve=.15,
                                    alpha=.5,safe=True,budget=True,control_minutes=step,rtol=1e-9)
            rows.append(dict(axis="control_minutes",value=step,user="T",route=fixture,mode="C",soc=.21,
                             event=trip["event"],ascent=trip["ascent"],human_Wh=trip["human_Wh"],
                             used_Wh=trip["used_Wh"],peak_Nm=trip["peak_Nm"],
                             energy_residual_Wh=trip["used_Wh"]-trip["discharged_Wh"]+trip["recovered_Wh"]))
    finally:
        del config["routes"][fixture]
    write("E01_convergence", rows)
    checks = []
    groups = defaultdict(list)
    for row in rows:
        groups[row["axis"], row["user"], row["route"], row["mode"], row["soc"]].append(row)
    for key, group in groups.items():
        a, b = group[-2:]
        dh = abs(a["ascent"]-b["ascent"])/max(abs(b["ascent"]), 1)
        de = abs(a["human_Wh"]-b["human_Wh"])/max(abs(b["human_Wh"]), 1)
        dp = abs(a["peak_Nm"]-b["peak_Nm"])
        checks.append(dict(axis=key[0], user=key[1], route=key[2], mode=key[3], soc=key[4],
                           relative_ascent_change=dh, relative_human_energy_change=de,
                           peak_change_Nm=dp, event_stable=a["event"] == b["event"],
                           pass_proposed_tolerance=dh < .001 and de < .001 and dp < .5
                           and a["event"] == b["event"]))
    write("E01_convergence_checks", checks)
    geometry = []
    for name, route in config["routes"].items():
        length = sum(s["length_m"] for s in route["segments"])
        ascent = sum(s["length_m"]*sin(radians(s["slope_deg"])) for s in route["segments"])
        assert abs(length-route["length_m"]) < 1e-8
        assert abs(ascent-route["total_ascent_m"]) < 1e-8
        geometry.append(dict(route=name, length_m=length, ascent_m=ascent, segments=len(route["segments"])))
    write("E01_geometry", geometry)
    # Analytic rest and constant-electrical-power examples are separate from real-person validation.
    write("E01_analytic", [dict(case="rest_recovery_5min", expected=.8*np.exp(-.05*5)),
                              dict(case="historical_S1_13W_50min_walk_5min_rest",
                                   expected=(13/.625+5)*50/60+5*5/60)])


def joint_profile(reference, user, route, *, mass=2.5, alpha=1., layout="hip", mode="D",
                  cap=30., phase=0.):
    person = config["users"][user]; seg = config["routes"][route]["segments"][0]
    curves, status = reference.segment(seg["terrain"], seg["slope_deg"], seg["step_height_m"])
    body = person["body_mass_kg"]
    load = person["carried_load_kg"]+(common["exo_mass_kg"]+mass if mode != "N" else 0)
    demand = curves[:, 0]*(body+alpha*load)
    basis = assist_basis(curves, seg["terrain"], phase, layout) if mode in "CD" else np.zeros_like(demand)
    plus, minus = power_coefficients(basis, curves[:, 1])
    demand_plus, _ = power_coefficients(demand, curves[:, 1])
    max_power = max(0., min(.4*body, (body+load)*9.81*sin(radians(seg["slope_deg"])), demand_plus))
    peak_basis = np.max(abs(basis), axis=1)
    actuated = peak_basis > 0
    upper = min(float(np.min(cap/peak_basis[actuated])), max_power/plus if plus else np.inf) if actuated.any() else 0.
    interval = safe_interval(demand, basis, 120., upper)
    mask = abs(basis) > 1e-12
    lower = max(0., float(np.max(np.minimum((demand[mask]-120)/basis[mask],
                                           (demand[mask]+120)/basis[mask]))) if mask.any() else 0.)
    bound = min(upper, float(np.min(np.maximum((demand[mask]-120)/basis[mask],
                                              (demand[mask]+120)/basis[mask]))) if mask.any() else upper)
    u = .5 if mode == "C" else .1+.4*(seg["slope_deg"]-5)/25+.3*.1+.2
    proposed = min(upper, min(.4*body*np.clip(u, 0, 1), max_power)/plus) if plus > 0 else 0.
    return dict(curves=curves, demand=demand, basis=basis, upper=upper, lower=lower,
                bound=bound, interval=interval, proposed=proposed, status=status, plus=plus, minus=minus)


def biomechanics(reference):
    rows = []; waveforms = []
    for user, route in (("T", "S1"), ("R", "S2")):
        for mode, alpha, mass, layout, cap, phase in product(
                "NPCD", (.5, .75, 1., 1.25, 1.5), (1., 2.5, 4.),
                ("hip", "hip_knee"), (20., 30., 40.), (-.05, 0., .05)):
            data = joint_profile(reference, user, route, mass=mass, alpha=alpha, layout=layout,
                                 mode=mode, cap=cap, phase=phase)
            demand, basis = data["demand"], data["basis"]
            for j, joint in enumerate(JOINTS):
                idx = int(np.argmax(abs(demand[j])))
                zero_violations = (abs(basis[j]) <= 1e-12) & (abs(demand[j]) > 120)
                rows.append(dict(user=user, route=route, mode=mode, alpha=alpha, mass=mass,
                                 layout=layout, actuator_cap_Nm=cap, phase=phase, joint=joint,
                                 peak_phase_pct=idx, demand_peak_Nm=float(demand[j, idx]),
                                 zero_assistance_overlimit_nodes=int(zero_violations.sum()),
                                 lower_Nm=data["lower"], upper_Nm=data["bound"],
                                 hardware_power_upper_Nm=data["upper"],
                                 feasible=data["interval"] is not None,
                                 reference_status=data["status"]))
        for layout in ("hip", "hip_knee"):
            data = joint_profile(reference, user, route, layout=layout, mode="C")
            for j, joint in enumerate(JOINTS):
                for i in range(100):
                    waveforms.append(dict(user=user, route=route, layout=layout, joint=joint,
                        phase_pct=i, demand_Nm=data["demand"][j,i],
                        proposed_assist_Nm=data["proposed"]*data["basis"][j,i],
                        proposed_residual_Nm=data["demand"][j,i]-data["proposed"]*data["basis"][j,i],
                        angular_velocity_rad_s=data["curves"][j,1,i],
                        safety_feasible=data["interval"] is not None,
                        interpretation="proposed_waveform_not_executed_when_infeasible"))
    write("E04_first_segment_diagnostics", rows)
    write("E04_waveforms", waveforms)
    curves = defaultdict(dict)
    source = ROOT/"results/biomechanics/subject_profiles.csv"
    if not source.exists():
        raise FileNotFoundError("Extract the processed-data Release: subject_profiles.csv is required")
    for row in csv.DictReader(source.open()):
        if row["activity"] not in ("rampascent", "stairascent"):
            continue
        key = row["activity"], float(row["condition_value"]), row["joint"]
        subject = row["subject"]
        values = curves[key].setdefault(subject, np.full(101, np.nan))
        values[round(float(row["phase_pct"]))] = float(row["moment_mean_Nm_kg"]) if row["moment_mean_Nm_kg"] else np.nan
    masses = {row["subject"]: float(row["mass_kg"]) for row in csv.DictReader((ROOT/"results/biomechanics/subjects.csv").open())}
    held_out = []; condition_out = []
    for (activity, condition, joint), people in curves.items():
        for subject, actual in people.items():
            others = np.array([v for s,v in people.items() if s != subject])
            counts = np.isfinite(others).sum(axis=0)
            prediction = np.divide(np.nansum(others,axis=0),counts,
                                   out=np.full(101,np.nan),where=counts>0)
            valid = np.isfinite(actual[:100]) & np.isfinite(prediction[:100])
            error = actual[:100][valid]-prediction[:100][valid]
            a = int(np.nanargmax(abs(actual[:100]))); b = int(np.nanargmax(abs(prediction[:100])))
            held_out.append(dict(activity=activity, condition=condition, joint=joint, subject=subject,
                                 phases_compared=int(valid.sum()),
                                 rmse_Nm_kg=float(np.sqrt(np.mean(error**2))),
                                 mae_Nm_kg=float(np.mean(abs(error))),
                                 peak_error_Nm_kg=float(abs(abs(actual[a])-abs(prediction[b]))),
                                 peak_phase_error_pct=min(abs(a-b), 100-abs(a-b)),
                                 unloaded_threshold_disagreement=int((np.nanmax(abs(actual))*masses[subject] > 120)
                                     != (np.nanmax(abs(prediction))*masses[subject] > 120))))
    for activity, joint in product(("rampascent", "stairascent"), JOINTS):
        conditions = sorted(c for a,c,j in curves if a == activity and j == joint)
        for lo, mid, hi in zip(conditions, conditions[1:], conditions[2:]):
            people = set(curves[activity,lo,joint]) & set(curves[activity,mid,joint]) & set(curves[activity,hi,joint])
            w = (mid-lo)/(hi-lo)
            for subject in sorted(people):
                actual = curves[activity,mid,joint][subject]
                prediction = (1-w)*curves[activity,lo,joint][subject]+w*curves[activity,hi,joint][subject]
                error = actual[:100]-prediction[:100]
                condition_out.append(dict(activity=activity, joint=joint, held_out_condition=mid,
                    lower_condition=lo, upper_condition=hi, subject=subject,
                    rmse_Nm_kg=float(np.sqrt(np.nanmean(error**2))),
                    mae_Nm_kg=float(np.nanmean(abs(error))),
                    interpretation="within_participant_leave_condition_out_not_loaded_validation"))
    write("E04_loso_extended", held_out)
    write("E04_leave_condition_out", condition_out)


def original_trial_checks():
    import sys
    sys.path.insert(0,str(ROOT/"scripts"))
    from camargo_tables import read_table,read_subjects
    raw=ROOT/"data/biomechanics/raw"
    if not (raw/"SubjectInfo.mat").exists():
        save_json("E04_original_data_status", dict(status="not_available", checks=0,
                                                  reason="missing_subject_metadata"))
        return
    ramp_trials = sorted((raw/"AB06").glob("*/ramp/id/*.mat"))
    complete_trials = [source for source in ramp_trials if all(
        (source.parent.parent/sensor/source.name).is_file() for sensor in ("ik", "jp"))][:3]
    if not complete_trials:
        save_json("E04_original_data_status", dict(status="not_available", checks=0,
                                                  reason="missing_complete_ab06_ramp_trials"))
        return
    mass=read_subjects(raw/"SubjectInfo.mat")["AB06"]["mass_kg"]
    rows=[]
    for source in complete_trials:
        _,moments,_=read_table(source)
        _,angles,_=read_table(source.parent.parent/"ik"/source.name)
        _,powers,_=read_table(source.parent.parent/"jp"/source.name)
        time=moments["Header"].astype(float)
        for joint,coordinate in (("hip","hip_flexion"),("knee","knee_angle"),("ankle","ankle_angle")):
            for side in "rl":
                name=coordinate+"_"+side;torque=moments[name+"_moment"].astype(float)
                angle=angles[name].astype(float);power=powers[name+"_power"].astype(float)
                reconstructed=torque*np.deg2rad(np.gradient(angle,time))
                good=np.isfinite(reconstructed)&np.isfinite(power)
                finite=np.isfinite(torque)
                rows.append(dict(subject="AB06",source=str(source.relative_to(raw)),joint=joint,side=side,mass_kg=mass,
                    raw_peak_Nm=float(np.max(abs(torque[finite]))),
                    normalized_peak_Nm_kg=float(np.max(abs(torque[finite]))/mass),
                    normalization_roundtrip_error_Nm=float(np.max(abs((torque[finite]/mass)*mass-torque[finite]))),
                    raw_power_identity_relative_rmse=float(np.sqrt(np.mean((reconstructed[good]-power[good])**2))
                                                          /max(np.sqrt(np.mean(power[good]**2)),1.)),
                    raw_time_step_s=float(np.median(np.diff(time))),
                    interpretation="raw_trial_arithmetic_check_not_loaded_joint_validation"))
    write("E04_original_trial_unit_checks",rows)
    save_json("E04_original_data_status", dict(
        status="complete" if len(complete_trials)==3 else "partial",
        trials=len(complete_trials), checks=len(rows)))


def main():
    reference = GaitReference()
    for label, operation in (("E01", lambda: numerical(reference)), ("E02", metabolic),
                             ("E04", lambda: biomechanics(reference)),("J07",original_trial_checks)):
        print(label, flush=True)
        operation()


if __name__ == "__main__":
    main()
