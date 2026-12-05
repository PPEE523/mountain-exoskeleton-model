"""E3 and E5/E6/E9: fixed-design simulations with common random draws."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import isfinite, sqrt
import argparse
import numpy as np
from scipy.stats import norm, spearmanr

from experiments.common import ROOT, SETTINGS, write, save_json, parameters, flatten
from src.coupled_model import Drive, simulate_coupled
from src.biomechanics import GaitReference
from src.model import config, simulate
from src.risk_framework import summarize_risks, trial_risks, risk_sensitivity


def dynamics():
    ref = GaitReference(); rows = []; traces = []
    for task_pace, user, route, mode in product((False, True), "TR", config["routes"], "NPCD"):
        old = simulate(user, route, mode, task_pace=task_pace)
        rows.append(dict(model="historical_average", task_pace=task_pace, user=user, route=route, mode=mode, **old))
        for safety in (False, True):
            trip = simulate_coupled(ref, user, route, mode, safe=safety, task_pace=task_pace,
                                    record=not task_pace and not safety)
            rows.append(dict(model="safety" if safety else "phase_diagnostic", task_pace=task_pace,
                             user=user, route=route, mode=mode, **flatten(trip)))
            for point in trip.get("trajectory", []):
                traces.append(dict(case=f"{user}_{route}_{mode}", user=user, route=route, mode=mode,
                                   model="phase_diagnostic", **point))
    write("E03_baseline", rows); write("E03_trajectories", traces)
    extremes = []
    for user, mode in product("TR", "NPCD"):
        for safety in (False, True):
            trip = simulate_coupled(ref, user, "S1", mode, repeats=6, safe=safety)
            extremes.append(dict(user=user, route="S1_repeated_6", mode=mode, safe=safety, **trip))
    for soc in (.05, .1, .2):
        trip = simulate_coupled(ref, "T", "S1", "C", mass=1., soc=soc, record=True)
        extremes.append(dict(user="T", route="S1_low_soc", mode="C", safe=False, soc=soc, **flatten(trip)))
        traces.extend(dict(case=f"T_S1_lowSOC_{soc}", user="T", route="S1", mode="C",
                           model="phase_diagnostic", **point) for point in trip["trajectory"])
    write("E03_extended", extremes); write("E03_trajectories", traces)
    battery = []
    for user, route, mode, mass, soc in product("TR", config["routes"], "CD",
            (1, 1.5, 2, 2.5, 3, 3.5, 4), (.05, .1, .2, .25, .5, .75, 1.)):
        for safety in (False, True):
            trip = simulate_coupled(ref, user, route, mode, mass=mass, soc=soc, safe=safety)
            battery.append(dict(user=user, route=route, mode=mode, mass=mass, soc=soc, safe=safety, **trip))
    write("E03_battery_grid", battery)
    print("E03 complete", flush=True)


def draws(seed=None):
    rng = np.random.default_rng(SETTINGS["seed"] if seed is None else seed)
    names = list(SETTINGS["uncertainties"])
    limits = np.array([SETTINGS["uncertainties"][key] for key in names])
    values = rng.uniform(limits[:,0], limits[:,1], size=(SETTINGS["samples"], len(names)))
    z = rng.normal(0, 1, len(values))
    return [dict(draw_id=i, **dict(zip(names, row)), phase_standard_normal=z[i]) for i,row in enumerate(values)]


def initialize_worker():
    global REFERENCE
    REFERENCE = GaitReference()


def cell_worker(cell):
    user, route, rms, reserve, safety = cell
    outputs = []
    for draw in draws():
        assumptions = {key: draw[key] for key in ("fatigue_accumulation_per_min", "fatigue_recovery_per_min",
                                                 "assist_metabolic_gain")}
        phase = rms*draw["phase_standard_normal"]
        with parameters(assumptions):
            trip = simulate_coupled(REFERENCE, user, route, mass=SETTINGS["battery_mass_kg"],
                layout=SETTINGS["layout"], controller=SETTINGS["controller"],
                soc=draw["soc"], initial_fatigue=draw["initial_fatigue"], alpha=draw["alpha"],
                reference_power=draw["reference_power"], phase_error=phase,
                reserve=reserve, safe=safety, drive=Drive(eta=draw["efficiency"]))
        outputs.append(dict(**draw, phase_error=phase, phase_abs=abs(phase), **trip))
    return cell, outputs


def wilson(events, total, confidence=.95):
    if not total:
        return float("nan"), float("nan")
    z = norm.ppf(.5+confidence/2); p = events/total
    denominator = 1+z*z/total
    middle = (p+z*z/(2*total))/denominator
    half = z*sqrt(p*(1-p)/total+z*z/(4*total*total))/denominator
    return max(0., middle-half), min(1., middle+half)


def summarize_cell(cell, trips):
    user, route, rms, reserve, safety = cell
    meta = dict(user=user, route=route, phase_rms=rms, reserve=reserve, safe=safety,
                mass=SETTINGS["battery_mass_kg"], layout=SETTINGS["layout"], n=len(trips))
    summary = summarize_risks(trips, gait_tolerance=SETTINGS["gait_tolerance"],
                              tolerances=SETTINGS["risk_tolerances"])
    records = [trial_risks(trip, SETTINGS["gait_tolerance"]) for trip in trips]
    rows = []
    for risk in "EGJ":
        metric = summary["metrics"][risk]
        event_count = sum(record[risk] is not None and record[risk][0] for record in records)
        unknown = sum(record[risk] is None for record in records)
        lo, hi = wilson(event_count, len(trips)) if not unknown else (
            wilson(event_count, len(trips), .975)[0],
            wilson(event_count+unknown, len(trips), .975)[1])
        rows.append(dict(**meta, risk=risk, confirmed_events=event_count, unknown=unknown,
            probability=metric["probability"], sample_interval_lower=lo, sample_interval_upper=hi,
            coverage_lower=metric["probability_bounds"][0], coverage_upper=metric["probability_bounds"][1],
            interval_method="Wilson95" if not unknown else "Bonferroni_Wilson97.5_endpoints_for_unknown_bounds",
            conditional_severity=metric["severity_given_event"], expected_loss=metric["risk"],
            normalized=metric["normalized"], priority=summary["priority"],
            dominant=summary["dominant"],
            completion_rate=np.mean(["arrival" in t["event"].split("+") for t in trips]),
            refusal_rate=np.mean([bool({"torque_infeasible", "unsupported_terrain", "budget_infeasible",
                "budget_reference_unavailable"} & set(t["event"].split("+"))) for t in trips]),
            reserve_rate=np.mean(["reserve" in t["event"].split("+") for t in trips]),
            mean_executed_coverage=np.mean([t["coverage"] for t in trips]),
            target_precision_met=(hi-lo)/2 <= SETTINGS["probability_target_half_width"] if not unknown else False))
    return rows, summary


def risk_experiments(workers=4):
    write("E05_common_draws", draws())
    cells = list(product("TR", ("S1", "S2", "S3"), SETTINGS["phase_rms"], SETTINGS["reserves"], (False, True)))
    summaries = []; pilots = []; sensitivity = []; intervals = []; pairing = []
    with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker) as executor:
        for number, (cell, trips) in enumerate(executor.map(cell_worker, cells), start=1):
            user, route, rms, reserve, safety = cell
            suffix = f"{user}_{route}_rms{rms}_reserve{reserve}_safe{int(safety)}"
            write("samples/"+suffix, trips)
            rows, _ = summarize_cell(cell, trips); summaries.extend(rows)
            pilot_rows, _ = summarize_cell(cell, trips[:SETTINGS["pilot_samples"]]); pilots.extend(pilot_rows)
            if rms == .085 and reserve == 0. and not safety:
                variables = list(SETTINGS["uncertainties"])+["phase_abs"]
                parameters_by_name = {name: [t[name] for t in trips] for name in variables}
                sensitivity.extend(dict(user=user, route=route, **row) for row in risk_sensitivity(
                    trips, parameters_by_name, gait_tolerance=SETTINGS["gait_tolerance"]))
                # Signed rank associations for continuous outputs; paired bootstrap intervals.
                rng = np.random.default_rng(SETTINGS["seed"]+31)
                for outcome in ("ascent", "human_Wh", "mismatch_Wh"):
                    y = np.array([t[outcome] for t in trips])
                    for name, values in parameters_by_name.items():
                        x = np.array(values)
                        rho = float(spearmanr(x, y).statistic) if np.ptp(y)>0 else float("nan")
                        bootstrap = []
                        for _ in range(200):
                            indices = rng.integers(0, len(trips), len(trips))
                            if np.ptp(y[indices])>0:
                                bootstrap.append(float(spearmanr(x[indices], y[indices]).statistic))
                        intervals.append(dict(user=user, route=route, output=outcome, parameter=name, rho=rho,
                            lower=np.percentile(bootstrap,2.5) if bootstrap else float("nan"),
                            upper=np.percentile(bootstrap,97.5) if bootstrap else float("nan"), n=len(trips)))
                losses = {}
                for risk in "EGJ":
                    records = [trial_risks(t, SETTINGS["gait_tolerance"])[risk] for t in trips]
                    if all(record is not None and record[1] is not None for record in records):
                        losses[risk] = np.array([float(record[0])*record[1] for record in records])/SETTINGS["risk_tolerances"][risk]
                for a,b in (("E","G"),("E","J"),("G","J")):
                    if a in losses and b in losses:
                        delta = losses[a]-losses[b]
                        means = [float(np.mean(delta[rng.integers(0,len(delta),len(delta))])) for _ in range(500)]
                        pairing.append(dict(user=user, route=route, comparison=f"{a}-{b}",
                            mean_difference=float(delta.mean()), lower=np.percentile(means,2.5), upper=np.percentile(means,97.5)))
            write("E05_risk_summary", summaries); write("E05_pilot_summary", pilots)
            print(f"E05 cell {number}/{len(cells)} {suffix}", flush=True)
    write("E09_risk_sensitivity", sensitivity)
    write("E09_signed_sensitivity_intervals", intervals)
    write("E06_paired_risk_differences", pairing)


def priority_map():
    ref = GaitReference(); rows = []; tolerance_rows = []
    for user, reserve, soc, alpha, safety in product("TR", (0., .15),
            (.05,.1,.2,.25,.5,.75,1.), np.linspace(.5,1.5,11), (False,True)):
        trips = [simulate_coupled(ref, user, "S1", soc=soc, alpha=alpha, reserve=reserve,
                                  safe=safety, phase_error=error) for error in (-.085,0.,.085)]
        for factor in SETTINGS["tolerance_multipliers"]:
            tolerances = {risk:value*factor for risk,value in SETTINGS["risk_tolerances"].items()}
            result = summarize_risks(trips, gait_tolerance=SETTINGS["gait_tolerance"]*factor, tolerances=tolerances)
            dominant = result["dominant"]
            priority = result["priority"]
            if priority == "compare_risk":
                priority = "unknown" if dominant is None else "+".join(dominant) if dominant else "none"
            row = dict(user=user, route="S1", reserve=reserve, soc=soc, alpha=alpha, safe=safety,
                       factor=factor, category=priority, n_finite_stress_scenarios=len(trips))
            tolerance_rows.append(row)
            if factor == 1.: rows.append(row)
    write("E06_priority_map", rows); write("E06_tolerance_scan", tolerance_rows)
    print("E06 complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("dynamics", "risk", "priority"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.stage == "risk": risk_experiments(args.workers)
    elif args.stage == "dynamics": dynamics()
    else: priority_map()
