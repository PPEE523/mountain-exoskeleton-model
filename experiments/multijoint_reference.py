"""M03 D31--D34 experiment runner, versioned independently of frozen results."""
import argparse
from collections import Counter, defaultdict
from dataclasses import asdict, replace
from hashlib import sha256
from itertools import product
import csv
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.coupled_model import simulate_coupled
from src import multijoint as m
from experiments import reference_speed as m02
from src.biomechanics import GaitReference, assist_basis, power_coefficients, safe_interval
from src.model import common, config

OUT = ROOT/"results/validation/multijoint"
BASE = "7c1b3bfc50d694dce981d03d4552476e7413dc47"
SPEC = "d6caef0a47844586b6750075231a39110f1b9bff"
ALPHAS = ((.5, .5), (1., 1.), (1.5, 1.5), (.5, 1.5), (1.5, .5))


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (tuple, list, np.ndarray)):
        return [clean(v) for v in obj]
    if isinstance(obj, (float, np.floating)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def write_csv(name, rows):
    rows = [clean(r) for r in rows]
    fields = list(dict.fromkeys(k for r in rows for k in r))
    path = OUT/(name+".csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(name, data):
    (OUT/(name+".json")).write_text(json.dumps(clean(data), ensure_ascii=False, indent=2,
                                              allow_nan=False)+"\n", encoding="utf-8")


def designs():
    for battery in (1., 2.5, 4.):
        for layout in ("hip", "hip_knee"):
            yield m.Design(layout, battery, 0., 0.)
        for layout, hardware, cap in product(("hip_ankle", "hip_knee_ankle"),
                                              (0., 1.2, 2.4, 3.6), (30., 54., 75., 90.)):
            yield m.Design(layout, battery, hardware, cap)


def design_id(d):
    return f"{d.layout}-b{d.battery:g}-h{d.hardware:g}-a{d.ankle_cap:g}"


def design_fields(d):
    return dict(design=design_id(d), layout=d.layout, battery_mass_kg=d.battery,
                incremental_bilateral_hardware_kg=d.hardware, ankle_cap_per_side_Nm=d.ankle_cap,
                total_device_mass_kg=d.device, power_cap_factor_W_kg=d.cap_factor,
                hardware_scope="original" if "ankle" not in d.layout else
                               "ideal_massless_bound" if d.hardware == 0. else "hypothetical_increment",
                actuator_scope="original" if d.ankle_cap in (0., 30.) else
                               "prototype_peak_reference" if d.ankle_cap == 54. else "requirement_stress")


def metadata(policy, user, seg, d):
    return dict(policy=policy, user=user, **seg.columns(), **design_fields(d))


def bound(curves, slope, user, d, corners, margin=0.):
    person = config["users"][user]
    body, payload = person["body_mass_kg"], person["carried_load_kg"]
    demands = m.load_demands(curves, body, payload, d.device, corners)
    cases = [m.ideal_bound(v, curves[:, 1], d.caps, 120.-margin) for v in demands]
    caps = [m.positive_cap(v, curves[:, 1], body, payload+d.device, slope, d.cap_factor) for v in demands]
    peak_pass = all(r["status"] == "relaxed_feasible" for r in cases)
    power_pass = peak_pass and all(r["min_positive_W"] <= cap+1e-8 for r, cap in zip(cases, caps))
    return demands, cases, caps, ("peak_fail" if not peak_pass else "power_fail" if not power_pass else "pass")


def regression(ref):
    old = m02.m01.read_csv(ROOT/"results/validation/reference_speed/targeted_dynamic.csv")
    rows = []
    for expected in old:
        if expected["mode"] not in "CD" or float(expected["alpha"]) not in (.5, 1.):
            continue
        trip = simulate_coupled(ref, "T", "S1", expected["mode"], mass=1.,
                soc=float(expected["modeled_initial_soc"]), alpha=float(expected["alpha"]),
                safe=True, layout=expected["layout"], reserve=float(expected["reserve_fraction"]),
                budget=expected["budget"] == "True")
        keys = ("distance", "ascent", "minutes", "human_Wh", "human_net_Wh", "used_Wh", "fatigue")
        error = max(abs(trip[k]-float(expected[k])) for k in keys)
        peak_error = abs(trip["peak_Nm"]-float(expected["actual_torque_peak_Nm"])) if expected["actual_torque_peak_Nm"] else 0.
        assert error < 1e-8 and peak_error < 1e-8 and trip["event"] == expected["event"]
        rows.append(dict(case=expected["case"], event=trip["event"], max_abs_difference=error,
                         peak_difference_Nm=peak_error, status="pass"))
    assert len(rows) == 64
    write_csv("reference_speed_dynamic_regression", rows)
    equivalent = []
    for user, alpha, layout in product("TR", (.5, 1., 1.5), ("hip", "hip_knee")):
        for seg in m02.all_segments(ref):
            if seg.curves is None:
                continue
            d = m.Design(layout=layout, hardware=0., ankle_cap=0.)
            p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user, d,
                          ((alpha, alpha),), shared=layout == "hip_knee")
            b = assist_basis(seg.curves, seg.terrain, 0., layout)
            cp, _ = power_coefficients(b, seg.curves[:, 1])
            peak = np.max(abs(b), axis=1)
            upper = min(np.min(np.divide(d.caps, peak, out=np.full(3, np.inf), where=peak > 0)),
                        p.pcap/cp if cp > 0 else np.inf)
            interval = safe_interval(p.d[0], b, 120., upper)
            solved = p.solve()
            assert (solved["status"] == "feasible") == (interval is not None)
            delta = None
            if interval:
                a = solved["amplitude"][0]*(2. if layout == "hip_knee" else 1.)
                delta = abs(a-interval[0])
                assert delta < 1e-7
            equivalent.append(dict(user=user, route=seg.route, segment=seg.index, alpha=alpha,
                                   layout=layout, interval_pass=interval is not None,
                                   vector_status=solved["status"], amplitude_difference=delta))
    write_csv("legacy_shared_equivalence", equivalent)
    return rows, equivalent


def static_experiments(refs):
    hardware, ideal, layouts, breaks = [], [], [], []
    status = Counter()
    start = time.monotonic()
    for policy, ref in refs.items():
        for user in "TR":
            person = config["users"][user]
            body, payload = person["body_mass_kg"], person["carried_load_kg"]
            for d in designs():
                for seg in m02.all_segments(ref):
                    base = metadata(policy, user, seg, d)
                    limits = {}
                    for a, e in ALPHAS:
                        row = dict(base, alpha_payload=a, alpha_equipment=e)
                        if seg.curves is None:
                            hardware.append(dict(row, status="unknown_reference"))
                            ideal.append(dict(row, status="unknown_reference"))
                            limits[a, e] = "unknown_reference"
                            continue
                        demands, relaxation, caps, decision = bound(seg.curves, seg.geometry["slope_deg"],
                                                                   user, d, ((a, e),))
                        demand = demands[0]
                        peaks = np.max(abs(demand), axis=1)
                        req = np.maximum(peaks-120., 0.)
                        q = float(np.max(abs(seg.curves[2, 0])))
                        max_increment = ((120.+d.ankle_cap)/q-body-a*payload)/e-4.5-d.battery
                        hardware.append(dict(row, status="peak_pass" if decision != "peak_fail" else "peak_fail",
                            hip_required_peak_Nm=req[0], knee_required_peak_Nm=req[1], ankle_required_peak_Nm=req[2],
                            ankle_demand_peak_Nm=peaks[2], ankle_mass_budget_increment_kg=max_increment,
                            minimum_peak_margin_Nm=float(np.min(120.+d.caps-peaks))))
                        ideal.append(dict(row, status=decision, power_cap_W=caps[0],
                            min_positive_W=relaxation[0]["min_positive_W"],
                            min_negative_W=relaxation[0]["min_negative_W"],
                            relaxation="bidirectional_phasewise_not_a_controller"))
                        limits[a, e] = decision
                        if a == e:
                            load_penalty = (1.+.15*.1)*(m.activity(body, payload+d.device, seg.geometry["slope_deg"])
                                                        -m.activity(body, payload, seg.geometry["slope_deg"]))
                            breaks.append(dict(row, matched_fatigue=.1, extra_metabolic_W=load_penalty,
                                ideal_break_even_positive_W=load_penalty/2., power_cap_W=caps[0],
                                ideal_net_benefit_upper_W=2*caps[0]-load_penalty,
                                bound_only=True))
                    for scenario, corners in [(f"alpha{a:g}", ((a, a),)) for a in (.5, 1., 1.5)]+[("robust_load", m.CORNERS)]:
                        exclude = next((limits[c] for c in corners if limits[c] != "pass"), None)
                        # Full LPs for every ideal survivor. Retain representative
                        # failures (first segment, light battery, original/2.4kg).
                        representative = seg.index == 1 and d.battery == 1. and d.hardware in (0., 2.4)
                        errors = (-.05, 0., .05) if scenario == "robust_load" else (0.,)
                        for kind in ("positive", "signed"):
                            row = dict(base, scenario=scenario, template=kind,
                                       error_set_cycles="|".join(map(str, errors)), safety_margin_target_Nm=0.,
                                       ideal_screen=exclude or "pass", phase_search="nominal_zero")
                            if seg.curves is None:
                                layouts.append(dict(row, status="unknown_reference"))
                                status["unknown_reference"] += 1
                                continue
                            if exclude and not representative:
                                layouts.append(dict(row, status="excluded_"+exclude, lp_executed=False))
                                status["excluded_"+exclude] += 1
                                continue
                            variant = replace(d, kind=kind)
                            p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user,
                                          variant, corners, errors)
                            solved = p.solve()
                            best = p.minimax()
                            status[solved["status"]] += 1
                            detail = dict(row, status=solved["status"], reason=solved["reason"], lp_executed=True,
                                          power_cap_W=p.pcap, minimax_status=best["status"],
                                          min_worst_residual_Nm=best.get("peak"),
                                          minimax_objective_delta=best.get("objective_delta"))
                            if best["status"] == "solved":
                                idx = best["binding"]
                                detail.update(safety_margin_Nm=120.-best["peak"], binding_corner=int(idx[0]),
                                              binding_error=int(idx[1]), binding_joint=("hip", "knee", "ankle")[idx[2]],
                                              binding_phase_pct=int(idx[3]))
                            if solved["status"] == "feasible":
                                relief = p.solve(objective="benefit")
                                assert relief["status"] == "feasible"
                                detail.update(min_template_positive_W=solved["positive_W"],
                                              max_net_relief_W=2*relief["positive_W"]-relief["negative_W"],
                                              negative_W_at_max_relief=relief["negative_W"],
                                              max_constraint_violation=solved["max_violation"],
                                              hip_A_Nm=solved["amplitude"][0], knee_A_Nm=solved["amplitude"][1],
                                              ankle_A_Nm=solved["amplitude"][2])
                            layouts.append(detail)
            print(f"D31/D32 {policy} {user} complete: {dict(status)}, {time.monotonic()-start:.1f}s", flush=True)
    write_csv("hardware_bounds", hardware)
    write_csv("ideal_power_bounds", ideal)
    write_csv("layout_lp", layouts)
    write_csv("break_even", breaks)
    return hardware, ideal, layouts, breaks


def route_summaries(layouts):
    groups = defaultdict(list)
    keys = ("policy", "user", "route", "design", "scenario", "template")
    for row in layouts:
        groups[tuple(row[k] for k in keys)].append(row)
    rows = []
    for key, items in groups.items():
        failed = [r for r in items if r["status"] == "infeasible" or r["status"].startswith("excluded_")]
        unknown = [r for r in items if r["status"].startswith("unknown")]
        known = [r for r in items if r.get("min_worst_residual_Nm") is not None]
        feasible = [r for r in items if r["status"] == "feasible"]
        row = dict(zip(keys, key), status="fail" if failed else "unknown" if unknown else "static_pass",
                   failed_segments=len(failed), unknown_segments=len(unknown), feasible_segments=len(feasible),
                   first_failure=min((r["segment"] for r in failed), default=None),
                   first_unknown=min((r["segment"] for r in unknown), default=None),
                   min_safety_margin_Nm=min((r["safety_margin_Nm"] for r in known), default=None),
                   max_minimum_positive_W=max((r["min_template_positive_W"] for r in feasible), default=None),
                   min_max_relief_W=min((r["max_net_relief_W"] for r in feasible), default=None),
                   layout=items[0]["layout"], battery_mass_kg=items[0]["battery_mass_kg"],
                   incremental_bilateral_hardware_kg=items[0]["incremental_bilateral_hardware_kg"],
                   ankle_cap_per_side_Nm=items[0]["ankle_cap_per_side_Nm"],
                   frontier_scope="finite_static_screening_not_dynamic_Pareto")
        rows.append(row)
    write_csv("robust_layout_summary", rows)
    # Keep every route record including failure/unknown; Pareto flag only where
    # all represented segments pass at identical scenario/policy/template.
    for row in rows:
        row["screening_nondominated"] = None
        if row["status"] != "static_pass":
            continue
        peers = [r for r in rows if all(r[k] == row[k] for k in ("policy", "user", "route", "scenario", "template"))
                 and r["status"] == "static_pass"]
        def objectives(r):
            return np.array([r["battery_mass_kg"]+r["incremental_bilateral_hardware_kg"],
                             r["ankle_cap_per_side_Nm"], r["max_minimum_positive_W"], -r["min_safety_margin_Nm"]])
        a = objectives(row)
        row["screening_nondominated"] = not any(np.all(objectives(r) <= a+1e-9)
                and np.any(objectives(r) < a-1e-9) for r in peers)
    write_csv("feasibility_frontier", rows)
    return rows


def sensitivity(refs, routes):
    rows = []
    allocation_rows = []
    # Predeclare representative hardware; additionally select up to one best
    # full-route nominal survivor for every user/route/layout/template group.
    choices = {(u, r, m.Design(layout=l, battery=1., hardware=0. if "ankle" not in l else 2.4,
                               ankle_cap=0. if "ankle" not in l else cap))
               for u, r, l, cap in product("TR", ("S1",), m.LAYOUTS, (54., 90.))}
    for user, route, layout, kind in product("TR", config["routes"], m.LAYOUTS, ("positive", "signed")):
        candidates = [r for r in routes if r["policy"] == "P0" and r["user"] == user and r["route"] == route
                      and r["layout"] == layout and r["template"] == kind and r["scenario"] == "alpha1"
                      and r["status"] == "static_pass"]
        if candidates:
            r = min(candidates, key=lambda x: x["battery_mass_kg"]+x["incremental_bilateral_hardware_kg"])
            choices.add((user, route, m.Design(layout, r["battery_mass_kg"], r["incremental_bilateral_hardware_kg"],
                                               r["ankle_cap_per_side_Nm"], kind)))
    phase_rows = []
    for user, route, design in sorted(choices, key=lambda x: (x[0], x[1], design_id(x[2]), x[2].kind)):
        segments = [s for s in m02.all_segments(refs["P0"]) if s.route == route]
        for seg in segments:
            base = metadata("P0", user, seg, design)
            if seg.curves is None:
                rows.append(dict(base, template=design.kind, status="unknown_reference"))
                continue
            for scenario, corners, errors in (("nominal", ((1., 1.),), (0.,)),
                                               ("robust", m.CORNERS, (-.05, 0., .05))):
                for shared in (False, True):
                    allocation = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user,
                                           design, corners, errors, shared=shared)
                    sol = allocation.solve()
                    best = allocation.minimax()
                    allocation_rows.append(dict(base, template=design.kind, scenario=scenario,
                        allocation="common_normalized_amplitude" if shared else "independent_joint_amplitudes",
                        status=sol["status"], min_positive_W=sol.get("positive_W"),
                        min_worst_residual_Nm=best.get("peak")))
            for margin, eps in product((0., 5., 10.), (.05, .085)):
                errors = (-eps, 0., eps)
                p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user, design, m.CORNERS, errors)
                fixed = p.solve(120.-margin)
                adjustable = [m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user, design,
                                        (corner,), errors).solve(120.-margin) for corner in m.CORNERS]
                rows.append(dict(base, template=design.kind, margin_target_Nm=margin,
                    errors=eps, status=fixed["status"], adjustable_all=all(r["status"] == "feasible" for r in adjustable),
                    adjustable_feasible_count=sum(r["status"] == "feasible" for r in adjustable)))
            # Full declared nominal phase grid on these representative cases;
            # search is per segment, no claim of one route-wide phase optimum.
            for phases_active in product((-.05, 0., .05), repeat=sum(m.LAYOUTS[design.layout])):
                it = iter(phases_active)
                phases = tuple(next(it) if installed else 0. for installed in m.LAYOUTS[design.layout])
                d = replace(design, phases=phases)
                for scenario, corners, errors in (("nominal", ((1., 1.),), (0.,)),
                                                  ("robust", m.CORNERS, (-.05, 0., .05))):
                    p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user, d, corners, errors)
                    sol = p.solve()
                    phase_rows.append(dict(base, template=d.kind, scenario=scenario,
                        phase_h=phases[0], phase_k=phases[1], phase_a=phases[2], status=sol["status"],
                        minimum_positive_W=sol.get("positive_W")))
            # Independent per-joint errors, distinct from common error tests.
            active = m.LAYOUTS[design.layout]
            bases = []
            for values in product((-.05, 0., .05), repeat=sum(active)):
                it = iter(values)
                phases = tuple(next(it) if a else 0. for a in active)
                bases.append(m.templates(seg.curves, seg.terrain, design.layout, design.kind, phases))
            p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], user, design, m.CORNERS)
            independent = m.VectorProblem(p.d, bases, p.w, p.caps, [p.pcap]).solve()
            rows.append(dict(base, template=design.kind, margin_target_Nm=0., errors=.05,
                             error_type="independent_per_joint", status=independent["status"]))
    write_csv("phase_margin_sensitivity", rows)
    write_csv("nominal_phase_search", phase_rows)
    write_csv("shared_vs_independent", allocation_rows)
    groups = defaultdict(list)
    phase_keys = ("user", "route", "design", "template", "scenario", "phase_h", "phase_k", "phase_a")
    for row in phase_rows:
        groups[tuple(row[k] for k in phase_keys)].append(row)
    phase_routes = []
    for key, values in groups.items():
        route = key[1]
        covered = len(values) == len(config["routes"][route]["segments"])
        all_pass = all(r["status"] == "feasible" for r in values)
        phase_routes.append(dict(zip(phase_keys, key), evaluated_segments=len(values),
            status="static_pass" if covered and all_pass else "unknown" if all_pass else "fail",
            search_scope="representative_hardware_and_survivors_only"))
    write_csv("phase_route_summary", phase_routes)
    return rows, phase_rows


def upgrade_sensitivity(refs, layouts):
    rows = []
    # Only nominal alpha=1 ideal-power failures, and template failures whose
    # peak relaxation passes. No original-spec result is relabeled upgraded.
    for row in layouts:
        if (row["policy"] != "P0" or row["scenario"] != "alpha1" or row["segment"] != 1
                or row["battery_mass_kg"] != 1. or row["incremental_bilateral_hardware_kg"] not in (0., 2.4)
                or row["ideal_screen"] == "peak_fail" or row["status"] == "feasible"):
            continue
        seg = next(s for s in m02.all_segments(refs["P0"]) if s.route == row["route"] and s.index == row["segment"])
        for cap in (.6, .8, 100.):
            d = m.Design(row["layout"], 1., row["incremental_bilateral_hardware_kg"],
                         row["ankle_cap_per_side_Nm"], row["template"], cap)
            p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], row["user"], d)
            sol = p.solve()
            rows.append(dict(metadata("P0", row["user"], seg, d), template=d.kind,
                             status=sol["status"], minimum_positive_W=sol.get("positive_W"),
                             scope="hypothetical_output_upgrade" if cap < 100 else "rated_cap_removed_gravity_biological_retained"))
    write_csv("upgraded_power_sensitivity", rows)
    return rows


def targeted(refs, route_rows):
    candidates, selection, outputs, traces = [], [], [], []
    for user, route in product("TR", config["routes"]):
        available = [r for r in route_rows if r["policy"] == "P0" and r["user"] == user and r["route"] == route
                     and r["status"] == "static_pass" and r["scenario"] in ("alpha1", "robust_load")
                     and not (r["incremental_bilateral_hardware_kg"] == 0. and "ankle" in r["layout"])]
        chosen = []
        # Favor robust then low mass and margin; round-robin layouts/templates
        # avoids selecting twelve near-duplicates of the same hardware.
        for key in product(("robust_load", "alpha1"), m.LAYOUTS, ("positive", "signed")):
            pool = [r for r in available if (r["scenario"], r["layout"], r["template"]) == key]
            if pool:
                chosen.append(min(pool, key=lambda r: (r["battery_mass_kg"]+r["incremental_bilateral_hardware_kg"],
                                                       -r["min_safety_margin_Nm"], r["ankle_cap_per_side_Nm"])))
        # At most 12 representative active candidates per user/route. The four
        # original M02 control/layout candidates occupy four slots for T/S1.
        limit = 8 if (user, route) == ("T", "S1") else 12
        for r in chosen[:limit]:
            d = m.Design(r["layout"], r["battery_mass_kg"], r["incremental_bilateral_hardware_kg"],
                         r["ankle_cap_per_side_Nm"], r["template"])
            candidates.append((user, route, d, 1., r["scenario"] == "robust_load", "D", "static_survivor"))
        if (user, route) == ("T", "S1"):
            for mode, layout in product("CD", ("hip", "hip_knee")):
                candidates.append((user, route, m.Design(layout, 1., 0., 0.), .5, False, mode, "M02_conditional_reference"))
        selection.append(dict(user=user, route=route, full_route_static_survivors=len(available),
                              selected_new=min(len(chosen), limit),
                              status="selected" if chosen else "no_new_full_route_candidate"))
    controls = {}
    for i, (user, route, d, alpha, robust, mode, reason) in enumerate(candidates):
        for control in "NP":
            key = (user, route, d, alpha, control)
            if key not in controls:
                controls[key] = m.simulate_vector(refs["P0"], user, route, d, control, alpha=alpha, record=False)
        diagnostic_key = (user, route, d, alpha, "P_diagnostic")
        if diagnostic_key not in controls:
            controls[diagnostic_key] = m.simulate_vector(refs["P0"], user, route, d, "P", alpha=alpha,
                                                        record=False, diagnostic_nonactive=True)
        for soc, reserve, error in product((.25, 1.), (0., .15), (-.05, 0., .05)):
            case = f"{i:03}-{user}-{route}-{soc}-{reserve}-{error}"
            trip = m.simulate_vector(refs["P0"], user, route, d, mode, alpha=alpha,
                    soc=soc, reserve=reserve, actual_error=error, robust=robust,
                    record=(soc == 1. and reserve == 0. and error == 0.))
            row = dict(case=case, policy="P0", user=user, route=route, **design_fields(d),
                       template=d.kind, alpha=alpha, robust=robust, mode=mode, selection=reason,
                       initial_soc=soc, reserve=reserve, actual_error=error,
                       **{k: v for k, v in trip.items() if k not in ("trajectory", "task_identity")})
            for control in "NP":
                baseline = controls[user, route, d, alpha, control]
                matched = m02.compare_full_task(trip, baseline)
                row[f"{control}_event"] = baseline["event"]
                row[f"{control}_matched_full_task"] = matched
                row[f"{control}_minus_active_net_Wh"] = baseline["human_net_Wh"]-trip["human_net_Wh"] if matched else None
                row[f"{control}_minus_active_gross_Wh"] = baseline["human_Wh"]-trip["human_Wh"] if matched else None
            diagnostic = controls[diagnostic_key]
            matched = m02.compare_full_task(trip, diagnostic)
            row["P_diagnostic_event"] = diagnostic["event"]
            row["P_diagnostic_matched_full_task"] = matched
            row["P_diagnostic_minus_active_net_Wh"] = diagnostic["human_net_Wh"]-trip["human_net_Wh"] if matched else None
            row["P_diagnostic_scope"] = "metabolic_counterfactual_only_joint_safety_not_enforced"
            outputs.append(row)
            traces.extend(dict(case=case, **t) for t in trip["trajectory"])
        print(f"D34 {i+1}/{len(candidates)} {user} {route} {design_id(d)} {d.kind}", flush=True)
    write_csv("targeted_dynamic", outputs)
    write_csv("targeted_trajectories", traces)
    write_csv("dynamic_selection", selection)
    control_rows = []
    for (user, route, d, alpha, mode), trip in controls.items():
        control_rows.append(dict(user=user, route=route, **design_fields(d), template=d.kind, alpha=alpha,
                                 mode=mode, **{k: v for k, v in trip.items() if k not in ("trajectory", "task_identity")}))
    write_csv("matched_controls", control_rows)
    # Electrical efficiency and additional idle are assumptions, not new device
    # specifications. Run one nominal representative per physical layout/user.
    electrical = []
    seen = set()
    for user, route, d, alpha, robust, mode, reason in candidates:
        key = (user, route, d.layout)
        if key in seen:
            continue
        seen.add(key)
        for eta, extra_idle in product((.55, .625, .70), (0., 2., 5.)):
            trip = m.simulate_vector(refs["P0"], user, route, d, mode, alpha=alpha, robust=robust,
                                     eta=eta, extra_idle=extra_idle, record=False)
            electrical.append(dict(user=user, route=route, **design_fields(d), template=d.kind,
                                    alpha=alpha, eta=eta, incremental_idle_W=extra_idle,
                                    **{k: v for k, v in trip.items() if k not in ("trajectory", "task_identity")}))
    write_csv("electrical_sensitivity", electrical)
    return outputs, selection


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("regression", "static", "sensitivity", "dynamic", "all"), default="all")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    strict = GaitReference()
    refs = {"P0": strict, "P1": m02.PeriodicReference(strict)}
    if args.stage in ("regression", "all"):
        regression(strict)
        print("M02 regression and shared-amplitude equivalence pass", flush=True)
    if args.stage in ("static", "all"):
        _, _, layouts, _ = static_experiments(refs)
        routes = route_summaries(layouts)
        print("Static route statuses", Counter(r["status"] for r in routes), flush=True)
    else:
        # Reload only fields consumed downstream with their actual types.
        layouts = None
        routes = None
    if args.stage in ("sensitivity", "dynamic"):
        routes = list(csv.DictReader((OUT/"robust_layout_summary.csv").open()))
        for r in routes:
            for k in ("battery_mass_kg", "incremental_bilateral_hardware_kg", "ankle_cap_per_side_Nm",
                      "min_safety_margin_Nm", "max_minimum_positive_W", "min_max_relief_W"):
                r[k] = float(r[k]) if r[k] else None
    if args.stage in ("sensitivity", "all"):
        sensitivity(refs, routes)
        if layouts is None:
            layouts = list(csv.DictReader((OUT/"layout_lp.csv").open()))
            for r in layouts:
                for k in ("battery_mass_kg", "incremental_bilateral_hardware_kg", "ankle_cap_per_side_Nm"):
                    r[k] = float(r[k])
                r["segment"] = int(r["segment"])
        upgrade_sensitivity(refs, layouts)
        print("Phase, margin, adjustable-load and power-upgrade sensitivity complete", flush=True)
    if args.stage in ("dynamic", "all"):
        targeted(refs, routes)
        print("Targeted dynamics complete", flush=True)


if __name__ == "__main__":
    main()
