"""Audit M03 artifacts, convergence, provenance and frozen-file integrity."""
import csv
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments import m03_multijoint as run, m03_solver as m, m02_reference_speed as m02
from gait_coupling import GaitReference

OUT = run.OUT


def read(name):
    return list(csv.DictReader((OUT/(name+".csv")).open()))


def numerical_checks():
    dynamic = read("targeted_dynamic")
    selected = []
    seen = set()
    for r in dynamic:
        key = r["user"], r["route"], r["layout"], r["template"]
        if (key in seen or r["actual_error"] != "0.0" or r["initial_soc"] != "1.0"
                or r["reserve"] != "0.0" or r["event"] != "arrival"):
            continue
        seen.add(key)
        selected.append(r)
    selected = selected[:4]
    rows, phase_rows = [], []
    ref = GaitReference()
    for r in selected:
        d = m.Design(r["layout"], float(r["battery_mass_kg"]), float(r["incremental_bilateral_hardware_kg"]),
                     float(r["ankle_cap_per_side_Nm"]), r["template"])
        fine = None
        outputs = []
        for step in (1., .5, .25):
            out = m.simulate_vector(ref, r["user"], r["route"], d, r["mode"], alpha=float(r["alpha"]),
                                    robust=r["robust"] == "True", control_minutes=step, rtol=1e-10, record=False)
            outputs.append((step, out))
            fine = out
        for step, out in outputs:
            rows.append(dict(case=r["case"], control_minutes=step, rtol=1e-10, event=out["event"],
                distance=out["distance"], human_Wh=out["human_Wh"], used_Wh=out["used_Wh"],
                peak_Nm=out["peak_Nm"], human_relative_difference_vs_finest=abs(out["human_Wh"]-fine["human_Wh"])/fine["human_Wh"],
                battery_difference_vs_finest_Wh=abs(out["used_Wh"]-fine["used_Wh"]),
                event_agrees_with_finest=out["event"] == fine["event"], energy_balance_Wh=out["energy_balance_Wh"]))
        for seg in m02.all_segments(ref):
            if seg.route != r["route"] or seg.curves is None:
                continue
            p = m.problem(seg.curves, seg.terrain, seg.geometry["slope_deg"], r["user"], d,
                          m.CORNERS if r["robust"] == "True" else ((float(r["alpha"]),)*2,),
                          (-.05, 0., .05) if r["robust"] == "True" else (0.,))
            base = p.solve()
            if base["status"] != "feasible":
                continue
            for n in (100, 200, 400):
                # Interpolate the already represented demand/basis/omega, keeping
                # load and hardware fixed. This does not add observed data.
                def dense(v):
                    x = np.arange(100)/100
                    return np.array([np.interp(np.arange(n)/n, x, a, period=1.)
                                      for a in v.reshape(-1, 100)]).reshape(*v.shape[:-1], n)
                pd = m.VectorProblem(dense(p.d), dense(p.b), dense(p.w), p.caps, [p.pcap])
                sol = pd.solve()
                base_peak = pd.residual(base["amplitude"])[0]
                phase_rows.append(dict(case=r["case"], route=seg.route, segment=seg.index, nodes=n,
                    status=sol["status"], native_amplitude_dense_residual_Nm=base_peak,
                    native_amplitude_dense_positive_W=float((pd.cp@base["amplitude"]).max()),
                    power_cap_W=p.pcap, scope="interpolation_only_not_continuous_certificate"))
    run.write_csv("numerical_convergence", rows)
    run.write_csv("phase_grid_audit", phase_rows)
    return rows, phase_rows


def audit():
    files = sorted(OUT.glob("*.csv"))
    tables = {p.stem: list(csv.DictReader(p.open())) for p in files}
    lp = tables["layout_lp"]
    feasible = [r for r in lp if r["status"] == "feasible"]
    assert all(float(r["max_constraint_violation"]) <= m.TOL for r in feasible)
    minimax = [r for r in lp if r.get("minimax_status") == "solved"]
    assert all(float(r["minimax_objective_delta"]) < 1e-6 for r in minimax)
    assert all((float(r["min_worst_residual_Nm"]) <= 120.+m.TOL) == (r["status"] == "feasible")
               for r in minimax)
    dyn = tables["targeted_dynamic"]
    assert all(r["diagnostic_nonactive"] == "False" for r in dyn)
    assert all(abs(float(r["energy_balance_Wh"])) < 1e-8 for r in dyn)
    assert all(not r["peak_Nm"] or float(r["peak_Nm"]) <= 120.+m.TOL for r in dyn)
    for r in dyn:
        for control in ("N", "P", "P_diagnostic"):
            matched = r[f"{control}_matched_full_task"] == "True"
            assert matched == bool(r[f"{control}_minus_active_net_Wh"])
            if matched:
                assert "arrival" in r["event"].split("+") and "arrival" in r[f"{control}_event"].split("+")
    # No core model, historical output, or M01/M02 source/result is changed.
    frozen_paths = ("coupled_model.py", "gait_coupling.py", "model.py", "energy_accounting.py",
                    "exoskeleton_scenarios.json", "results/m01", "results/m02", "results/experiments",
                    "results/biomechanics", "experiments/m01_joint_diagnosis.py",
                    "experiments/m02_reference_speed.py", "experiments/m02_speed_evidence.py")
    check = subprocess.run(["git", "diff", "--exit-code", run.BASE, "--", *frozen_paths], cwd=ROOT,
                           capture_output=True, text=True)
    assert check.returncode == 0, check.stdout
    (OUT/"logs/frozen_integrity.txt").write_text("PASS: core, historical biomechanical inputs, M01/M02 and frozen experiments unchanged vs "+run.BASE+"\n")
    from collections import Counter
    routes = tables["robust_layout_summary"]
    summary = dict(baseline_commit=run.BASE, spec_commit=run.SPEC, phase_nodes=100, limit_Nm=120.,
        table_rows={k: len(v) for k, v in tables.items()},
        hardware_status=dict(Counter(r["status"] for r in tables["hardware_bounds"])),
        ideal_status=dict(Counter(r["status"] for r in tables["ideal_power_bounds"])),
        fixed_template_status=dict(Counter(r["status"] for r in lp)),
        lp_executed=sum(r.get("lp_executed") == "True" for r in lp),
        minimax_solved=len(minimax), max_minimax_objective_delta=max(float(r["minimax_objective_delta"]) for r in minimax),
        max_postsolve_constraint_violation=max(float(r["max_constraint_violation"]) for r in feasible),
        route_status=dict(Counter(r["status"] for r in routes)),
        route_status_nominal_by_user={u: dict(Counter(r["status"] for r in routes if r["user"] == u
            and r["scenario"] == "alpha1" and r["policy"] == "P0")) for u in "TR"},
        robust_route_status_by_user={u: dict(Counter(r["status"] for r in routes if r["user"] == u
            and r["scenario"] == "robust_load" and r["policy"] == "P0")) for u in "TR"},
        dynamic_events=dict(Counter(r["event"] for r in dyn)),
        dynamic_new_events=dict(Counter(r["event"] for r in dyn if r["selection"] == "static_survivor")),
        dynamic_matched_N=sum(r["N_matched_full_task"] == "True" for r in dyn),
        dynamic_matched_P=sum(r["P_matched_full_task"] == "True" for r in dyn),
        dynamic_matched_P_metabolic_counterfactual=sum(r["P_diagnostic_matched_full_task"] == "True" for r in dyn),
        max_energy_balance_error_Wh=max(abs(float(r["energy_balance_Wh"])) for r in dyn),
        max_executed_peak_Nm=max(float(r["peak_Nm"]) for r in dyn if r["peak_Nm"]),
        frozen_integrity="pass", full_integrated_72000_rerun=False,
        scope="fixed reference; assumed hardware/load rectangle; sampled phase only; conditional prototype")
    run.write_json("M03_summary", summary)
    # Manifest hashes the complete handoff while excluding itself. Commit is
    # base provenance; implementation source hashes identify this run precisely.
    sources = [ROOT/p for p in ("experiments/m03_solver.py", "experiments/m03_multijoint.py",
         "experiments/m03_figures.py", "experiments/m03_audit.py", "tests/test_m03_multijoint.py",
         "docs/modeling/M03_multijoint_assistance.md", "coupled_model.py", "gait_coupling.py",
         "energy_accounting.py", "model.py", "exoskeleton_scenarios.json",
         "results/biomechanics/group_profiles.csv", "results/m02/targeted_dynamic.csv")]
    artifacts = [p for p in OUT.rglob("*") if p.is_file() and p.name != "M03_manifest.json"]
    # Record every original M01/M02 artifact hash, not just a diff summary.
    preserved = [p for folder in ("results/m01", "results/m02") for p in (ROOT/folder).rglob("*")
                 if p.is_file()]
    def receipt(paths):
        return {str(p.relative_to(ROOT)): dict(bytes=p.stat().st_size, sha256=sha256(p.read_bytes()).hexdigest())
                for p in sorted(paths)}
    run.write_json("M03_manifest", dict(baseline_commit=run.BASE, spec_commit=run.SPEC,
        python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
        sources=receipt(sources), preserved_M01_M02=receipt(preserved), artifacts=receipt(artifacts)))
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    if "--numerics" in sys.argv:
        convergence, phases = numerical_checks()
        print(f"Completed {len(convergence)} convergence and {len(phases)} phase-grid checks")
    else:
        audit()
