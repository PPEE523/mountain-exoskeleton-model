"""Independent output invariants and source/asset receipts for E1--E10."""
from collections import Counter
import csv
import json
import math
from pathlib import Path
import platform
import re
import subprocess
import numpy as np
import scipy

from experiments.common import ROOT,OUT,FIGURES,SETTINGS,read,save_json,sha256


def main():
    counts={};balance=0.;safe_peak=0.;total=0;all_events=Counter()
    output_files=sorted(OUT.rglob("*.csv"))
    for path in output_files:
        with path.open(encoding="utf-8") as stream:
            rows=csv.DictReader(stream)
            count=0
            for row in rows:
                count+=1
                if "used_Wh" in row and row.get("discharged_Wh"):
                    values=[float(row[key]) for key in ("used_Wh","discharged_Wh","recovered_Wh")]
                    residual=abs(values[0]-values[1]+values[2]);balance=max(balance,residual)
                    assert residual<1e-6,(path,residual)
                if row.get("net_mechanical_Wh"):
                    net, positive, negative = (float(row[k]) for k in
                        ("net_mechanical_Wh", "positive_Wh", "negative_Wh"))
                    assert abs(net-positive+negative)<1e-6, (path, net, positive, negative)
                if row.get("human_net_Wh"):
                    assert 0 <= float(row["human_net_Wh"]) <= float(row["human_Wh"])+1e-6, path
                if "distance" in row:
                    for key in ("distance","ascent","minutes","human_Wh"):
                        if row.get(key):assert math.isfinite(float(row[key])) and float(row[key])>=-1e-7,(path,key)
                if path.parent.name=="samples":
                    total+=1;all_events[row["event"]]+=1
                    safety=path.stem.endswith("safe1")
                    if safety and float(row["distance"])>0:
                        assert float(row["coverage"])>=1-1e-8
                        assert float(row["peak_Nm"])<=120+1e-6
                        safe_peak=max(safe_peak,float(row["peak_Nm"]))
                    if "reserve0.15" in path.stem:
                        assert "depletion" not in row["event"].split("+")
            counts[path.relative_to(OUT).as_posix()]=count
    assert counts["E03_baseline.csv"]==144
    assert counts["E03_battery_grid.csv"]==1176
    assert counts["E05_risk_summary.csv"]==216
    assert len(list((OUT/"samples").glob("*.csv")))==72 and total==72000
    assert sum(counts[name] for name in counts if name.startswith("optimization/"))==72576
    assert counts["E07_legacy_safe_grid.csv"]==1344
    assert all(row["event"]=="torque_infeasible" for row in read("E07_legacy_safe_grid"))
    assert all(row["pass_proposed_tolerance"]=="True" for row in read("E01_convergence_checks"))
    for row in read("E05_risk_summary"):
        for lo,hi in (("coverage_lower","coverage_upper"),("sample_interval_lower","sample_interval_upper")):
            assert -1e-12<=float(row[lo])<=float(row[hi])<=1+1e-12
        unknown=int(row["unknown"])
        if unknown:assert math.isnan(float(row["probability"])),"Unknown samples must not become a zero estimate"
        elif float(row["probability"])==0:
            assert float(row["sample_interval_upper"])>0.,"Zero observations do not prove zero population risk"
    manifest=json.loads((FIGURES/"figure_manifest.json").read_text(encoding="utf-8"))
    main_figures=[entry for entry in manifest if isinstance(entry["id"],int)]
    assert len(main_figures)==12
    for entry in manifest:
        for name,digest in entry["input_sha256"].items():
            assert sha256(ROOT/name)==digest,(entry["id"],name)
        for suffix in ("png","pdf","svg"):
            path=FIGURES/(entry["stem"]+"."+suffix)
            assert path.stat().st_size>1000
    log=OUT/"logs/unit_tests.txt"
    if not log.exists():log=OUT/"logs/observation_tests.txt"
    test_output=log.read_text()
    test_run=int(re.search(r"Ran (\d+) tests",test_output).group(1))
    skipped=re.search(r"skipped=(\d+)",test_output)
    skipped=int(skipped.group(1)) if skipped else 0
    assert "\nOK" in test_output and "FAILED" not in test_output
    save_json("audit_report",dict(status="output_invariants_passed_not_full_empirical_validation",
        frozen_baseline_tests_recorded=20,unit_tests_run=test_run,unit_tests_passed=test_run-skipped,unit_tests_skipped=skipped,
        historical_tables=7,risk_sample_runs=total,risk_condition_cells=72,legacy_safe_candidates_simulated=1344,
        declared_design_condition_combinations=72576,
        design_reference_simulations=84,design_exclusions="necessary_condition_certificate_not_72576_ODE_runs",
        maximum_energy_balance_error_Wh=balance,maximum_executed_safe_sample_peak_Nm=safe_peak,
        events=dict(all_events),output_rows=counts,main_figures=12,supplementary_figures=len(manifest)-12,
        unresolved=["No admissible active full-route configuration in the frozen design grid",
            "No actual loaded-rescue or fatigue calibration; laboratory reference scope only",
            "Stair residual, metabolic conversion and efficiency remain scenario assumptions",
            "E10 physical performance-to-rental coupling blocked; external logistics assumptions only"],
        interpretation="Passing invariants establishes computational consistency of the stated experiments, not physical deployability."))
    sources=sorted(ROOT.glob("*.py"))+sorted((ROOT/"tests").glob("*.py"))
    sources+=sorted((ROOT/"experiments").glob("*.py"))+sorted((ROOT/"configs").glob("*.json"))
    sources+=sorted((ROOT/"data/literature").glob("*"))
    try:
        source_revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        source_revision = None
    receipt=dict(configuration_base_commit=SETTINGS["base_commit"], model="integrated-v2.0",
        source_revision=source_revision,
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        seed=SETTINGS["seed"],samples_per_condition=SETTINGS["samples"],
        source_sha256={path.relative_to(ROOT).as_posix():sha256(path) for path in sources if path.is_file()},
        input_sha256={path.relative_to(ROOT).as_posix():sha256(path) for path in
            [ROOT/"configs/scenarios.json",ROOT/"results/biomechanics/group_profiles.csv",
             ROOT/"results/biomechanics/participant_peak_summary.csv",ROOT/"results/biomechanics/subject_profiles.csv"] if path.exists()},
        missing_original_inputs=[path.relative_to(ROOT).as_posix() for path in
            [ROOT/"results/biomechanics/subject_profiles.csv"] if not path.exists()],
        result_sha256={path.relative_to(ROOT).as_posix():sha256(path) for path in output_files},
        figure_sha256={path.relative_to(ROOT).as_posix():sha256(path) for path in sorted(FIGURES.glob("*")) if path.is_file()})
    save_json("run_manifest",receipt)
    print("Audit passed: 72,000 sample runs, 12 main figures, all energy/interval/safety invariants",flush=True)


if __name__=="__main__":main()
