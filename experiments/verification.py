"""Check frozen evidence and compare newly computed study tables."""
import argparse
from itertools import groupby, zip_longest
from contextlib import contextmanager
import csv
import gzip
from hashlib import sha256
from math import isclose
from pathlib import Path

from experiments.reference_experiments import OUT, ROOT, read, report, table
from src.multijoint import LIMIT, TOL
from experiments.study import BASE, FROZEN, winner


PAPER = ROOT / "results/paper"
MANIFEST = ROOT / "docs/evidence.sha256"
TEXT_SUFFIXES = {".csv", ".json", ".txt"}


def replay():
    from experiments import reference_speed as m02
    from src.biomechanics import GaitReference

    reference = GaitReference()
    segments = m02.all_segments(reference)
    for result in m02.verify_p0(segments):
        print(result)
    cases, _ = m02.dynamic_grid(reference, segments)
    frozen = read('results/validation/reference_speed/targeted_dynamic.csv')
    maximum = 0.
    for run, expected in zip(cases, frozen, strict=True):
        for field, before in expected.items():
            after = run.get(field)
            if isinstance(after, float):
                maximum = max(maximum, abs(after-float(before)))
            elif ('' if after is None else str(after)) != before:
                raise AssertionError((run['case'], field, after, before))
    if maximum > 1e-10:
        raise AssertionError(f'Reference-speed maximum numeric change {maximum}')
    print(f'Reference-speed {len(cases)} cases, event match; maximum absolute numeric delta {maximum}')


def document_comparisons():
    selected, *_ = winner()
    before = read(FROZEN/'finalist_dense_phase.csv')
    after = read(OUT/'finalist_dense_phase.csv')
    corner = read(OUT/'finalist_corner_confirmation.csv')
    confirmation = read(OUT/'candidates_confirmation.csv')
    convergence = read(OUT/'finalist_control_convergence.csv')
    old_selection = read(FROZEN/'joint_vs_sequential.csv')[0]
    selection = read(OUT/'joint_vs_sequential.csv')[0]
    policy = selected['policy_id']
    maximum = lambda rows, field: max(float(r[field]) for r in rows if r[field])
    minimum = lambda rows, field: min(float(r[field]) for r in rows if r[field])
    residual = maximum(after,'residual_Nm')
    cap_deficit = max(float(r['independent_positive_W'])-float(r['cap_W']) for r in after)
    reserve_surplus = min(float(r['remaining_Wh'])-270*float(r['reserve']) for r in corner)
    stages = after+corner+confirmation+convergence
    if any(r['policy_id']!=policy for r in stages):
        raise AssertionError('mixed policy IDs in final confirmation')
    assert max(cap_deficit, residual-LIMIT, maximum(after,'allowance_excess_W'), -reserve_surplus) <= TOL
    with gzip.open(OUT/'finalist_risk_trials.csv.gz','rt',encoding='utf-8',newline='') as stream:
        risk = list(csv.DictReader(stream))
    gated = [r for r in risk if r['diagnostic']=='False']
    assert len(risk)==12000 and len(gated)==6000
    assert all(r['policy_id']==policy for r in risk)
    assert maximum(gated,'executed_positive_cap_excess_W') <= TOL
    assert maximum(gated,'executed_physical_excess_minutes') == 0.
    assert not any(r['J_executed']=='True' for r in gated)

    def comparison(metric, unit, old, new, source, scope):
        return dict(metric=metric,unit=unit,rc1=old,rc2=new,source=source,scope=scope)

    risk_key = {'phase_rms':'0.03','reserve':'0.15','diagnostic':'False','risk':'G'}
    old_cell = next(r for r in read(FROZEN/'finalist_risk_cells.csv')
                    if all(r[k]==v for k,v in risk_key.items()))
    new_cell = next(r for r in read(OUT/'finalist_risk_cells.csv')
                    if all(r[k]==v for k,v in risk_key.items()))
    table('rectification_comparison',[
        comparison('maximum_independent_positive_power','W',maximum(before,'independent_positive_W'),
                   maximum(after,'independent_positive_W'),'finalist_dense_phase.csv','First command per segment vs all executed commands in confirmation and sensitivity'),
        comparison('maximum_common_positive_power','W',maximum(before,'common_positive_W'),
                   maximum(after,'common_positive_W'),'finalist_dense_phase.csv','Same declared scopes as independent power'),
        comparison('executed_command_count_audited','count',len(before)//3,len(after)//3,
                   'finalist_dense_phase.csv','Three phase quadratures per command'),
        comparison('minimum_robust_residual_margin','N m',LIMIT-maximum(before,'residual_Nm'),LIMIT-residual,
                   'finalist_dense_phase.csv','Tolerance-level differences round to zero'),
        comparison('maximum_independent_battery_power','W',None,maximum(after,'independent_battery_W'),
                   'finalist_dense_phase.csv','Includes electrical sensitivity and idle'),
        comparison('maximum_battery_allowance_excess','W',None,maximum(after,'allowance_excess_W'),
                   'finalist_dense_phase.csv','Numerical roundoff at the modeled budget constraint'),
        comparison('minimum_corner_surplus_above_reserve','Wh',None,reserve_surplus,
                   'finalist_corner_confirmation.csv','All four corners with two reserve policies'),
        comparison('joint_policy_mean_human_energy','Wh',old_selection['joint_mean_human_Wh'],
                   selection['joint_mean_human_Wh'],'joint_vs_sequential.csv','Selection changed from 12 to 72 scenarios per policy'),
        comparison('hierarchical_mean_human_energy','Wh',old_selection['hierarchical_mean_human_Wh'],
                   selection['hierarchical_mean_human_Wh'],'joint_vs_sequential.csv','Selection changed from 12 to 72 scenarios per policy'),
        comparison('independent_confirmations_arrived','count',32,sum(r['event']=='arrival' for r in confirmation),
                   'candidates_confirmation.csv','Same seed and distributions'),
        *(comparison('gated_finalist_'+field,'count',old_cell[field],new_cell[field],
                     'finalist_risk_cells.csv','1,000 shared draws; 0.03 cycle RMS and 15% reserve, G')
          for field in ('arrivals','event_count','unknown_count')),
        comparison('gated_finalist_G_identification_low','fraction',old_cell['identification_low'],
                   new_cell['identification_low'],'finalist_risk_cells.csv','Same shared-draw slice'),
        comparison('gated_finalist_G_identification_high','fraction',old_cell['identification_high'],
                   new_cell['identification_high'],'finalist_risk_cells.csv','Same shared-draw slice'),
    ])
    risk_priority = read(OUT/'risk_priority.csv')+read(OUT/'finalist_risk_priority.csv')
    prioritized = [r for r in risk_priority if r['status']=='identified']
    dims = ('user','route','policy','policy_id','phase_rms','diagnostic','reserve','tolerance_factor')
    group_key = lambda r: tuple(r.get(k,'') for k in dims)
    ranking_changes = []
    for key, group in groupby(sorted(prioritized,key=group_key),key=group_key):
        definitions = {r['J_definition']:r['dominant_risk'] for r in group}
        if len(set(definitions.values()))>1:
            ranking_changes.append(dict(zip(dims,key,strict=True),**definitions))
    table('ranking_changes',ranking_changes or [dict(status='no_identified_changes')])

    report('final_status',dict(release='V3.0-rc2', rc1_commit=BASE, candidate=selected['candidate'],
        policy_id=policy, layout=selected['layout'], complete_policies=int(selection['complete_policies']),
        finalist_trials=len(risk), gated_trials=len(gated), maximum_robust_cap_excess_W=cap_deficit,
        minimum_robust_joint_margin_Nm=LIMIT-residual, minimum_corner_excess_charge_Wh=reserve_surplus,
        numerical_energy_residual_Wh=max(abs(float(r['energy_balance_Wh'])) for r in corner+confirmation+convergence),
        positive_Wh_1min_full_charge=next(float(r['positive_Wh']) for r in convergence if r['draw']=='convergence-1-1'),
        net_metabolic_saving_against_unaided=all(float(r['N_minus_active_net_Wh'])>0. for r in confirmation),
        identified_definition_comparisons=len(prioritized)//3, ranking_changes=len(ranking_changes),
        operational_admission=False, hardware_validation='unavailable', min_realized_charge_Wh=minimum(corner,'remaining_Wh')))


def fingerprint(path):
    data = path.read_bytes()
    if path.suffix in TEXT_SUFFIXES:
        data = data.replace(b"\r\n", b"\n")
    return sha256(data).hexdigest()


def verify_manifest():
    entries = MANIFEST.read_text(encoding="utf-8").splitlines()
    for entry in entries:
        digest, relative = entry.split("  ", 1)
        path = ROOT / relative
        if not path.is_file():
            raise FileNotFoundError(f"Missing frozen evidence: {relative}. Restore this file from Git.")
        if fingerprint(path) != digest:
            raise ValueError(f"Frozen evidence checksum differs: {relative}")
    print(f"Verified SHA-256 for {len(entries)} frozen evidence files.")


@contextmanager
def csv_records(path):
    opener = gzip.open if path.suffix == ".gz" else Path.open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        yield csv.reader(stream)


def close_field(actual, expected):
    if actual == expected:
        return True
    try:
        return isclose(float(actual), float(expected), rel_tol=1e-10, abs_tol=1e-9)
    except ValueError:
        return False


def compare_tables(actual, expected):
    with csv_records(actual) as current, csv_records(expected) as frozen:
        header = next(frozen)
        if next(current) != header:
            raise ValueError(f"Column mismatch in {actual.name}")
        number = 1
        for number, (after, before) in enumerate(zip_longest(current, frozen), 2):
            if after is None or before is None or len(after) != len(before):
                raise ValueError(f"Row shape mismatch in {actual.name}, line {number}")
            for name, new, old in zip(header, after, before, strict=True):
                if not close_field(new, old):
                    raise ValueError(f"{actual.name}:{number} column {name}: {new!r} versus {old!r}")
    return number - 1


def verify_recomputed():
    # Receipts include runtime and environment metadata. Compare the numerical records.
    tables = (
        "policy_registry.csv", "candidates_selection.csv", "energy_budget_audit.csv",
        "joint_vs_sequential.csv", "final_pareto.csv", "candidates_confirmation.csv",
        "finalist_corner_confirmation.csv", "finalist_dense_phase.csv", "finalist_trajectories.csv",
        "finalist_control_convergence.csv", "waveform_electrical_sensitivity.csv",
        "finalist_risk_trials.csv.gz", "finalist_risk_cells.csv", "finalist_risk_priority.csv",
        "finalist_sensitivity.csv", "risk_trials_unified.csv.gz", "risk_cells.csv",
        "risk_priority.csv", "paired_differences.csv", "sensitivity.csv", "metabolic_scenarios.csv",
        "break_even_requirements.csv", "optimistic_benefit_bound.csv", "sustainable_ascent.csv",
        "sustainable_trajectories.csv", "stair_pace_sensitivity.csv", "conditional_fleet.csv",
        "fleet_candidates.csv", "conditional_rescue.csv", "cost_sensitivity.csv", "service_inputs.csv",
        "ranking_changes.csv", "rectification_comparison.csv", "multijoint_regression.csv",
    )
    for name in tables:
        rows = compare_tables(OUT / name, PAPER / name)
        print(f"{name}: {rows:,} rows match frozen values and classifications.")


def verify_counts():
    for path, count in (
        (PAPER / "metabolic_scenarios.csv", 576),
        (PAPER / "candidates_confirmation.csv", 32),
        (PAPER / "finalist_corner_confirmation.csv", 144),
        (PAPER / "risk_trials_unified.csv.gz", 144_000),
        (PAPER / "finalist_risk_trials.csv.gz", 12_000),
        (FROZEN / "candidates_screened.csv", 6_552),
        (PAPER / "candidates_selection.csv", 100),
        (PAPER / "finalist_dense_phase.csv", 11_398 * 3),
    ):
        with csv_records(path) as rows:
            next(rows)
            actual = sum(1 for _ in rows)
        if actual != count:
            raise ValueError(f"{path.name}: expected {count} records, found {actual}")
        print(f"{path.name}: {count:,} records")
    selection = read(PAPER / "candidates_selection.csv")
    if sum(r["arrivals"] == r["scenario_count"] == "72" for r in selection) != 66:
        raise ValueError("Expected 66 policies completing all 72 shared scenarios.")
    audit = read(PAPER / "finalist_dense_phase.csv")
    commands = {(r["scope"], r["trial"], r["step"]) for r in audit}
    if len(commands) != 11_398 or {r["phase_nodes"] for r in audit} != {"100", "200", "400"}:
        raise ValueError("Unexpected audited command count or gait grids.")
    print("66 complete policies and 11,398 distinct commands on three gait grids.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = {"replay": replay, "summarize": document_comparisons,
               "verify": verify_manifest, "counts": verify_counts, "compare": verify_recomputed}
    parser.add_argument("action", choices=actions)
    actions[parser.parse_args().action]()


if __name__ == "__main__":
    main()
