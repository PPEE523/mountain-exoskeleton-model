"""Replay frozen checks and assemble the rc2 evidence indexes and checksum manifest."""
import argparse
from itertools import groupby
import gzip
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from experiments.final_v3 import OUT, ROOT, read, report, table
from experiments.m03_solver import LIMIT, TOL
from experiments.v3_rc2 import BASE, FROZEN, winner


FIGURES = ROOT/'figures/final_v3_rc2'
DOCS = ROOT/'docs/final'
TEXT_SUFFIXES = {'.csv', '.json', '.md', '.py', '.svg', '.txt'}


def replay():
    from experiments import m02_reference_speed as m02
    from gait_coupling import GaitReference

    reference = GaitReference()
    segments = m02.all_segments(reference)
    for result in m02.verify_p0(segments):
        print(result)
    cases, _ = m02.dynamic_grid(reference, segments)
    frozen = read('results/m02/targeted_dynamic.csv')
    maximum = 0.
    for run, expected in zip(cases, frozen, strict=True):
        for field, before in expected.items():
            after = run.get(field)
            if isinstance(after, float):
                maximum = max(maximum, abs(after-float(before)))
            elif ('' if after is None else str(after)) != before:
                raise AssertionError((run['case'], field, after, before))
    if maximum > 1e-10:
        raise AssertionError(f'M02 maximum numeric change {maximum}')
    print(f'M02 {len(cases)} cases, event match; maximum absolute numeric delta {maximum}')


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


def indexes():
    document_comparisons()
    selected, *_ = winner()
    policy = selected['policy_id']
    p = 'results/final_v3_rc2/'
    claims = [
        ('Q1.1','Scenario metabolic energy across slope, load, speed and step height',p+'metabolic_scenarios.csv','Synthetic factorial, fixed fatigue, stair increment exploratory'),
        ('Q1.2','Conditional ideal break-even mass and power',p+'break_even_requirements.csv|'+p+'optimistic_benefit_bound.csv','Matched task only. Ideal positive-only assistance and theoretical gravity bound'),
        ('Q1.3','No modeled net saving against unaided in matched independent confirmation',p+'candidates_confirmation.csv','32 paired completed T/S1 tasks with the selected policy'),
        ('Q2.1','Finite-route ascent and fatigue, battery, distance and elevation trajectories',p+'finalist_trajectories.csv|'+p+'finalist_control_convergence.csv','Held commands and modeled walking/rest. T/S1'),
        ('Q2.2','First stops and ascent under repetition and pace sensitivity',p+'sustainable_ascent.csv|'+p+'sustainable_trajectories.csv|'+p+'stair_pace_sensitivity.csv','Physical diagnostics and phase-resolved runs are labeled separately'),
        ('Q3.1','Modeled E/G/J probability and severity with explicit unknowns',p+'risk_cells.csv|'+p+'finalist_risk_cells.csv|'+p+'finalist_risk_trials.csv.gz','Synthetic draws. Offline rejection and diagnostic exposures have different scopes'),
        ('Q3.2','Priority sensitivity to severity, normalization and input distributions',p+'risk_priority.csv|'+p+'finalist_risk_priority.csv|'+p+'ranking_changes.csv|'+p+'finalist_sensitivity.csv','Dimensionless expected loss comparisons require complete identification'),
        ('Q4.1','Finite-screen design space and common shortlist comparison', 'results/final_v3/candidates_screened.csv|'+p+'joint_vs_sequential.csv|'+p+'candidates_selection.csv|'+p+'final_pareto.csv','Frozen broad screening followed by 72 shared trials per policy in the rc1 shortlist'),
        ('Q4.2','All held finalist commands meet the sampled independent and common bounds',p+'finalist_dense_phase.csv|'+p+'finalist_corner_confirmation.csv','Piecewise-linear error bound for fixed gait quadratures'),
        ('Q4.3','Conditional fleet economics and no current operational admission',p+'deployment_status.json|'+p+'conditional_fleet.csv|'+p+'conditional_rescue.csv|'+p+'cost_sensitivity.csv','Hypothetical demand, costs and return service. Continuous hardware and descent evidence unavailable'),
        ('V.1','Source validation and observed-phase leave-one-subject-out support','docs/final/REFERENCES_VERIFIED.md|results/m02/speed_model_status.json|results/m02/speed_model_validation_summary.csv','Observed ramp phases only. No complete-cycle speed calibration'),
        ('V.2','Step convergence, energy balance and historical regression',p+'finalist_control_convergence.csv|'+p+'final_status.json|'+p+'logs','Numerical/model verification'),
    ]
    table('claim_traceability',(dict(claim_id=code,claim_en=claim,source_data=source,applicability=scope,
        policy_id=policy if code in {'Q1.3','Q2.1','Q3.1','Q3.2','Q4.1','Q4.2','Q4.3','V.2'} else None)
        for code,claim,source,scope in claims))
    params = read(FROZEN/'parameter_registry.csv')
    extra = [
        ('finalist battery mass', selected['battery_kg'],'kg','policy_registry.csv; hypothetical sizing'),
        ('finalist bilateral hardware increment',selected['hardware_kg'],'kg','policy_registry.csv; hypothetical sizing'),
        ('finalist signed waveform amplitude rating','30 hip / 30 ankle','N m per side','scenario design bound; continuous duty envelope unavailable'),
        ('finalist bilateral positive mechanical cap','26','W','0.4 W/kg × 65 kg'),
        ('gravity power','(M + X) × g × v × sin(theta)','W','actual task speed; device and payload counted in X'),
        ('quadrature phase grids','100 / 200 / 400','nodes per cycle','v3_control.PHASE_GRIDS'),
        ('independent joint phase domain','[-0.05, 0.05] each','cycle','v3_rc2 declared robust design domain'),
        ('LP internal numerical guard','1e-6','W','v3_control.POWER_BUFFER_W; rated cap unchanged'),
        ('G mismatch event threshold','0.005; factors 0.5 / 1 / 2','fraction of matched modeled gross human energy','v3_rc2.evidence'),
        ('normalized risk comparison tolerance','0.01; factors 0.5 / 1 / 2','dimensionless','declared sensitivity scale; no clinical calibration'),
        ('J executed phase duration','dt times overloaded phase fraction','min','native 100-node reference, 400-node finalist'),
        ('joint speed calibration','unknown','n/a','results/m02/speed_model_status.json; no whole-cycle correction'),
        ('independent confirmation seed','20261205','integer','v3_rc2.confirm'),
        ('common-error Monte Carlo seed','20261201','integer','v3_m06.SEED'),
    ]
    table('parameter_registry',params+[dict(parameter=k,value=v,unit=u,source=s) for k,v,u,s in extra])
    for index in ('claim_traceability','figure_index'):
        for row in read(OUT/(index+'.csv')):
            for value in row['source_data'].split('|'):
                if not (ROOT/value).exists():
                    raise FileNotFoundError(value)


def fingerprint(file):
    data = file.read_bytes()
    if file.suffix in TEXT_SUFFIXES:
        data = data.replace(b'\r\n',b'\n')
    return sha256(data).hexdigest()


def verify_frozen():
    watched = ['results','figures','data','configs','output','model.py','coupled_model.py','gait_coupling.py',
               'docs/final/FINAL_PAPER_DRAFT.md']
    changed = subprocess.check_output(['git','diff','--name-only',BASE,'--',*watched],cwd=ROOT,text=True).splitlines()
    allowed = ('results/final_v3_rc2/','figures/final_v3_rc2/')
    violations = [p for p in changed if not p.startswith(allowed)]
    if violations:
        raise AssertionError(violations)
    print(f'PASS frozen outputs, paper draft and core model unchanged since {BASE}')


def manifest(verify):
    target = OUT/'SHA256SUMS.txt'
    if verify:
        for row in target.read_text(encoding='utf-8').splitlines():
            digest, path = row.split('  ',1)
            if fingerprint(ROOT/path)!=digest:
                raise AssertionError(f'check failed: {path}')
        print(f'PASS {len(target.read_text(encoding="utf-8").splitlines())} manifest entries')
    else:
        code = ['experiments/'+name+'.py' for name in ('final_v3','m03_solver','v3_audit','v3_control',
            'v3_finalist_risk','v3_m07','v3_trip','v3_rc2','v3_rc2_delivery','v3_rc2_figures')]
        names = ['FINAL_RESULTS','FINAL_THEORY','REFERENCES_VERIFIED','FINAL_RELEASE_REPORT','README_DELIVERY']
        paths = [*map(lambda name: DOCS/(name+'.md'),names),*(ROOT/name for name in code),
                 ROOT/'tests/test_final_v3_rc2.py',*OUT.rglob('*'),*FIGURES.rglob('*')]
        entries = [f'{fingerprint(path)}  {path.relative_to(ROOT).as_posix()}'
                   for path in sorted(paths) if path.is_file() and path!=target]
        target.write_text('\n'.join(entries)+'\n',encoding='utf-8',newline='\n')
        print(f'Wrote {len(entries)} manifest entries')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('replay','index','frozen','manifest','verify'))
    action = parser.parse_args().action
    {'replay':replay,'index':indexes,'frozen':verify_frozen,
     'manifest':lambda:manifest(False),'verify':lambda:manifest(True)}[action]()


if __name__=='__main__':
    main()
