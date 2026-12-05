"""Waveform, fixed-policy and multi-joint reference experiments."""
import argparse
from collections import Counter
import csv
from dataclasses import asdict, replace
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src import multijoint as legacy
from src.control import Envelope, basis, requirements
from src.dynamics import RouteModel, Trip
from src.biomechanics import GaitReference
from src.model import config

DEFAULT_OUTPUT = ROOT / '_reproduction/results'
OUT = Path(os.environ.get('MOUNTAIN_RESULTS_OUTPUT', DEFAULT_OUTPUT)).resolve()
BASE = 'ca350541d475bad4142a9d6878d0247fad0de1d7'
SPEC = 'aeda7555df20f635a2f3da32133b3aa5f4ea093a'
LOADS = (*legacy.CORNERS, (1., 1.))
REPRESENTATIVES = [(user, legacy.Design(layout, 1., 1.2, ankle, 'signed'))
                   for user, layout, ankle in product('TR', ('hip_ankle', 'hip_knee_ankle'), (30., 75., 90.))
                   if (user == 'T' and ankle == 30.) or (user == 'R' and ankle != 30.)]


def validate_output():
    results = ROOT/'results'
    if any(OUT == frozen or frozen in OUT.parents for frozen in (results, ROOT/'data')):
        raise ValueError('use a scratch output directory outside the frozen results and data trees')


def table(name, rows):
    validate_output()
    rows = list(rows)
    keys = list(dict.fromkeys(key for row in rows for key in row))
    dst = OUT / (name + '.csv')
    dst.parent.mkdir(parents=True, exist_ok=True)
    temporary = dst.with_suffix('.tmp')
    with temporary.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(dst)


def report(name, data):
    validate_output()
    dst = OUT / (name + '.json')
    temporary = dst.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    temporary.replace(dst)


def read(path):
    with (ROOT / path).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def design_fields(d):
    return dict(layout=d.layout, battery_kg=d.battery, hardware_kg=d.hardware,
                ankle_peak_per_side_Nm=d.ankle_cap, waveform=d.kind,
                cap_W_per_kg=d.cap_factor, worn_kg=d.device, phase_command=d.phases)


def trim(trip):
    return {key: value for key, value in trip.items() if key != 'trajectory'}


def arrivals(trip):
    return 'arrival' in trip['event'].split('+')


def baseline(reference):
    results = []
    expected = read('results/validation/multijoint/targeted_dynamic.csv')
    for row in expected:
        d = legacy.Design(row['layout'], float(row['battery_mass_kg']),
                          float(row['incremental_bilateral_hardware_kg']),
                          float(row['ankle_cap_per_side_Nm']), row['template'])
        run = legacy.simulate_vector(reference, row['user'], row['route'], d, row['mode'],
            alpha=float(row['alpha']), soc=float(row['initial_soc']), reserve=float(row['reserve']),
            actual_error=float(row['actual_error']), robust=row['robust'] == 'True', record=False)
        fields = ('distance', 'ascent', 'minutes', 'fatigue', 'remaining_Wh', 'human_Wh', 'peak_Nm')
        delta = {k+'_abs_delta': abs(run[k]-float(row[k])) if row[k] and run[k] is not None else None
                 for k in fields}
        passed = (run['event'] == row['event'] and all((run[k] is None) == (not row[k]) for k in fields)
                  and all(v is None or v < 1e-5 for v in delta.values()))
        results.append(dict(case=row['case'], expected_event=row['event'], actual_event=run['event'],
                            passed=passed, **delta))
    table('multijoint_regression', results)
    return dict(cases=len(results), passed=sum(r['passed'] for r in results))


def dense_audit(curves, segment, design, demands, amplitude, offsets, nodes):
    phase = np.arange(nodes) / nodes
    original = np.arange(curves.shape[-1]) / curves.shape[-1]
    zero = basis(curves, segment['terrain'], design)
    waves = np.array([[np.interp(phase-e, original, w, period=1) for w in zero] for e in offsets])
    omega = np.array([np.interp(phase, original, w, period=1) for w in curves[:, 1]])
    torque = waves * np.asarray(amplitude)[None, :, None]
    low, high = demands.min(axis=0), demands.max(axis=0)
    peaks = [np.max(abs(np.array([np.interp(phase, original, v, period=1) for v in d])-torque))
             for d in (low, high)]
    positive = 2*np.maximum(torque*omega, 0.).mean(axis=2)
    negative = 2*np.maximum(-torque*omega, 0.).mean(axis=2)
    return dict(residual_Nm=float(max(peaks)), common_positive_W=float(positive.sum(axis=1).max()),
                independent_positive_W=float(positive.max(axis=0).sum()),
                common_negative_W=float(negative.sum(axis=1).max()),
                independent_negative_W=float(negative.max(axis=0).sum()))


def waveform_screen(reference, quick):
    regression = baseline(reference)
    static, hardware, audit, dynamic = [], [], [], []
    users_designs = REPRESENTATIVES[:2] if quick else REPRESENTATIVES
    errors_by_scope = [('nominal', (0.,), False), ('common_05', (-.05, 0., .05), False),
                       ('independent_05', (-.05, 0., .05), True), ('independent_085', (-.085, 0., .085), True)]
    for (user, d), kind, route, (scope, errors, independent), margin, cap in product(
            users_designs, ('positive', 'signed', 'positive_work', 'demand_aligned'),
            ('S1',) if quick else config['routes'], errors_by_scope, (0., 5., 10.), (0., 5., 10., 20., np.inf)):
        d = replace(d, kind=kind)
        model = RouteModel(reference, user, route, d, nominal=scope == 'nominal', errors=errors,
                           independent=independent, margin=margin, envelope=Envelope(negative_budget_W=cap))
        fields = dict(user=user, route=route, **design_fields(d), scope=scope, margin_Nm=margin,
                      negative_budget_W=cap if np.isfinite(cap) else None)
        for j, control in enumerate(model.controllers):
            if control is None:
                static.append(dict(**fields, segment=j+1, status='unsupported_terrain'))
                continue
            status, amp = control.optimize('min_battery')
            static.append(dict(**fields, segment=j+1, status=status,
                               minimum_worst_battery_W=control.battery(amp, .625, 0., 5.) if amp is not None else None))
            if amp is None or kind != 'signed' or margin != 0 or np.isfinite(cap):
                continue
            for k, joint in enumerate(('hip', 'knee', 'ankle')):
                values = control.peak_requirements[:, k]*amp[k]
                hardware.append(dict(**fields, segment=j+1, joint=joint, amplitude_Nm=amp[k],
                    positive_peak_Nm=values[0], negative_peak_Nm=values[1], positive_peak_W=values[2],
                    negative_peak_W=values[3], rate_Nm_per_cycle=values[4], rate_Nm_s_at_1_Hz=values[4],
                    envelope_evidence='conditional_required'))
            offsets = np.linspace(min(errors), max(errors), max(1, round((max(errors)-min(errors))/.005)+1))
            for nodes in (100, 200, 400):
                audit.append(dict(**fields, segment=j+1, nodes=nodes, error_samples=len(offsets),
                    **dense_audit(model.curves[j], model.segments[j], d, control.demands, amp, offsets, nodes)))
    for (user, design), nominal, independent in product(users_designs, (False, True), (False, True)):
        if nominal and independent:
            continue
        model = RouteModel(reference, user, 'S1', design, nominal=nominal, independent=independent)
        phase_cases = [(e,)*3 for e in (-.085, -.05, 0., .05, .085)]
        if independent:
            phase_cases += [x for x in product((-.05, .05), repeat=3) if len(set(x)) > 1]
        for load, error, soc, reserve in product(LOADS, phase_cases, (.25, 1.), (0., .15)):
            trip = Trip(load=load, phase=error, soc=soc, reserve=reserve)
            result = model.run(trip)
            dynamic.append(dict(user=user, route='S1', **design_fields(design), nominal=nominal,
                independent=independent, alpha_payload=load[0], alpha_equipment=load[1], phase=error,
                soc=soc, reserve=reserve, **trim(result)))
    table('robust_waveform_screen', static)
    table('actuator_waveform_requirements', hardware)
    table('waveform_phase_audit', audit)
    table('waveform_corner_dynamics', dynamic)
    return dict(baseline=regression, static_rows=len(static), dynamic_rows=len(dynamic),
                dynamic_events=dict(Counter(row['event'] for row in dynamic)), dense_audits=len(audit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=('baseline', 'waveforms', 'screen', 'risk', 'operations', 'all'), default='all')
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--resume', action='store_true', help='reuse matching completed stage receipts')
    args = parser.parse_args()
    validate_output()
    if (OUT == DEFAULT_OUTPUT or DEFAULT_OUTPUT in OUT.parents) and args.stage!='baseline':
        parser.error('set MOUNTAIN_RESULTS_OUTPUT to a separate scratch directory for reference experiments')
    reference = GaitReference()
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    stages = {'baseline': lambda: baseline(reference), 'waveforms': lambda: waveform_screen(reference, args.quick)}
    if args.stage in ('screen', 'all'):
        from experiments import design_screening
        stages['screen'] = lambda: design_screening.run(reference, args.quick)
    if args.stage in ('risk', 'all'):
        from experiments import risk_sampling
        stages['risk'] = lambda: risk_sampling.run(reference, args.quick)
    if args.stage in ('operations', 'all'):
        from experiments import operations
        stages['operations'] = operations.run
    profile_hash = sha256((ROOT/'results/biomechanics/group_profiles.csv').read_bytes()).hexdigest()
    source_hash = sha256(b''.join(p.read_bytes() for p in
                 sorted([Path(__file__), *Path(__file__).parent.glob('*.py'), *(ROOT/'src').glob('*.py')]))).hexdigest()
    def run_stage(stage):
        path = OUT / (stage+'_run.json')
        if args.resume and path.exists():
            existing = json.loads(path.read_text(encoding='utf-8'))
            if (existing.get('source_hash'), existing['group_profile_sha256'], existing['quick']) == (
                    source_hash, profile_hash, args.quick):
                return existing['result']
        began = time.perf_counter()
        result = stages[stage]()
        report(stage+'_run', dict(base=BASE, spec=SPEC, source_hash=source_hash, quick=args.quick,
            group_profile_sha256=profile_hash, wall_seconds=time.perf_counter()-began, result=result,
            python=sys.version, numpy=np.__version__, scipy=scipy.__version__))
        return result
    result = ({stage: run_stage(stage) for stage in ('waveforms', 'screen', 'risk', 'operations')}
              if args.stage == 'all' else run_stage(args.stage))
    receipt = dict(base=BASE, spec=SPEC, python=sys.version, numpy=np.__version__,
                   scipy=scipy.__version__, quick=args.quick, wall_seconds=time.perf_counter()-start,
                   group_profile_sha256=profile_hash, source_hash=source_hash,
                   result=result)
    report(args.stage+'_run', receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
