"""Independent finalist risk run using the selected adaptive budget controller."""
import ast
from itertools import product
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.reference_experiments import read, report, table, trim, arrivals
from src.multijoint import Design
from experiments.risk_sampling import RANGES, SEED, summaries, evaluations
from src.dynamics import RouteModel, Trip
from src.biomechanics import GaitReference


def main():
    start = perf_counter()
    winner = read('data/reference/fixed_policy/joint_vs_sequential.csv')[0]
    result = next(r for r in read('data/reference/fixed_policy/candidates_selection.csv')
                  if r['candidate']==winner['joint_candidate'] and r['mean_human_Wh']==winner['joint_mean_human_Wh'])
    design = Design(result['layout'], float(result['battery_kg']), float(result['hardware_kg']),
                    float(result['ankle_peak_per_side_Nm']), result['waveform'],
                    float(result['cap_W_per_kg']), ast.literal_eval(result['phase_command']))
    strategy = result['strategy']
    if strategy != 'nominal' or result['lookahead'] != 'True':
        raise ValueError('this cached finalist audit requires the selected nominal objective and lookahead')
    reference = GaitReference()
    model = RouteModel(reference, winner['user'], winner['route'], design, independent=True)
    n = 1000
    rng = np.random.default_rng(SEED)
    shared = {k: rng.uniform(lo, hi, n) for k, (lo, hi) in RANGES.items()}
    gaussian = rng.normal(size=n)
    preferred = [[c.optimize('nominal', beta=float(beta))[1] for c in model.controllers] for beta in shared['beta']]
    trials, cells = [], []
    for rms, reserve, diagnostic in product((.03, .085, .15), (0., .15), (False, True)):
        conditions = dict(user=winner['user'], route=winner['route'], candidate=winner['joint_candidate'],
                          phase_rms=rms, reserve=reserve, diagnostic=diagnostic)
        rows = []
        for i in range(n):
            parameters = {k: float(col[i]) for k,col in shared.items()}
            load = parameters.pop('alpha_payload'), parameters.pop('alpha_device')
            phase = float((gaussian[i]*rms+.5)%1-.5)
            case = Trip(**parameters, load=load, phase=(phase,)*3, reserve=reserve)
            trip = model.run(case, strategy=strategy, lookahead=True, diagnostic=diagnostic,
                             preferred=preferred[i])
            risks = {f'{risk}_{field}': val for risk,pair in evaluations(trip).items()
                     for field,val in zip(('event','loss'),pair)}
            rows.append(dict(**conditions, draw=i, alpha_payload=load[0], alpha_device=load[1],
                             actual_error=phase, **parameters, **trim(trip), **risks))
        trials.extend(rows)
        cells.extend(dict(**conditions, n=n, arrivals=sum(map(arrivals, rows)),
                          positive_distance=int(sum(r['distance_m']>0 for r in rows)), **s) for s in summaries(rows, .005))
        print(conditions, flush=True)
    table('finalist_risk_trials', trials)
    table('finalist_risk_cells', cells)
    report('finalist_risk_run', dict(trials=len(trials), cells=len(cells)//3, seed=SEED,
                                  candidate=winner['joint_candidate'], wall_seconds=perf_counter()-start))


if __name__ == '__main__':
    from experiments.study import risk
    risk(4)
