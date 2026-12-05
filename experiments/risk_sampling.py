"""Paired scenario trials with Wilson intervals and missing-exposure bounds."""
from collections import Counter
from itertools import product
from math import sqrt

import numpy as np
from scipy.stats import spearmanr

from experiments.reference_experiments import REPRESENTATIVES, arrivals, table, trim
from src.dynamics import RouteModel, Trip
from src.model import config

SEED = 20261201
POLICIES = ('robust_min_battery', 'nominal_min_battery')
BLOCKED = {'unsupported_terrain', 'solver_unknown', 'template_or_peak', 'shared_power',
           'exposure_stress_rejected', 'budget_reference_unavailable', 'conservative_budget'}
RANGES = dict(soc=(.05, 1.), initial_fatigue=(0., .3), alpha_payload=(.5, 1.5),
              alpha_device=(.5, 1.5), eta=(.55, .7), beta=(1.5, 2.5), reference=(4., 7.),
              fatigue_rate=(.004, .012), recovery=(.02, .1))


def wilson(k, n):
    if not n:
        return None, None
    z = 1.95996398454
    center = (k + z*z/2)/(n + z*z)
    half = z*sqrt(k*(n-k)/n + z*z/4)/(n + z*z)
    return max(0., center-half), min(1., center+half)


def evaluations(result, threshold=.005):
    unknown = result['event'] in BLOCKED
    hits = set(result['event'].split('+'))
    depletion = 'depletion' in hits and not hits & {'arrival', 'fatigue'}
    gait = result['gait_loss_Wh']/result['gait_nominal_Wh'] if result['gait_nominal_Wh'] else 0.
    violation = bool(result['overload_minutes'] > 0.)
    duration = result['known_exposure_minutes']
    severity = result['overload_excess_Nm_min'] / (120*duration) if duration else 0.
    return dict(E=(True, result['dead_load_severity']) if depletion else (None, None) if unknown else (False, 0.),
                G=(None, None) if unknown else (bool(gait > threshold), gait if gait > threshold else 0.),
                J=(True, None if unknown else severity) if violation else (None, None) if unknown else (False, 0.))


def summaries(rows, threshold):
    outcomes = [evaluations(r, threshold) for r in rows]
    n = len(rows)
    for risk in 'EGJ':
        pairs = [entry[risk] for entry in outcomes]
        k = sum(event is True for event, _ in pairs)
        u = sum(event is None for event, _ in pairs)
        losses = [severity for _, severity in pairs if severity is not None]
        low, high = wilson(k, n-u)
        yield dict(risk=risk, event_count=k, unknown_count=u, known_trials=n-u,
                   identified_probability=k/n if not u else None, identification_low=k/n,
                   identification_high=(k+u)/n, known_only_wilson_low=low,
                   known_only_wilson_high=high, expected_loss=float(np.mean(losses)) if len(losses)==n else None,
                   mean_known_event_severity=(float(np.mean([s for e, s in pairs if e and s is not None]))
                                              if any(e and s is not None for e, s in pairs) else None))


def run(reference, quick):
    count = 40 if quick else 1000
    generator = np.random.default_rng(SEED)
    shared = {key: generator.uniform(low, high, count) for key, (low, high) in RANGES.items()}
    gaussian = generator.normal(size=count)
    bootstrap = np.random.default_rng(SEED+1)
    trials, cells, paired, sensitivity, rankings = [], [], [], [], []
    for user, route in product('TR', config['routes']):
        d = next(d for label, d in REPRESENTATIVES if label == user)
        models = {policy: RouteModel(reference, user, route, d, nominal=policy.startswith('nominal'),
                                    independent=policy.startswith('robust')) for policy in POLICIES}
        commands = {policy: [None if control is None else control.optimize('min_battery')
                            for control in model.controllers] for policy, model in models.items()}
        for rms, reserve, diagnostic in product((.03, .085, .15), (0., .15), (False, True)):
            condition = dict(user=user, route=route, phase_rms=rms, reserve=reserve, diagnostic=diagnostic)
            by_policy = {}
            for policy in POLICIES:
                fields = dict(**condition, policy=policy, target_n=1000, attempted_n=count)
                plan = commands[policy]
                scope = ('complete_sampled_plan' if all(p is not None and p[1] is not None for p in plan)
                         else 'predeclared_reference_safe_prefix_only')
                rows = []
                for draw in range(count):
                    inputs = {key: float(column[draw]) for key, column in shared.items()}
                    values = inputs.copy()
                    load = values.pop('alpha_payload'), values.pop('alpha_device')
                    error = float((gaussian[draw]*rms+.5)%1-.5)
                    trip = Trip(**values, load=load, phase=(error,)*3, reserve=reserve, step_minutes=30.)
                    result = trim(models[policy].run(trip, diagnostic=diagnostic, fixed=plan))
                    risks = {f'{risk}_{field}': value for risk, pair in evaluations(result).items()
                             for field, value in zip(('event', 'loss'), pair)}
                    row = dict(**condition, policy=policy, draw=draw, actual_error=error,
                               **inputs, **result, **risks)
                    rows.append(row)
                    trials.append(row)
                by_policy[policy] = rows
                events = Counter(r['event'] for r in rows)
                facts = dict(**fields, policy_scope=scope, arrivals=sum(map(arrivals, rows)),
                             executed_trials=sum(r['known_exposure_minutes']>0 for r in rows),
                             mean_executed_distance_m=float(np.mean([r['distance_m'] for r in rows])),
                             stop_counts=json_counts(events))
                for factor in (.5, 1., 2.):
                    risk_rows = list(summaries(rows, .005*factor))
                    scores = {x['risk']: x['expected_loss']/(.01*factor) for x in risk_rows
                              if x['expected_loss'] is not None}
                    rankings.append(dict(**facts, tolerance_factor=factor,
                        top=max(scores, key=scores.get) if len(scores)==3 and max(scores.values())>0 else None,
                        ranking_status='identified' if len(scores)==3 else 'unidentified'))
                    if factor == 1.:
                        cells.extend(dict(**facts, **x, normalized_loss=scores.get(x['risk'])) for x in risk_rows)
                for key in (*shared, 'actual_error'):
                    for outcome in ('distance_m', 'E_event', 'G_event', 'J_event'):
                        valid = [(r[key], r[outcome]) for r in rows if r[outcome] is not None]
                        score = None
                        if len(valid)>2 and len({r[1] for r in valid})>1:
                            score = float(spearmanr(*zip(*valid)).statistic)
                        sensitivity.append(dict(**fields, parameter=key, outcome=outcome,
                                                n_known=len(valid), spearman=score))
            first, second = (by_policy[name] for name in POLICIES)
            for outcome in ('distance_m', 'E_loss', 'G_loss', 'J_loss'):
                differences = np.array([a[outcome]-b[outcome] for a, b in zip(first, second, strict=True)
                               if a[outcome] is not None and b[outcome] is not None])
                if len(differences):
                    draws = differences[bootstrap.integers(0, len(differences), (500, len(differences)))].mean(axis=1)
                    low, high = map(float, np.quantile(draws, [.025, .975]))
                else:
                    low = high = None
                paired.append(dict(**condition, comparison='robust_minus_nominal', outcome=outcome,
                    n_paired=len(differences), n_target=count, mean=float(differences.mean()) if len(differences) else None,
                    bootstrap_low=low, bootstrap_high=high))
            print(f'Risk {user} {route} RMS {rms:g} reserve {reserve:g} diagnostic {diagnostic}', flush=True)
    for name, rows in [('risk_trials', trials), ('risk_cells', cells), ('paired_differences', paired),
                      ('sensitivity', sensitivity), ('risk_priority', rankings)]:
        table(name, rows)
    return dict(seed=SEED, policy_cell_count=len(cells)//3, trials=len(trials),
                positive_distance_trials=int(sum(r['distance_m']>0 for r in trials)),
                per_policy=int(len(trials)/len(POLICIES)), target_per_cell=1000)


def json_counts(counts):
    import json
    return json.dumps(dict(counts), sort_keys=True)
