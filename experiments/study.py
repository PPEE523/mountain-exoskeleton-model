"""Reproduce the manuscript experiments from the frozen reference inputs."""
import argparse
import ast
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import gzip
import io
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.reference_experiments import OUT, arrivals, design_fields, read, report, table, trim, validate_output
from src.multijoint import CORNERS, LIMIT, TOL, Design, gravity_power
from src.control import (PHASE_GRIDS, POWER_BUFFER_W, error_breakpoints, powers, raw_basis,
                                    sample_grid, sampled_waveforms)
from experiments.design_screening import as_input, ascent, bounds
from experiments.risk_sampling import RANGES, SEED, BLOCKED, wilson
from src.dynamics import RouteModel, Trip, activity
from src.biomechanics import GaitReference
from src.model import common, config

BASE = 'e1fe19d62feccb74780f986acbe72c717b425ab4'
FROZEN = ROOT/'data/reference/fixed_policy'
PHASE_CASES = ((0.,)*3, *product((-.05, .05), repeat=3))
METRICS = ('E', 'G', 'J_peak', 'J_time', 'J_phase_fraction', 'J_phase_minutes')
STRATEGY_ORDER = ('nominal', 'max_relief', 'weighted', 'projection', 'min_battery')


def ranking_key(row):
    return (row['mean_human_Wh'], row['worn_kg'], row['max_used_Wh'],
            len(row['layout'].split('_')), STRATEGY_ORDER.index(row['strategy']),
            not row['lookahead'], row['policy_id'])


def design_from(row):
    return Design(row['layout'], float(row['battery_kg']), float(row['hardware_kg']),
                  float(row['ankle_peak_per_side_Nm']), row['waveform'], float(row['cap_W_per_kg']),
                  ast.literal_eval(row['phase_command']))


def policy_key(user, route, design, strategy, lookahead):
    spec = dict(user=user, route=route, design=asdict(design), mode='D', objective=strategy,
                reserve_lookahead=lookahead, reference_policy='P0', joint_limit_Nm=LIMIT,
                independent_phase_domain=[-.05,.05], phase_grids=PHASE_GRIDS,
                numerical_power_buffer_W=POWER_BUFFER_W, version='V3.0-rc2')
    identity = json.dumps(spec, sort_keys=True, separators=(',', ':'))
    return sha256(identity.encode()).hexdigest(), identity


def matches(a, b):
    return (arrivals(a) and arrivals(b) and a['task_identity']==b['task_identity']
            and abs(a['minutes']-b['minutes'])<1e-7 and abs(a['distance_m']-b['distance_m'])<1e-7)


def preferred_commands(model, strategy, ticket):
    if strategy not in ('nominal', 'max_relief'):
        return None
    return [None if control is None else control.optimize(
        strategy, beta=ticket.beta, eta=ticket.eta, braking=ticket.braking, idle=ticket.idle)[1]
        for control in model.controllers]


def selection_worker(task):
    candidate, user, route, d, policies = task
    model = RouteModel(GaitReference(), user, route, d, independent=True, dense=True)
    scenarios = [Trip(load=load, phase=phase, soc=soc)
                 for soc, load, phase in product((.25, 1.), CORNERS, PHASE_CASES)]
    rows, runs, definitions = [], [], []
    for strategy, lookahead in policies:
        key, identity = policy_key(user, route, d, strategy, lookahead)
        header = dict(candidate=candidate, policy_id=key, user=user, route=route, strategy=strategy,
                      lookahead=lookahead, **design_fields(d))
        definitions.append(dict(**header, canonical_definition=identity))
        preferred = preferred_commands(model, strategy, Trip())
        cases = [model.run(t, strategy=strategy, lookahead=lookahead, preferred=preferred) for t in scenarios]
        if any(c['executed_positive_cap_excess_W']>TOL or abs(c['energy_balance_Wh'])>TOL for c in cases):
            raise AssertionError(f'Executed cap or energy balance failed for {key}')
        for index, (t, case) in enumerate(zip(scenarios, cases, strict=True)):
            runs.append(dict(**header, draw=index, **as_input(t), **trim(case)))
        rows.append(dict(**header, arrivals=sum(map(arrivals,cases)), scenario_count=len(cases),
                         mean_human_Wh=float(np.mean([c['human_Wh'] for c in cases])) if all(map(arrivals,cases)) else None,
                         max_used_Wh=max(c['used_Wh'] for c in cases),
                         minimum_safe_ascent_m=min(c['ascent_m'] for c in cases)))
    return rows, runs, definitions


def select(workers):
    old = read(FROZEN/'candidates_selection.csv')
    groups = defaultdict(list)
    for row in old:
        groups[(int(row['candidate']), row['user'], row['route'], design_from(row))].append(
            (row['strategy'], row['lookahead']=='True'))
    tasks = [(*key, policies) for key, policies in groups.items()]
    rows, trials, definitions = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for full in pool.map(selection_worker, tasks):
            for output, member in zip((rows,trials,definitions),full,strict=True):
                output.extend(member)
            print('selection hardware', full[0][0]['candidate'], flush=True)
    compare, pareto = [], []
    for baseline in read(FROZEN/'joint_vs_sequential.csv'):
        user, route = baseline['user'], baseline['route']
        route_rows = [r for r in rows if (r['user'],r['route'])==(user,route)]
        feasible = [r for r in route_rows if r['mean_human_Wh'] is not None]
        best = min(feasible, key=ranking_key, default=None)
        reference = min((r for r in feasible if r['layout']=='hip_ankle' and r['hardware_kg']==1.2
                         and r['ankle_peak_per_side_Nm']==30. and r['strategy']=='projection'
                         and not r['lookahead']), key=ranking_key, default=None)
        hier = None if reference is None else min(
            (r for r in feasible if r['battery_kg']==reference['battery_kg']), key=ranking_key)
        row = dict(user=user, route=route, frozen_screened=int(baseline['screened']),
                   frozen_static_pass=int(baseline['static_pass']), reevaluated_policies=len(route_rows),
                   complete_policies=len(feasible), reference_policy_id=reference['policy_id'] if reference else None,
                   selection_scope='shared_rc1_shortlist_all_4_load_corners_9_phase_cases_2_soc_reserve_0.15',
                   tie_break='energy, worn mass, battery draw, fewer installed joints, declared strategy order, lookahead, ID')
        for tag, r in [('joint',best),('hierarchical',hier)]:
            row.update({tag+'_policy_id':r['policy_id'] if r else None,
                        tag+'_candidate':r['candidate'] if r else None,
                        tag+'_mean_human_Wh':r['mean_human_Wh'] if r else None})
        compare.append(row)
        for r in feasible:
            a = np.array(ranking_key(r)[:3])
            if not any(np.all((b := np.array(ranking_key(other)[:3]))<=a) and np.any(b<a) for other in feasible):
                pareto.append(r)
    for name, data in [('policy_registry',definitions),('candidates_selection',rows),('energy_budget_audit',trials),
                       ('joint_vs_sequential',compare),('final_pareto',pareto)]:
        table(name,data)


def winner(directory=OUT):
    row = next((r for r in read(directory/'joint_vs_sequential.csv') if r['joint_policy_id']), None)
    if row is None:
        return None
    matches = [r for r in read(directory/'policy_registry.csv') if r['policy_id']==row['joint_policy_id']]
    if len(matches)!=1:
        raise ValueError('policy identity is missing or ambiguous')
    policy = matches[0]
    d = design_from(policy)
    strategy, lookahead = policy['strategy'], policy['lookahead']=='True'
    canonical = policy_key(policy['user'],policy['route'],d,strategy,lookahead)
    if canonical != (policy['policy_id'],policy['canonical_definition']):
        raise AssertionError('policy identity does not encode its recorded controls')
    return policy, d, strategy, lookahead


def phase_audit(model, ticket, result, policy_id, trial_id, cache):
    for index, interval in enumerate(result['trajectory'],1):
        if interval['resting'] or not interval['interval_minutes']:
            continue
        j = interval['segment']-1
        c, curves = model.controllers[j],model.curves[j]
        amp = np.array([interval['command_'+joint+'_Nm'] for joint in ('hip','knee','ankle')])
        for nodes in PHASE_GRIDS:
            if (j,nodes) not in cache:
                wave = raw_basis(curves,model.segments[j]['terrain'],model.design)
                errors = error_breakpoints(nodes,model.design.phases,-.05,.05,wave.shape[-1])
                waves = sampled_waveforms(wave,model.design.phases,errors,nodes)
                low, high = sample_grid(c.demands, nodes).min(axis=0), sample_grid(c.demands,nodes).max(axis=0)
                p,n = powers(waves,sample_grid(curves[:,1],nodes))
                cache[j,nodes] = waves,low,high,p,n,len(errors)
            waves,low,high,p,n,errors = cache[j,nodes]
            residual = max(np.max(abs(low-waves*amp[None,:,None])),np.max(abs(high-waves*amp[None,:,None])))
            watts = p/ticket.eta+ticket.braking*n
            common_positive, independent_positive = (p@amp).max(), p.max(axis=0)@amp
            common_battery, independent_battery = (watts@amp).max()+ticket.idle, watts.max(axis=0)@amp+ticket.idle
            cap = c.problem.pcap
            allowance = interval['battery_allowance_W']
            if max(independent_positive-cap, residual-LIMIT) > TOL or (
                    allowance is not None and independent_battery-allowance>TOL):
                raise AssertionError((trial_id,index,nodes,independent_positive,residual,independent_battery,allowance))
            yield dict(policy_id=policy_id, trial=trial_id, step=index, segment=j+1, phase_nodes=nodes,
                       error_breakpoints=errors, step_minutes=ticket.step_minutes, initial_soc=ticket.soc,
                       reserve=ticket.reserve, eta=ticket.eta, braking=ticket.braking, idle_W=ticket.idle,
                       interval_minutes=interval['interval_minutes'], residual_Nm=residual, margin_Nm=LIMIT-residual,
                       common_positive_W=common_positive, independent_positive_W=independent_positive,
                       common_negative_W=(n@amp).max(), independent_negative_W=n.max(axis=0)@amp,
                       common_battery_W=common_battery, independent_battery_W=independent_battery,
                       battery_allowance_W=allowance, cap_W=cap, allowance_excess_W=(
                           max(0.,independent_battery-allowance) if allowance is not None else None),
                       realized_positive_W=interval['realized_positive_W'],
                       realized_battery_W=interval['battery_W'], remaining_Wh=interval['remaining_Wh'],
                       command_hip_Nm=amp[0],command_knee_Nm=amp[1],command_ankle_Nm=amp[2])


def confirm():
    selection = winner()
    if selection is None:
        report('finalist_status',dict(status='no_admissible_policy_in_rc1_shortlist'))
        return
    p,d,strategy,lookahead = selection
    model = RouteModel(GaitReference(),p['user'],p['route'],d,independent=True,dense=True)
    prefix = {k:p[k] for k in ('candidate','policy_id','user','route')}
    rng = np.random.default_rng(20261205)
    trials = [(f'independent-{i}',Trip(soc=float(rng.uniform(.25,1.)),load=tuple(rng.uniform(.5,1.5,2)),
               phase=tuple(rng.uniform(-.05,.05,3))), 'independent') for i in range(32)]
    trials += [(f'corner-{i}',Trip(soc=soc,load=load,phase=phase,reserve=reserve), 'corner')
               for i,(soc,load,phase,reserve) in enumerate(product((.25,1.),CORNERS,PHASE_CASES,(0.,.15)))]
    trials += [(f'convergence-{step:g}-{soc:g}',Trip(step_minutes=step,soc=soc),'convergence')
               for step,soc in product((1.,.5,.25),(.25,1.))]
    trials += [(f'electrical-{i}',Trip(eta=eta,braking=b,idle=idle,soc=.25),'electrical')
               for i,(eta,b,idle) in enumerate(product((.55,.625,.70),(0.,.1,.3),(5.,7.,10.)))]
    buckets = defaultdict(list)
    audit, trajectories, cache = [], [], {}
    for case,t,scope in trials:
        a = model.run(t, strategy=strategy, lookahead=lookahead, record=True,
                      preferred=preferred_commands(model,strategy,t))
        n = model.run(t,'N',synthetic_controls=True)
        passive = model.run(t,'P',synthetic_controls=True)
        audit.extend(dict(scope=scope, **row) for row in phase_audit(model,t,a,p['policy_id'],case,cache))
        def difference(other, key):
            return other[key]-a[key] if matches(a,other) else None
        buckets[scope].append(dict(**prefix,draw=case,strategy=strategy,lookahead=lookahead,
            eta=t.eta,braking=t.braking,idle_W=t.idle,step_min=t.step_minutes, **as_input(t),**trim(a),
            N_event=n['event'],P_event_diagnostic=passive['event'],
            N_minus_active_Wh=difference(n,'human_Wh'),N_minus_active_net_Wh=difference(n,'human_net_Wh'),
            P_minus_active_Wh_diagnostic=difference(passive,'human_Wh'),
            P_minus_active_net_Wh_diagnostic=difference(passive,'human_net_Wh')))
        if scope in ('independent','convergence'):
            trajectories.extend(dict(**prefix,case=case,scope=scope,**row) for row in a['trajectory'])
    for scope, name in [('independent','candidates_confirmation'),('corner','finalist_corner_confirmation'),
                        ('electrical','waveform_electrical_sensitivity'),('convergence','finalist_control_convergence')]:
        table(name,buckets[scope])
    table('finalist_dense_phase',audit)
    table('finalist_trajectories',trajectories)
    report('finalist_status',dict(status='conditional_confirmation', **prefix,
        independent_arrivals=sum(map(arrivals,buckets['independent'])), corner_arrivals=sum(map(arrivals,buckets['corner'])),
        audited_rows=len(audit), executed_commands=len(audit)//len(PHASE_GRIDS),
        max_independent_positive_W=float(max(r['independent_positive_W'] for r in audit)),
        max_residual_Nm=float(max(r['residual_Nm'] for r in audit)),
        maximum_allowance_excess_W=float(max((r['allowance_excess_W'] or 0.) for r in audit))))


def evidence(result, threshold=.005):
    """Separate observed-prefix measurements from identified terminal losses."""
    event = result['event']
    blocked = event in BLOCKED
    tokens = set(event.split('+'))
    depletion = 'depletion' in tokens and not tokens & {'arrival','fatigue'}
    observed = result['known_exposure_minutes']
    phase_minutes = result['overload_phase_minutes']
    integral = result['overload_excess_Nm_min']
    violated = result['overload_minutes'] > 0.
    peak = result['peak_Nm']
    gait_denom = result['gait_nominal_Wh']
    prefix_peak = max(0.,peak/LIMIT-1.) if violated and peak is not None else 0.
    prefix_time = integral/(LIMIT*observed) if observed else None
    prefix_phase = phase_minutes/observed if observed else None
    prefix_gait = result['gait_loss_Wh']/gait_denom if gait_denom and observed else None
    if violated and (not observed or peak is None):
        raise ValueError('executed overload is missing its measured prefix')
    return dict(
        safety_refusal=blocked and event!='solver_unknown' and event!='unsupported_terrain',
        observation_status=('unknown_after_measured_prefix' if blocked and observed else
                            'unknown_no_execution' if blocked else 'observed_policy_endpoint'),
        E_event=True if depletion else None if blocked else False,
        E_loss=result['dead_load_severity'] if depletion else None if blocked else 0.,
        G_event=None if blocked or prefix_gait is None else prefix_gait>threshold,
        G_loss=None if blocked or prefix_gait is None else prefix_gait if prefix_gait>threshold else 0.,
        J_event=True if violated else None if blocked else False,
        J_peak_loss=None if blocked else prefix_peak,
        J_time_loss=None if blocked else prefix_time if violated else 0.,
        J_phase_fraction_loss=None if blocked else prefix_phase if violated else 0.,
        J_phase_minutes_loss=None if blocked else phase_minutes,
        J_executed=violated, exposed_minutes=observed, phase_exposure_minutes=phase_minutes,
        prefix_peak_excess=prefix_peak if observed else None, prefix_time_average_excess=prefix_time,
        prefix_exposed_phase_fraction=prefix_phase, prefix_gait_fraction=prefix_gait)


def risk_rows(rows, factor=1.):
    scored = [evidence(row,.005*factor) for row in rows]
    count = len(scored)
    for metric in METRICS:
        risk_class = metric[0]
        flags = [r[risk_class+'_event'] for r in scored]
        losses = [r[metric+'_loss'] for r in scored]
        k, u = flags.count(True), flags.count(None)
        known = [x for x in losses if x is not None]
        event_losses = [x for flag,x in zip(flags,losses,strict=True) if flag and x is not None]
        lo,hi = wilson(k,count-u)
        yield dict(risk=risk_class, severity=metric, n=count, event_count=k, unknown_count=u,
                   severity_unknown_count=count-len(known), identified_probability=k/count if not u else None,
                   identification_low=k/count, identification_high=(k+u)/count,
                   known_only_wilson_low=lo, known_only_wilson_high=hi,
                   expected_loss=float(np.mean(known)) if len(known)==count else None,
                   known_only_mean_loss=float(np.mean(known)) if known else None,
                   mean_known_event_severity=float(np.mean(event_losses)) if event_losses else None,
                   identified_prefix_phase_minutes_mean=float(np.mean([r['phase_exposure_minutes'] for r in scored])),
                   safety_refusals=sum(r['safety_refusal'] for r in scored),
                   executed_overload_count=sum(r['J_executed'] for r in scored),
                   severity_unit='min' if metric=='J_phase_minutes' else 'dimensionless')


def stat_tables(grouped, *, paired=False):
    cells, ranks, sensitivity, comparisons = [], [], [], []
    for key, rows in grouped.items():
        header = dict(zip(key[0],key[1],strict=True))
        exposure = dict(arrivals=sum(map(arrivals,rows)),
                        executed_trials=sum(r['known_exposure_minutes']>0 for r in rows),
                        stop_counts=json.dumps(Counter(r['event'] for r in rows),sort_keys=True))
        vals = [evidence(r) for r in rows]
        for factor in (.5,1.,2.):
            records = list(risk_rows(rows,factor))
            indexed = {r['severity']:r['expected_loss'] for r in records}
            for j in ('J_peak','J_time','J_phase_fraction'):
                scores = [indexed[m] for m in ('E','G',j)]
                maximum = max(scores) if all(s is not None for s in scores) else None
                top = ''.join(risk for risk,score in zip('EGJ',scores,strict=True)
                              if maximum is not None and maximum>0 and abs(score-maximum)<1e-12)
                ranks.append(dict(**header, tolerance_factor=factor, J_definition=j,
                    dominant_risk=top or None, status='identified' if maximum is not None else 'unidentified',
                    **{k+'_normalized':v/(.01*factor) if v is not None else None
                       for k,v in zip('EGJ',scores,strict=True)}))
            if factor==1.:
                cells.extend(dict(**header,**exposure,**r,
                    normalized_loss=(r['expected_loss']/.01 if r['expected_loss'] is not None
                                     and r['severity_unit']=='dimensionless' else None)) for r in records)
        for name in (*RANGES,'actual_error'):
            if name not in rows[0]:
                continue
            for severity in ('E','G','J_peak','J_time','J_phase_fraction'):
                observed = [(a[name],b[severity+'_loss']) for a,b in zip(rows,vals,strict=True)
                            if b[severity+'_loss'] is not None]
                rho = None
                if len(observed)>2 and len({v[0] for v in observed})>1 and len({v[1] for v in observed})>1:
                    rho = float(spearmanr(*zip(*observed)).statistic)
                sensitivity.append(dict(**header,parameter=name,severity=severity,n_known=len(observed),spearman=rho))
    if paired:
        rng = np.random.default_rng(20261202)
        dim = next(iter(grouped))[0]
        by_scenario = defaultdict(dict)
        for (_, key),rows in grouped.items():
            by_scenario[key[:-1]][key[-1]] = {a['draw']:evidence(a) for a in rows}
        for key, policies in by_scenario.items():
            robust, nominal = (policies[p] for p in ('robust_min_battery','nominal_min_battery'))
            if robust.keys()!=nominal.keys():
                raise ValueError('unpaired reference draws')
            for metric in METRICS:
                loss = metric+'_loss'
                delta = np.array([robust[i][loss]-nominal[i][loss] for i in robust
                                  if robust[i][loss] is not None and nominal[i][loss] is not None])
                ci = (None,None)
                if len(delta):
                    samples = delta[rng.integers(0,len(delta),(500,len(delta)))].mean(axis=1)
                    ci = tuple(map(float,np.quantile(samples,[.025,.975])))
                comparisons.append(dict(**dict(zip(dim[:-1],key,strict=True)),severity=metric,
                    n_paired=len(delta),n_target=len(robust),mean=float(delta.mean()) if len(delta) else None,
                    bootstrap_low=ci[0],bootstrap_high=ci[1]))
    return cells,ranks,sensitivity,comparisons


def write_gzip(name, rows):
    rows = list(rows)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/(name+'.csv.gz')).open('wb') as binary:
        with gzip.GzipFile(fileobj=binary,filename='',mode='wb',mtime=0) as zipped:
            with io.TextIOWrapper(zipped,encoding='utf-8',newline='') as stream:
                writer = csv.DictWriter(stream,fields,lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)


def reference_risk():
    dimensions = ('user','route','phase_rms','reserve','diagnostic','policy')
    grouped = defaultdict(list)
    numeric = (*RANGES,'actual_error','peak_Nm','known_exposure_minutes','overload_minutes',
               'overload_phase_minutes','overload_excess_Nm_min','gait_loss_Wh','gait_nominal_Wh','dead_load_severity')
    for file in sorted(FROZEN.glob('risk_trials_part*.csv.gz')):
        with gzip.open(file,'rt',encoding='utf-8',newline='') as stream:
            for raw in csv.DictReader(stream):
                row = {k:raw[k] for k in (*dimensions,'event','draw')}
                row.update({k:float(raw[k]) if raw[k] else None for k in numeric})
                grouped[dimensions,tuple(row[k] for k in dimensions)].append(row)
    cells,ranks,sensitivity,paired = stat_tables(grouped,paired=True)
    for name, data in [('risk_cells',cells),('risk_priority',ranks),('sensitivity',sensitivity),
                       ('paired_differences',paired)]:
        table(name,data)
    write_gzip('risk_trials_unified',({**{k:r[k] for k in (*dimensions,'event','draw')},**evidence(r)}
                                    for rows in grouped.values() for r in rows))
    report('reference_risk_run',dict(derived_trials=sum(map(len,grouped.values())),policy_cells=len(grouped),
                                    evidence='unchanged rc1 reference policies at 1 m/s; raw records recomputed'))


_RISK_CACHE = {}


def risk_worker(task):
    p,d,strategy,lookahead,rms,reserve,diagnostic = task
    if p['policy_id'] not in _RISK_CACHE:
        _RISK_CACHE[p['policy_id']] = RouteModel(GaitReference(),p['user'],p['route'],d,independent=True,dense=True),{}
    model, plans = _RISK_CACHE[p['policy_id']]
    n = 1000
    rng = np.random.default_rng(SEED)
    sampled = zip(*(rng.uniform(lo,hi,n) for lo,hi in RANGES.values()),rng.normal(size=n),strict=True)
    fields = dict(user=p['user'],route=p['route'],candidate=p['candidate'],policy_id=p['policy_id'],
                  phase_rms=rms,reserve=reserve,diagnostic=diagnostic)
    rows = []
    for i, sample in enumerate(sampled):
        x = dict(zip(RANGES,map(float,sample[:-1]),strict=True))
        load = x['alpha_payload'],x['alpha_device']
        error = float((sample[-1]*rms+.5)%1-.5)
        parameters = {k:v for k,v in x.items() if k not in ('alpha_payload','alpha_device')}
        t = Trip(**parameters,load=load,phase=(error,)*3,reserve=reserve)
        if i not in plans:
            plans[i] = preferred_commands(model,strategy,t)
        r = trim(model.run(t,strategy=strategy,lookahead=lookahead,diagnostic=diagnostic,preferred=plans[i]))
        if not diagnostic and (r['executed_positive_cap_excess_W']>TOL or abs(r['energy_balance_Wh'])>TOL):
            raise AssertionError('gated finalist executed outside its modeled power cap')
        rows.append(dict(**fields,draw=i,actual_error=error,**x,**r))
    return (tuple(fields),tuple(fields.values())),rows


def risk(workers):
    selected = winner()
    if selected is None:
        report('finalist_risk_run',dict(status='no_admissible_policy'))
        return
    groups = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for key,rows in pool.map(risk_worker,[(*selected,*c) for c in product((.03,.085,.15),(0.,.15),(False,True))]):
            groups[key] = rows
            print('finalist risk',key[1][-3:],flush=True)
    cells,ranks,sensitivity,_ = stat_tables(groups)
    write_gzip('finalist_risk_trials',({**r,**evidence(r)} for cases in groups.values() for r in cases))
    table('finalist_risk_cells',cells)
    table('finalist_risk_priority',ranks)
    table('finalist_sensitivity',sensitivity)
    report('finalist_risk_run',dict(status='rerun',trials=sum(map(len,groups.values())),seed=SEED,
        policy_id=selected[0]['policy_id'],candidate=selected[0]['candidate'],phase_draws='common wrapped Gaussian',
        independently_varied_joint_errors='see finalist_corner_confirmation.csv'))


def science():
    from experiments.operations import run as deploy
    reference = GaitReference()
    bounds(reference)
    ascent(reference)
    selected = winner()
    context = selected[1] if selected else Design(battery=1., hardware=1.2)
    metabolic = []
    for user, grade, speed, payload, (height, stair) in product('TR',(0.,5.,10.,15.,20.,25.),
            (.8,1.,1.4),(0.,2.,18.,30.),((0.,0.),(.12,.1),(.15,.1),(.18,.2))):
        body = config['users'][user]['body_mass_kg']
        resting = body*common['resting_metabolic_rate_W_kg']
        worn = payload+context.device
        naked_W = resting+1.015*activity(body,payload,grade,speed,height,stair)
        passive_W = resting+1.015*activity(body,worn,grade,speed,height,stair)
        available = max(0.,min(context.cap_factor*body,gravity_power(body,worn,grade,speed)))
        ideal = max(resting,passive_W-2*available)
        metabolic.append(dict(user=user,slope_deg=grade,speed_m_s=speed,payload_kg=payload,
            stair_height_m=height,stair_cost=stair,fatigue=.1,worn_kg=context.device,
            unaided_gross_W=naked_W,passive_gross_W=passive_W,ideal_assisted_gross_W=ideal,
            unaided_gross_Wh_per_km=naked_W/(3.6*speed),passive_gross_Wh_per_km=passive_W/(3.6*speed),
            ideal_assisted_gross_Wh_per_km=ideal/(3.6*speed),ideal_cap_W=available,
            ideal_break_even_power_W=(passive_W-naked_W)/2,
            ideal_saving_upper_W=naked_W-ideal,scope='synthetic factorial; fixed fatigue; upper bound'))
    table('metabolic_scenarios',metabolic)
    if selected is not None:
        p,d,strategy,lookahead = selected
        model = RouteModel(reference,p['user'],p['route'],d,independent=True,dense=True)
        rows = []
        for speed,stair,load,mode in product((.8,1.,1.4),(0.,.1,.2),CORNERS,'NPCD'):
            ticket = Trip(speed=speed,stair_cost=stair,load=load)
            run = model.run(ticket,mode,strategy=strategy,lookahead=lookahead,synthetic_controls=mode in 'NP')
            rows.append(dict(policy_id=p['policy_id'],speed_m_s=speed,stair_cost_coefficient=stair,
                             alpha_payload=load[0],alpha_equipment=load[1],**trim(run)))
        table('stair_pace_sensitivity',rows)
    deploy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('select','confirm','risk','reference_risk','science','all'))
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be at least 1')
    validate_output()
    OUT.mkdir(parents=True, exist_ok=True)
    choices = dict(select=lambda:select(args.workers),confirm=confirm,
                   risk=lambda:risk(args.workers),reference_risk=reference_risk,science=science)
    for stage in choices if args.stage=='all' else (args.stage,):
        choices[stage]()


if __name__ == '__main__':
    main()
