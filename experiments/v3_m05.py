"""Route energy bounds, held-command comparisons, and finite co-design search."""
from itertools import product
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from experiments.final_v3 import arrivals, design_fields, table, trim, REPRESENTATIVES
from experiments.m03_solver import Design
from experiments.v3_control import Envelope
from experiments.v3_trip import RouteModel, Trip
from model import config


def matched(a, b):
    if arrivals(a) and arrivals(b) and abs(a['minutes']-b['minutes']) < 1e-7:
        return b['human_Wh']-a['human_Wh']
    return None


def bounds(reference):
    rows = []
    for user, route, mass, hardware, cap, beta in product('TR', config['routes'],
            (1., 2.5, 4.), (0., 1.2, 2.4, 3.6), (.4, .6, .8), (1.5, 2., 2.5)):
        design = Design(battery=mass, hardware=hardware, cap_factor=cap)
        model = RouteModel(reference, user, route, design)
        trip = Trip(beta=beta, reserve=0., step_minutes=30.)
        unaided = model.run(trip, 'N', synthetic_controls=True)
        active = model.run(trip, optimistic=True)
        delta = matched(active, unaided)
        rows.append(dict(user=user, route=route, **design_fields(design), beta=beta,
                         unaided_event=unaided['event'], optimistic_event=active['event'],
                         optimistic_human_Wh=active['human_Wh'] if arrivals(active) else None,
                         unaided_human_Wh=unaided['human_Wh'] if arrivals(unaided) else None,
                         optimistic_saving_upper_Wh=delta,
                         no_net_saving_proven=delta is not None and delta < -1e-8))
    table('optimistic_benefit_bound', rows)
    roots = []
    for user, route in product('TR', config['routes']):
        trip = Trip(reserve=0., step_minutes=30.)
        base = RouteModel(reference, user, route, Design()).run(trip, 'N', synthetic_controls=True)
        for dimension, lower, upper in [('hardware_kg', 0., 8.), ('cap_W_per_kg', 0., 1.5)]:
            def difference(value):
                design = (Design(battery=1., hardware=value, cap_factor=.4) if dimension == 'hardware_kg'
                          else Design(battery=1., hardware=1.2, cap_factor=value))
                result = RouteModel(reference, user, route, design).run(trip, optimistic=True)
                return matched(result, base)
            lo, hi = difference(lower), difference(upper)
            root = brentq(difference, lower, upper) if lo is not None and hi is not None and lo*hi < 0 else None
            roots.append(dict(user=user, route=route, variable=dimension, lower=lower, upper=upper,
                              saving_at_lower_Wh=lo, saving_at_upper_Wh=hi, necessary_break_even=root))
    table('break_even_requirements', roots)
    return rows


def ascent(reference):
    rows, traces = [], []
    for user, route, mode, (speed, bout, pause), soc, repeats in product('TR', config['routes'], 'NPCD',
            ((.8, 30., 5.), (1., 30., 5.), (1.1, 45., 3.), (1.4, 30., 5.)), (.25, 1.), (1, 5)):
        design = next(d for u, d in REPRESENTATIVES if u == user)
        trip = Trip(speed=speed, walk=bout, pause=pause, soc=soc, repeats=repeats, deadline=240.)
        model = RouteModel(reference, user, route, design)
        for diagnostic in (False, True):
            scenario = replace(trip, reserve=0. if diagnostic else .15)
            identity = len(rows)
            record = speed == 1. and soc == 1. and repeats == 5
            result = model.run(scenario, mode, diagnostic=diagnostic, record=record,
                               synthetic_controls=diagnostic and mode in 'NP', relax_joint=diagnostic)
            if diagnostic and mode in 'CD':
                # Historical aggregate-power diagnostic has no phase-coverage gate.
                from model import simulate
                if speed == 1. and bout == 30. and pause == 5.:
                    old = simulate(user, route, mode, mass=design.battery, start_charge=soc, repeats=repeats)
                    rows.append(dict(case=f'legacy-{identity}', user=user, route=route, mode=mode,
                        speed_m_s=speed, walk_min=bout, rest_min=pause, soc=soc, repeats=repeats,
                        scope='historical_average_power_original_frame', **old))
            rows.append(dict(case=f'vector-{identity}', user=user, route=route, **design_fields(design),
                speed_m_s=speed, walk_min=bout, rest_min=pause, soc=soc, repeats=repeats,
                scope='phase_model_diagnostic' if diagnostic else 'sampled_operational', **trim(result)))
            traces.extend(dict(case=f'vector-{identity}', **r) for r in result['trajectory'])
    table('sustainable_ascent', rows)
    table('sustainable_trajectories', traces)
    return rows


def co_design(reference, quick):
    phases = ((0.,)*3,) if quick else ((-.025,)*3, (0.,)*3, (.025,)*3)
    batteries = np.arange(1., 4.1, .5)
    designs = [Design(layout, m, 0., 0., template, .4, p) for layout, m, template, p in
               product(('hip', 'hip_knee'), batteries, ('positive', 'signed'), phases)]
    designs += [Design(layout, m, h, a, template, .4, p) for layout, m, h, a, template, p in
                product(('hip_ankle', 'hip_knee_ankle'), batteries, (1.2, 2.4, 3.6),
                        (30., 54., 75., 90.), ('signed', 'positive_work'), phases)]
    screening, selected, confirmation, comparisons, pareto, energy = [], [], [], [], [], []
    for user, route in product('TR', config['routes']):
        pool = []
        for d in designs:
            model = RouteModel(reference, user, route, d, independent=True)
            options = [None if c is None else c.optimize('min_battery')[1] for c in model.controllers]
            reasons = ['unknown' if c is None else 'pass' if a is not None else 'infeasible'
                       for c, a in zip(model.controllers, options)]
            status = 'infeasible' if 'infeasible' in reasons else 'unknown' if 'unknown' in reasons else 'sampled_pass'
            energy_min = None if status != 'sampled_pass' else sum(
                c.battery(a, .625, 0., 5.) * seg['length_m']/3600
                for c, a, seg in zip(model.controllers, options, model.segments))
            row = dict(candidate=len(screening), user=user, route=route, **design_fields(d),
                       status=status, walking_budget_Wh=energy_min,
                       segments_pass=reasons.count('pass'), segments_unknown=reasons.count('unknown'))
            screening.append(row)
            if energy_min is not None:
                pool.append((energy_min, d.device, d.ankle_cap, row['candidate'], d))
        # A finite static screen is followed by declared proxy selection within each
        # battery and layout. Both design procedures share the resulting shortlist.
        shortlist = {}
        for item in sorted(pool, key=lambda x: x[:4]):
            _, _, _, case, d = item
            shortlist.setdefault((d.battery, d.layout), (case, d))
        evaluated = []
        scenarios = [Trip(soc=soc, phase=phase, load=load) for soc, phase, load in
                     product((.25, 1.), ((-.05,)*3, (0.,)*3, (.05,)*3), ((.5, 1.5), (1.5, 1.5)))]
        for case, d in shortlist.values():
            model = RouteModel(reference, user, route, d, independent=True)
            for strategy, lookahead in product(('projection', 'min_battery', 'nominal', 'max_relief', 'weighted'), (False, True)):
                runs = [model.run(ticket, strategy=strategy, lookahead=lookahead) for ticket in scenarios]
                summary = dict(candidate=case, user=user, route=route, **design_fields(d),
                    strategy=strategy, lookahead=lookahead, arrivals=sum(map(arrivals, runs)), scenario_count=len(runs),
                    mean_human_Wh=float(np.mean([r['human_Wh'] for r in runs])) if all(map(arrivals, runs)) else None,
                    max_used_Wh=max(r['used_Wh'] for r in runs), minimum_safe_ascent_m=min(r['ascent_m'] for r in runs))
                selected.append(summary)
                for draw, (ticket, result) in enumerate(zip(scenarios, runs)):
                    energy.append(dict(candidate=case, user=user, route=route, strategy=strategy,
                                       lookahead=lookahead, draw=draw, **as_input(ticket), **trim(result)))
                if summary['mean_human_Wh'] is not None:
                    evaluated.append((summary, d))
        key = lambda entry: (entry[0]['mean_human_Wh'], entry[1].device, entry[0]['max_used_Wh'], entry[0]['candidate'])
        feasible_ref = [e for e in evaluated if e[1].layout == 'hip_ankle' and e[1].hardware == 1.2
                        and e[1].ankle_cap == 30. and e[0]['strategy'] == 'projection' and not e[0]['lookahead']]
        reference_entry = min(feasible_ref, key=key, default=None)
        joint = min(evaluated, key=key, default=None)
        hierarchical = None if reference_entry is None else min(
            (e for e in evaluated if e[1].battery == reference_entry[1].battery), key=key)
        comparisons.append(dict(user=user, route=route, screened=len(designs), static_pass=len(pool),
             shortlisted=len(shortlist), dynamic_full_task=len(evaluated),
             joint_candidate=joint[0]['candidate'] if joint else None,
             joint_mean_human_Wh=joint[0]['mean_human_Wh'] if joint else None,
             hierarchical_candidate=hierarchical[0]['candidate'] if hierarchical else None,
             hierarchical_mean_human_Wh=hierarchical[0]['mean_human_Wh'] if hierarchical else None,
             original_reference_status='no_sampled_feasible_reference' if not any(e[1].layout=='hip' for e in evaluated) else 'feasible',
             conditional_reference_status='full_task_reference' if reference_entry else 'no_feasible_reference_battery'))
        for entry, d in evaluated:
            metrics = [entry['mean_human_Wh'], d.device, entry['max_used_Wh']]
            if not any(all(a <= b for a, b in zip(key(other)[:3], metrics)) and
                       any(a < b for a, b in zip(key(other)[:3], metrics)) for other in evaluated):
                pareto.append(entry)
        if joint:
            spec, d = joint
            rng = np.random.default_rng(20261205)
            model = RouteModel(reference, user, route, d, independent=True)
            for draw in range(32):
                ticket = Trip(soc=float(rng.uniform(.25, 1.)), load=tuple(rng.uniform(.5, 1.5, 2)),
                              phase=tuple(rng.uniform(-.05, .05, 3)))
                result = model.run(ticket, strategy=spec['strategy'], lookahead=spec['lookahead'])
                unaided = model.run(ticket, 'N', synthetic_controls=True)
                passive = model.run(ticket, 'P', synthetic_controls=True)
                confirmation.append(dict(candidate=spec['candidate'], user=user, route=route, draw=draw,
                    **as_input(ticket), **trim(result), N_minus_active_Wh=matched(result, unaided),
                    P_minus_active_Wh_diagnostic=matched(result, passive)))
    for name, rows in [('candidates_screened', screening), ('candidates_selection', selected),
                       ('candidates_confirmation', confirmation), ('joint_vs_sequential', comparisons),
                       ('final_pareto', pareto), ('energy_budget_audit', energy)]:
        table(name, rows)
    return dict(screened=len(screening), policies=len(selected), confirmation=len(confirmation), pareto=len(pareto))


def as_input(ticket):
    return dict(soc=ticket.soc, reserve=ticket.reserve, alpha_payload=ticket.load[0],
                alpha_equipment=ticket.load[1], actual_phase=ticket.phase)


def run(reference, quick):
    bound = bounds(reference)
    dynamic = ascent(reference)
    designs = co_design(reference, quick)
    return dict(optimistic_bound_rows=len(bound), sustainable_ascent_rows=len(dynamic), **designs)
