"""Full-service scenario logistics with a separate evidence gate and rescue pool."""
from dataclasses import asdict, replace
from itertools import product
import json
from math import ceil, isfinite

import numpy as np

from src.deployment import Cost, Pool, Request, Service, Turnover, annual_cost, run_day
from experiments.reference_experiments import OUT, ROOT, report, table


def service_from_vector(assisted, unaided, *, identity, independent_admission, capacity, reserve,
                        additional_hours, additional_net_Wh, additional_benefit_Wh,
                        complete_service_evidence, risk):
    """Require evidence for every rental interval and a matched human-energy reference."""
    if not independent_admission or not complete_service_evidence or risk is None:
        raise ValueError('missing independent admission or complete service evidence')
    if (assisted.get('task_identity') != identity or unaided.get('task_identity') != identity
            or assisted.get('mode') not in ('C', 'D') or unaided.get('mode') != 'N'
            or any('arrival' not in result['event'].split('+') for result in (assisted, unaided))
            or abs(assisted['distance_m']-unaided['distance_m']) > 1e-7
            or abs(assisted['minutes']-unaided['minutes']) > 1e-7
            or abs(assisted['ascent_m']-unaided['ascent_m']) > 1e-7):
        raise ValueError('require the same completed task')
    peak = assisted['peak_Nm']
    if (peak is None or not isfinite(peak) or peak > 120.+1e-7
            or abs(assisted['energy_balance_Wh']) > 1e-7
            or abs(assisted['remaining_Wh']+assisted['used_Wh']-capacity) > 1e-7
            or additional_hours <= 0 or additional_net_Wh < 0
            or assisted['remaining_Wh']-additional_net_Wh < reserve*capacity):
        raise ValueError('trip violates full-charge, torque or reserve constraints')
    return Service(assisted['minutes']/60+additional_hours, assisted['used_Wh']+additional_net_Wh,
                   assisted['used_Wh']+additional_net_Wh,
                   unaided['human_Wh']-assisted['human_Wh']+additional_benefit_Wh, risk)


def run():
    settings = json.loads((ROOT/'configs/experiments.json').read_text())['deployment']
    visitor_cost = Cost(**settings['costs'])
    rescue_cost = replace(visitor_cost, labor_annual=20000., rental_price=0.)
    turn = Turnover(65., .9, .25, .1, .10)
    # Neutral numerical placeholders are used only by the shared scheduling
    # engine. Neither unknown physical benefit nor unknown risk is reported as zero.
    tourist_cases = [('low', 2.5, 45.), ('external_base', 3., 58.5), ('high', 3.5, 80.)]
    service_rows = [dict(scope=scope, role='T', duration_h=hours, charge_Wh=wh,
                         additional_scope='complete hypothetical rental', admissible=False)
                    for scope, hours, wh in tourist_cases]
    service_rows.append(dict(scope='external_base', role='R', duration_h=2., charge_Wh=25.,
                             additional_scope='complete hypothetical response', admissible=False))
    confirmation = OUT/'finalist_control_convergence.csv'
    decisions = OUT/'joint_vs_sequential.csv'
    if confirmation.exists() and decisions.exists():
        import csv
        with decisions.open(encoding='utf-8') as stream:
            key = next((r['joint_policy_id'] for r in csv.DictReader(stream) if
                        r['user']=='T' and r['route']=='S1' and r.get('joint_policy_id')), None)
        with confirmation.open(encoding='utf-8') as stream:
            records = list(csv.DictReader(stream))
        candidate = next((r for r in records if key and r.get('policy_id')==key
                          and 'arrival' in r['event'].split('+')
                          and float(r['soc'])==1. and float(r['step_min'])==1.), None)
        if candidate:
            additional_hours, additional_Wh = 2.08, 34.
            tourist_cases.append(('ascent_extension', float(candidate['minutes'])/60+additional_hours,
                                  float(candidate['used_Wh'])+additional_Wh))
            scope, duration, charge = tourist_cases[-1]
            service_rows.append(dict(scope=scope, role='T', duration_h=duration, charge_Wh=charge,
                ascent_case=candidate['candidate'], ascent_policy_id=key,
                ascent_draw=candidate['draw'], additional_hours=additional_hours,
                additional_Wh=additional_Wh, additional_scope='assumed descent, rest and handover; unknown safety and benefit',
                admissible=False))
    table('service_inputs', service_rows)
    fleets, costs, rescue = [], [], []
    day_types = settings['demand_days']
    for (scope, duration, energy), n, spares_fraction, charge_fraction, demand_factor in product(
            tourist_cases, (0, 50, 100, 150, 200, 300, 400), (0., .5), (.1, .2, .5), (.8, 1., 1.2)):
        if not n and (spares_fraction or charge_fraction != .1):
            continue
        pool = Pool(n, int(n*spares_fraction), ceil(n*charge_fraction))
        visitor = Service(duration, energy, energy, 0., 0.)
        days = []
        for _, demand in day_types:
            requests = round(demand*demand_factor)
            batches = [requests//8+(i < requests%8) for i in range(8)]
            profile = [Request(float(hour), visitor, int(batch)) for hour, batch in
                       zip(np.linspace(0, 6.5, 8), batches) if batch]
            days.append(run_day(pool, profile, turn, close_h=10., unavailable=round(.03*n)))
        totals = {k: sum(w*r[k] for (w, _), r in zip(day_types, days))
                  for k in ('requested', 'served', 'grid_Wh', 'discharged_Wh')}
        opening = all(d['dawn_ready'] for d in days)
        row = dict(scope=scope, demand_factor=demand_factor, devices=n, spare_packs=pool.spare_packs,
            chargers=pool.chargers, annual_requests=totals['requested'], annual_served=totals['served'],
            unmet_requests=totals['requested']-totals['served'], service_rate=totals['served']/totals['requested'],
            ordinary_service_rate=days[0]['served']/days[0]['requested'], peak_service_rate=days[-1]['served']/days[-1]['requested'],
            all_packs_ready_each_dawn=opening, packs_at_opening_if_ready=n-round(.03*n)+pool.spare_packs if opening else None,
            annual_grid_Wh=totals['grid_Wh'], annual_discharged_Wh=totals['discharged_Wh'],
            full_service_risk=None, human_energy_benefit_Wh=None, evidence_admissible=False)
        for price, extra_hardware_annual in product((60., 80., 100.), (0., 300., 600.)):
            cost = replace(visitor_cost, device_annual=visitor_cost.device_annual+extra_hardware_annual,
                           rental_price=price) if n else replace(visitor_cost, labor_annual=0.)
            annual = annual_cost(pool, totals, cost)
            variable = (cost.labor_trip+cost.transfer_trip+cost.electricity_kWh*energy/(1000*turn.charger_eta)
                        +cost.battery_wear_kWh*energy/1000)
            fixed = annual-variable*totals['served']
            finances = dict(price_CNY=price, extra_hardware_annual_CNY=extra_hardware_annual,
                annual_cost_CNY=annual, contribution_CNY=totals['served']*price-annual,
                break_even_price_CNY=annual/totals['served'] if totals['served'] else None,
                break_even_volume=ceil(max(0., fixed)/(price-variable)) if n and price>variable else None)
            costs.append(dict(**row, **finances))
            if price == 80. and extra_hardware_annual == 300.:
                fleets.append(dict(**row, **finances))
    rescue_service = Service(2., 25., 25., None, 0.)
    calls = [((1., 1), (6., 1)), ((1., 2), (1.25, 1)), ((1., 3), (1.1, 2))]
    for n, spares, chargers in product(range(1, 9), (0, 1), (1, 2)):
        pool = Pool(n, spares, chargers)
        results = [run_day(pool, tuple(Request(t, rescue_service, k) for t, k in call), turn,
                           unavailable=int(i==2), response_h=.25) for i, call in enumerate(calls)]
        year = sum(w for w, _ in day_types)
        shortage = sum(w for (w, _), r in zip(day_types, results) if r['shortage'])/year
        availability = (year*n-day_types[2][0])/(year*n)
        totals = {k: sum(w*r[k] for (w, _), r in zip(day_types, results))
                  for k in ('served', 'grid_Wh', 'discharged_Wh')}
        rescue.append(dict(devices=n, spare_packs=spares, chargers=chargers,
            annual_cost_CNY=annual_cost(pool, totals, rescue_cost), shortage_day_fraction=shortage,
            availability=availability, conditional_logistics_pass=shortage<=.05 and availability>=.95
            and all(r['dawn_ready'] for r in results), operational_approval=False))
    chosen = min((r for r in rescue if r['conditional_logistics_pass']),
                 key=lambda r: r['annual_cost_CNY'], default=None)
    for name, rows in [('fleet_candidates', fleets), ('conditional_fleet', fleets),
                       ('cost_sensitivity', costs), ('conditional_rescue', rescue)]:
        table(name, rows)
    status = dict(operational_device_candidates=0, decision='no unconditional procurement or dispatch',
                  conventional_rescue='retain existing conventional response',
                  conditional_rescue_minimum=chosen, cost_source='configs/experiments.json; assumptions',
                  unavailable_inputs=['continuous hardware envelope', 'descent safety', 'full-service benefit and risk',
                                      'observed demand and supplier quotations'], fleet_rows=len(fleets))
    report('deployment_status', status)
    return status
