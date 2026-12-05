"""Audit finalist convergence and reference evidence without changing frozen tables."""
from dataclasses import replace
import csv
from itertools import product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.reference_experiments import OUT, dense_audit, read, table, trim
from src.multijoint import Design
from experiments.reference_speed import PeriodicReference
from src.dynamics import RouteModel, Trip
from src.biomechanics import GaitReference


def main():
    reference = GaitReference()
    p1 = PeriodicReference(reference)
    chosen = read('data/reference/fixed_policy/joint_vs_sequential.csv')[0]
    policies = [r for r in read('data/reference/fixed_policy/candidates_selection.csv')
                if r['candidate']==chosen['joint_candidate'] and r['mean_human_Wh']==chosen['joint_mean_human_Wh']]
    nominee = policies[0]
    design = Design(nominee['layout'], float(nominee['battery_kg']), float(nominee['hardware_kg']),
                    float(nominee['ankle_peak_per_side_Nm']), nominee['waveform'])
    model = RouteModel(reference, 'T', 'S1', design, independent=True)
    convergence, phase, electrical, stairs = [], [], [], []
    for step in (1., .5, .25):
        for soc in (.25, 1.):
            case = Trip(step_minutes=step, soc=soc)
            result = model.run(case, strategy=nominee['strategy'], lookahead=True, record=True)
            convergence.append(dict(candidate=nominee['candidate'], step_min=step, initial_soc=soc, **trim(result)))
            visited = set()
            for row in result['trajectory']:
                if row['resting'] or row['segment'] in visited:
                    continue
                j = row['segment']-1
                visited.add(j+1)
                command = [row['command_'+joint+'_Nm'] for joint in ('hip','knee','ankle')]
                for nodes in (100, 200, 400):
                    audited = dense_audit(model.curves[j], model.segments[j], design,
                                          model.controllers[j].demands, command,
                                          [i*.005 for i in range(-10, 11)], nodes)
                    phase.append(dict(candidate=nominee['candidate'], step_min=step, initial_soc=soc,
                                      segment=j+1, phase_nodes=nodes, **audited))
    for eta, braking, extra_idle in product((.55, .625, .70), (0., .1, .3), (0., 2., 5.)):
        case = Trip(eta=eta, braking=braking, idle=5+extra_idle, soc=.25)
        electrical.append(dict(eta=eta, braking=braking, extra_idle_W=extra_idle,
            **trim(model.run(case, strategy=nominee['strategy'], lookahead=True))))
    for stair, mode, speed in product((0., .1, .2), 'NPCD', (.8, 1., 1.4)):
        ticket = Trip(stair_cost=stair, speed=speed)
        result = model.run(ticket, mode, diagnostic=mode in 'NP', synthetic_controls=mode in 'NP')
        stairs.append(dict(stair_cost_coefficient=stair, speed_m_s=speed, **trim(result)))
    historical = read('results/validation/joint_feasibility/subject_peaks.csv')
    subjects = [dict(**r, evidence_scope='historical empirical unassisted peaks') for r in historical
                if r['activity']=='rampascent' and r['condition']=='5.2' and r['joint']=='ankle']
    parameters = [('body_mass', '65/75', 'kg', 'problem statement'), ('payload', '2/18', 'kg', 'problem statement'),
                  ('frame_mass', '4.5', 'kg', 'problem statement'), ('energy_density', '180', 'Wh/kg', 'problem statement'),
                  ('torque_limit', '120', 'N m per side', 'problem statement'), ('eta', '.55–.70', 'ratio', 'problem statement'),
                  ('braking_cost', '0/.1/.3', 'electrical/mechanical W', 'exploratory'),
                  ('cap', '.4/.6/.8', 'W/kg bilateral', 'model basis and hypothetical upgrades'),
                  ('alpha_L and alpha_e', '.5–1.5', 'ratio', 'assumed independent uncertainty'),
                  ('beta', '1.5–2.5', 'W/W', 'scenario range'), ('idle', '5/7/10', 'W', 'engineering scenario'),
                  ('initial SOC', '.05–1', 'ratio', 'Monte Carlo scenario'), ('fatigue recovery', '.02–.1', '1/min', 'scenario'),
                  ('beta fatigue exponential', '1.5', 'ratio', 'model assumption'), ('reserve', '0/.15', 'ratio', 'dispatch scenario'),
                  ('phase RMS', '.03/.085/.15', 'cycles', 'wrapped normal scenario'),
                  ('fatigue accumulation', '.004–.012', '1/min', 'scenario around problem baseline .008'),
                  ('stair cost', '0/.1/.2', 'ratio', 'exploratory'), ('charger', '65', 'W', 'operating assumption')]
    table('parameter_registry', [dict(parameter=k, value=v, unit=u, source=s) for k,v,u,s in parameters])
    coverage = []
    for candidate in ('T', 'R'):
        for route in ('S1', 'S2', 'S3'):
            for tag, ref in [('P0', reference), ('P1', p1)]:
                qualified = RouteModel(ref, candidate, route, design, independent=True)
                statuses = ['unsupported' if c is None else c.optimize('min_battery')[0]
                            for c in qualified.controllers]
                coverage.extend(dict(user=candidate, route=route, reference_policy=tag,
                                     segment=i+1, status=status) for i,status in enumerate(statuses))
    table('final_reference_coverage', coverage)
    for name, rows in [('finalist_control_convergence', convergence), ('finalist_dense_phase', phase),
                       ('waveform_electrical_sensitivity', electrical), ('stair_pace_sensitivity', stairs),
                       ('individual_curve_sensitivity', subjects)]:
        table(name, rows)


if __name__ == '__main__':
    from experiments.study import confirm
    confirm()
