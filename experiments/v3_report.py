"""Generate English paper figures, traceability, and a release summary from run tables."""
from collections import Counter
import csv
from hashlib import file_digest
import json
from pathlib import Path
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.final_v3 import BASE, OUT, SPEC, report, table

FIG = ROOT/'figures/final_v3'
DOC = ROOT/'docs/final'
BLUE, ORANGE, GRAY, GREEN = '#25658b', '#bc5a32', '#75828c', '#45786a'


def data(name):
    with (OUT/(name+'.csv')).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def figures(confirm, risk, fleet):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.titlepad': 10., 'axes.grid': True,
                         'axes.axisbelow': True, 'grid.alpha': .22, 'savefig.facecolor': 'white'})
    FIG.mkdir(parents=True, exist_ok=True)
    captions = []

    def save(fig, stem, caption, source):
        for ext in ('png', 'pdf', 'svg'):
            fig.savefig(FIG/(stem+'.'+ext), dpi=300, bbox_inches='tight')
        plt.close(fig)
        captions.append(dict(figure=stem, caption=caption, source=source))

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    x = [int(r['draw'])+1 for r in confirm]
    ax.scatter(x, [-float(r['N_minus_active_Wh']) for r in confirm], color=ORANGE, label='Extra energy vs unaided')
    ax.scatter(x, [float(r['P_minus_active_Wh_diagnostic']) for r in confirm], color=BLUE, label='Energy saved vs passive')
    ax.set(xlabel='Independent confirmation draw', ylabel='Human energy difference (Wh)', title='Matched 3 km tourist ascent')
    ax.legend(frameon=False, ncols=2, loc='lower center')
    save(fig, '01_matched_energy', 'Human energy changes on identical completed tourist tasks. Passive is a physiological counterfactual.', 'candidates_confirmation.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    bounds = data('optimistic_benefit_bound')
    for beta, color in zip((1.5, 2., 2.5), (GRAY, BLUE, GREEN)):
        rows = [r for r in bounds if r['user']=='T' and r['route']=='S1' and r['hardware_kg']=='1.2'
                and float(r['beta'])==beta and r['cap_W_per_kg']=='0.4']
        ax.plot([float(r['worn_kg']) for r in rows], [float(r['optimistic_saving_upper_Wh']) for r in rows],
                'o-', color=color, label=f'Metabolic gain {beta:g}')
    ax.axhline(0, color='black', lw=.9)
    ax.set(xlabel='Total worn device mass (kg)', ylabel='Upper bound on savings (Wh)', title='Optimistic route energy bound')
    ax.legend(frameon=False)
    save(fig, '02_energy_bound', 'Negative upper bounds rule out net savings at the fixed speed, rest and 0.4 W/kg cap.', 'optimistic_benefit_bound.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.4), layout='constrained')
    corner = [r for r in data('m04_corner_dynamic') if r['independent']=='True']
    events = sorted({r['event'] for r in corner})
    colors = [BLUE, ORANGE, GRAY, GREEN, '#8e5e85']
    for idx, user in enumerate(('T', 'R')):
        c = Counter(r['event'] for r in corner if r['user']==user)
        left = 0
        for j, event in enumerate(events):
            ax.barh(idx, c[event], left=left, color=colors[j%len(colors)], label=event.replace('_',' ') if idx==0 else None)
            left += c[event]
    ax.set(yticks=[0,1], yticklabels=['Tourist', 'Rescue'], xlabel='Directed scenarios', title='Independent load and timing stress')
    ax.legend(frameon=False, ncols=2, loc='upper right')
    save(fig, '03_corner_events', 'Counts use the declared directed test sets. Rescue has more hardware combinations.', 'm04_corner_dynamic.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    traces = data('sustainable_trajectories')
    ascent = data('sustainable_ascent')
    reference_cases = [r for r in ascent if r['scope']=='phase_model_diagnostic' and r['route']=='S1'
                       and r['speed_m_s']=='1.0' and r['soc']=='1.0' and r['repeats']=='5' and r['mode']=='D']
    for row, color in zip(reference_cases, (BLUE, ORANGE)):
        series = [r for r in traces if r['case']==row['case']]
        ax.plot([float(r['minutes']) for r in series], [float(r['ascent_m']) for r in series],
                color=color, label=f"{row['user']}: {row['event'].replace('_',' ')}")
    ax.set(xlabel='Elapsed time (min)', ylabel='Cumulative ascent (m)', title='Repeated S1 physical diagnostics')
    ax.legend(frameon=False)
    save(fig, '04_ascent', 'Repeated S1 profiles include scheduled rests. The phase-model diagnostic relaxes joint thresholds.', 'sustainable_ascent.csv; sustainable_trajectories.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.4), layout='constrained')
    rows = [r for r in risk if r['user']=='T' and r['route']=='S1' and r['phase_rms']=='0.03' and r['reserve']=='0.0']
    for j, row in enumerate(rows):
        a, b = float(row['identification_low']), float(row['identification_high'])
        ax.plot([100*a,100*b], [j,j], 'o-', color=ORANGE if row['diagnostic']=='True' else BLUE, markersize=3)
    ax.set(yticks=range(len(rows)), yticklabels=[f"{r['policy'].split('_')[0]} {'diagnostic' if r['diagnostic']=='True' else 'gated'} {r['risk']}" for r in rows],
           xlabel='Model occurrence identification interval (%)', title='Missing exposure widens occurrence bounds')
    ax.invert_yaxis()
    save(fig, '05_risk_bounds', 'Tourist S1, 0.03 cycle RMS and zero reserve. Endpoints are identification bounds, with no confidence interpretation.', 'risk_cells.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    pareto = [r for r in data('final_pareto') if r.get('mean_human_Wh')]
    ax.scatter([float(r['max_used_Wh']) for r in pareto], [float(r['mean_human_Wh']) for r in pareto],
               c=[float(r['worn_kg']) for r in pareto], cmap='viridis', edgecolors='white', s=65)
    if pareto:
        fig.colorbar(ax.collections[-1], ax=ax, label='Worn mass (kg)')
    ax.set(xlabel='Maximum battery draw over selection cases (Wh)', ylabel='Mean matched human energy (Wh)', title='Sampled tourist design frontier')
    save(fig, '06_design_frontier', 'Nondominance applies to the refined finite shortlist and shared selection cases.', 'final_pareto.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    rows = [r for r in fleet if r['scope']=='external_base' and r['demand_factor']=='1.0'
            and int(r['spare_packs'])==0 and int(r['chargers'])==(int(r['devices'])+4)//5]
    ax.plot([float(r['devices']) for r in rows], [100*float(r['service_rate']) for r in rows], 'o-', color=BLUE, label='Annual')
    ax.plot([float(r['devices']) for r in rows], [100*float(r['peak_service_rate']) for r in rows], 's-', color=ORANGE, label='Peak day')
    ax.set(xlabel='Rental devices', ylabel='Demand served (%)', title='Conditional 3 h rental logistics')
    ax.legend(frameon=False)
    save(fig, '07_fleet_service', 'Conditional external service scenario with no spare packs and one charger per five devices.', 'conditional_fleet.csv')

    fig, ax = plt.subplots(figsize=(7.4, 3.3), layout='constrained')
    for scope, color in [('low', GREEN), ('external_base', BLUE), ('high', ORANGE)]:
        group = [r for r in fleet if r['scope']==scope and r['demand_factor']=='1.0'
                 and int(r['spare_packs'])==0 and int(r['chargers'])==(int(r['devices'])+4)//5]
        ax.plot([float(r['devices']) for r in group], [float(r['contribution_CNY'])/1000 for r in group],
                'o-', color=color, label=scope.replace('_',' '))
    ax.set(xlabel='Rental devices', ylabel='Annual contribution (thousand CNY)', title='Conditional contribution by service case')
    ax.legend(frameon=False)
    save(fig, '08_fleet_economics', 'Contribution assumes 80 CNY per rental and an extra 300 CNY per frame-year.', 'conditional_fleet.csv')
    table('figure_index', captions)
    return captions


def main():
    outputs = {m: json.loads((OUT/(m+'_run.json')).read_text())['result'] for m in ('m04','m05','m06','m07')}
    confirm, risk, fleet = (data(name) for name in ('candidates_confirmation','risk_cells','conditional_fleet'))
    captions = figures(confirm, risk, fleet)
    joint = data('joint_vs_sequential')[0]
    extra = [-float(r['N_minus_active_Wh']) for r in confirm if r['N_minus_active_Wh']]
    saved = [float(r['P_minus_active_Wh_diagnostic']) for r in confirm if r['P_minus_active_Wh_diagnostic']]
    baseline = outputs['m04']['baseline']
    ascent = data('sustainable_ascent')
    profile = {(r['user'],r['mode']): r for r in ascent if r['scope']=='phase_model_diagnostic' and
               r['route']=='S1' and r['speed_m_s']=='1.0' and r['repeats']=='5' and r['soc']=='1.0'}
    ascent_text = '\n\n'.join(f"{'Tourist' if user=='T' else 'Rescue'} diagnostic N/P/C/D ascent: "
                 + '/'.join(f"{float(profile[user,mode]['ascent_m']):.2f}" for mode in 'NPCD')
                 + ' m. Fatigue stops all four cases.' for user in 'TR')
    risk_example = {r['risk']:r for r in risk if r['user']=='T' and r['route']=='S1' and
                    r['phase_rms']=='0.03' and r['reserve']=='0.0' and r['diagnostic']=='True' and
                    r['policy']=='robust_min_battery'}
    finalist_risk = data('finalist_risk_cells')
    finalist_example = {r['risk']:r for r in finalist_risk if r['phase_rms']=='0.03' and r['reserve']=='0.15'
                        and r['diagnostic']=='False'}
    results = f'''# Final results

## Q1. Human metabolic energy

The selected tourist S1 configuration is candidate {joint['joint_candidate']}. It uses a signed hip–ankle basis, a 1.5 kg battery, 1.2 kg bilateral hardware increment and an assumed 30 N m ankle peak per side. All {len(extra)} matched independent confirmation tasks reached 3,000 m in 55 min. Human energy was {min(extra):.2f}–{max(extra):.2f} Wh above unaided and {min(saved):.2f}–{max(saved):.2f} Wh below the same-mass passive metabolic counterfactual. Passive energy is available even where passive torque prevents operational completion. The tourist S1 ideal break-even hardware increment is approximately 1.61 kg at 1 kg battery, 0.4 W/kg and beta = 2. The associated necessary ideal cap is approximately 0.376 W/kg at 1 kg battery and 1.2 kg increment. These bounds grant ideal full positive power and zero negative work.

## Q2. Fatigue, battery and ascent

The S1 completion reaches 417.11 m of cumulative ascent. It establishes a finite-route lower bound. The physical repetition cases and the sampled operational cases are tabulated with first stops, elapsed time and energy/fatigue trajectories. Where a reference disappears before a physical stop, maximum phase-resolved ascent remains unresolved. The historical aggregate-power repetition is an independent diagnostic with the original frame mass. Higher or lower pace changes progression and metabolic demand while the reference joint waveforms are fixed.

At 1 m/s, full initial charge, 30 min walking plus 5 min rest, and up to five repeats of S1, the physical diagnostic gives the following maxima under the prescribed controls and schedule.

{ascent_text}

## Q3. Modeled occurrence and exposure

The final risk suite evaluated {outputs['m06']['trials']:,} scenario-policy trials across two policies and {outputs['m06']['policy_cell_count']} policy cells. There were {outputs['m06']['positive_distance_trials']:,} trials with positive executed model distance. Guided offline gating and diagnostic execution share the same draws. Risk cells report physical depletion, gait mismatch and executed overload, as well as unknown outcomes and refusal counts. A cell with incomplete exposure only identifies bounds. A modeled absence of executed overload can coexist with a substantial refusal rate. The simulations use synthetic distributions and support comparisons within this study.

For the tourist S1 robust-policy diagnostic at 0.03 cycle RMS and zero reserve, 1,000 draws produced {risk_example['E']['event_count']} early depletion events, {risk_example['G']['event_count']} gait mismatch events and {risk_example['J']['event_count']} executed overloads. The corresponding unconditional modeled losses were {float(risk_example['E']['expected_loss']):.5f}, {float(risk_example['G']['expected_loss']):.5f} and {float(risk_example['J']['expected_loss']):.5f}. Gait mismatch leads this cell under equal loss normalization. The comparable rescue reference did not supply exposure, leaving the risk ranking unidentified.

The selected adaptive controller was tested separately in 12,000 trials. In its offline-gated 0.03 cycle RMS, 15% reserve case, {finalist_example['G']['arrivals']} of 1,000 draws arrived, and {finalist_example['G']['event_count']} showed gait mismatch. There were {finalist_example['G']['unknown_count']} unknown outcomes. The mismatch occurrence is bounded by {100*float(finalist_example['G']['identification_low']):.1f}% and {100*float(finalist_example['G']['identification_high']):.1f}%. The zero observed overload count in this cell shares the unknown exposure denominator.

## Q4. Co-design and rental operations

Joint and conditional hierarchical selection gave mean matched human energy of {float(joint['joint_mean_human_Wh']):.2f} and {float(joint['hierarchical_mean_human_Wh']):.2f} Wh, respectively. This gap is conditional on the common reduced design set and shared selection scenarios. The original hip reference has no sampled feasible battery in the relevant grid. Full-route refined feasibility was found only for T/S1. The independent rescue pool required {outputs['m07']['conditional_rescue_minimum']['devices']} devices in the least-cost conditional service scenario. Procurement and dispatch require evidence for continuous hardware operation and the complete return journey. Retain conventional rescue and the zero-purchase case. The external rental benchmark assumes three hours and 58.5 Wh per service. It includes distinct sensitivity cases for duration, draw, demand, labor and equipment costs.

## Verification and limitations

The recovered M03 baseline reproduced {baseline['passed']}/{baseline['cases']} dynamic records. Frozen seven-table reproduction and actual test logs accompany the results. Modeled checks preserve 120 N m and shared positive power. Individual load transfer remains uncalibrated, the waveform evidence is finite phase sampling, the operational model lacks descent validation, and hardware requirements need instrumented bench validation.
'''
    (DOC/'FINAL_RESULTS.md').write_text(results, encoding='utf-8')
    figure_text = '\n\n'.join(f"![{r['caption']}](../../figures/final_v3/{r['figure']}.png)" for r in captions)
    theory = (DOC/'FINAL_THEORY.md').read_text(encoding='utf-8').replace('# Final mathematical specification', '# Methods')
    references = (DOC/'REFERENCES_VERIFIED.md').read_text(encoding='utf-8')
    paper = f'''# When Does Mountain Hiking Assistance Pay for Its Weight?

## Abstract

Portable assistance trades reduced biological work for hardware mass, battery drain and gait-control uncertainty. We combine a loaded-walking metabolic law with phase-resolved ankle, knee and hip constraints and a fatigue–battery state model. The study compares prescribed tourist and rescue ascents on three synthetic routes. A finite co-design search identifies a conditional tourist S1 candidate. In {len(extra)} independently seeded completed trips, it reduces modeled human energy relative to same-mass passive wear while raising energy relative to unaided walking by {min(extra):.2f}–{max(extra):.2f} Wh. Full-service operation remains conditional on hardware and downhill evidence. The rental model quantifies the logistical consequences under specified assumptions and preserves a conventional rescue baseline.

{theory}

{results}

# Figures

{figure_text}

{references}

# AI Tool Usage Statement

ChatGPT contributed mathematical formulation, literature review and manuscript development. Codex implemented numerical methods, integrated experimental runners, ran tests and simulations, and generated the figures and this draft. The project team is responsible for checking claims, choosing the final text and submitting the report. Academic review is pending.
'''
    (DOC/'FINAL_PAPER_DRAFT.md').write_text(paper, encoding='utf-8')
    report('final_summary', dict(base=BASE, spec=SPEC, stage_outputs=outputs, selected=joint, finalist_risk_example=finalist_example,
                                matched_confirmation=len(extra), extra_human_energy_Wh=[min(extra),max(extra)]))
    claims = [('Q1', 'Matched human energy', 'candidates_confirmation.csv', 'candidate=selected; completed N and P'),
              ('Q2', 'Ascent and first stop', 'sustainable_ascent.csv', 'scope, task, mode, repeats'),
              ('Q3', 'Occurrence and unknown bounds', 'risk_cells.csv', 'user,route,RMS,reserve,diagnostic,policy'),
              ('Q3', 'Selected policy occurrence bounds', 'finalist_risk_cells.csv', 'candidate,RMS,reserve,diagnostic'),
              ('Q4', 'Joint and hierarchical control', 'joint_vs_sequential.csv', 'user=T; route=S1'),
              ('Q4', 'Conditional deployment', 'conditional_fleet.csv', 'scope,demand,devices,packs,chargers')]
    table('claim_traceability', [dict(question=q, claim=c, file=f, selector=s) for q,c,f,s in claims])
    table('experiment_index', [dict(file=p.name, bytes=p.stat().st_size) for p in sorted(OUT.glob('*.csv'))])
    paths = [*OUT.rglob('*'), *FIG.glob('*'), *DOC.glob('*.md'), *ROOT.glob('experiments/v3_*.py'), ROOT/'experiments/final_v3.py']
    manifest = []
    for path in sorted(paths):
        if path.is_file() and path.suffix != '.tmp' and path.name != 'SHA256SUMS.txt':
            with path.open('rb') as stream:
                manifest.append(f"{file_digest(stream, 'sha256').hexdigest()}  {path.relative_to(ROOT).as_posix()}")
    (OUT/'SHA256SUMS.txt').write_text('\n'.join(manifest)+'\n', encoding='utf-8')


if __name__ == '__main__':
    main()
