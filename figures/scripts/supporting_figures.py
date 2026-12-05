"""English paper figures using the corrected and explicitly scoped source tables."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from experiments.reference_experiments import ROOT, read
import os
from experiments.study import FROZEN

OUT = Path(os.environ.get('MOUNTAIN_FIGURE_INPUT', ROOT/'results/paper')).resolve()
FIGURES = Path(os.environ.get('MOUNTAIN_FIGURE_OUTPUT', ROOT/'_reproduction/figures/supporting')).resolve()
COLORS = ('#176D81','#9A3F59','#B26F33','#505B72','#3E8070','#8874A3')


def data(name):
    return read(OUT/(name+'.csv'))


def main():
    FIGURES.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                         'svg.fonttype':'none','svg.hashsalt':'mountain-v3-rc2',
                         'axes.spines.top':False,'axes.spines.right':False})
    index = []

    def finish(fig, number, title, caption, sources, applicability):
        prefix = FIGURES/number
        fig.savefig(prefix.with_suffix('.png'),dpi=300)
        fig.savefig(prefix.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None})
        svg = prefix.with_suffix('.svg')
        fig.savefig(svg,metadata={'Date':None})
        lines = svg.read_text(encoding='utf-8').splitlines()
        svg.write_text('\n'.join(x.rstrip() for x in lines)+'\n',encoding='utf-8',newline='\n')
        plt.close(fig)
        index.append(dict(figure=number,title=title,caption_en=caption,applicability=applicability,
                          source_data='|'.join(Path(p).as_posix() for p in sources),
                          **{ext:prefix.with_suffix('.'+ext).as_posix()
                             for ext in ('png','pdf','svg')},png_dpi=300))

    def start(title,xlabel,ylabel):
        fig,ax = plt.subplots(figsize=(7.2,4.35),layout='constrained')
        ax.set(title=title,xlabel=xlabel,ylabel=ylabel)
        return fig,ax

    grid = data('metabolic_scenarios')
    name = 'Modeled energy across slopes and carried loads'
    fig,ax = start(name,'Uphill slope (degrees)','Gross unaided energy (Wh per km)')
    for color,payload in zip(COLORS,('0.0','2.0','18.0','30.0')):
        r = [x for x in grid if x['user']=='T' and x['speed_m_s']=='1.0'
             and x['payload_kg']==payload and x['stair_height_m']=='0.0']
        ax.plot([float(x['slope_deg']) for x in r],[float(x['unaided_gross_Wh_per_km']) for x in r],
                'o-',color=color,label=f'{float(payload):g} kg payload')
    ax.legend(frameon=False)
    finish(fig,'01_metabolic_slope_load',name,
           'Predicted gross human energy per kilometre increases with uphill grade and carried load in the factorial scenarios.',
           [OUT/'metabolic_scenarios.csv'],'Tourist body mass 65 kg, no device, 1 m/s, walking fatigue fixed at 0.1, ramp scenarios.')

    name = 'Ideal break-even power across walking speeds'
    fig,ax = start(name,'Uphill slope (degrees)','Positive mechanical power (W)')
    for color,v in zip(COLORS,('.8','1.0','1.4')):
        speed = str(float(v))
        r = [x for x in grid if x['user']=='T' and x['speed_m_s']==speed and x['payload_kg']=='2.0'
             and x['stair_height_m']=='0.0']
        ax.plot([float(x['slope_deg']) for x in r],[float(x['ideal_break_even_power_W']) for x in r],
                'o-',color=color,label=f'Break-even at {float(v):g} m/s')
        ax.plot([float(x['slope_deg']) for x in r],[float(x['ideal_cap_W']) for x in r],
                ':',color=color)
    ax.axhline(26,color='#555555',ls='--',label='26 W rated cap')
    ax.legend(frameon=False)
    finish(fig,'02_break_even_speed',name,
           'Solid lines give the necessary ideal positive power from the installed-device load penalty at a metabolic assistance coefficient of 2. Dotted lines give the lower of the gravity and rated caps at each speed.',
           [OUT/'metabolic_scenarios.csv',OUT/'break_even_requirements.csv'],
           'Tourist 2 kg payload, selected installed mass, ramp scenarios. Positive-only theoretical bound.')

    confirm = data('candidates_confirmation')
    chosen = next(r for r in data('policy_registry') if r['policy_id']==confirm[0]['policy_id'])
    capacity = 180*float(chosen['battery_kg'])
    name = 'Energy differences on matched completed trips'
    fig,ax = start(name,'Independent confirmation draw','Reference minus active net energy (Wh)')
    for color,col,label in zip(COLORS,('N_minus_active_net_Wh','P_minus_active_net_Wh_diagnostic'),
                               ('Unaided reference','Same-mass passive diagnostic')):
        points = [(int(r['draw'].split('-')[-1])+1,float(r[col])) for r in confirm if r[col]]
        ax.scatter(*zip(*points),s=18,color=color,label=label)
    ax.axhline(0,color='#555555',lw=.8)
    ax.legend(frameon=False)
    finish(fig,'03_matched_confirmation',name,
           'Positive values favour active assistance. The passive comparator is a metabolic counterfactual with the same worn mass.',
           [OUT/'candidates_confirmation.csv',OUT/'policy_registry.csv'],
           'Selected T/S1 policy, 3 km, equal speed and rest schedule, completed matched tasks only.')

    traces = data('finalist_trajectories')
    for number,title,fields in [
        ('04_fatigue_trajectory','Fatigue and distance during finalist execution',
         [('fatigue','Fatigue fraction'),('distance_m','Distance (m)')]),
        ('05_battery_trajectory','Battery charge and elevation gain during finalist execution',
         [('remaining_Wh','Remaining battery energy (Wh)'),('ascent_m','Cumulative ascent (m)')]),
    ]:
        fig,axes = plt.subplots(2,1,sharex=True,figsize=(7.2,5.5),layout='constrained')
        fig.suptitle(title)
        for color,soc in zip(COLORS,('0.25','1')):
            r = [x for x in traces if x['case']==f'convergence-1-{soc}']
            initial = dict(fatigue=.1, remaining_Wh=float(soc)*capacity, distance_m=0.,ascent_m=0.)
            for ax,(field,unit) in zip(axes,fields,strict=True):
                ax.set_ylabel(unit)
                ax.plot([0.,*[float(x['minutes']) for x in r]],
                        [initial[field],*[float(x[field]) for x in r]],color=color,label=f'Initial SOC {soc}')
        if fields[0][0]=='remaining_Wh':
            axes[0].axhline(.15*capacity,color='#555555',ls='--',label='15% reserve')
        axes[0].legend(frameon=False)
        axes[-1].set_xlabel('Elapsed time (min)')
        finish(fig,number,title,
               'Held commands are integrated over explicit walking and rest intervals. Distance and cumulative ascent are recorded on the same time axis in the source table.',
               [OUT/'finalist_trajectories.csv',OUT/'finalist_control_convergence.csv'],
               'Selected T/S1 policy; nominal phase and load; 1-minute control updates; SOC 0.25 and 1.0.')

    name = 'Ascent before the first modeled stopping event'
    fig,ax = start(name,'Study population and mode','Cumulative ascent (m)')
    ascent = [r for r in data('sustainable_ascent') if r['route']=='S1' and r['speed_m_s']=='1.0'
              and r['repeats']=='5' and r['soc']=='1.0' and r['scope']=='phase_model_diagnostic']
    ascent.sort(key=lambda r:(r['user']!='T','NPCD'.index(r['mode'])))
    ax.bar([r['user']+' '+r['mode'] for r in ascent],[float(r['ascent_m']) for r in ascent],
           color=[COLORS[r['user']!='T'] for r in ascent])
    finish(fig,'06_ascent_stops',name,
           'Cumulative ascent ends at the first modeled stop or the simulation horizon. The diagnostic scope relaxes torque for active modes and supplies a comparison of fatigue and depletion.',
           [OUT/'sustainable_ascent.csv',OUT/'sustainable_trajectories.csv'],
           'S1 repeated at most five times, 1 m/s, full initial charge, original reference designs; finite model horizon.')

    name = 'Risk identification bounds for the selected controller'
    fig,ax = start(name,'Identified probability range (%)','Risk and phase uncertainty')
    cells = data('finalist_risk_cells')
    r = [x for x in cells if x['reserve']=='0.15' and x['diagnostic']=='False' and x['severity'] in ('E','G','J_peak')]
    for i,row in enumerate(r):
        lo,hi = 100*float(row['identification_low']),100*float(row['identification_high'])
        color = COLORS['EGJ'.index(row['risk'])]
        ax.plot([lo,hi],[i,i],color=color,lw=2)
        ax.scatter([lo,hi],[i,i],color=color,s=12)
    ax.set_yticks(np.arange(len(r)),[f"{x['risk']}  RMS {x['phase_rms']}" for x in r])
    ax.set_xlim(-2,102)
    finish(fig,'07_risk_identification',name,
           'Lower and upper endpoints treat unobserved outcomes as nonevents and events, respectively. The ranges express identification, separate from sampling intervals.',
           [OUT/'finalist_risk_cells.csv',OUT/'finalist_risk_trials.csv.gz'],
           'Selected T/S1 policy; 15% reserve; offline rejection enabled; 1,000 common-error draws per condition.')

    name = 'Risk rankings under alternative overload severity definitions'
    fig,ax = start(name,'Overload severity definition','Expected loss divided by 0.01')
    comparison = [r for r in data('risk_priority') if
                  (r['user'],r['route'],r['phase_rms'],r['reserve'],r['diagnostic'],r['policy'],r['tolerance_factor'])
                  ==('T','S1','0.085','0.0','True','robust_min_battery','1.0')]
    x = np.arange(len(comparison))
    for i,k in enumerate('EGJ'):
        ax.bar(x+(i-1)*.23,[float(r[k+'_normalized']) if r[k+'_normalized'] else np.nan for r in comparison],
               .22,color=COLORS[i],label=k)
    ax.set_xticks(x,['Peak excess','Time-average excess','Exposed phase fraction'])
    ax.legend(frameon=False)
    finish(fig,'08_risk_severity_ranking',name,
           'Expected loss includes observed nonevents. The dimensionless J definition changes the magnitude used in the ranking.',
           [OUT/'risk_priority.csv',OUT/'risk_cells.csv'],
           'Tourist S1 reference robust minimum-battery diagnostic, 0.085 cycle RMS, zero reserve, base tolerances.')

    name = 'Association of scenario inputs with executed overload loss'
    fig,ax = start(name,'Spearman rank correlation','Scenario parameter')
    rs = [r for r in data('finalist_sensitivity') if r['phase_rms']=='0.15' and r['reserve']=='0.0'
          and r['diagnostic']=='True' and r['severity']=='J_peak' and r['spearman']]
    rs.sort(key=lambda r:abs(float(r['spearman'])))
    values = [float(r['spearman']) for r in rs]
    ax.barh([r['parameter'].replace('_',' ') for r in rs],values,
            color=[COLORS[0] if x>=0 else COLORS[1] for x in values])
    ax.axvline(0,color='#555555',lw=.8)
    finish(fig,'09_risk_sensitivity',name,
           'Signed rank correlations relate each synthetic scenario input to the peak excess loss among observations with identified severity.',
           [OUT/'finalist_sensitivity.csv',OUT/'finalist_risk_trials.csv.gz'],
           'Selected controller, diagnostic exposure, RMS phase error 0.15 cycles, zero reserve. Associations are conditional.')

    name = 'Shared mechanical power before and after correction'
    fig,ax = start(name,'S1 segment','Maximum relative to the 26 W cap (mW)')
    for color,rows,label in zip(COLORS,(read(FROZEN/'finalist_dense_phase.csv'),data('finalist_dense_phase')),
                              ('rc1 first command per segment','rc2 all audited commands')):
        grouped = {}
        for r in rows:
            seg = int(r['segment'])
            grouped[seg] = max(grouped.get(seg,0.),float(r['independent_positive_W']))
        ax.plot(sorted(grouped),[1000*(grouped[i]-26) for i in sorted(grouped)],'.-',color=color,label=label)
    ax.axhline(0,color='#555555',ls='--',label='Rated shared cap')
    ax.set_ylim(-15,15)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.17),ncol=2,frameon=False)
    finish(fig,'10_shared_power_audit',name,
           'Maxima combine independent joint errors across sampled phase grids. The view zooms to ±15 mW around the cap. The two releases use different command-audit coverage.',
           [FROZEN/'finalist_dense_phase.csv',OUT/'finalist_dense_phase.csv'],
           'T/S1 finalist stress audit. Mechanical power is bilateral. Sampling scope is recorded in each release.')

    name = 'Matched energy frontier for the shared policy pool'
    fig,ax = start(name,'Worn device mass (kg)','Mean human energy (Wh)')
    r = [r for r in data('candidates_selection') if r['mean_human_Wh']]
    frontier = {r['policy_id'] for r in data('final_pareto')}
    for i, subset in enumerate(([x for x in r if x['policy_id'] not in frontier],
                                [x for x in r if x['policy_id'] in frontier])):
        ax.scatter([float(x['worn_kg']) for x in subset],[float(x['mean_human_Wh']) for x in subset],
                   color=COLORS[i],s=25,label=('Other feasible policies','Three-objective Pareto set')[i])
    ax.legend(frameon=False)
    finish(fig,'11_design_frontier',name,
           'The Pareto set is defined in mean human energy, worn mass, and maximum battery energy. The figure displays its energy–mass projection.',
           [OUT/'candidates_selection.csv',OUT/'final_pareto.csv',OUT/'joint_vs_sequential.csv'],
           'T/S1 shared rc1 shortlist, 72 matched scenarios per policy, independent phase envelope, reserve 0.15.')

    name = 'Hardware screening at a fixed battery mass'
    fig,ax = start(name,'Ankle peak rating per side (N m)','Added bilateral hardware mass (kg)')
    cells = read(FROZEN/'candidates_screened.csv')
    r = [x for x in cells if x['user']=='T' and x['route']=='S1' and x['layout']=='hip_ankle'
         and x['phase_command']=='(0.0, 0.0, 0.0)' and x['battery_kg']=='1.5' and x['waveform']=='signed']
    for color,flag,label in [(COLORS[0],'sampled_pass','rc1 static pass'),(COLORS[1],'infeasible','rc1 static rejection')]:
        q = [x for x in r if x['status']==flag]
        if q:
            ax.scatter([float(x['ankle_peak_per_side_Nm']) for x in q],[float(x['hardware_kg']) for x in q],
                       color=color,label=label,s=45)
    ax.scatter([float(chosen['ankle_peak_per_side_Nm'])],[float(chosen['hardware_kg'])],
               facecolors='none',edgecolors='#222222',s=130,label='rc2 finalist hardware')
    ax.legend(frameon=False)
    finish(fig,'12_hardware_screen',name,
           'The frozen broad screen supplies the design-domain context. The ring locates the hardware subsequently evaluated with corrected control constraints.',
           [FROZEN/'candidates_screened.csv',OUT/'policy_registry.csv',OUT/'finalist_dense_phase.csv'],
           'T/S1, 1.5 kg battery, signed hip–ankle basis at zero offset; assumed mass and rating combinations.')

    name = 'Conditional annual fleet economics'
    fig,ax = start(name,'Rental devices','Annual contribution (thousand CNY)')
    fleet = data('conditional_fleet')
    for color,scope in zip(COLORS,('external_base','ascent_extension')):
        group = [r for r in fleet if r['scope']==scope and r['demand_factor']=='1.0'
                 and float(r['spare_packs'])==0 and
                 float(r['chargers'])==np.ceil(.2*float(r['devices']))]
        group.sort(key=lambda r:int(r['devices']))
        if group:
            ax.plot([float(r['devices']) for r in group],[float(r['contribution_CNY'])/1000 for r in group],
                    'o-',color=color,label=scope.replace('_',' '))
    ax.axhline(0,lw=.7,color='#555555')
    ax.legend(frameon=False)
    finish(fig,'13_fleet_economics',name,
           'Conditional annual contribution at base demand and tariff. The ascent extension adds a prescribed service continuation to the selected modeled uphill trip.',
           [OUT/'conditional_fleet.csv',OUT/'service_inputs.csv',OUT/'conditional_rescue.csv'],
           '80 CNY tariff, zero spares, charging ports at 20% of fleet rounded up. Complete-service admission remains unresolved.')

    name = 'Leave-one-participant-out waveform validation'
    fig,ax = start(name,'Ramp slope (degrees)','Ankle waveform MAE (N m/kg)')
    loso = ROOT/'results/validation/reference_speed/speed_model_validation_summary.csv'
    r = [x for x in read(loso) if x['joint']=='ankle' and x['phase_scope']=='observed_phase_0_97_only'
         and x['scheme']=='LOSO_same_grade' and x['n_evaluated']!='0']
    r.sort(key=lambda x:float(x['grade_deg']))
    for color,key,label in zip(COLORS,('geometry_MAE_Nm_kg','speed_MAE_Nm_kg'),('Geometry','Speed-aware')):
        ax.plot([float(x['grade_deg']) for x in r],[float(x[key]) for x in r],
                'o-',color=color,label=label)
    ax.legend(frameon=False)
    finish(fig,'14_waveform_validation',name,
           'Participant-held-out comparison on the common observed phase interval. The complete-cycle speed model remains unidentified.',
           [loso,ROOT/'results/validation/reference_speed/speed_model_status.json',OUT/'finalist_control_convergence.csv'],
           'Camargo unassisted ramp reference, 0–97% observed phase, training-support overlap only. No whole-cycle speed correction.')


if __name__=='__main__':
    main()
