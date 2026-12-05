"""Additional E4/E6/E9 checks that vary assumptions one at a time."""
from itertools import product
import json
import numpy as np

from experiments.common import SETTINGS, read, write, parameters, flatten
from src.coupled_model import Drive, simulate_coupled
from src.biomechanics import GaitReference
from src.model import config
from experiments.foundation import joint_profile, phase_grid


def one_factor():
    ref=GaitReference();rows=[]
    factors={
        "mass":(1.,2.5,4.),"alpha":(.5,1.,1.5),"reference_power":(4.,5.,7.),
        "phase_error":(0.,.03,.085,.15),"stair_cost":(0.,.5,1.),
        "actuator_cap":(20.,30.,40.),"eta":(.55,.625,.7),
        "fatigue_accumulation_per_min":(.004,.008,.012),
        "fatigue_recovery_per_min":(.02,.05,.1),"assist_metabolic_gain":(1.5,2.,2.5),
        "mismatch_loss_coefficient":(0.,1.,2.),"kappa_minus":(-.5,0.,.3),
        "task_pace":(False,True)}
    for user,route,safety in product("TR",config["routes"],(False,True)):
        for factor,values in factors.items():
            for value in values:
                overrides={};common_values={};drive=Drive()
                if factor in ("fatigue_accumulation_per_min","fatigue_recovery_per_min",
                              "assist_metabolic_gain","mismatch_loss_coefficient"):
                    common_values[factor]=value
                elif factor=="actuator_cap":overrides["actuator_torque_caps"]=[value]*3
                elif factor=="eta":drive=Drive(eta=value)
                elif factor=="kappa_minus":drive=Drive(kappa_minus=value,charge_limit_W=20.)
                else:overrides[factor]=value
                with parameters(common_values):
                    trip=simulate_coupled(ref,user,route,safe=safety,drive=drive,**overrides)
                rows.append(dict(user=user,route=route,safe=safety,factor=factor,value=value,**flatten(trip)))
        print("E09 one-factor",user,route,safety,flush=True)
    write("E09_one_factor",rows)


def phase_safety():
    ref=GaitReference();rows=[]
    for user,alpha,layout,span in product("TR",(.5,1.,1.5),("hip","hip_knee"),(.03,.085,.15)):
        intervals=[];minimum=[]
        for offset in np.linspace(-span,span,31):
            result=joint_profile(ref,user,"S1",alpha=alpha,layout=layout,phase=float(offset))
            intervals.append(result["interval"])
        nonempty=all(interval is not None for interval in intervals)
        lower=max(interval[0] for interval in intervals) if nonempty else float("nan")
        upper=min(interval[1] for interval in intervals) if nonempty else float("nan")
        rows.append(dict(user=user,route="S1",alpha=alpha,layout=layout,phase_half_span=span,
                         phase_nodes_tested=31,pointwise_feasible_nodes=sum(i is not None for i in intervals),
                         intersection_feasible=nonempty and lower<=upper,lower_Nm=lower,upper_Nm=upper,
                         interpretation="finite_phase_grid_intersection_not_continuous_robust_certificate"))
    write("E04_phase_uncertainty_intersection",rows)


def risk_preference():
    source=read("E05_risk_summary");groups={};rows=[]
    for row in source:
        key=(row["user"],row["route"],row["phase_rms"],row["reserve"],row["safe"])
        groups.setdefault(key,{})[row["risk"]]=row
    for key,metrics in groups.items():
        losses={risk:float(row["expected_loss"]) for risk,row in metrics.items()}
        for factors in product(SETTINGS["tolerance_multipliers"],repeat=3):
            scores={risk:losses[risk]/(SETTINGS["risk_tolerances"][risk]*factor) for risk,factor in zip("EGJ",factors)}
            maximum=max(scores.values()) if all(np.isfinite(v) for v in scores.values()) else float("nan")
            ranking="unknown" if not np.isfinite(maximum) else "none" if maximum==0 else "+".join(
                risk for risk,value in scores.items() if abs(value-maximum)<=1e-12)
            rows.append(dict(user=key[0],route=key[1],phase_rms=key[2],reserve=key[3],safe=key[4],
                E_tolerance_factor=factors[0],G_tolerance_factor=factors[1],J_tolerance_factor=factors[2],
                normalized_E=scores["E"],normalized_G=scores["G"],normalized_J=scores["J"],
                raw_score_dominant=ranking,decision_priority=metrics["E"]["priority"]))
    write("E06_independent_tolerance_scan",rows)


if __name__=="__main__":
    phase_safety();risk_preference();one_factor()
