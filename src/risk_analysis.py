"""Risk extension to the original ODE; leaves experiments/historical_tables.py unchanged."""
from itertools import product
from math import exp, pi
import csv
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from src.model import config, common, simulate
from src.risk_reference import PeakReference

ROOT=Path(__file__).resolve().parents[1]

def risk_run(ref,user,route,mass=2.5,soc=1.,mode="C",gain=1.,alpha=1.,phase=.03,reference_power=5.):
    # Baseline dynamic path; gait penalty is a post-processing proxy, not fed back.
    out=simulate(user,route,mode,mass=mass,start_charge=soc,gain=gain,
                 reference_power=reference_power)
    p=config["users"][user]
    body=p["body_mass_kg"]
    # Mechanical energy from battery energy after removing controller idle energy.
    mechanical=max(0.,out["used_Wh"]-common["idle_power_W"]*out["minutes"]/60)*common["efficiency"]
    mismatch=mechanical*(1-exp(-.5*(2*pi*phase)**2))
    j=ref.route(user,route,mass,mode,alpha,distance=out["distance"])
    # Matched exposure: compare passive vs no device at the same local slope and fatigue.
    d=min(out["distance"],config["routes"][route]["length_m"]-1e-8)
    seg=next(s for s in config["routes"][route]["segments"] if s["s_start_m"]<=d<s["s_end_m"])
    from math import tan,radians
    def power(load):
        base=1.5*body+2*(body+load)*(load/body)**2+(body+load)*(1.5+35*tan(radians(seg["slope_deg"])))
        rest=1.2*body
        return rest+(1+.15*out["fatigue"])*(base-rest)
    no=power(p["carried_load_kg"])
    passive=power(p["carried_load_kg"]+common["exo_mass_kg"]+mass)
    dead="depletion" in out["event"]
    return dict(user=user,route=route,mass=mass,soc=soc,mode=mode,gain=gain,
                alpha=alpha,phase=phase,reference_power=reference_power,**out,
                depletion=int(dead),passive_penalty=(passive-no)/no,
                mismatch_Wh=mismatch,mismatch_fraction=mismatch/max(out["human_Wh"],1e-12),
                **j)

def write(name,rows):
    directory=ROOT/"results"/"extension"
    directory.mkdir(parents=True,exist_ok=True)
    with (directory/(name+".csv")).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def main(n=1000):
    ref=PeakReference()
    baseline=[risk_run(ref,u,r,mode=m,soc=z) for u,r,m,z in
              product("TR",config["routes"],"CD",(1.,.1,.05))]
    write("risk_baseline",baseline)
    rng=np.random.default_rng(20261201)
    samples=rng.uniform([1,.05,.5,.03,4],[4,1,1.5,.15,7],size=(n,5))
    summaries=[]; sensitivity=[]
    for u,r in product("TR",config["routes"]):
        rows=[risk_run(ref,u,r,mass=m,soc=z,alpha=a,phase=p,reference_power=q)
              for m,z,a,p,q in samples]
        write("mc_"+u+"_"+r,rows)
        metrics=("depletion","mismatch_fraction","demand_exceed","optimistic_exceed","mean_excess")
        summary=dict(user=u,route=r,n=n,mean_coverage=np.mean([x["coverage"] for x in rows]))
        for metric in metrics:
            y=np.array([x[metric] for x in rows],float)
            valid=np.isfinite(y)
            summary[metric]=float(np.mean(y[valid])) if valid.any() else float("nan")
            summary[metric+"_valid"]=int(valid.sum())
            for k in ("mass","soc","alpha","phase","reference_power"):
                x=np.array([v[k] for v in rows],float)
                rho=spearmanr(x[valid],y[valid]).statistic if valid.sum()>2 and np.ptp(y[valid])>0 else float("nan")
                sensitivity.append(dict(user=u,route=r,metric=metric,parameter=k,rho=rho))
        summary["battery_expected_penalty"]=np.mean([x["depletion"]*x["passive_penalty"] for x in rows])
        summaries.append(summary)
    write("risk_summary",summaries);write("risk_sensitivity",sensitivity)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=1000)
    a=p.parse_args()
    if a.samples<3: p.error("samples must be >=3")
    main(a.samples)
