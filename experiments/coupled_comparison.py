"""Reproducible coupled-model scenario experiments and uncertainty screening."""
from itertools import product
import numpy as np
from scipy.stats import spearmanr
from src.biomechanics import GaitReference
from src.coupled_model import simulate_coupled
from src.model import config
from src.risk_analysis import write

def main(n=200):
    ref=GaitReference()
    rows=[]
    for u,r,m,phase in product("TR",config["routes"],"NPCD",(0.,.03,.085,.15)):
        if m in "NP" and phase:continue
        out=simulate_coupled(ref,u,r,m,phase=phase)
        rows.append(dict(user=u,route=r,mode=m,phase=phase,**out))
    write("coupled_baseline",rows)
    rng=np.random.default_rng(20261201)
    # Sample fixed per-task phase offsets, not independent stride-level noise.
    samples=np.column_stack((rng.uniform(1,4,n),rng.uniform(.05,1,n),
                             rng.uniform(.5,1.5,n),rng.normal(0,.085,n),
                             rng.uniform(4,7,n)))
    summary=[];sens=[]
    for u,r in product("TR",config["routes"]):
        rr=[]
        for mass,soc,alpha,phase,pref in samples:
            out=simulate_coupled(ref,u,r,"D",mass=mass,soc=soc,alpha=alpha,phase=phase,reference_power=pref)
            rr.append(dict(mass=mass,soc=soc,alpha=alpha,phase_abs=abs(phase),pref=pref,
                           depletion=int("depletion" in out["event"]),
                           overload=float(out["peak_Nm"]>120) if out["coverage"]>=1-1e-8 else float("nan"),
                           negative_fraction=out["negative_Wh"]/max(out["human_Wh"],1e-12),**out))
        write("coupled_mc_"+u+"_"+r,rr)
        s=dict(user=u,route=r,n=n)
        for metric in ("depletion","overload","negative_fraction","ascent"):
            y=np.array([x[metric] for x in rr]);valid=np.isfinite(y)
            s[metric]=float(y[valid].mean()) if valid.any() else float("nan")
            s[metric+"_valid"]=int(valid.sum())
            for par in ("mass","soc","alpha","phase_abs","pref"):
                x=np.array([v[par] for v in rr])
                rho=spearmanr(x[valid],y[valid]).statistic if valid.sum()>2 and np.ptp(y[valid])>0 else float("nan")
                sens.append(dict(user=u,route=r,metric=metric,parameter=par,rho=rho))
        summary.append(s)
    write("coupled_summary",summary);write("coupled_sensitivity",sens)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=200)
    a=p.parse_args()
    if a.samples<3:p.error("samples must be >=3")
    main(a.samples)
