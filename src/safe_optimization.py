"""Grid comparison under explicit phase-wise safety constraints."""
from itertools import product
import numpy as np
from src.biomechanics import GaitReference
from src.coupled_model import simulate_coupled
from src.model import config
from src.risk_analysis import write

def main():
    ref=GaitReference()
    rows=[];choices=[]
    for u,r,z,layout in product("TR",config["routes"],(.25,1.),("hip","hip_knee")):
        candidates=[]
        for m,mode,gain in product((1,1.5,2,2.5,3,3.5,4),"CD",(.5,1,1.5,2)):
            out=simulate_coupled(ref,u,r,mode,mass=m,soc=z,gain=gain,layout=layout,reserve=.15,safe=True)
            row=dict(user=u,route=r,soc=z,layout=layout,mass=m,mode=mode,gain=gain,**out)
            rows.append(row);candidates.append(row)
        def feasible(x): return "arrival" in x["event"].split("+") and x["coverage"]>=1-1e-8 and x["peak_Nm"]<=120+1e-7
        def key(x):return (x["human_Wh"],x["mass"],x["used_Wh"])
        fixed=[x for x in candidates if x["mode"]=="C" and x["gain"]==1 and feasible(x)]
        pack=min(fixed,key=key)["mass"] if fixed else None
        for method,pool in (("sequential",[x for x in candidates if x["mass"]==pack]),("joint",candidates)):
            good=[x for x in pool if feasible(x)]
            base=dict(user=u,route=r,soc=z,layout=layout,method=method)
            choices.append(dict(**base,status="feasible" if good else "no_feasible_candidate",
                                mass=min(good,key=key)["mass"] if good else "",
                                mode=min(good,key=key)["mode"] if good else "",
                                gain=min(good,key=key)["gain"] if good else "",
                                human_Wh=min(good,key=key)["human_Wh"] if good else "",
                                used_Wh=min(good,key=key)["used_Wh"] if good else "",
                                peak_Nm=min(good,key=key)["peak_Nm"] if good else ""))
    write("safe_grid",rows);write("safe_choices",choices)

if __name__=="__main__": main()
