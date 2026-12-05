"""Finite candidate optimization and energy-linked fleet capacity screening."""
from itertools import product
from math import floor
from src.model import config, common, simulate
from src.risk_reference import PeakReference
from src.risk_analysis import write

def optimize():
    ref=PeakReference()
    rows=[]; choices=[]
    for u,r,z in product("TR",config["routes"],(.25,1.)):
        candidates=[]
        for m,mode,gain in product((1,1.5,2,2.5,3,3.5,4),"CD",(.5,1,1.5,2)):
            out=simulate(u,r,mode,mass=m,start_charge=z,gain=gain,reserve=.15)
            j=ref.route(u,r,m,mode,distance=out["distance"])
            row=dict(user=u,route=r,soc=z,mass=m,mode=mode,gain=gain,**out,**j)
            rows.append(row);candidates.append(row)
        # Same objective for both methods: completion first, then energy;
        # incomplete candidates ranked by ascent, not their truncated energy.
        def key(x):
            complete="arrival" in x["event"]
            return (not complete, 0 if complete else -x["ascent"],
                    x["human_Wh"] if complete else x["mass"],x["mass"])
        fixed=[x for x in candidates if x["mode"]=="C" and x["gain"]==1]
        pack=min(fixed,key=key)["mass"]
        for method,pool in (("sequential",[x for x in candidates if x["mass"]==pack]),
                            ("joint",candidates)):
            choices.append(dict(method=method,**min(pool,key=key)))
    write("optimization_grid",rows);write("optimization_choices",choices)
    return choices

def fleet(choices):
    op=config["operations"]
    rows=[]
    for c in choices:
        if c["method"]!="joint" or c["user"]!="T" or c["soc"]!=1 or "arrival" not in c["event"]:
            continue
        if c["minutes"]>op["rental_hours"]*60: continue
        # One simulated ascent per rental; return travel is not included.
        for energy_factor,extra_cost,n in product((1.,2.,3.),(0,10,20),op["fleet_candidates"]):
            energy=c["used_Wh"]*energy_factor
            if energy>(1-common["reserve_soc_Q4"])*common["battery_density_Wh_kg"]*c["mass"]:
                continue
            charge=energy/(op["charging_efficiency"]*op["charging_power_W"])
            turns=floor((op["open_hours"]+charge)/(op["rental_hours"]+charge))
            capacity=turns*floor(op["availability"]*n)
            served=sum(days*min(capacity,demand) for days,demand in
                       zip(op["days_per_year_example"],op["daily_request_scenarios"]))
            fixed=n*op["tourist_purchase_CNY"]*(1/op["life_years"]+op["annual_maintenance_fraction"])
            variable=served*(energy/1000/op["charging_efficiency"]*op["grid_price_CNY_kWh"]+extra_cost)
            rows.append(dict(route=c["route"],mass=c["mass"],energy_factor=energy_factor,
                             extra_cost_per_rental=extra_cost,units=n,charge_hours=charge,
                             daily_capacity=capacity,annual_rentals=served,
                             peak_share=min(1,capacity/max(op["daily_request_scenarios"])),
                             annual_contribution=served*op["price_CNY"]-fixed-variable))
    if rows: write("fleet_extension",rows)

if __name__=="__main__":
    fleet(optimize())
