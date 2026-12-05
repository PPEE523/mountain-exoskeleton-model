"""Recalculate the manuscript tables and supporting scenarios."""
import argparse
import csv
import io
from itertools import product
from math import exp, floor, pi, radians, tan
from pathlib import Path

from scipy.optimize import brentq
from src.model import config, simulate

ROOT = Path(__file__).resolve().parents[1]

def rows():
    yield "baseline", [dict(user=u, route=r, mode=m, **simulate(u,r,m))
                       for u,r,m in product("TR",config["routes"],"NPCD")]
    ramp = []
    for u,p in config["users"].items():
        body, load = p["body_mass_kg"], p["carried_load_kg"]
        for angle in (5,10):
            def power(x):
                b = 1.5*body + 2*(body+x)*(x/body)**2 + (body+x)*(1.5+35*tan(radians(angle)))
                return 1.2*body + 1.015*(b-1.2*body)
            n, passive = power(load), power(load+7)
            ramp.append(dict(user=u, slope_deg=angle, unaided_W=n, passive_W=passive,
                             constant_W=passive-0.4*body, break_even=(passive-n)/(0.8*body)))
    yield "ramp", ramp
    yield "phase_error", [dict(rms_fraction=r, multiplier=(a:=1-exp(-0.5*(2*pi*r)**2)),
                               tourist_W=13*a, rescue_W=15*a) for r in (.03,.085,.15)]
    cases=[]
    def case(label, user, route, mode, **options):
        cases.append(dict(scenario=label,user=user,route=route,mode=mode,
                          **simulate(user,route,mode,**options)))
    for z in (.05,.1,.2,1):
        case(f"1kg_charge_{z}","T","S1","C",mass=1,start_charge=z)
    for k in (0,.5,1):
        case(f"stair_cost_{k}","T","S2","C",stair_cost=k)
    for ref in (4,5,7):
        case(f"reference_power_{ref}","R","S1","N",reference_power=ref)
    for order in config["stress_tests"]["O"]["macro_order_sets"]:
        case("order_"+"".join(map(str,order)),"T","S2","D",order=order)
    case("repeated_route","T","S1","C",repeats=4)
    case("rescue_pace","R","S3","C",task_pace=True)
    budget=simulate("T","S1","D")["used_Wh"]
    gain=brentq(lambda g:simulate("T","S1","C",gain=g)["used_Wh"]-budget,0,2)
    case(f"matched_constant_gain_{gain:.8f}","T","S1","C",gain=gain)
    yield "sensitivity", cases

    grid=[]
    selected=[]
    for z in (.25,1):
        feasible={}
        for m,policy,g in product((1,1.5,2,2.5,3,3.5,4),"CD",(.5,1,1.5,2)):
            outcome=simulate("T","S1",policy,mass=m,start_charge=z,gain=g,reserve=.15)
            row=dict(start_charge=z,mass_kg=m,mode=policy,gain=g,**outcome)
            grid.append(row)
            if outcome["event"] in ("arrival","reserve+arrival"):
                feasible[m,policy,g]=row
        cost=lambda k: feasible[k]["human_Wh"]
        first=min((k for k in feasible if k[1:]==("C",1)),key=cost)
        sequential=min((k for k in feasible if k[0]==first[0]),key=cost)
        for method,key in (("sequential",sequential),("joint",min(feasible,key=cost))):
            selected.append(dict(method=method,**feasible[key]))
    yield "battery_grid",grid
    yield "battery_selection",selected

    op=config["operations"]
    fleet=[]
    recharge_hours=1
    turns=floor((op["open_hours"]+recharge_hours)/(op["rental_hours"]+recharge_hours))
    for n in op["fleet_candidates"]:
        capacity=turns*floor(op["availability"]*n)
        served=sum(days*min(capacity,demand) for days,demand in
                   zip(op["days_per_year_example"],op["daily_request_scenarios"]))
        gross=served*op["price_CNY"]
        annual_cost=n*op["tourist_purchase_CNY"]*(1/op["life_years"]+op["annual_maintenance_fraction"])
        electricity=served*op["charging_power_W"]*recharge_hours/1000*op["grid_price_CNY_kWh"]
        fleet.append(dict(units=n,daily_capacity=capacity,annual_rentals=served,
                          peak_share=min(1,capacity/max(op["daily_request_scenarios"])),
                          gross_CNY=gross,contribution_CNY=gross-annual_cost-electricity))
    yield "fleet",fleet

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="compare with committed results")
    args=parser.parse_args()
    directory=ROOT/"results/baseline/historical"
    if not args.check:
        directory.mkdir(exist_ok=True)
    for name,records in rows():
        stream=io.StringIO()
        writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow({k: f"{v:.6f}" if isinstance(v,float) else v for k,v in record.items()})
        p=directory/(name+".csv")
        if args.check:
            if p.read_text(encoding="utf-8") != stream.getvalue():
                raise SystemExit(f"Result mismatch: {p.name}")
        else:
            p.write_text(stream.getvalue(),encoding="utf-8",newline="\n")
        print(name,len(records))

if __name__=="__main__":
    main()
