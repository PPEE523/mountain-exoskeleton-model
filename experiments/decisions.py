"""E7/E8 certificates and E10 conditional logistics, without inventing feasible trips."""
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from dataclasses import asdict
from itertools import product
from math import ceil
import numpy as np

from experiments.common import ROOT, OUT, SETTINGS, write, save_json
from src.coupled_model import simulate_coupled
from src.biomechanics import GaitReference
from src.joint_design import Design, search_designs, pareto
from src.model import config, common
from src.deployment import Service, Pool, Request, Day, Turnover, Cost, assess_fleet, select_fleet


def optimization():
    # Re-run the original 1,344-point design grid on the integrated solver.
    (OUT/"logs").mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="mcm-legacy-grid-") as temporary:
        command=("import sys;from pathlib import Path;import risk_analysis,safe_optimization;"
                 "risk_analysis.ROOT=Path(sys.argv[1]);safe_optimization.main()")
        with (OUT/"logs/legacy_safe_grid.txt").open("w") as log:
            subprocess.run([sys.executable,"-c",command,temporary],cwd=ROOT,
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        for original,target in (("safe_grid","E07_legacy_safe_grid"),("safe_choices","E07_legacy_safe_choices")):
            content=(Path(temporary)/"results/extension"/(original+".csv")).read_bytes()
            (OUT/(target+".csv")).write_bytes(content.replace(b"\r\n",b"\n"))
    ref = GaitReference(); grid = SETTINGS["design_grid"]
    designs = [Design(mass, (a0, at, af, ae), phase, layout)
               for mass,a0,at,af,ae,phase,layout in product(grid["mass"],grid["a0"],grid["a_theta"],
                   grid["a_fatigue"],grid["a_soc"],grid["phase"],grid["layout"])]
    assert len(designs) == 6048
    summaries = []; certificates = []
    policy = (tuple(SETTINGS["controller"]), 0., "hip")
    for user, route, soc in product("TR", config["routes"], (.25,1.)):
        seg = config["routes"][route]["segments"][0]
        curves, status = ref.segment(seg["terrain"],seg["slope_deg"],seg["step_height_m"])
        person = config["users"][user]
        per_kg = float(np.max(abs(curves[2,0])))
        rows = []
        # Both frozen layouts have identically zero ankle basis, at every phase.
        # Thus a first-segment ankle violation is independent of all four gains,
        # nominal timing, available battery energy and safety projection.
        for design in designs:
            ankle = per_kg*(person["body_mass_kg"]+person["carried_load_kg"]+common["exo_mass_kg"]+design.mass)
            blocked = ankle > common["joint_net_torque_limit_Nm"]
            assert blocked, "Certificate no longer excludes this design: simulate it before selecting"
            rows.append(dict(user=user,route=route,soc=soc,mass=design.mass,
                a0=design.controller[0],a_theta=design.controller[1],a_fatigue=design.controller[2],
                a_soc=design.controller[3],phase=design.nominal_phase,layout=design.layout,
                status="certified_first_segment_infeasible",ankle_peak_Nm=ankle,limit_Nm=120.,
                reason="unactuated_ankle",simulated=False))
        write(f"optimization/grid_{user}_{route}_soc{soc}", rows)
        # Validate the certificate through the actual new multiobjective interface.
        references = [Design(mass, policy[0],0.,"hip") for mass in grid["mass"]]
        assessed, comparison = search_designs(ref,references,[(1.,dict(soc=soc,task_pace=False))],
            user=user,route=route,reserve=.15,gait_tolerance=SETTINGS["gait_tolerance"],
            tolerances=SETTINGS["risk_tolerances"],reference_policy=policy,min_finish=.95)
        assert all(not row["feasible"] and row["trips"][0]["event"] == "torque_infeasible" for row in assessed)
        for method in ("joint","sequential"):
            selection = comparison[method]
            summaries.append(dict(user=user,route=route,soc=soc,method=method,
                declared_candidates=len(designs),certificate_excluded=len(rows),
                simulated_reference_candidates=len(assessed),feasible=0,frontier_size=0,
                status=selection["status"],safe_prefix_m=0.,
                minimum_ankle_peak_Nm=min(row["ankle_peak_Nm"] for row in rows)))
        certificates.append(dict(user=user,route=route,soc=soc,candidates=len(designs),
            rule="ankle_basis_is_zero_and_minimum_mass_demand_exceeds_120_Nm",
            minimum_mass=grid["mass"][0],minimum_demand_Nm=min(row["ankle_peak_Nm"] for row in rows),
            actual_reference_interface_checks=len(assessed),reference_status=status))
        print("E07", user,route,soc,"6048 certified infeasible",flush=True)
    write("E07_comparison", summaries); write("E07_certificates", certificates)
    historical = []
    for row in csv.DictReader((ROOT/"results/baseline/historical/battery_grid.csv").open()):
        if "arrival" not in row["event"].split("+"):
            continue
        record = dict(soc=float(row["start_charge"]),mass=float(row["mass_kg"]),mode=row["mode"],
                      gain=float(row["gain"]),human_Wh=float(row["human_Wh"]),used_Wh=float(row["used_Wh"]))
        record["objective"] = (record["human_Wh"],record["mass"],record["used_Wh"])
        historical.append(record)
    frontiers = {id(row) for soc in (.25,1.) for row in pareto(r for r in historical if r["soc"]==soc)}
    for row in historical:
        row["nondominated_in_all_3_historical_objectives"] = id(row) in frontiers
        row["interpretation"] = "historical_average_power_only_not_safety_admissible"
    write("E08_historical_reference_frontier", historical)
    save_json("E08_status", dict(status="no_feasible_frozen_design_frontier",
        deterministic_candidates=6048*12,certificate_excluded=6048*12,
        reference_simulations=84,
        independent_MC_confirmation="not_applicable_no_selected_feasible_design",
        note="No continuous global optimum or deployment claim; do not relax ankle limit to create a frontier."))


def deployment():
    settings = SETTINGS["deployment"]
    visitor_service = Service(settings["rental_hours"],settings["rental_net_Wh"],settings["rental_net_Wh"],
                              settings["rental_physical_benefit_Wh_assumption"],0.)
    rescue_service = Service(settings["rescue_hours"],settings["rescue_net_Wh"],settings["rescue_net_Wh"],None,0.)
    days = []
    for index,(weight, count) in enumerate(settings["demand_days"]):
        batches = [count//8+(i < count%8) for i in range(8)]
        visitors = tuple(Request(float(hour),visitor_service,int(batch))
                         for hour,batch in zip(np.linspace(0,6.5,8),batches) if batch)
        calls = (((1.,1),(6.,1)), ((1.,2),(1.25,1)), ((1.,3),(1.1,2)))[index]
        rescue = tuple(Request(hour,rescue_service,n) for hour,n in calls)
        days.append(Day(weight,visitors,rescue,tourist_unavailable=0,rescue_unavailable=int(index==2)))
    visitor_turnover = Turnover(65.,.9,settings["transport_h"],settings["inspection_h"])
    rescue_turnover = Turnover(65.,.9,settings["transport_h"],settings["inspection_h"],.1)
    visitor_cost = Cost(**settings["costs"])
    rescue_cost = Cost(**(settings["costs"] | dict(labor_annual=20000.,rental_price=0.)))
    arguments = dict(days=days,visitor_turnover=visitor_turnover,rescue_turnover=rescue_turnover,
        visitor_cost=visitor_cost,rescue_cost=rescue_cost,close_h=settings["close_h"],
        response_h=settings["response_h"],epsilon_R=settings["rescue_shortage_tolerance"],
        min_rescue_availability=settings["rescue_availability_minimum"])
    rescue_rows = []
    for n,spares,chargers in product(range(1,9),(0,1),(1,2)):
        result = assess_fleet(Pool(0,0,0),Pool(n,spares,chargers),**arguments)
        rescue_rows.append(result)
    eligible = [r for r in rescue_rows if r["rescue_feasible"]]
    selected_rescue = min(eligible,key=lambda r:r["rescue_cost"])["rescue"] if eligible else None
    write("E10_rescue_scenarios", [dict(devices=r["rescue"].devices,spares=r["rescue"].spare_packs,
        chargers=r["rescue"].chargers,annual_cost=r["rescue_cost"],
        shortage_probability=r["shortage_probability"],availability=r["rescue_availability"],
        logistics_feasible=r["rescue_feasible"],physical_task_validated=False,
        interpretation="external_service_input_scenario_only") for r in rescue_rows])
    fleets = []
    if selected_rescue is not None:
        for n,spare_fraction,charger_fraction in product(settings["visitor_devices"],(0.,.5),(.1,.2,.5)):
            result = assess_fleet(Pool(n,int(n*spare_fraction),ceil(n*charger_fraction)),selected_rescue,**arguments)
            fleets.append(result)
    selection = select_fleet(fleets) if fleets else dict(status="no_feasible_rescue",frontier=[])
    nondominated = {id(r) for r in selection["frontier"]}
    write("E10_conditional_fleets", [dict(devices=r["tourist"].devices,spares=r["tourist"].spare_packs,
        chargers=r["tourist"].chargers,profit_CNY=r["profit"],cost_CNY=r["cost"],served=r["served"],
        requested=r["visitors"]["requested"],service_fraction=r["served"]/r["visitors"]["requested"],
        physical_benefit_Wh=r["physical_Wh"],risk=r["operation_risk"],
        logistics_feasible=r["feasible"],nondominated_logistics=id(r) in nondominated,
        physical_task_validated=False,
        dispatch_recommendation="none_under_current_joint_model",
        interpretation="conditional_full_rental_and_demand_assumptions_not_actual_site_data") for r in fleets])
    save_json("E10_status",dict(status="physical_coupling_blocked;conditional_logistics_scenarios_computed",
        Service_from_trip_admissible_count=0,
        externally_assumed_visitor_service=asdict(visitor_service),
        externally_assumed_rescue_service=asdict(rescue_service),
        conditional_minimum_cost_rescue=asdict(selected_rescue) if selected_rescue else None,
        conditional_logistics_selection=selection["status"],
        unmet_inputs=["safe complete gait-model trip","full rental measured energy/time",
                      "real arrival timestamps and rescue concurrency","actual cost data"],
        note="A logistics-feasible pool is not a physically validated dispatch recommendation. No current route is certified for this frozen layout."))
    print("E10 conditional logistics complete",flush=True)


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument("stage",choices=("optimization","deployment"))
    stage=parser.parse_args().stage
    if stage=="optimization":optimization()
    else:deployment()
