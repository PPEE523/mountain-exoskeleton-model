import json
from itertools import product
from math import radians, sin, tan
from pathlib import Path

from scipy.integrate import solve_ivp

config = json.loads((Path(__file__).resolve().parents[1] / "configs/scenarios.json").read_text(encoding="utf-8"))
common = config["common"]


def simulate(user, route, mode, mass=2.5, start_charge=1.0, gain=1.0,
             reserve=0.0, stair_cost=0.0, repeats=1, order=None,
             task_pace=False, reference_power=5.0, tolerance=1e-9):
    person = config["users"][user]
    body = person["body_mass_kg"]
    load = person["carried_load_kg"]
    active = mode in ("C", "D")
    if mode != "N":
        load += common["exo_mass_kg"] + mass
    capacity = common["battery_density_Wh_kg"] * mass
    resting_power = common["resting_metabolic_rate_W_kg"] * body
    speed, bout, pause = 1.0, 30.0, 5.0
    if task_pace:
        speed = person["task_speed_m_s"]
        bout, pause = person["walk_minutes"], person["rest_minutes"]
    segments = config["routes"][route]["segments"]
    if order is not None:
        segments = [seg for i in order for seg in segments if seg["macro_segment"] == i]

    # States integrated by the solver: fatigue, remaining Wh, human Wh.
    initial_energy = capacity * start_charge if active else 0.0
    state = [person["initial_fatigue"], initial_energy, 0.0]
    elapsed = distance = ascent = walked = 0.0

    def output(event):
        return dict(event=event, minutes=elapsed, distance=distance, ascent=ascent,
                    fatigue=state[0], human_Wh=state[2], used_Wh=initial_energy-state[1])

    def fatigue_event(t, y):
        return 1.0 - y[0]

    def energy_event(t, y):
        return y[1] - reserve * capacity

    fatigue_event.direction = energy_event.direction = -1
    fatigue_event.terminal = energy_event.terminal = True
    events = [fatigue_event, energy_event] if active else [fatigue_event]

    for seg in segments * repeats:
        angle = radians(seg["slope_deg"])
        gravity = (body + load) * 9.81 * speed * sin(angle)
        base = (1.5*body + 2*(body+load)*(load/body)**2
                + (body+load)*(1.5*speed**2 + 0.35*speed*100*tan(angle)))
        extra = stair_cost * (seg["step_height_m"]/0.15) * gravity
        activity = base - resting_power + extra
        remaining_walk = seg["length_m"] / (60*speed)
        while remaining_walk > 1e-10:
            at_rest = bout - walked < 1e-9
            duration = pause if at_rest else min(remaining_walk, bout-walked)

            def rates(t, y):
                fatigue, energy, _ = y
                if at_rest:
                    return [-0.05*fatigue, -5/60 if active else 0, resting_power/60]
                command = 0.0
                if mode == "C":
                    command = 0.5*gain
                elif mode == "D":
                    command = gain*(0.10 + 0.40*(seg["slope_deg"]-5)/25
                                    + 0.30*fatigue + 0.20*energy/capacity)
                assist = min(0.4*body*min(1.0, max(0.0, command)), gravity)
                human = max(resting_power,
                            resting_power + (1+0.15*fatigue)*activity - 2*assist)
                demand = (human-resting_power)/(reference_power*body)
                drain = (assist/0.625 + 5)/60 if active else 0
                return [0.008*demand**1.5, -drain, human/60]

            sol = solve_ivp(rates, (0, duration), state, events=events,
                            rtol=tolerance, atol=tolerance*0.01)
            if not sol.success:
                raise RuntimeError(sol.message)
            dt = sol.t[-1]
            state = sol.y[:, -1]
            elapsed += dt
            if at_rest:
                walked = 0.0
            else:
                ds = 60*speed*dt
                distance += ds
                ascent += ds*sin(angle)
                remaining_walk -= dt
                walked += dt
            if sol.status == 1:
                hits = []
                if abs(1-state[0]) < 1e-8:
                    hits.append("fatigue")
                if active and abs(state[1]-reserve*capacity) < 1e-7:
                    hits.append("reserve" if reserve else "depletion")
                if abs(distance-config["routes"][route]["length_m"]*repeats) < 1e-7:
                    hits.append("arrival")
                return output("+".join(hits))
    return output("arrival")


if __name__ == "__main__":
    for user, route in product(("T", "R"), ("S1", "S2", "S3")):
        row = [simulate(user, route, mode) for mode in "NPCD"]
        print(user, route, [(r["event"], round(r["ascent"], 1)) for r in row])

    masses = [1, 1.5, 2, 2.5, 3, 3.5, 4]
    for charge in (0.25, 1.0):
        feasible = {}
        for m, policy, gain in product(masses, "CD", (0.5, 1, 1.5, 2)):
            r = simulate("T", "S1", policy, mass=m, start_charge=charge,
                         gain=gain, reserve=0.15)
            if r["event"] in ("arrival", "reserve+arrival"):
                feasible[m, policy, gain] = r["human_Wh"]
        initial = [key for key in feasible if key[1:] == ("C", 1)]
        pack = min(initial, key=feasible.get)[0]
        sequential = min((k for k in feasible if k[0] == pack), key=feasible.get)
        joint = min(feasible, key=feasible.get)
        print(charge, sequential, feasible[sequential], joint, feasible[joint])
