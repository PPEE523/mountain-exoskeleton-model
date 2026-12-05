"""Evaluate a declared finite design grid with common scenario draws."""
from dataclasses import dataclass
from math import isfinite

from src.coupled_model import Drive, simulate_coupled
from src.risk_framework import BLOCKED, summarize_risks


@dataclass(frozen=True)
class Design:
    mass: float
    controller: tuple
    nominal_phase: float
    layout: str


def evaluate_design(ref, design, draws, *, user, route, reserve, gait_tolerance,
                    tolerances, min_finish=1., fatigue_limit=1., drive=Drive(), budget=False):
    """Each draw is (weight, keyword overrides of declared scenario uncertainties)."""
    draws = tuple(draws)
    if not draws or not 0 <= min_finish <= 1 or not 0 < fatigue_limit <= 1 or not 0 <= reserve <= 1:
        raise ValueError("invalid decision assumptions")
    weights, cases = zip(*draws)
    if any(not isfinite(w) or w <= 0 for w in weights):
        raise ValueError("scenario weights must be positive and finite")
    allowed = {"soc", "phase_error", "alpha", "task_pace", "reference_power", "stair_cost",
               "carried_load_kg", "initial_fatigue"}
    if any(set(case)-allowed for case in cases):
        raise ValueError("scenario draws may not override the policy or constraints")
    trips = [simulate_coupled(ref, user, route, mass=design.mass, controller=design.controller,
                             phase=design.nominal_phase, layout=design.layout,
                             reserve=reserve, safe=True, drive=drive, budget=budget, fatigue_cap=fatigue_limit,
                             **(dict(task_pace=user == "R") | case))
             for case in cases]
    probability = lambda values: sum(w*x for w, x in zip(weights, values))/sum(weights)
    finish = [bool("arrival" in t["event"].split("+")) for t in trips]
    all_covered = all(t["distance"] <= 1e-8 or t["coverage"] >= 1-1e-8 for t in trips)
    admissible = all_covered and all(
        not (BLOCKED & set(t["event"].split("+")))
        and t["fatigue"] <= fatigue_limit+1e-7
        and (not isfinite(t["peak_Nm"]) or t["peak_Nm"] <= 120.+1e-7)
        and t["minimum_Wh"] >= reserve*t["capacity_Wh"]-1e-6
        for t in trips)
    # A zero-charge dispatch contributes to failure probability and E-risk.
    risk = summarize_risks(trips, gait_tolerance=gait_tolerance, tolerances=tolerances, weights=weights)
    p_finish = probability(finish)
    metrics = dict(p_finish=p_finish, ascent=probability(t["ascent"] for t in trips),
                   fatigue=probability(t["fatigue"] for t in trips),
                   R_E=risk["metrics"]["E"]["risk"], R_G=risk["metrics"]["G"]["risk"])
    events = sorted({event for trip in trips for event in trip["event"].split("+")})
    metrics["event_rates"] = {
        event: probability(event in t["event"].split("+") for t in trips) for event in events
    }
    if p_finish:
        for name in ("human_Wh", "used_Wh"):
            metrics[name] = probability(t[name] if ok else 0. for t, ok in zip(trips, finish))/p_finish
    else:
        metrics.update(human_Wh=float("nan"), used_Wh=float("nan"))
    # Tourist energy comparisons require identical completed scenario draws.
    required_finish = 1. if user == "T" else min_finish
    objective = ((metrics["human_Wh"], design.mass, metrics["used_Wh"], metrics["R_G"])
                 if user == "T" else
                 (-metrics["ascent"], -p_finish, metrics["fatigue"], metrics["R_E"]))
    feasible = (admissible and p_finish >= required_finish-1e-12
                and all(isfinite(x) for x in objective))
    return dict(design=design, metrics=metrics, risk=risk, trips=trips,
                admissible=admissible, feasible=feasible, objective=objective)


def pareto(rows):
    """All nondominated objective vectors, including tied designs."""
    rows = list(rows)
    return [a for a in rows if not any(
        all(x <= y for x, y in zip(b["objective"], a["objective"]))
        and any(x < y for x, y in zip(b["objective"], a["objective"]))
        for b in rows if b is not a)]


def compare_designs(rows, reference_policy):
    """Find both frontiers on the identical assessed design grid."""
    rows = tuple(rows)
    fixed = [r for r in rows if r["feasible"] and
             (r["design"].controller, r["design"].nominal_phase, r["design"].layout)
             == reference_policy]
    # One declared tie-break for selecting which pack to freeze.
    pack = min(fixed, key=lambda r: (r["objective"], r["design"].mass))["design"].mass if fixed else None
    pool = [r for r in rows if r["design"].mass == pack]
    return dict(joint=_selection(rows),
                sequential=_selection(pool) if pack is not None else
                dict(status="no_feasible_reference_pack", frontier=[], fallback=None),
                reference_mass=pack)


def search_designs(ref, designs, draws, *, reference_policy, **settings):
    """Run only the caller-provided candidates, with one common draw sequence."""
    designs, draws = tuple(designs), tuple(draws)
    if not designs:
        raise ValueError("declare a nonempty finite design grid")
    rows = [evaluate_design(ref, design, draws, **settings) for design in designs]
    return rows, compare_designs(rows, reference_policy)


def _selection(rows):
    feasible = [r for r in rows if r["feasible"]]
    if feasible:
        return dict(status="feasible", frontier=pareto(feasible), fallback=None)
    # Farthest demonstrated safe prefix per candidate's worst declared draw,
    # including zero-progress draws. This is a replan diagnostic only.
    candidates = []
    for row in rows:
        if not all(t["distance"] == 0 or (t["coverage"] >= 1-1e-8 and
                   t["peak_Nm"] <= 120.+1e-7) for t in row["trips"]):
            continue
        guaranteed = min(t["ascent"] for t in row["trips"])
        if guaranteed > 0:
            candidates.append((guaranteed, row["design"]))
    fallback = max(candidates, key=lambda x: (x[0], -x[1].mass), default=None)
    return dict(status="no_feasible_candidate", frontier=[], fallback=fallback)
