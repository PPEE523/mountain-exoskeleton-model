"""Event-based risk on shared finite scenarios, with explicit missing coverage."""
from math import isfinite, nan

from scipy.stats import spearmanr

RISKS = ("E", "G", "J")
BLOCKED = frozenset(("unsupported_terrain", "torque_infeasible", "budget_infeasible",
                     "budget_reference_unavailable"))


def trial_risks(trip, gait_tolerance, torque_limit=120.):
    """Return (event, severity) pairs; None means the risk cannot be evaluated."""
    if not isfinite(gait_tolerance) or gait_tolerance < 0 or not isfinite(torque_limit) or torque_limit <= 0:
        raise ValueError("invalid risk thresholds")
    terminal = set(trip["event"].split("+"))
    blocked = terminal & BLOCKED
    duration_known = not blocked
    covered = trip["coverage"] >= 1-1e-8
    zero_exposure = trip["distance"] <= 1e-8 and duration_known
    # Fatigue/arrival at the same instant are competing stops, not early depletion.
    if "depletion" in terminal and not {"arrival", "fatigue"}.intersection(terminal):
        energy = True, trip["depletion_penalty"]
    else:
        energy = (False, 0.) if duration_known else None
    gait = joint = None
    if covered and duration_known:
        dg = trip["mismatch_Wh"]/trip["nominal_Wh"] if trip["nominal_Wh"] > 0 else 0.
        dj = max(0., trip["peak_Nm"]/torque_limit-1.)
        gait, joint = (dg > gait_tolerance, dg), (dj > 1e-10, dj)
    elif zero_exposure:
        gait = joint = (False, 0.)
    elif trip["peak_Nm"] > torque_limit*(1+1e-10):
        # An observed violation proves occurrence; an uncovered segment can
        # still increase peak severity, so its full peak score is missing.
        joint = (True, None)
    return dict(E=energy, G=gait, J=joint)


def summarize_risks(trips, *, gait_tolerance, tolerances, weights=None):
    """Estimate risk and rank only complete, comparable finite scenario samples."""
    trips = tuple(trips)
    weights = tuple(1. for _ in trips) if weights is None else tuple(weights)
    if (not trips or len(weights) != len(trips)
            or any(not isfinite(w) or w <= 0 for w in weights)):
        raise ValueError("positive finite weights required for all trips")
    if set(tolerances) != set(RISKS) or any(not isfinite(t) or t <= 0 for t in tolerances.values()):
        raise ValueError("declare one positive tolerance per risk")
    records = [trial_risks(t, gait_tolerance) for t in trips]
    total = sum(weights)
    metrics = {}
    scores = {}
    for risk in RISKS:
        observed = [(r[risk], w) for r, w in zip(records, weights) if r[risk] is not None]
        known_weight = sum(w for _, w in observed)
        event_weight = sum(w for (event, _), w in observed if event)
        complete = len(observed) == len(records) and all(d is not None for (_, d), _ in observed)
        probability = event_weight/total if len(observed) == len(records) else nan
        weighted_severity = sum(w*d for (event, d), w in observed if event and d is not None)
        conditional = weighted_severity/event_weight if complete and event_weight else nan
        expectation = weighted_severity/total if complete else nan
        scores[risk] = expectation/tolerances[risk]
        score = scores[risk]
        level = ("unknown" if not isfinite(score) else "above_tolerance" if score > 1
                 else "at_tolerance" if score == 1 else "within_tolerance")
        metrics[risk] = dict(probability=probability, severity_given_event=conditional,
                             risk=expectation, normalized=score, level=level,
                             observed_weight=known_weight/total,
                             probability_bounds=(event_weight/total,
                                                 (total-known_weight+event_weight)/total))
    dominant = None
    if all(isfinite(s) for s in scores.values()):
        greatest = max(scores.values())
        dominant = tuple(r for r, s in scores.items() if greatest > 0 and abs(greatest-s) <= 1e-12)
    safety_failed = any("torque_infeasible" in t["event"]
                        or t["peak_Nm"] > 120.*(1+1e-10) for t in trips)
    safety_unknown = any(t["event"] in ("unsupported_terrain", "budget_reference_unavailable")
                         or (t["distance"] > 0 and t["coverage"] < 1-1e-8) for t in trips)
    priority = "joint_safety" if safety_failed else "insufficient_coverage" if safety_unknown else "compare_risk"
    return dict(metrics=metrics, dominant=dominant, priority=priority)


def operation_score(summary):
    """Worst relative performance risk after completeness and hard safety checks."""
    scores = [summary["metrics"][risk]["normalized"] for risk in RISKS]
    if summary["priority"] != "compare_risk" or not all(isfinite(x) for x in scores):
        raise ValueError("require complete, safety-admissible risk input for dispatch")
    return max(scores[:2])


def risk_sensitivity(trips, parameters, *, gait_tolerance):
    """Spearman screening on paired, equally weighted draws, by event and loss."""
    records = [trial_risks(t, gait_tolerance) for t in trips]
    rows = []
    for parameter, values in parameters.items():
        values = tuple(values)
        if len(values) != len(records) or any(not isfinite(x) for x in values):
            raise ValueError("each parameter needs a finite value for every trial")
        for risk in RISKS:
            observed = [(x, r[risk]) for x, r in zip(values, records) if r[risk] is not None]
            for measure in ("occurrence", "event_weighted_loss"):
                pairs = [(x, int(event) if measure == "occurrence" else (d if event else 0.))
                         for x, (event, d) in observed
                         if measure == "occurrence" or d is not None]
                rho = nan
                if len(pairs) > 2:
                    x, y = zip(*pairs)
                    if len(set(x)) > 1 and len(set(y)) > 1:
                        rho = float(spearmanr(x, y).statistic)
                rows.append(dict(parameter=parameter, risk=risk, measure=measure,
                                 observed=len(pairs), total=len(records), rho=rho))
    return rows
