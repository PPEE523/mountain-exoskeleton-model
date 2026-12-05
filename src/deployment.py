"""Finite-scenario fleet decisions with dedicated tourist and rescue pools."""
from dataclasses import dataclass
from heapq import heappop, heappush
from math import isfinite

from src.joint_design import pareto


@dataclass(frozen=True)
class Service:
    """One complete rental or mission, from dispatch until return."""
    hours: float
    replenish_Wh: float
    discharged_Wh: float
    human_benefit_Wh: float | None
    risk: float

    @classmethod
    def from_trip(cls, assisted, unaided, *, hours, additional_hours,
                  additional_net_Wh, additional_discharge_Wh, additional_benefit_Wh,
                  risk, reserve, additional_minimum_Wh):
        """Use a complete matched route and explicit accounting for all other time.

        additional_minimum_Wh is the lowest battery level in the other portions;
        it can be the arrival energy when the interval uses no battery.
        """
        if ("arrival" not in assisted["event"].split("+") or assisted["trip_mode"] not in ("C", "D")
                or not 0 <= reserve <= 1 or assisted["coverage"] < 1-1e-8
                or not isfinite(assisted["peak_Nm"]) or assisted["peak_Nm"] > 120.+1e-7):
            raise ValueError("require completed task and represented active torque feasibility")
        benefit = None
        if unaided is not None:
            if ("arrival" not in unaided["event"].split("+") or unaided["trip_mode"] != "N"
                    or assisted["task_identity"] != unaided["task_identity"]
                    or abs(assisted["distance"]-unaided["distance"]) > 1e-6
                    or abs(assisted["ascent"]-unaided["ascent"]) > 1e-6):
                raise ValueError("the unaided reference must finish the same task")
            benefit = unaided["human_Wh"]-assisted["human_Wh"]+additional_benefit_Wh
        if not all(isfinite(x) for x in (hours, additional_hours, additional_net_Wh, additional_discharge_Wh)):
            raise ValueError("require finite full-service data")
        start_Wh = assisted["remaining_Wh"] + assisted["used_Wh"]
        capacity = assisted["capacity_Wh"]
        net = assisted["used_Wh"] + additional_net_Wh
        floor = reserve*capacity
        if (abs(start_Wh-capacity) > 1e-6 or not -1e-6 <= additional_hours <= hours
                or abs(assisted["minutes"]/60+additional_hours-hours) > 1e-6
                or not 0 <= net <= capacity-floor+1e-6 or additional_discharge_Wh < 0
                or min(assisted["minimum_Wh"], additional_minimum_Wh) < floor-1e-6
                or not isfinite(additional_minimum_Wh) or additional_minimum_Wh > capacity):
            raise ValueError("require full dispatch charge, full service duration and reserve data")
        return cls(hours, net, assisted["discharged_Wh"]+additional_discharge_Wh, benefit, risk)

    def __post_init__(self):
        values = (self.hours, self.replenish_Wh, self.discharged_Wh, self.risk)
        if (not all(isfinite(x) for x in values) or self.hours <= 0
                or (self.human_benefit_Wh is not None and not isfinite(self.human_benefit_Wh))
                or not 0 <= self.replenish_Wh <= self.discharged_Wh or self.risk < 0):
            raise ValueError("invalid full-service accounting")


@dataclass(frozen=True)
class Pool:
    devices: int
    spare_packs: int
    chargers: int

    def __post_init__(self):
        if any(type(n) is not int or n < 0 for n in (self.devices, self.spare_packs, self.chargers)):
            raise ValueError("inventory counts must be nonnegative integers")


@dataclass(frozen=True)
class Turnover:
    charger_W: float
    charger_eta: float
    transport_h: float
    inspection_h: float = 0.
    preparation_h: float = 0.

    def __post_init__(self):
        if (not all(isfinite(x) for x in vars(self).values())
                or self.charger_W <= 0 or not 0 < self.charger_eta <= 1
                or min(self.transport_h, self.inspection_h, self.preparation_h) < 0):
            raise ValueError("invalid turnover parameters")


@dataclass(frozen=True)
class Cost:
    # Annualized purchase costs are separate for bare frame, pack and port.
    device_annual: float
    battery_annual: float
    charger_annual: float
    maintenance_annual: float
    electricity_kWh: float
    battery_wear_kWh: float
    labor_annual: float
    labor_trip: float
    transfer_trip: float
    rental_price: float = 0.

    def __post_init__(self):
        if any(not isfinite(x) or x < 0 for x in vars(self).values()):
            raise ValueError("costs must be finite and nonnegative")


@dataclass(frozen=True)
class Request:
    hour: float
    service: Service
    count: int = 1


@dataclass(frozen=True)
class Day:
    days: float
    tourist: tuple
    rescue: tuple
    tourist_unavailable: int = 0
    rescue_unavailable: int = 0


def run_day(pool, requests, turnover, *, unavailable=0, close_h=None,
            response_h=None, next_ready_h=24.):
    """Single-station FCFS; return/transfer precede battery swap and port queue."""
    if type(unavailable) is not int or unavailable < 0:
        raise ValueError("unavailable count must be a nonnegative integer")
    if (not isfinite(next_ready_h) or next_ready_h <= 0
            or any(x is not None and (not isfinite(x) or x < 0) for x in (close_h, response_h))):
        raise ValueError("invalid time horizon")
    effective = max(0, pool.devices-unavailable)
    devices = [0.]*effective
    packs = [0.]*(effective+pool.spare_packs)
    chargers = [0.]*pool.chargers
    returned = []
    requested = served = shortage = 0
    grid = discharge = benefit = risk = 0.
    sequence = 0

    def charge_returns(until):
        while returned and returned[0][0] <= until:
            t, _, Wh = heappop(returned)
            if Wh == 0:
                heappush(packs, t)
            elif chargers:
                start = max(t, heappop(chargers))
                ready = start + Wh/(turnover.charger_eta*turnover.charger_W)
                heappush(chargers, ready)
                heappush(packs, ready)

    for request in sorted(requests, key=lambda r: r.hour):
        t, service, count = request.hour, request.service, request.count
        if not isfinite(t) or not 0 <= t < next_ready_h or type(count) is not int or count < 1:
            raise ValueError("invalid request")
        if close_h is not None and service.human_benefit_Wh is None:
            raise ValueError("visitor service requires a matched physical benefit estimate")
        charge_returns(t)
        requested += count
        # Rescue teams require the full simultaneous batch. Rentals are divisible.
        available = min(sum(q <= t for q in devices), sum(q <= t for q in packs))
        can_serve = min(count, available)
        if close_h is not None and t+turnover.preparation_h+service.hours > close_h:
            can_serve = 0
        if response_h is not None and (can_serve < count or turnover.preparation_h > response_h):
            can_serve = 0
        shortage += count-can_serve
        for _ in range(can_serve):
            heappop(devices)
            heappop(packs)
            end = t+turnover.preparation_h+service.hours+turnover.transport_h
            heappush(devices, end+turnover.inspection_h)
            heappush(returned, (end, sequence, service.replenish_Wh))
            sequence += 1
            grid += service.replenish_Wh/turnover.charger_eta
            discharge += service.discharged_Wh
            benefit += service.human_benefit_Wh if service.human_benefit_Wh is not None else 0.
            risk += service.risk
        served += can_serve
    charge_returns(float("inf"))
    dawn_ready = (len(packs) == effective+pool.spare_packs and
                  max((*devices, *packs), default=0.) <= next_ready_h)
    return dict(requested=requested, served=served, shortage=shortage, grid_Wh=grid,
                discharged_Wh=discharge, benefit_Wh=benefit, risk=risk, dawn_ready=dawn_ready)


def annual_cost(pool, sums, cost):
    return ((cost.device_annual+cost.maintenance_annual)*pool.devices
            +cost.battery_annual*(pool.devices+pool.spare_packs)
            +cost.charger_annual*pool.chargers+cost.labor_annual
            +cost.electricity_kWh*sums["grid_Wh"]/1000
            +cost.battery_wear_kWh*sums["discharged_Wh"]/1000
            +(cost.labor_trip+cost.transfer_trip)*sums["served"])


def assess_fleet(tourist, rescue, days, *, visitor_turnover, rescue_turnover,
                 visitor_cost, rescue_cost, close_h, response_h, epsilon_R,
                 min_service_fraction=0., min_rescue_availability=0.,
                 max_operation_risk=float("inf"), next_ready_h=24.):
    days = tuple(days)
    if (not days or any(not isfinite(d.days) or d.days <= 0 for d in days)
            or not 0 <= epsilon_R <= 1 or not 0 <= min_service_fraction <= 1
            or not 0 <= min_rescue_availability <= 1
            or not max_operation_risk >= 0):
        raise ValueError("invalid fleet decision inputs")
    totals = [{k: 0. for k in ("requested", "served", "grid_Wh", "discharged_Wh", "benefit_Wh", "risk")}
              for _ in range(2)]
    visitor_ready = rescue_ready = True
    short_days = available_device_days = 0.
    for day in days:
        visitor_sample = run_day(tourist, day.tourist, visitor_turnover, unavailable=day.tourist_unavailable,
                                 close_h=close_h, next_ready_h=next_ready_h)
        rescue_sample = run_day(rescue, day.rescue, rescue_turnover, unavailable=day.rescue_unavailable,
                                response_h=response_h, next_ready_h=next_ready_h)
        short_days += day.days*(rescue_sample["shortage"] > 0)
        available_device_days += day.days*max(0, rescue.devices-day.rescue_unavailable)
        visitor_ready &= visitor_sample["dawn_ready"]
        rescue_ready &= rescue_sample["dawn_ready"]
        for sample, aggregate in zip((visitor_sample, rescue_sample), totals):
            for k in aggregate:
                aggregate[k] += day.days*sample[k]
    t, r = totals
    cost_t, cost_r = annual_cost(tourist, t, visitor_cost), annual_cost(rescue, r, rescue_cost)
    profit = t["served"]*visitor_cost.rental_price-cost_t-cost_r
    days_total = sum(d.days for d in days)
    rescue_shortage = short_days/days_total
    rescue_availability = available_device_days/(days_total*rescue.devices) if rescue.devices else 0.
    rescue_feasible = (rescue_ready and rescue_shortage <= epsilon_R
                       and rescue_availability >= min_rescue_availability)
    service = t["served"]/t["requested"] if t["requested"] else 1.
    physical = t["benefit_Wh"]
    operation_risk = t["risk"]+r["risk"]
    return dict(tourist=tourist, rescue=rescue, visitors=t, missions=r, rescue_cost=cost_r,
                cost=cost_t+cost_r, profit=profit, served=t["served"], physical_Wh=physical,
                operation_risk=operation_risk, shortage_probability=rescue_shortage,
                rescue_availability=rescue_availability, rescue_feasible=rescue_feasible,
                feasible=visitor_ready and rescue_feasible and service >= min_service_fraction
                and operation_risk <= max_operation_risk,
                objective=(-profit, -t["served"], -physical, operation_risk))


def select_fleet(assessments):
    """Rescue is a stand-alone minimum-cost service decision; tourist choice is Pareto."""
    rows = tuple(assessments)
    rescue_rows = [r for r in rows if r["rescue_feasible"]]
    if not rescue_rows:
        return dict(status="no_feasible_rescue", rescue=[], frontier=[])
    cheapest = min(r["rescue_cost"] for r in rescue_rows)
    rescue_options = list(dict.fromkeys(r["rescue"] for r in rescue_rows if r["rescue_cost"] == cheapest))
    feasible = [r for r in rows if r["rescue_cost"] == cheapest and r["feasible"]]
    return dict(status="feasible" if feasible else "no_feasible_tourist_fleet",
                rescue=rescue_options, frontier=pareto(feasible))
