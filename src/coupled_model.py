"""Phase-resolved uphill dynamics on the existing metabolic/fatigue model."""
from dataclasses import dataclass
from math import isfinite, radians, sin, tan

import numpy as np
from scipy.integrate import solve_ivp

from src.energy_accounting import battery_power_from_components, metabolic_power
from src.biomechanics import assist_basis, power_coefficients, safe_interval
from src.model import common, config


@dataclass(frozen=True)
class Drive:
    eta: float = common["efficiency"]
    kappa_minus: float = 0.
    charge_limit_W: float = 0.
    idle_W: float = common["idle_power_W"]

    def __post_init__(self):
        if not np.isfinite((self.eta, self.kappa_minus, self.charge_limit_W, self.idle_W)).all():
            raise ValueError("drive constants must be finite")
        if not 0 < self.eta <= 1 or self.kappa_minus < -1:
            raise ValueError("invalid drive conversion")
        if self.charge_limit_W < 0 or self.idle_W < 0:
            raise ValueError("invalid electrical limits")

    def power(self, plus, minus, energy, capacity):
        """Net battery watts (positive discharge); rejected recovery dissipates."""
        requested = battery_power_from_components(
            plus, minus, self.eta, max(0., -self.kappa_minus), self.idle_W,
            braking_cost=max(0., self.kappa_minus),
        )
        if self.kappa_minus >= 0:
            return requested
        charge_limit = self.charge_limit_W if energy < capacity else 0.
        return max(-charge_limit, requested)


def simulate_coupled(ref, user, route, mode="D", mass=2.5, soc=1., gain=1.,
                     phase=0., alpha=1., layout="hip", reserve=0., safe=False,
                     stair_cost=0., reference_power=5., repeats=1, rtol=1e-7,
                     controller=None, *, phase_error=0., task_pace=False,
                     drive=Drive(), budget=False, control_minutes=1.,
                     negative_cap_W=np.inf, fatigue_cap=1., actuator_torque_caps=None,
                     carried_load_kg=None, initial_fatigue=None, record=False,
                     negative_work_cost=None, phase_penalty_gain=0.):
    """Angles in degrees, phase offsets in cycles, time in min, energy in Wh."""
    if (mode not in ("N", "P", "C", "D") or not 0 <= reserve <= 1 or not 0 <= soc <= 1
            or not 0 < fatigue_cap <= common["fatigue_limit"]
            or not np.isfinite((mass, gain, phase, alpha, stair_cost, reference_power,
                                phase_error, rtol, control_minutes)).all()
            or min(mass, reference_power, rtol, control_minutes) <= 0
            or min(gain, alpha, stair_cost, negative_cap_W) < 0 or np.isnan(negative_cap_W)
            or not isinstance(repeats, int) or repeats < 1):
        raise ValueError("invalid scenario")
    if budget and (not safe or drive.kappa_minus < 0):
        raise ValueError("lookahead requires safety projection and a non-regenerative drive")
    coeff = (.10, .40, .30, .20) if controller is None else tuple(controller)
    if len(coeff) != 4 or not np.isfinite(coeff).all():
        raise ValueError("controller needs four finite coefficients")
    person = config["users"][user]
    body = person["body_mass_kg"]
    payload = person["carried_load_kg"] if carried_load_kg is None else carried_load_kg
    fatigue_start = person["initial_fatigue"] if initial_fatigue is None else initial_fatigue
    if not isfinite(payload) or payload < 0 or not 0 <= fatigue_start <= 1:
        raise ValueError("invalid carried load or initial fatigue")
    load = payload if mode == "N" else payload + common["exo_mass_kg"] + mass
    active = mode in ("C", "D")
    capacity = common["battery_density_Wh_kg"] * mass
    initial = capacity * soc if active else 0.
    floor = reserve * capacity
    rest = common["resting_metabolic_rate_W_kg"] * body
    v, bout, pause = 1., 30., 5.
    if task_pace:
        v, bout, pause = (person["task_speed_m_s"], person["walk_minutes"], person["rest_minutes"])
    lim = common["joint_net_torque_limit_Nm"]
    max_power = common["assist_avg_power_cap_W_kg"] * body
    torque_caps = np.asarray(actuator_torque_caps if actuator_torque_caps is not None else
                             [common["assist_peak_torque_cap_Nm"]]*3, dtype=float)
    if torque_caps.shape != (3,) or not np.isfinite(torque_caps).all() or np.any(torque_caps < 0):
        raise ValueError("provide nonnegative hip, knee and ankle torque limits")
    beta = common["assist_metabolic_gain"]
    negative_cost = common["mismatch_loss_coefficient"] if negative_work_cost is None else negative_work_cost
    if any(not isfinite(value) or value < 0 for value in (negative_cost, phase_penalty_gain)):
        raise ValueError("metabolic penalties must be finite and nonnegative")

    def activity(slope, height, external):
        angle = radians(slope)
        gravity = (body + external) * common["g_m_s2"] * v * sin(angle)
        base = (1.5*body + 2*(body+external)*(external/body)**2
                + (body+external)*(1.5*v*v + .35*v*100*tan(angle)))
        return base - rest + stair_cost*height/.15*gravity, gravity

    def physical_limit(basis, plus, minus, power_limit):
        peak_basis = np.max(abs(basis), axis=1)
        actuated = peak_basis > 0
        if not actuated.any():
            return 0.
        torque_limit = np.min(torque_caps[actuated]/peak_basis[actuated])
        return min(torque_limit, power_limit/plus if plus > 0 else np.inf,
                   negative_cap_W/minus if minus > 0 else np.inf)

    def segment_data(seg):
        slope, height = seg["slope_deg"], seg["step_height_m"]
        terrain = seg["terrain"]
        curves, status = ref.segment(terrain, slope, height)
        demand_met, gravity = activity(slope, height, load)
        power_limit = max(0., min(max_power, gravity))
        if curves is None:
            return demand_met, power_limit, None, status
        demand = curves[:, 0] * (body + alpha*load)
        omega = curves[:, 1]
        demand_plus, _ = power_coefficients(demand, omega)
        power_limit = min(power_limit, demand_plus)
        basis = assist_basis(curves, terrain, phase + phase_error, layout) if active else np.zeros_like(demand)
        nominal = assist_basis(curves, terrain, phase, layout) if active else basis
        pos, neg = power_coefficients(basis, omega)
        pos0, neg0 = power_coefficients(nominal, omega)
        upper = physical_limit(basis, pos, neg, power_limit)
        interval = safe_interval(demand, basis, lim, upper)
        nominal_upper = physical_limit(nominal, pos0, neg0, power_limit)
        future = safe_interval(demand, nominal, lim, nominal_upper)
        future_W = None if future is None else drive.power(future[0]*pos0, future[0]*neg0, 0., capacity)
        return demand_met, power_limit, (demand, basis, pos, neg, pos0, neg0, upper,
                                        interval, nominal_upper, future_W), status

    segments = config["routes"][route]["segments"] * repeats
    # Fixed geometry, pulse basis and safety interval reused across rest/control steps.
    prepared = [segment_data(seg) for seg in segments]
    # F, E, W_h, W_+, W_-, overload minutes, integrated joint excess, W_mis,
    # matched nominal W_h, discharged Wh, recovered Wh.
    y = np.array([fatigue_start, initial, *([0.]*9)])
    distance = ascent = elapsed = walked = covered = boundary = peak = 0.
    total_distance = sum(seg["length_m"] for seg in segments)
    minimum_energy = initial
    peak_proposal = peak_infeasible = 0.
    dead_increment = None
    stop_segment = None
    trajectory = []

    def metabolic(base, fatigue, plus, minus, error=0.):
        return metabolic_power(rest, base, fatigue, common["fatigue_metabolic_feedback"],
                               plus, beta, minus, negative_cost, error, phase_penalty_gain)

    def result(event):
        output = dict(event=event, trip_mode=mode,
                    task_identity=(user, route, task_pace, repeats, stair_cost, reference_power,
                                   payload, fatigue_start),
                    distance=distance, ascent=ascent, minutes=elapsed,
                    route_distance=total_distance, fatigue=float(y[0]),
                    remaining_Wh=float(y[1]), minimum_Wh=minimum_energy,
                    capacity_Wh=capacity, human_Wh=float(y[2]),
                    human_net_Wh=max(0., float(y[2])-rest*elapsed/60), used_Wh=float(initial-y[1]),
                    positive_Wh=float(y[3]), negative_Wh=float(y[4]),
                    net_mechanical_Wh=float(y[3]-y[4]), overload_minutes=float(y[5]),
                    joint_excess_minutes=float(y[6]), mismatch_Wh=float(y[7]),
                    nominal_Wh=float(y[8]), discharged_Wh=float(y[9]), recovered_Wh=float(y[10]),
                    peak_Nm=peak if covered else float("nan"),
                    proposal_peak_Nm=peak_proposal if covered or stop_segment is not None else float("nan"),
                    infeasible_min_excess=peak_infeasible,
                    coverage=covered/distance if distance else 0.,
                    boundary_m=boundary, stop_segment=stop_segment,
                    depletion_penalty=dead_increment)
        if record:
            output["trajectory"] = trajectory
        return output

    def depletion_loss(seg, state):
        fatigue = state[0]
        no_device = activity(seg["slope_deg"], seg["step_height_m"], payload)[0]
        with_device = activity(seg["slope_deg"], seg["step_height_m"], load)[0]
        power_no = metabolic(no_device, fatigue, 0., 0.)
        return max(0., (metabolic(with_device, fatigue, 0., 0.) - power_no) / power_no)

    if active and initial <= floor:
        if not reserve:
            dead_increment = depletion_loss(segments[0], y)
        return result("reserve" if reserve else "depletion")
    if y[0] >= fatigue_cap:
        return result("fatigue")

    def minimum_remaining(index, remaining, walked_now):
        """Forecast nominal minimum safe power and scheduled electronics consumption."""
        watt_minutes = future_walk = 0.
        for k in range(index, len(segments)):
            minutes = remaining if k == index else segments[k]["length_m"]/(60*v)
            if minutes <= 1e-9:
                continue
            profile = prepared[k][2]
            if profile is None or profile[-1] is None:
                return None
            watt_minutes += profile[-1] * minutes
            future_walk += minutes
        if future_walk > 0:
            breaks = max(0, int(np.ceil((walked_now+future_walk)/bout - 1e-12))-1)
            watt_minutes += breaks * pause * drive.idle_W
        return watt_minutes/60

    def fatigue_event(t, z):
        return fatigue_cap - z[0]

    def target_amplitude(z, slope, pos, power_limit):
        if pos <= 0 or not active:
            return 0.
        if mode == "C":
            u = .5*gain
        else:
            u = gain*(coeff[0]+coeff[1]*(slope-5)/25+coeff[2]*z[0]+coeff[3]*z[1]/capacity)
        return min(max_power*np.clip(u, 0., 1.), power_limit)/pos

    def energy_event(t, z):
        return z[1] - floor

    fatigue_event.terminal = energy_event.terminal = True
    fatigue_event.direction = energy_event.direction = -1
    events = [fatigue_event, energy_event] if active else [fatigue_event]

    for index, (seg, data) in enumerate(zip(segments, prepared)):
        slope = seg["slope_deg"]
        base, power_limit, profile, status = data
        remaining = seg["length_m"]/(60*v)
        while remaining > 1e-9:
            resting = bout-walked < 1e-9 and pause > 0
            if bout-walked < 1e-9 and not resting:
                walked = 0.
            if not resting and profile is None and safe:
                stop_segment = index
                return result("unsupported_terrain")
            if profile is not None:
                demand, basis, pos, neg, pos0, neg0, upper, interval, nominal_upper, _ = profile
                if safe and interval is None and not resting:
                    stop_segment = index
                    proposal = min(upper, target_amplitude(y, slope, pos, power_limit))
                    peak_proposal = max(peak_proposal, float(np.max(abs(demand-proposal*basis))))
                    # Infimum safety violation under hardware constraints, for diagnostics only.
                    lo, hi = lim, max(lim, float(np.max(abs(demand))))
                    for _ in range(40):
                        mid = (lo+hi)/2
                        if safe_interval(demand, basis, mid, upper) is None:
                            lo = mid
                        else:
                            hi = mid
                    peak_infeasible = (hi/lim-1)
                    return result("torque_infeasible")
            duration = pause if resting else min(remaining, bout-walked)
            operating = interval if profile is not None and safe else None

            def command(z):
                if profile is None:
                    return 0., 0.
                proposed = target_amplitude(z, slope, pos, power_limit)
                limits = operating if operating is not None else (0., upper)
                return float(np.clip(proposed, *limits)), min(proposed, upper)

            held = None
            if budget and active and resting:
                forecast = minimum_remaining(index, remaining, 0.)
                if forecast is None:
                    stop_segment = index
                    return result("budget_reference_unavailable")
                if y[1] < floor + forecast + pause*drive.idle_W/60 - 1e-8:
                    stop_segment = index
                    return result("budget_infeasible")
            if budget and active and not resting:
                duration = min(duration, control_minutes)
                forecast = minimum_remaining(index, max(0., remaining-duration), walked+duration)
                if forecast is None:
                    stop_segment = index
                    return result("budget_reference_unavailable")
                budget_W = (y[1]-floor-forecast)*60/duration
                slope_W = pos/drive.eta + drive.kappa_minus*neg
                low, high = operating
                if budget_W < drive.idle_W + low*slope_W - 1e-8:
                    stop_segment = index
                    return result("budget_infeasible")
                if slope_W > 0:
                    high = max(low, min(high, (budget_W-drive.idle_W)/slope_W))
                operating = low, high
                held = command(y)

            def rates(t, z, force_full=False):
                if resting:
                    battery = drive.idle_W if active else 0.
                    return [-common["fatigue_recovery_per_min"]*z[0], -battery/60, rest/60,
                            0., 0., 0., 0., 0., rest/60, battery/60, 0.]
                amp, _ = held if held is not None else command(z)
                plus = amp*pos if profile is not None else 0.
                minus = amp*neg if profile is not None else 0.
                human = metabolic(base, z[0], plus, minus, phase_error)
                compare = human
                over = excess = 0.
                if profile is not None:
                    matched = min(amp, nominal_upper)
                    compare = metabolic(base, z[0], matched*pos0, matched*neg0)
                    joint_excess = np.maximum(abs(demand-amp*basis)/lim-1, 0.)
                    over = float(np.mean(np.any(joint_excess > 1e-10, axis=0)))
                    excess = float(joint_excess.sum(axis=0).mean())
                energy_for_drive = capacity if force_full else 0.
                electrical = drive.power(plus, minus, energy_for_drive, capacity) if active else 0.
                return [common["fatigue_accumulation_per_min"]*((human-rest)/(body*reference_power))
                        **common["fatigue_exponent"], -electrical/60, human/60, plus/60, minus/60,
                        over, excess, max(0., human-compare)/60, compare/60,
                        max(0., electrical)/60, max(0., -electrical)/60]

            # Regeneration uses sample-and-hold so the full-capacity crossing has
            # a fixed sign of electrical power on each walking interval.
            if active and not resting and drive.kappa_minus < 0:
                duration = min(duration, control_minutes)
                held = command(y)
            steps = []
            if active and not resting and drive.kappa_minus < 0:
                amp = held[0]
                requested = drive.power(amp*pos, amp*neg, 0., capacity) if profile is not None else drive.idle_W
                fill_time = (capacity-y[1])*60/(-requested) if requested < 0 else np.inf
                if fill_time < duration:
                    if fill_time > 0:
                        steps.append((fill_time, False))
                    steps.append((duration-max(0., fill_time), True))
            if not steps:
                steps.append((duration, False))

            dt = 0.
            for span, full in steps:
                if full:
                    y[1] = capacity
                sol = solve_ivp(lambda t, z: rates(t, z, full), (0, span), y, events=events,
                                rtol=rtol, atol=rtol*.01, max_step=1.)
                if not sol.success:
                    raise RuntimeError(sol.message)
                if record:
                    for local_time, state in zip(sol.t, sol.y.T):
                        derivatives = rates(local_time, state, full)
                        amp = (held if held is not None else command(state))[0] if not resting else 0.
                        advance = 0. if resting else 60*v*(dt+local_time)
                        net_peak = (float(np.max(abs(demand-amp*basis)))
                                    if profile is not None and not resting else float("nan"))
                        sample_time = elapsed+dt+float(local_time)
                        trajectory.append(dict(
                            minutes=sample_time, segment=index,
                            resting=resting, distance=distance+advance,
                            ascent=ascent+advance*sin(radians(slope)),
                            fatigue=float(state[0]), remaining_Wh=float(state[1]),
                            human_Wh=float(state[2]), human_net_Wh=max(0., float(state[2])-rest*sample_time/60),
                            positive_Wh=float(state[3]), net_mechanical_Wh=float(state[3]-state[4]),
                            negative_Wh=float(state[4]), human_W=60*float(derivatives[2]),
                            battery_W=-60*float(derivatives[1]),
                            positive_W=60*float(derivatives[3]),
                            negative_W=60*float(derivatives[4]), amplitude_Nm=float(amp),
                            peak_Nm=net_peak, reference_status=status))
                dt += sol.t[-1]
                y = sol.y[:, -1]
                minimum_energy = min(minimum_energy, float(np.min(sol.y[1])))
                if not resting and profile is not None:
                    for z in sol.y.T:
                        amp, proposal = held if held is not None else command(z)
                        peak = max(peak, float(np.max(abs(demand-amp*basis))))
                        peak_proposal = max(peak_proposal, float(np.max(abs(demand-proposal*basis))))
                if sol.status == 1:
                    break
            elapsed += dt
            if resting:
                walked = 0.
            else:
                ds = 60*v*dt
                distance += ds
                ascent += ds*sin(radians(slope))
                remaining -= dt
                walked += dt
                if profile is not None:
                    covered += ds
                    if status == "boundary":
                        boundary += ds
            if sol.status == 1:
                hits = []
                if y[0] >= fatigue_cap-1e-7:
                    hits.append("fatigue")
                if active and y[1] <= floor+1e-6:
                    hits.append("reserve" if reserve else "depletion")
                    if not reserve:
                        # During a scheduled rest both modes are at resting power.
                        dead_increment = 0. if resting else depletion_loss(seg, y)
                if distance >= total_distance-1e-7:
                    hits.append("arrival")
                return result("+".join(hits))
    return result("arrival")
