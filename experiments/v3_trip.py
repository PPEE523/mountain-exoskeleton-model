"""Held-command trip simulation with an exact integrated fatigue and energy ledger."""
from dataclasses import dataclass
from math import exp, radians, sin, tan

import numpy as np

from experiments import m03_solver as legacy
from experiments.v3_control import (PHASE_GRIDS, Controller, Envelope, basis, raw_basis,
                                    realized_phase, requirements, sample_grid)
from model import common, config

EPS = 1e-8


@dataclass(frozen=True)
class Trip:
    speed: float = 1.
    walk: float = 30.
    pause: float = 5.
    initial_fatigue: float = .1
    reference: float = 5.
    fatigue_rate: float = .008
    recovery: float = .05
    beta: float = 2.
    eta: float = .625
    braking: float = 0.
    idle: float = 5.
    stair_cost: float = 0.
    soc: float = 1.
    reserve: float = .15
    load: tuple = (1., 1.)
    phase: tuple = (0., 0., 0.)
    step_minutes: float = 1.
    repeats: int = 1
    deadline: float = np.inf

    def __post_init__(self):
        finite = (self.speed, self.walk, self.pause, self.initial_fatigue, self.reference,
                  self.fatigue_rate, self.recovery, self.beta, self.eta, self.braking,
                  self.idle, self.stair_cost, self.soc, self.reserve, self.step_minutes, *self.load, *self.phase)
        if (not np.isfinite(finite).all() or min(self.speed, self.walk, self.reference,
                self.step_minutes, self.deadline) <= 0 or np.isnan(self.deadline)
                or self.repeats < 1 or int(self.repeats) != self.repeats
                or not 0 <= self.initial_fatigue <= 1 or not 0 < self.eta <= 1
                or not 0 <= self.soc <= 1 or not 0 <= self.reserve <= 1
                or min(self.pause, self.fatigue_rate, self.recovery, self.beta,
                       self.braking, self.idle, self.stair_cost, *self.load) < 0):
            raise ValueError('invalid trip inputs')


def activity(body, load, slope, speed, step_height=0., stair_cost=0.):
    grade = 100 * tan(radians(slope))
    return (1.5 * body + 2 * (body + load) * (load / body)**2
            + (body + load) * (1.5 * speed**2 + .35 * speed * grade)
            - common['resting_metabolic_rate_W_kg'] * body
            + stair_cost*step_height/.15*(body+load)*common['g_m_s2']*speed*sin(radians(slope)))


def fatigue_parameters(fatigue, base, relief, body, trip):
    intercept, slope = base - relief, .15 * base
    initial = max(0., intercept + slope * fatigue)
    coefficient = trip.fatigue_rate / (trip.reference * body)**1.5
    if fatigue >= 1.:
        return initial, slope, coefficient, 0.
    if initial == 0 or coefficient == 0:
        return initial, slope, coefficient, np.inf
    final = intercept + slope
    time = 2 * (1 - fatigue) / (coefficient * np.sqrt(initial * final)
                                * (np.sqrt(initial) + np.sqrt(final)))
    return initial, slope, coefficient, time


def fatigue_step(fatigue, rate, slope, coefficient, duration):
    factor = .5 * slope * coefficient * np.sqrt(rate) * duration
    integral = rate * duration / (1 - factor)
    delta = coefficient * rate**1.5 * duration * (1 - factor/2) / (1 - factor)**2
    return min(1., fatigue + delta), integral / 60


def schedule(segments, trip):
    """Yield explicit held walking intervals and rests, including rest at a segment boundary."""
    walked = elapsed = 0.
    for index, segment in enumerate(segments * trip.repeats):
        remaining = segment['length_m'] / (60 * trip.speed)
        while remaining > EPS and elapsed < trip.deadline - EPS:
            resting = walked >= trip.walk - EPS
            requested = trip.pause if resting else min(remaining, trip.walk - walked, trip.step_minutes)
            duration = min(requested, trip.deadline - elapsed)
            if duration > EPS:
                yield index, segment, resting, duration
            elapsed += duration
            if resting:
                walked = 0.
            else:
                walked += duration
                remaining -= duration


class RouteModel:
    def __init__(self, reference, user, route, design, *, nominal=False, independent=False,
                 errors=(-.05, 0., .05), margin=0., envelope=Envelope(), dense=False):
        self.user, self.route, self.design = user, route, design
        self.segments = config['routes'][route]['segments']
        self.curves = [reference.segment(s['terrain'], s['slope_deg'], s['step_height_m'])[0]
                       for s in self.segments]
        self.controller_options = dict(corners=((1., 1.),) if nominal else legacy.CORNERS,
            errors=(0.,) if nominal else errors, independent=independent, margin=margin,
            envelope=envelope, dense=dense)
        self.by_speed = {}
        self.controllers = self.controllers_at(1.)
        self.envelope = envelope
        self.dense = dense

    def controllers_at(self, speed):
        if speed not in self.by_speed:
            self.by_speed[speed] = [None if c is None else Controller(
                c, s, self.user, self.design, speed=speed, **self.controller_options)
                for s, c in zip(self.segments, self.curves, strict=True)]
        return self.by_speed[speed]

    def run(self, trip, mode='D', *, strategy='projection', lookahead=False,
            diagnostic=False, optimistic=False, record=False, synthetic_controls=False, fixed=None,
            relax_joint=False, preferred=None):
        if mode not in ('N', 'P', 'C', 'D'):
            raise ValueError('invalid device mode')
        active = mode in ('C', 'D')
        if trip.speed != 1. and (fixed is not None or preferred is not None):
            raise ValueError('precomputed commands are scoped to the 1 m/s reference run')
        controls = self.controllers_at(trip.speed) if active and not optimistic else self.controllers
        if relax_joint and (not diagnostic or lookahead):
            raise ValueError('joint relaxation is a physical diagnostic without operational lookahead')
        person = config['users'][self.user]
        body, payload = person['body_mass_kg'], person['carried_load_kg']
        device = self.design.device if mode != 'N' else 0.
        resting_W = common['resting_metabolic_rate_W_kg'] * body
        capacity = common['battery_density_Wh_kg'] * self.design.battery
        initial = charge = trip.soc * capacity if active and not optimistic else 0.
        floor = trip.reserve * capacity
        idle = trip.idle if active and not optimistic else 0.
        fatigue = trip.initial_fatigue
        time = distance = ascent = net_human = positive = negative = used = 0.
        phase_excess = phase_nominal = overload = overload_integral = phase_exposure = known_minutes = 0.
        peak = proposed = dead_severity = minimum = None
        positive_excess_max = max_executed_power = max_executed_battery = 0.
        physical_excess_minutes = 0.
        planned_peak_power = planned_peak_battery = 0.
        total = sum(s['length_m'] for s in self.segments) * trip.repeats
        trajectory = []
        battery_options = dict(eta=trip.eta, braking=trip.braking, idle=idle)

        def output(event, stop=None):
            return dict(event=event, stop_segment=stop, distance_m=distance, ascent_m=ascent, mode=mode,
                        task_identity=(self.user, self.route, trip.speed, trip.walk, trip.pause,
                                       trip.deadline, trip.repeats, trip.stair_cost),
                        route_distance_m=total, minutes=time, fatigue=fatigue, remaining_Wh=charge,
                        human_Wh=net_human+resting_W*time/60, human_net_Wh=net_human, positive_Wh=positive,
                        negative_Wh=negative, used_Wh=used, energy_balance_Wh=initial-charge-used,
                        peak_Nm=peak, proposed_peak_Nm=proposed, dead_load_severity=dead_severity,
                        gait_loss_Wh=phase_excess, gait_nominal_Wh=phase_nominal,
                        overload_minutes=overload, overload_excess_Nm_min=overload_integral,
                        overload_phase_minutes=phase_exposure,
                        executed_max_positive_W=max_executed_power,
                        executed_max_battery_W=max_executed_battery,
                        executed_positive_cap_excess_W=positive_excess_max,
                        executed_physical_excess_minutes=physical_excess_minutes,
                        plan_worst_positive_W=planned_peak_power, plan_worst_battery_W=planned_peak_battery,
                        known_exposure_minutes=known_minutes, minimum_budget_Wh=minimum,
                        trajectory=trajectory)

        if active and not optimistic and charge <= floor + EPS:
            if charge <= EPS:
                slope = self.segments[0]['slope_deg']
                worn = resting_W+max(0., (1+.15*fatigue)*activity(body, payload+device, slope, trip.speed))
                naked = resting_W+max(0., (1+.15*fatigue)*activity(body, payload, slope, trip.speed))
                dead_severity = max(0., (worn-naked)/naked)
            return output('depletion' if charge <= EPS else 'reserve')
        if fixed is not None and lookahead:
            raise ValueError('a fixed plan cannot use feedback lookahead')
        exposure_cache = {}
        intervals = list(schedule(self.segments, trip))
        suffix = np.zeros(len(intervals) + 1)
        if active and lookahead:
            watts = []
            for control in controls:
                status, amp = ('unsupported', None) if control is None else control.optimize(
                    'min_battery', **battery_options)
                watts.append(control.battery(amp, **battery_options) if amp is not None else np.nan)
            for i in range(len(intervals) - 1, -1, -1):
                index, _, resting, duration = intervals[i]
                suffix[i] = suffix[i + 1] + (idle if resting else watts[index % len(watts)]) * duration / 60
            minimum = float(suffix[0]) if np.isfinite(suffix[0]) else None
            if minimum is None:
                return output('budget_reference_unavailable')
            if charge - floor < minimum - EPS:
                return output('conservative_budget')
        for i, (index, segment, resting, duration) in enumerate(intervals):
            j = index % len(self.segments)
            curves, control = self.curves[j], controls[j]
            slope = segment['slope_deg']
            base = activity(body, payload + device, slope, trip.speed, segment['step_height_m'], trip.stair_cost)
            plus = minus = nom_plus = nom_minus = 0.
            actual_cap = None
            allowance = None
            dense_peak = None
            max_grid_plus = 0.
            plan_positive = plan_battery = 0.
            physical = True
            current_peak = None
            amp = np.zeros(3)
            if not resting:
                if optimistic:
                    # An upper bound grants ideal conversion of the rated and
                    # gravitational cap and does not assume a biological curve.
                    plus = max(0., min(self.design.cap_factor*body,
                                       legacy.gravity_power(body, payload+device, slope, trip.speed)))
                    nom_plus = plus
                elif active or not synthetic_controls:
                    if curves is None:
                        return output('unsupported_terrain', index+1)
                    demand = legacy.load_demands(curves, body, payload, device, (trip.load,))[0]
                    if active:
                        allowance = np.inf if not lookahead else max(0., (charge-floor-suffix[i+1])*60/duration)
                        cap = control.problem.pcap
                        cp = control.nominal_cp
                        weights = (cp > 1e-12).astype(float)
                        weights /= max(weights.sum(), 1.)
                        fraction = .5 if mode == 'C' else np.clip(.1+.4*(slope-5)/25
                                                                  +.3*fatigue+.2*charge/capacity, 0., 1.)
                        target = np.divide(fraction*cap*weights, cp, out=np.zeros(3), where=cp > 1e-12)
                        cached = preferred[j] if preferred is not None else None
                        if cached is not None and control.battery(cached, **battery_options) <= allowance + EPS:
                            status, amp = 'feasible', cached
                        else:
                            status, amp = (fixed[j] if fixed is not None else
                            control.optimize(strategy, beta=trip.beta, target=target,
                                             price=.15+.3*(1-charge/capacity), allowance=allowance,
                                             relax_joint=relax_joint, **battery_options))
                        if amp is None:
                            return output(status, index+1)
                        if self.dense:
                            plan_positive = control.bounded_positive(amp)
                            plan_battery = control.battery(amp,**battery_options)
                            if (plan_positive>control.problem.pcap+legacy.TOL or plan_battery>allowance+legacy.TOL
                                    or (not relax_joint and (control.lower is None or
                                        np.any(amp<control.lower-legacy.TOL) or np.any(amp>control.upper+legacy.TOL)))):
                                return output('solver_unknown', index+1)
                        if j not in exposure_cache:
                            wav = basis(curves, segment['terrain'], self.design, trip.phase)
                            cp, cm = legacy.coefficients(wav, curves[:, 1])
                            actual_cap = legacy.positive_cap(demand, curves[:, 1], body, payload+device,
                                                            slope, self.design.cap_factor, speed=trip.speed)
                            refined = []
                            if self.dense:
                                phases = np.asarray(self.design.phases)+trip.phase
                                raw = raw_basis(curves, segment['terrain'], self.design)
                                for nodes in PHASE_GRIDS[1:]:
                                    b, p, n, w = realized_phase(curves, raw, phases, nodes)
                                    refined.append((b, p, n, sample_grid(demand, nodes), requirements(b[None], w)))
                            exposure_cache[j] = wav, cp, cm, actual_cap, requirements(wav[None], curves[:, 1]), refined
                        wav, cp, cm, actual_cap, loads, refined = exposure_cache[j]
                        plus, minus = float(cp@amp), float(cm@amp)
                        nom_plus, nom_minus = float(control.nominal_cp@amp), float(control.nominal_cm@amp)
                        req = loads * amp
                        physical = (plus <= actual_cap + legacy.TOL
                                    and minus <= self.envelope.negative_budget_W + legacy.TOL
                                    and np.all(req <= control.limits[:, None] + legacy.TOL)
                                    and np.all(abs(wav * amp[:, None]).max(axis=1) <= self.design.caps + legacy.TOL))
                        max_grid_plus = plus
                        max_grid_battery = trip.idle+plus/trip.eta+trip.braking*minus
                        for refined_b, refined_p, refined_n, refined_d, refined_loads in refined:
                            grid_plus, grid_minus = float(refined_p@amp), float(refined_n@amp)
                            max_grid_plus = max(max_grid_plus, grid_plus)
                            max_grid_battery = max(max_grid_battery, trip.idle+grid_plus/trip.eta+trip.braking*grid_minus)
                            refined_residual = abs(refined_d-refined_b*amp[:, None])
                            grid_peak = float(np.max(refined_residual))
                            dense_peak = grid_peak if dense_peak is None else max(dense_peak, grid_peak)
                            physical &= (grid_plus <= actual_cap + legacy.TOL
                                         and grid_minus <= self.envelope.negative_budget_W + legacy.TOL
                                         and np.all(refined_loads*amp <= control.limits[:, None]+legacy.TOL)
                                         and np.all(abs(refined_b*amp[:, None]).max(axis=1)
                                                    <= self.design.caps+legacy.TOL))
                        if self.dense:
                            physical &= max_grid_battery <= allowance+legacy.TOL
                    else:
                        wav = np.zeros_like(demand)
                        physical = True
                    residual = abs(demand - wav * amp[:, None])
                    current_peak = float(residual.max())
                    proposal_peak = max(current_peak, dense_peak) if dense_peak is not None else current_peak
                    proposed = proposal_peak if proposed is None else max(proposed, proposal_peak)
                    if not diagnostic and (not physical or proposal_peak > legacy.LIMIT + legacy.TOL):
                        return output('exposure_stress_rejected', index+1)
                    if active and refined:
                        residual = refined_residual
                        current_peak = proposal_peak
            power = 0. if optimistic else idle + plus/trip.eta + trip.braking*minus
            relief = trip.beta * plus - minus
            if resting:
                fatigue_stop = np.inf
            else:
                rate, span, coefficient, fatigue_stop = fatigue_parameters(fatigue, base, relief, body, trip)
            energy_stop = 60*(charge-floor)/power if active and power > 0 else np.inf
            dt = max(0., min(duration, fatigue_stop, energy_stop))
            if resting:
                fatigue *= exp(-trip.recovery*dt)
                if active and not optimistic:
                    phase_nominal += resting_W*dt/60
            else:
                new_fatigue, human = fatigue_step(fatigue, rate, span, coefficient, dt)
                if active and not optimistic:
                    # The two clipped powers are ordered for the entire interval
                    # because the state is held common and only relief changes.
                    nominal_relief = trip.beta*nom_plus - nom_minus
                    offset = relief - nominal_relief
                    # Integrate the second floor at the same actual fatigue path.
                    nominal = nominal_integral(fatigue, base, nominal_relief, rate, span, coefficient, dt)
                    phase_nominal += resting_W*dt/60 + nominal
                    phase_excess += max(0., human-nominal) if offset < 0 else 0.
                fatigue = new_fatigue
                ds = dt*trip.speed*60
                distance += ds
                ascent += ds*sin(radians(slope))
                net_human += human
                if current_peak is not None and dt > 0:
                    peak = current_peak if peak is None else max(peak, current_peak)
                    known_minutes += dt
                    if current_peak > legacy.LIMIT + legacy.TOL:
                        overload += dt
                        overload_integral += (current_peak-legacy.LIMIT)*dt
                        phase_exposure += dt*np.mean(np.any(residual > legacy.LIMIT + legacy.TOL, axis=0))
            charge -= power*dt/60
            if dt > 0 and active and not optimistic:
                max_executed_battery = max(max_executed_battery, power)
                if not resting:
                    planned_peak_power = max(planned_peak_power,plan_positive)
                    planned_peak_battery = max(planned_peak_battery,plan_battery)
                    max_executed_power = max(max_executed_power, max_grid_plus)
                    positive_excess_max = max(positive_excess_max, max_grid_plus-actual_cap)
                    if not physical:
                        physical_excess_minutes += dt
            used += power*dt/60
            positive += plus*dt/60
            negative += minus*dt/60
            time += dt
            if record:
                trajectory.append(dict(minutes=time, distance_m=distance, ascent_m=ascent,
                    remaining_Wh=charge, fatigue=fatigue, human_Wh=net_human+resting_W*time/60,
                    peak_Nm=current_peak, command_hip_Nm=amp[0], command_knee_Nm=amp[1],
                    command_ankle_Nm=amp[2], battery_W=power, interval_minutes=dt,
                    realized_positive_W=plus, realized_negative_W=minus, realized_positive_cap_W=actual_cap,
                    realized_dense_peak_Nm=dense_peak,
                    battery_allowance_W=allowance if allowance is not None and np.isfinite(allowance) else None,
                    resting=resting, segment=index+1))
            hits = []
            if fatigue_stop <= dt+EPS:
                hits.append('fatigue')
            if energy_stop <= dt+EPS:
                hits.append('reserve' if trip.reserve else 'depletion')
                if not trip.reserve:
                    worn = resting_W if resting else resting_W+max(0., (1+.15*fatigue)*base)
                    naked_base = activity(body, payload, slope, trip.speed, segment['step_height_m'], trip.stair_cost)
                    naked = resting_W if resting else resting_W+max(0., (1+.15*fatigue)*naked_base)
                    dead_severity = max(0., (worn-naked)/naked)
            if distance >= total-EPS:
                hits.append('arrival')
            if hits:
                return output('+'.join(hits), index+1)
        return output('deadline' if time >= trip.deadline-EPS else 'arrival')


def nominal_integral(fatigue, base, relief, rate, slope, coefficient, dt):
    """Exact integral of nominal-phase net power along the actual fatigue path."""
    nominal = (1+.15*fatigue)*base - relief
    factor = .5*slope*coefficient*np.sqrt(rate)
    if factor == 0:
        return max(0., nominal)*dt/60
    offset = nominal - rate
    if nominal + rate*((1-factor*dt)**-2-1) <= 0:
        return 0.
    if nominal < 0:
        start = -nominal / (factor*np.sqrt(-offset)*(np.sqrt(-offset)+np.sqrt(rate)))
    else:
        start = 0.
    return max(0., (dt-start)*(rate/((1-factor*dt)*(1-factor*start))+offset)/60)
