"""Isolated M03 fixed-reference vector assistance; no changes to V2.0.

Torques are per side. Power coefficients already include both sides.
HiGHS solves the represented phase grid, never a continuous safety certificate.
"""
from dataclasses import dataclass
from itertools import product
from math import radians, sin, tan

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

from src.energy_accounting import metabolic_power
from src.biomechanics import assist_basis, shifted
from src.model import common, config

LIMIT = 120.
TOL = 1e-7
LAYOUTS = {"hip": (1, 0, 0), "hip_knee": (1, 1, 0),
           "hip_ankle": (1, 0, 1), "hip_knee_ankle": (1, 1, 1)}
CORNERS = tuple(product((.5, 1.5), repeat=2))


def templates(curves, terrain, layout, kind="positive", phases=(0., 0., 0.)):
    installed = np.asarray(LAYOUTS[layout], bool)
    q, w = curves[:, 0], curves[:, 1]
    if kind == "positive":
        b = np.where(q*w > 0, q, 0.)
        b[0] = assist_basis(curves, terrain, 0., "hip")[0]
    elif kind == "signed":
        b = q.copy()
    else:
        raise ValueError("unknown template")
    for j in range(3):
        b[j] /= max(float(np.max(abs(b[j]))), 1e-12)
        if not installed[j]:
            b[j] = 0.
    return np.array([shifted(v, phase) for v, phase in zip(b, phases)])


def coefficients(b, omega):
    p = b*omega
    return 2*np.maximum(p, 0.).mean(axis=1), 2*np.maximum(-p, 0.).mean(axis=1)


def load_demands(curves, body, payload, device, corners):
    return np.array([curves[:, 0]*(body+a*payload+e*device) for a, e in corners])


def gravity_power(body, external, slope, speed=1.):
    if not np.isfinite(speed) or speed <= 0:
        raise ValueError("walking speed must be finite and positive")
    return (body+external)*common["g_m_s2"]*speed*sin(radians(slope))


def positive_cap(demand, omega, body, external, slope, cap_factor=.4, *, speed=1.):
    gravity = gravity_power(body, external, slope, speed)
    biological = float(2*np.maximum(demand*omega, 0.).mean(axis=1).sum())
    return max(0., min(cap_factor*body, gravity, biological))


def ideal_bound(demand, omega, torque_caps, limit=LIMIT):
    """Bidirectional independent per-phase relaxation, no waveform restriction.

    Closest-to-zero torque in each residual-feasible interval minimizes both
    positive and negative work separately. Thus these minima are simultaneous.
    """
    caps = np.asarray(torque_caps)[:, None]
    lo = np.maximum(demand-limit, -caps)
    hi = np.minimum(demand+limit, caps)
    if np.any(lo > hi+1e-10):
        return dict(status="peak_infeasible", min_positive_W=None, min_negative_W=None)
    torque = np.maximum(lo, np.minimum(0., hi))
    cp, cm = coefficients(torque, omega)
    return dict(status="relaxed_feasible", min_positive_W=float(cp.sum()),
                min_negative_W=float(cm.sum()))


def _lp(c, matrix, rhs, bounds, equality=None):
    eq, erhs = (None, None) if equality is None else equality
    result = linprog(c, A_ub=np.asarray(matrix) if len(matrix) else None,
                     b_ub=np.asarray(rhs) if len(rhs) else None, bounds=bounds,
                     A_eq=eq, b_eq=erhs, method="highs",
                     options={"primal_feasibility_tolerance": 1e-8,
                              "dual_feasibility_tolerance": 1e-8})
    return result


class VectorProblem:
    """Same amplitude vector at every declared load corner and error scenario."""

    def __init__(self, demands, bases, omega, caps, power_caps, negative_cap=np.inf,
                 shared=False):
        self.d = np.asarray(demands, float)
        self.b = np.asarray(bases, float)
        self.w = np.asarray(omega, float)
        self.caps = np.asarray(caps, float)
        self.pcap = float(np.min(power_caps))
        self.ncap = negative_cap
        self.shared = shared
        if (self.d.ndim != 3 or self.b.ndim != 3 or self.d.shape[1:] != self.w.shape
                or self.b.shape[1:] != self.w.shape or self.w.shape[0] != 3
                or not np.isfinite(self.d).all() or not np.isfinite(self.b).all()
                or not np.isfinite(self.w).all() or not np.isfinite(self.caps).all()
                or min(self.caps) < 0 or not np.isfinite(self.pcap) or self.pcap < 0
                or np.isnan(negative_cap) or negative_cap < 0):
            raise ValueError("invalid vector problem")
        self.cp, self.cm = zip(*(coefficients(b, self.w) for b in self.b))
        self.cp, self.cm = np.array(self.cp), np.array(self.cm)
        peak = np.max(abs(self.b), axis=(0, 2))
        self.upper = np.divide(self.caps, peak, out=np.zeros(3), where=peak > 1e-12)
        self.power_matrix = list(self.cp)
        self.power_rhs = [self.pcap]*len(self.b)
        if np.isfinite(negative_cap):
            self.power_matrix.extend(self.cm)
            self.power_rhs.extend([negative_cap]*len(self.b))

    def equality(self, n=3):
        if not self.shared:
            return None
        # Legacy HK uses one amplitude on half-normalized hip/knee templates.
        active = np.flatnonzero(self.upper > 0.)
        if len(active) < 2:
            return None
        rows = np.zeros((len(active)-1, n))
        for row, j in zip(rows, active[1:]):
            row[active[0]], row[j] = 1., -1.
        return rows, np.zeros(len(rows))

    def residual(self, amplitude):
        r = self.d[:, None, :, :] - np.asarray(amplitude)[None, None, :, None]*self.b[None]
        index = np.unravel_index(np.argmax(abs(r)), r.shape)
        return float(abs(r[index])), index

    def safe_bounds(self, limit):
        low, high = np.zeros(3), self.upper.copy()
        dlow, dhigh = self.d.min(axis=0), self.d.max(axis=0)
        for b in self.b:
            for j in range(3):
                nz = abs(b[j]) > 1e-12
                if np.any(abs(dlow[j, ~nz]) > limit+1e-10) or np.any(abs(dhigh[j, ~nz]) > limit+1e-10):
                    return None
                for d in (dlow[j], dhigh[j]):
                    a, c = (d[nz]-limit)/b[j, nz], (d[nz]+limit)/b[j, nz]
                    if nz.any():
                        low[j] = max(low[j], float(np.minimum(a, c).max()))
                        high[j] = min(high[j], float(np.maximum(a, c).min()))
        if np.any(low > high+1e-10):
            return None
        return list(zip(low, np.maximum(low, high)))

    def solve(self, limit=LIMIT, objective="min_positive", target=None):
        bounds = self.safe_bounds(limit)
        if bounds is None:
            return dict(status="infeasible", reason="template_or_peak", amplitude=None)
        nominal = len(self.b)//2
        cost = self.cp[nominal] if objective == "min_positive" else -2*self.cp[nominal]+self.cm[nominal]
        matrix, rhs = list(self.power_matrix), list(self.power_rhs)
        if target is not None:
            # LP L1 projection, with unit amplitude weights. Not a Euclidean QP.
            cost = np.r_[np.zeros(3), np.ones(3)]
            matrix = [np.r_[row, np.zeros(3)] for row in matrix]
            for j in range(3):
                row = np.zeros(6)
                row[j], row[j+3] = 1., -1.
                matrix.extend([row, np.r_[-np.eye(3)[j], -np.eye(3)[j]]])
                rhs.extend([float(target[j]), -float(target[j])])
            bounds += [(0., None)]*3
        result = _lp(cost, matrix, rhs, bounds, self.equality(len(cost)))
        if not result.success:
            return dict(status="infeasible" if result.status == 2 else "unknown",
                        reason="shared_power_or_allocation" if result.status == 2 else result.message,
                        amplitude=None)
        a = result.x[:3]
        peak, index = self.residual(a)
        violation = max(0., peak-limit, float(np.max(self.cp@a-self.pcap)),
                        float(np.max(a-self.upper)), float(np.max(-a)))
        if np.isfinite(self.ncap):
            violation = max(violation, float(np.max(self.cm@a-self.ncap)))
        if violation > TOL:
            return dict(status="unknown", reason="postsolve_residual", amplitude=None)
        return dict(status="feasible", reason="", amplitude=a, peak=peak,
                    binding=index, positive_W=float(self.cp[nominal]@a),
                    negative_W=float(self.cm[nominal]@a), max_violation=violation)

    def minimax(self):
        matrix = [np.r_[row, 0.] for row in self.power_matrix]
        rhs = list(self.power_rhs)
        # Extremal demands suffice at each phase because residual is affine.
        dlow, dhigh = self.d.min(axis=0), self.d.max(axis=0)
        for b in self.b:
            for j in range(3):
                for sign, d in ((-1., dhigh[j]), (1., dlow[j])):
                    rows = np.zeros((self.w.shape[1], 4))
                    rows[:, j], rows[:, 3] = sign*b[j], -1.
                    matrix.extend(rows)
                    rhs.extend(sign*d)
        result = _lp([0., 0., 0., 1.], matrix, rhs,
                     list(zip(np.zeros(3), self.upper))+[(0., None)], self.equality(4))
        if not result.success:
            return dict(status="unknown", reason=result.message)
        peak, index = self.residual(result.x[:3])
        return dict(status="solved", peak=peak, amplitude=result.x[:3], binding=index,
                    objective_delta=abs(peak-result.x[3]))


@dataclass(frozen=True)
class Design:
    layout: str = "hip_ankle"
    battery: float = 1.
    hardware: float = 2.4
    ankle_cap: float = 54.
    kind: str = "positive"
    cap_factor: float = .4
    phases: tuple = (0., 0., 0.)

    @property
    def device(self):
        return common["exo_mass_kg"]+self.battery+self.hardware

    @property
    def caps(self):
        return np.array([30., 30., self.ankle_cap])*LAYOUTS[self.layout]


def problem(curves, terrain, slope, user, design, corners=((1., 1.),), errors=(0.,),
            shared=False):
    person = config["users"][user]
    body, payload = person["body_mass_kg"], person["carried_load_kg"]
    demands = load_demands(curves, body, payload, design.device, corners)
    bases = np.array([templates(curves, terrain, design.layout, design.kind,
                               tuple(p+e for p in design.phases)) for e in errors])
    power = [positive_cap(d, curves[:, 1], body, payload+design.device, slope, design.cap_factor)
             for d in demands]
    return VectorProblem(demands, bases, curves[:, 1], design.caps, power, shared=shared)


def activity(body, external, slope):
    rest = common["resting_metabolic_rate_W_kg"]*body
    base = (1.5*body+2*(body+external)*(external/body)**2
            +(body+external)*(1.5+.35*100*tan(radians(slope))))
    return base-rest


def simulate_vector(ref, user, route, design, mode="D", *, alpha=1., soc=1., reserve=0.,
                    robust=False, actual_error=0., errors=(-.05, 0., .05), eta=.625,
                    extra_idle=0., control_minutes=1., rtol=1e-8, record=True,
                    diagnostic_nonactive=False):
    """V2 fatigue/energy ODE and event semantics, isolated held vector LP control.

    No regeneration and no energy lookahead. Fixed robust A covers declared
    loads/errors on each control interval; actual error is used only in exposure.
    """
    if mode not in ("N", "P", "C", "D") or not (0 <= soc <= 1 and 0 <= reserve <= 1):
        raise ValueError("invalid dynamic scenario")
    if min(alpha, extra_idle) < 0 or not 0 < eta <= 1 or control_minutes <= 0:
        raise ValueError("invalid dynamic parameters")
    person = config["users"][user]
    body, payload = person["body_mass_kg"], person["carried_load_kg"]
    external = payload+(0. if mode == "N" else design.device)
    device = 0. if mode == "N" else design.device
    rest = common["resting_metabolic_rate_W_kg"]*body
    active = mode in ("C", "D")
    if diagnostic_nonactive and active:
        raise ValueError("diagnostic bypass is restricted to nonactive counterfactuals")
    capacity = 180*design.battery
    initial = capacity*soc if active else 0.
    idle = 5.+extra_idle if active else 0.
    floor = capacity*reserve
    # F, E, human Wh, positive Wh, negative Wh, discharged Wh
    y = np.array([person["initial_fatigue"], initial, 0., 0., 0., 0.])
    elapsed = distance = ascent = walked = boundary = peak = 0.
    trajectory = []
    segments = config["routes"][route]["segments"]
    total = sum(s["length_m"] for s in segments)
    stop = None

    def output(event):
        return dict(event=event, distance=distance, ascent=ascent, minutes=elapsed,
                    fatigue=float(y[0]), remaining_Wh=float(y[1]), used_Wh=float(initial-y[1]),
                    human_Wh=float(y[2]), human_net_Wh=float(y[2]-rest*elapsed/60),
                    positive_Wh=float(y[3]), negative_Wh=float(y[4]), discharged_Wh=float(y[5]),
                    peak_Nm=peak if distance else None, boundary_m=boundary, stop_segment=stop,
                    route_distance=total, trajectory=trajectory,
                    task_identity=(user, route, 1., 30., 5., payload),
                    energy_balance_Wh=float(initial-y[1]-y[5]), no_lookahead=True,
                    diagnostic_nonactive=diagnostic_nonactive)

    if active and initial <= floor:
        return output("reserve" if reserve else "depletion")
    prepared = []
    for seg in segments:
        curves, status = ref.segment(seg["terrain"], seg["slope_deg"], seg["step_height_m"])
        if curves is None:
            prepared.append((curves, status, None))
            continue
        if active:
            corners = CORNERS if robust else ((alpha, alpha),)
            p = problem(curves, seg["terrain"], seg["slope_deg"], user, design,
                        corners, errors if robust else (0.,))
        else:
            d = load_demands(curves, body, payload, device, ((alpha, alpha),))
            p = VectorProblem(d, np.zeros((1, 3, 100)), curves[:, 1], np.zeros(3), [0.])
        prepared.append((curves, status, p))

    def fatigue_event(t, state):
        return 1.-state[0]

    def energy_event(t, state):
        return state[1]-floor

    for event in (fatigue_event, energy_event):
        event.terminal, event.direction = True, -1
    events = (fatigue_event, energy_event) if active else (fatigue_event,)
    for index, (seg, (curves, status, p)) in enumerate(zip(segments, prepared), 1):
        remaining = seg["length_m"]/60
        base = activity(body, external, seg["slope_deg"])
        while remaining > 1e-9:
            resting = 30.-walked < 1e-9
            duration = 5. if resting else min(remaining, 30.-walked, control_minutes)
            amp = np.zeros(3)
            if not resting:
                if curves is None:
                    stop = index
                    return output("unsupported_terrain")
                if active:
                    u = .5 if mode == "C" else np.clip(.1+.4*(seg["slope_deg"]-5)/25
                                                       +.3*y[0]+.2*y[1]/capacity, 0., 1.)
                    cp = p.cp[len(p.b)//2]
                    weights = (cp > 1e-12).astype(float)
                    weights /= max(weights.sum(), 1.)
                    target = np.divide(u*p.pcap*weights, cp, out=np.zeros(3), where=cp > 1e-12)
                    sol = p.solve(target=target)
                else:
                    sol = (dict(status="feasible", amplitude=np.zeros(3))
                           if diagnostic_nonactive else p.solve())
                if sol["status"] != "feasible":
                    stop = index
                    return output("torque_infeasible" if sol["status"] == "infeasible" else "solver_unknown")
                amp = sol["amplitude"]
                actual_b = templates(curves, seg["terrain"], design.layout, design.kind,
                                     tuple(a+actual_error for a in design.phases)) if active else np.zeros((3, 100))
                actual_d = load_demands(curves, body, payload, device, ((alpha, alpha),))[0]
                this_peak = float(np.max(abs(actual_d-amp[:, None]*actual_b)))
                cp, cm = coefficients(actual_b, curves[:, 1])
                plus, minus = float(cp@amp), float(cm@amp)
                actual_limit = positive_cap(actual_d, curves[:, 1], body, external,
                                            seg["slope_deg"], design.cap_factor)
                # Stress evaluation stops before any unapproved exposure. The
                # controller's optimization has never used the actual error.
                if not diagnostic_nonactive and (this_peak > LIMIT+TOL or plus > actual_limit+TOL):
                    stop = index
                    return output("phase_stress_rejected")
            else:
                plus = minus = 0.
                this_peak = None
            battery = plus/eta+idle

            def rates(t, state):
                human = rest if resting else metabolic_power(rest, base, state[0], .15,
                                                              plus, 2., minus, 1., 0., 0.)
                fatigue = -.05*state[0] if resting else .008*((human-rest)/(5*body))**1.5
                return [fatigue, -battery/60, human/60, plus/60, minus/60, battery/60]

            ode = solve_ivp(rates, (0., duration), y, events=events, rtol=rtol,
                            atol=rtol*.01, max_step=1.)
            if not ode.success:
                raise RuntimeError(ode.message)
            if record:
                for t, z in zip(ode.t, ode.y.T):
                    ds = 0. if resting else 60*t
                    trajectory.append(dict(minutes=elapsed+float(t), segment=index, resting=resting,
                        distance=distance+ds, ascent=ascent+ds*sin(radians(seg["slope_deg"])),
                        fatigue=float(z[0]), remaining_Wh=float(z[1]), human_Wh=float(z[2]),
                        positive_W=plus, negative_W=minus, battery_W=battery,
                        hip_amplitude_Nm=float(amp[0]), knee_amplitude_Nm=float(amp[1]),
                        ankle_amplitude_Nm=float(amp[2]), peak_Nm=this_peak, reference_status=status))
            dt = float(ode.t[-1])
            y = ode.y[:, -1]
            elapsed += dt
            if resting:
                walked = 0.
            else:
                ds = 60*dt
                distance += ds
                ascent += ds*sin(radians(seg["slope_deg"]))
                walked += dt
                remaining -= dt
                peak = max(peak, this_peak)
                if status == "boundary":
                    boundary += ds
            if ode.status == 1:
                hits = []
                if y[0] >= 1.-1e-7:
                    hits.append("fatigue")
                if active and y[1] <= floor+1e-6:
                    hits.append("reserve" if reserve else "depletion")
                if distance >= total-1e-7:
                    hits.append("arrival")
                stop = index
                return output("+".join(hits))
    return output("arrival")
