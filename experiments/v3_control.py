"""V3 sampled waveform constraints and non-regenerative energy control.

Torque and instantaneous drive requirements are per side. Average positive
and negative mechanical power budgets are shared by all joints on both sides.
"""
from dataclasses import dataclass

import numpy as np

from experiments import m03_solver as legacy
from gait_coupling import shifted
from model import config


@dataclass(frozen=True)
class Envelope:
    positive_torque_Nm: float = np.inf
    negative_torque_Nm: float = np.inf
    positive_power_W: float = np.inf
    negative_power_W: float = np.inf
    torque_rate_Nm_cycle: float = np.inf
    negative_budget_W: float = np.inf

    def __post_init__(self):
        values = tuple(vars(self).values())
        if np.isnan(values).any() or min(values) < 0:
            raise ValueError("drive limits must be nonnegative")


def basis(curves, terrain, design, errors=(0., 0., 0.)):
    """Apply direction masks at nominal timing, then shift the commanded wave."""
    kind = design.kind
    original = kind if kind in ('positive', 'signed') else 'signed'
    wave = legacy.templates(curves, terrain, design.layout, original)
    if kind == 'positive_work':
        wave = np.where(wave * curves[:, 1] > 0, wave, 0.)
    elif kind == 'demand_aligned':
        # Retain signed demand alignment in the commanded (zero-error) cycle.
        wave = np.where(wave * curves[:, 0] >= 0, wave, 0.)
    elif kind not in ('positive', 'signed'):
        raise ValueError(f'unknown waveform {kind}')
    return np.array([shifted(w, p + e) for w, p, e in zip(wave, design.phases, errors, strict=True)])


def requirements(waves, omega):
    """Return joint-wise peak requirements per unit amplitude across scenarios."""
    power = waves * omega
    rate = np.diff(waves, axis=-1, append=waves[..., :1]) * waves.shape[-1]
    return np.array([
        np.maximum(waves, 0.).max(axis=(0, 2)),
        np.maximum(-waves, 0.).max(axis=(0, 2)),
        np.maximum(power, 0.).max(axis=(0, 2)),
        np.maximum(-power, 0.).max(axis=(0, 2)),
        abs(rate).max(axis=(0, 2)),
    ])


class Controller:
    def __init__(self, curves, segment, user, design, *, corners=legacy.CORNERS,
                 errors=(-.05, 0., .05), independent=False, margin=0., envelope=Envelope()):
        person = config['users'][user]
        body, payload = person['body_mass_kg'], person['carried_load_kg']
        self.demands = legacy.load_demands(curves, body, payload, design.device, corners)
        self.waves = np.array([basis(curves, segment['terrain'], design, (e,) * 3) for e in errors])
        self.omega = curves[:, 1]
        self.peak_requirements = requirements(self.waves, self.omega)
        self.limits = np.array(list(vars(envelope).values()), float)[:-1]
        power_caps = [legacy.positive_cap(d, self.omega, body, payload + design.device,
                                         segment['slope_deg'], design.cap_factor) for d in self.demands]
        self.problem = legacy.VectorProblem(self.demands, self.waves, self.omega, design.caps,
                                            power_caps, envelope.negative_budget_W)
        self.nominal_cp, self.nominal_cm = legacy.coefficients(
            basis(curves, segment['terrain'], design), self.omega)
        self.independent = independent
        self.limit = legacy.LIMIT - margin
        self.upper = self.problem.upper.copy()
        cap_matrix = np.broadcast_to(self.limits[:, None], self.peak_requirements.shape)
        ratios = np.divide(cap_matrix, self.peak_requirements,
                           out=np.full_like(cap_matrix, np.inf), where=self.peak_requirements > 0)
        self.hardware_upper = np.minimum(self.upper, ratios.min(axis=0))
        self.upper = self.hardware_upper.copy()
        limits = self.problem.safe_bounds(self.limit)
        self.lower = None if limits is None else np.array(limits)[:, 0]
        if limits is not None:
            self.upper = np.minimum(self.upper, np.array(limits)[:, 1])

    def optimize(self, strategy='weighted', *, beta=2., eta=.625, braking=0., idle=5.,
                 price=.15, allowance=np.inf, target=None, k_negative=1., relax_joint=False):
        if (not np.isfinite([beta, eta, braking, idle, price, k_negative]).all()
                or min(beta, braking, idle, price, k_negative) < 0 or not 0 < eta <= 1
                or np.isnan(allowance) or allowance < 0):
            raise ValueError('invalid controller energy parameters')
        a_min, a_max = (np.zeros(3), self.hardware_upper) if relax_joint else (self.lower, self.upper)
        p = self.problem
        if a_min is None or np.any(a_min > a_max + 1e-9):
            return 'template_or_peak', None
        a_max = np.maximum(a_min, a_max)
        electricity = p.cp / eta + braking * p.cm
        relief = beta * p.cp - k_negative * p.cm
        cp = p.cp.max(axis=0, keepdims=True) if self.independent else p.cp
        cm = p.cm.max(axis=0, keepdims=True) if self.independent else p.cm
        if self.independent:
            electricity = electricity.max(axis=0, keepdims=True)
            relief = relief.min(axis=0, keepdims=True)
        matrix = list(cp)
        rhs = [p.pcap] * len(cp)
        if np.isfinite(p.ncap):
            matrix.extend(cm)
            rhs.extend([p.ncap] * len(cm))
        if np.any(np.asarray(matrix) @ a_min > np.asarray(rhs) + legacy.TOL):
            return 'shared_power', None
        if float(max(electricity @ a_min)) + idle > allowance + legacy.TOL:
            return 'conservative_budget', None
        if strategy == 'min_battery':
            # All electrical coefficients are nonnegative and the feasible
            # amplitude set is bounded below component by component.
            return 'feasible', a_min.copy()
        if np.isfinite(allowance):
            matrix.extend(electricity)
            rhs.extend([allowance - idle] * len(electricity))
        bounds = list(zip(a_min, a_max))
        if strategy == 'nominal':
            cost = -beta * self.nominal_cp + k_negative * self.nominal_cm
        elif strategy == 'projection':
            if target is None:
                raise ValueError('projection requires an amplitude target')
            matrix = [np.r_[row, np.zeros(3)] for row in matrix]
            matrix.extend(np.c_[np.eye(3), -np.eye(3)])
            matrix.extend(np.c_[-np.eye(3), -np.eye(3)])
            rhs.extend(np.r_[target, -np.asarray(target)])
            bounds += [(0., None)] * 3
            cost = np.r_[np.zeros(3), np.ones(3)]
        elif strategy in ('weighted', 'max_relief'):
            matrix = [np.r_[row, 0., 0.] for row in matrix]
            matrix.extend(np.c_[-relief, np.ones(len(relief)), np.zeros(len(relief))])
            rhs.extend(np.zeros(len(relief)))
            matrix.extend(np.c_[electricity, np.zeros(len(electricity)), -np.ones(len(electricity))])
            rhs.extend([-idle] * len(electricity))
            bounds += [(None, None), (0., None)]
            cost = [0., 0., 0., -1., price if strategy == 'weighted' else 0.]
        else:
            raise ValueError(f'unknown control strategy {strategy}')
        result = legacy._lp(cost, matrix, rhs, bounds)
        if not result.success:
            return 'solver_unknown', None
        amplitude = result.x[:3]
        if (np.max(np.asarray(matrix) @ result.x - rhs) > legacy.TOL
                or (not relax_joint and p.residual(amplitude)[0] > self.limit + legacy.TOL)):
            return 'solver_unknown', None
        return 'feasible', amplitude

    def battery(self, amplitude, eta, braking, idle):
        electrical = self.problem.cp / eta + braking * self.problem.cm
        if self.independent:
            electrical = electrical.max(axis=0, keepdims=True)
        return float(max(electrical @ amplitude)) + idle
