"""Mechanical, electrical, and metabolic accounting shared by the coupled model."""
from dataclasses import dataclass
from math import isfinite, tau


@dataclass(frozen=True)
class EnergyBalance:
    positive_mechanical_Wh: float
    negative_mechanical_Wh: float
    net_mechanical_Wh: float
    battery_draw_Wh: float
    regenerative_return_Wh: float
    auxiliary_Wh: float


def split_mechanical_power(power_W):
    """Nonnegative magnitudes of the positive and negative parts of one component."""
    power = float(power_W)
    if not isfinite(power):
        raise ValueError("mechanical power must be finite")
    return max(power, 0.), max(-power, 0.)


def battery_power_from_components(positive_mechanical_W, negative_mechanical_W,
                                  motor_efficiency, regen_efficiency=0.,
                                  auxiliary_power_W=0., *, braking_cost=0.):
    """Requested signed terminal power before battery charge limits, in watts."""
    powers = (positive_mechanical_W, negative_mechanical_W, auxiliary_power_W, braking_cost)
    if any(not isfinite(value) or value < 0 for value in powers):
        raise ValueError("power magnitudes and braking cost must be finite and nonnegative")
    if not 0 < motor_efficiency <= 1 or not 0 <= regen_efficiency <= 1:
        raise ValueError("invalid conversion efficiency")
    gross = positive_mechanical_W / motor_efficiency + auxiliary_power_W
    return gross + (braking_cost-regen_efficiency)*negative_mechanical_W


def electrical_power(power_mechanical_W, motor_efficiency,
                     regen_efficiency=0., auxiliary_power_W=0.):
    """Battery power for a single signed mechanical component."""
    return battery_power_from_components(*split_mechanical_power(power_mechanical_W),
                                         motor_efficiency, regen_efficiency, auxiliary_power_W)


def integrate_energy(power_W, dt_s, motor_efficiency,
                     regen_efficiency=0., auxiliary_power_W=0.):
    """Single-component interval ledger before battery charge limits.

    battery_draw_Wh is the motoring term. Auxiliary demand and potential
    regenerative return are listed separately.
    """
    if not isfinite(dt_s) or dt_s < 0:
        raise ValueError("interval duration must be finite and nonnegative")
    positive, negative = split_mechanical_power(power_W)
    battery_power_from_components(positive, negative, motor_efficiency,
                                  regen_efficiency, auxiliary_power_W)
    scale = dt_s / 3600.
    return EnergyBalance(positive*scale, negative*scale, (positive-negative)*scale,
                         positive/motor_efficiency*scale, regen_efficiency*negative*scale,
                         auxiliary_power_W*scale)


def metabolic_power(resting_W, task_increment_W, fatigue_fraction,
                    fatigue_feedback, assist_positive_W, metabolic_assist_gain,
                    negative_work_W=0., negative_work_cost=0.,
                    phase_error_cycles=0., phase_penalty_gain=0.):
    """Metabolic watts with an optional residual cost for phase misalignment."""
    values = (resting_W, task_increment_W, fatigue_fraction, fatigue_feedback,
              assist_positive_W, metabolic_assist_gain, negative_work_W,
              negative_work_cost, phase_error_cycles, phase_penalty_gain)
    if not all(map(isfinite, values)):
        raise ValueError("metabolic inputs must be finite")
    if min(resting_W, assist_positive_W, metabolic_assist_gain,
           negative_work_W, negative_work_cost, phase_penalty_gain) < 0:
        raise ValueError("power magnitudes and costs must be nonnegative")
    # Intermediate ODE stages can extend past the terminal fatigue threshold.
    phase_error = (phase_error_cycles + .5) % 1. - .5
    assisted = (resting_W + (1+fatigue_feedback*fatigue_fraction)*task_increment_W
                - metabolic_assist_gain*assist_positive_W + negative_work_cost*negative_work_W)
    if phase_penalty_gain:
        assisted += phase_penalty_gain * (tau*phase_error)**2 * assist_positive_W
    return max(resting_W, assisted)
