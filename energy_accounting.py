"""Consistent mechanical, electrical and metabolic energy accounting.

All powers are in W and energies in Wh. Positive actuator power means
mechanical energy delivered by the exoskeleton to the human joint system.
Negative actuator power means mechanical energy absorbed by the actuator.
Negative mechanical work is NOT assumed to be battery regeneration.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class EnergyBalance:
    positive_mechanical_Wh: float
    negative_mechanical_Wh: float
    net_mechanical_Wh: float
    battery_draw_Wh: float
    regenerative_return_Wh: float
    auxiliary_Wh: float


def split_mechanical_power(power_W):
    """Return nonnegative positive and negative magnitudes for signed power."""
    p = float(power_W)
    return max(p, 0.0), max(-p, 0.0)


def electrical_power(power_mechanical_W, motor_efficiency,
                     regen_efficiency=0.0, auxiliary_power_W=0.0):
    """Battery-side power; regen_efficiency=0 means no energy recovery."""
    if not 0 < motor_efficiency <= 1:
        raise ValueError("motor_efficiency must be in (0, 1]")
    if not 0 <= regen_efficiency <= 1:
        raise ValueError("regen_efficiency must be in [0, 1]")
    if auxiliary_power_W < 0:
        raise ValueError("auxiliary_power_W must be nonnegative")
    positive, negative = split_mechanical_power(power_mechanical_W)
    return (positive / motor_efficiency
            - regen_efficiency * negative + auxiliary_power_W)


def integrate_energy(power_W, dt_s, motor_efficiency,
                     regen_efficiency=0.0, auxiliary_power_W=0.0):
    """Single interval energy balance using constant interval power."""
    if dt_s < 0:
        raise ValueError("dt_s must be nonnegative")
    positive, negative = split_mechanical_power(power_W)
    scale = dt_s / 3600.0
    return EnergyBalance(
        positive_mechanical_Wh=positive * scale,
        negative_mechanical_Wh=negative * scale,
        net_mechanical_Wh=(positive-negative) * scale,
        battery_draw_Wh=positive / motor_efficiency * scale,
        regenerative_return_Wh=regen_efficiency * negative * scale,
        auxiliary_Wh=auxiliary_power_W * scale,
    )


def metabolic_power(resting_W, task_increment_W, fatigue_fraction,
                    fatigue_feedback, assist_positive_W,
                    metabolic_assist_gain,
                    negative_work_W=0.0,
                    negative_work_cost=0.0,
                    phase_error_cycles=0.0,
                    phase_penalty_gain=0.0):
    """Phenomenological metabolic-power model, not a muscle efficiency law.

    The assist gain and both penalties require calibration against gas-exchange
    data. phase_error_cycles is a wrapped cycle fraction in [-0.5, 0.5].
    """
    if min(resting_W, task_increment_W, assist_positive_W,
           negative_work_W, metabolic_assist_gain,
           negative_work_cost, phase_penalty_gain) < 0:
        raise ValueError("power terms and coefficients must be nonnegative")
    if not 0 <= fatigue_fraction <= 1:
        raise ValueError("fatigue_fraction must be in [0, 1]")
    phase_error = (phase_error_cycles + 0.5) % 1.0 - 0.5
    fatigue_increment = (1.0 + fatigue_feedback * fatigue_fraction) * task_increment_W
    assistance_benefit = metabolic_assist_gain * assist_positive_W
    absorption_cost = negative_work_cost * negative_work_W
    phase_cost = phase_penalty_gain * (2.0 * 3.141592653589793 * phase_error)**2 * assist_positive_W
    return max(resting_W, resting_W + fatigue_increment
               - assistance_benefit + absorption_cost + phase_cost)


def battery_power_from_components(positive_mechanical_W, negative_mechanical_W,
                                  motor_efficiency, regen_efficiency=0.0,
                                  auxiliary_power_W=0.0):
    """Battery power from separately integrated positive/negative magnitudes."""
    if positive_mechanical_W < 0 or negative_mechanical_W < 0:
        raise ValueError("mechanical work-rate magnitudes must be nonnegative")
    if not 0 < motor_efficiency <= 1 or not 0 <= regen_efficiency <= 1:
        raise ValueError("invalid conversion efficiency")
    if auxiliary_power_W < 0:
        raise ValueError("auxiliary_power_W must be nonnegative")
    return (positive_mechanical_W / motor_efficiency
            - regen_efficiency * negative_mechanical_W + auxiliary_power_W)
