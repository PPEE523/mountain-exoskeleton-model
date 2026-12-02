"""Human metabolic model and its coupling to exoskeleton mechanical work."""
from dataclasses import dataclass
from math import tan

import numpy as np


@dataclass(frozen=True)
class MetabolicBalance:
    passive_W: float
    assisted_W: float
    assistance_benefit_W: float
    phase_mismatch_penalty_W: float
    negative_work_penalty_W: float


def pandolf_walking_power(
    body_mass_kg,
    external_load_kg,
    speed_m_s,
    slope_deg,
    terrain_factor=1.0,
):
    """Pandolf-Givoni-Goldman load carriage model; output is metabolic watts."""
    if body_mass_kg <= 0 or external_load_kg < 0 or speed_m_s < 0:
        raise ValueError("invalid body mass, load, or speed")
    if terrain_factor <= 0:
        raise ValueError("terrain_factor must be positive")
    grade_percent = 100.0 * tan(np.deg2rad(slope_deg))
    load_ratio = external_load_kg / body_mass_kg
    power = (
        1.5 * body_mass_kg
        + 2.0 * (body_mass_kg + external_load_kg) * load_ratio**2
        + (body_mass_kg + external_load_kg)
        * (1.5 * speed_m_s**2 + 0.35 * speed_m_s * grade_percent)
    )
    return float(terrain_factor * power)


def passive_metabolic_power(
    body_mass_kg,
    external_load_kg,
    speed_m_s,
    slope_deg,
    fatigue,
    resting_rate_W_kg=1.2,
    fatigue_feedback=0.15,
    terrain_factor=1.0,
):
    """Metabolic power while wearing the specified load but receiving no assistance."""
    resting_W = resting_rate_W_kg * body_mass_kg
    walking_W = pandolf_walking_power(
        body_mass_kg,
        external_load_kg,
        speed_m_s,
        slope_deg,
        terrain_factor,
    )
    activity_W = max(0.0, walking_W - resting_W)
    return float(resting_W + (1.0 + fatigue_feedback * fatigue) * activity_W)


def assisted_metabolic_power(
    passive_W,
    positive_mechanical_W,
    negative_mechanical_W=0.0,
    beta=2.1,
    phase_error_rad=0.0,
    mismatch_coefficient=1.0,
    negative_work_coefficient=0.0,
    resting_W=0.0,
):
    """Apply metabolic benefit and explicitly separated mismatch/negative-work costs.

    The mismatch term is a phenomenological residual cost (e.g. compensatory
    co-contraction), not a second estimate of electrical or mechanical loss.
    It should be calibrated or set to zero if measured metabolic data already
    include this effect. Negative-work cost is uncalibrated and defaults to zero.
    """
    inputs = (passive_W, positive_mechanical_W, negative_mechanical_W, beta,
              mismatch_coefficient, negative_work_coefficient, resting_W)
    if any(not np.isfinite(v) for v in inputs):
        raise ValueError("metabolic model inputs must be finite")
    if passive_W < 0 or positive_mechanical_W < 0 or negative_mechanical_W < 0:
        raise ValueError("power inputs must be non-negative")
    if beta < 0 or mismatch_coefficient < 0 or negative_work_coefficient < 0:
        raise ValueError("metabolic coefficients must be non-negative")
    if resting_W < 0:
        raise ValueError("resting_W must be non-negative")

    benefit = beta * positive_mechanical_W
    mismatch = (
        mismatch_coefficient
        * positive_mechanical_W
        * (1.0 - np.cos(phase_error_rad))
    )
    negative_penalty = negative_work_coefficient * negative_mechanical_W
    assisted = max(
        resting_W,
        passive_W - benefit + mismatch + negative_penalty,
    )
    return MetabolicBalance(
        passive_W=float(passive_W),
        assisted_W=float(assisted),
        assistance_benefit_W=float(benefit),
        phase_mismatch_penalty_W=float(mismatch),
        negative_work_penalty_W=float(negative_penalty),
    )
