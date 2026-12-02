"""Mechanical and electrical power accounting with explicit sign conventions."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class PowerBalance:
    positive_mechanical_W: float
    negative_mechanical_W: float
    signed_mechanical_W: float
    battery_output_W: float


def split_joint_power(torque_Nm, angular_velocity_rad_s):
    """Split joint powers before summing, so different joints cannot cancel."""
    torque = np.asarray(torque_Nm, dtype=float)
    velocity = np.asarray(angular_velocity_rad_s, dtype=float)
    if torque.shape != velocity.shape:
        raise ValueError("torque and angular-velocity arrays must have identical shapes")
    if not np.all(np.isfinite(torque)) or not np.all(np.isfinite(velocity)):
        raise ValueError("joint torque and angular velocity must be finite")
    joint_power = torque * velocity
    positive = float(np.maximum(joint_power, 0.0).sum())
    negative = float(np.maximum(-joint_power, 0.0).sum())
    return positive, negative


def battery_output_power(
    positive_mechanical_W,
    negative_mechanical_W,
    efficiency,
    idle_power_W=0.0,
    regenerative_efficiency=0.0,
):
    """Return signed battery output power; positive means discharging.

    Negative mechanical work is not credited unless regenerative efficiency is
    explicitly supplied. The baseline scenario uses regenerative_efficiency=0.
    """
    values = (positive_mechanical_W, negative_mechanical_W, idle_power_W)
    if any(not np.isfinite(v) or v < 0 for v in values):
        raise ValueError("power inputs must be finite and non-negative")
    if not 0 < efficiency <= 1:
        raise ValueError("efficiency must lie in (0, 1]")
    if not 0 <= regenerative_efficiency <= 1:
        raise ValueError("regenerative_efficiency must lie in [0, 1]")
    return (
        positive_mechanical_W / efficiency
        + idle_power_W
        - regenerative_efficiency * negative_mechanical_W
    )


def power_balance(
    torque_Nm,
    angular_velocity_rad_s,
    efficiency,
    idle_power_W=0.0,
    regenerative_efficiency=0.0,
):
    positive, negative = split_joint_power(torque_Nm, angular_velocity_rad_s)
    battery = battery_output_power(
        positive,
        negative,
        efficiency,
        idle_power_W,
        regenerative_efficiency,
    )
    return PowerBalance(
        positive_mechanical_W=positive,
        negative_mechanical_W=negative,
        signed_mechanical_W=positive - negative,
        battery_output_W=battery,
    )
