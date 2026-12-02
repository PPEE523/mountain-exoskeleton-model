"""Interpolate measured condition means; load correction remains an explicit assumption."""
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ASSUMPTIONS = json.loads((ROOT / "data/biomechanics/assumptions.json").read_text())


class JointReference:
    """Measured unassisted joint profiles with explicit terrain/load support.

    Moment values are returned in Nm. Angle and angular velocity remain in rad
    and rad/s. The load correction is an assumption documented in
    data/biomechanics/assumptions.json, not a fit to loaded trials.
    """

    def __init__(self, path=None):
        path = path or ROOT / "results/biomechanics/group_profiles.csv"
        self.profiles = {}
        self.kinematics = {}
        with Path(path).open(encoding="utf-8") as stream:
            for row in csv.DictReader(stream):
                key = row["activity"], float(row["condition_value"]), row["joint"]
                if key not in self.profiles:
                    self.profiles[key] = np.full(101, np.nan)
                    self.kinematics[key] = {
                        "angle_rad": np.full(101, np.nan),
                        "angular_velocity_rad_s": np.full(101, np.nan),
                        "moment_sd_Nm_kg": np.full(101, np.nan),
                        "n_subjects": np.full(101, np.nan),
                    }
                idx = round(float(row["phase_pct"]))
                self.profiles[key][idx] = self._number(row.get("moment_mean_Nm_kg"))
                for name, column in (
                    ("angle_rad", "angle_mean_rad"),
                    ("angular_velocity_rad_s", "angular_velocity_mean_rad_s"),
                    ("moment_sd_Nm_kg", "moment_sd_Nm_kg"),
                    ("n_subjects", "moment_n_subjects"),
                ):
                    self.kinematics[key][name][idx] = self._number(row.get(column))

    @staticmethod
    def _number(value):
        if value in (None, ""):
            return np.nan
        try:
            return float(value)
        except (TypeError, ValueError):
            return np.nan

    def _resolve_condition(self, activity, condition, joint, allow_boundary_approximation):
        conditions = sorted(c for a, c, j in self.profiles if a == activity and j == joint)
        if not conditions:
            raise ValueError(f"No measured profiles for activity={activity!r}, joint={joint!r}")
        if not conditions[0] <= condition <= conditions[-1]:
            tolerances = ASSUMPTIONS["boundary_approximation_tolerance"]
            tolerance = (
                tolerances["ramp_deg"] if activity.startswith("ramp")
                else tolerances["stair_height_m"] if activity.startswith("stair")
                else 0.0
            )
            nearest = min(conditions, key=lambda c: abs(c - condition))
            if allow_boundary_approximation and abs(nearest - condition) <= tolerance:
                condition = nearest
            else:
                raise ValueError(
                    f"Condition {condition} outside measured support "
                    f"[{conditions[0]}, {conditions[-1]}] for {activity}/{joint}"
                )
        lower = max(c for c in conditions if c <= condition)
        upper = min(c for c in conditions if c >= condition)
        weight = 0.0 if lower == upper else (condition - lower) / (upper - lower)
        return lower, upper, weight, condition

    @staticmethod
    def _blend(a, b, weight):
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        if weight == 0:
            return a.copy()
        return (1.0 - weight) * a + weight * b

    def profile(
        self,
        activity,
        condition,
        joint,
        body_mass_kg,
        extra_load_kg=0,
        load_coefficient=None,
        allow_boundary_approximation=False,
    ):
        """Return measured phase profiles and the explicit load approximation."""
        if load_coefficient is None:
            load_coefficient = ASSUMPTIONS["load_correction"]["alpha_baseline"]
        if body_mass_kg <= 0 or extra_load_kg < 0 or load_coefficient < 0:
            raise ValueError("Invalid mass or load correction coefficient")

        lower, upper, weight, condition_used = self._resolve_condition(
            activity, float(condition), joint, allow_boundary_approximation
        )
        key_a = activity, lower, joint
        key_b = activity, upper, joint
        moment_norm = self._blend(self.profiles[key_a], self.profiles[key_b], weight)
        output = {}
        for name in self.kinematics[key_a]:
            output[name] = self._blend(
                self.kinematics[key_a][name], self.kinematics[key_b][name], weight
            )

        load_scale = body_mass_kg + load_coefficient * extra_load_kg
        output["moment_Nm"] = moment_norm * load_scale
        output["moment_sd_Nm"] = output.pop("moment_sd_Nm_kg") * load_scale
        output["condition_requested"] = float(condition)
        output["condition_used"] = condition_used
        output["condition_interpolated"] = lower != upper
        output["load_scale_kg"] = load_scale
        return output

    def moment(
        self,
        activity,
        condition,
        joint,
        body_mass_kg,
        extra_load_kg=0,
        load_coefficient=None,
        allow_boundary_approximation=False,
    ):
        """Return 101 phase samples in Nm; refuse terrain extrapolation by default."""
        return self.profile(
            activity=activity,
            condition=condition,
            joint=joint,
            body_mass_kg=body_mass_kg,
            extra_load_kg=extra_load_kg,
            load_coefficient=load_coefficient,
            allow_boundary_approximation=allow_boundary_approximation,
        )["moment_Nm"]
