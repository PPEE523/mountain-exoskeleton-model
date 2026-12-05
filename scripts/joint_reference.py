"""Interpolate measured condition means; load correction remains an explicit assumption."""
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ASSUMPTIONS = json.loads((ROOT / "data/biomechanics/assumptions.json").read_text(encoding="utf-8"))


class JointReference:
    def __init__(self, path=None):
        path = path or ROOT / "results/biomechanics/group_profiles.csv"
        self.profiles = {}
        with Path(path).open(encoding="utf-8") as stream:
            for row in csv.DictReader(stream):
                key = row["activity"], float(row["condition_value"]), row["joint"]
                if key not in self.profiles:
                    self.profiles[key] = np.full(101, np.nan)
                idx = round(float(row["phase_pct"]))
                self.profiles[key][idx] = float(row["moment_mean_Nm_kg"]) if row["moment_mean_Nm_kg"] else np.nan

    def moment(self, activity, condition, joint, body_mass_kg, extra_load_kg=0,
               load_coefficient=None, allow_boundary_approximation=False):
        """Return 101 phase samples in Nm; refuse terrain extrapolation by default.

        The shape-preserving load factor 1 + alpha*L/M is a modelling assumption,
        not a regression fitted to loaded trials. No assistance is subtracted here.
        """
        if load_coefficient is None:
            load_coefficient = ASSUMPTIONS["load_correction"]["alpha_baseline"]
        if body_mass_kg <= 0 or extra_load_kg < 0 or load_coefficient < 0:
            raise ValueError("Invalid mass or load correction coefficient")
        conditions = sorted(c for a, c, j in self.profiles if a == activity and j == joint)
        if not conditions:
            raise ValueError(f"Condition {condition} outside measured support {conditions}")
        if not conditions[0] <= condition <= conditions[-1]:
            tolerances = ASSUMPTIONS["boundary_approximation_tolerance"]
            tolerance = (tolerances["ramp_deg"] if activity.startswith("ramp") else
                         tolerances["stair_height_m"] if activity.startswith("stair") else 0)
            nearest = min(conditions, key=lambda c: abs(c-condition))
            if allow_boundary_approximation and abs(nearest-condition) <= tolerance:
                condition = nearest
            else:
                raise ValueError(f"Condition {condition} outside measured support {conditions}")
        lower = max(c for c in conditions if c <= condition)
        upper = min(c for c in conditions if c >= condition)
        a = self.profiles[activity, lower, joint]
        if lower == upper:
            normalized = a.copy()
        else:
            b = self.profiles[activity, upper, joint]
            weight = (condition-lower)/(upper-lower)
            normalized = (1-weight)*a + weight*b
        return normalized * (body_mass_kg + load_coefficient*extra_load_kg)
