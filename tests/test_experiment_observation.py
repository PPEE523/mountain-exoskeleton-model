"""Check the optional observation output against a closed-form battery example."""
import unittest
from unittest.mock import patch

import numpy as np

from src.coupled_model import simulate_coupled
from src.model import config


class FixedReference:
    def segment(self, *_):
        curves = np.zeros((3, 2, 100))
        curves[0, 0] = .8
        curves[0, 1] = 1.
        return curves, "interpolation"


class ObservationChecks(unittest.TestCase):
    def test_observation_preserves_solution_and_reports_watts(self):
        route = dict(length_m=120., segments=[dict(
            length_m=120., slope_deg=8., step_height_m=0., terrain="ramp")])
        with patch.dict(config["routes"], observed=route):
            plain = simulate_coupled(FixedReference(), "T", "observed", "C")
            recorded = simulate_coupled(FixedReference(), "T", "observed", "C", record=True)
        for key in ("minutes", "distance", "human_Wh", "human_net_Wh", "net_mechanical_Wh",
                    "remaining_Wh", "peak_Nm"):
            self.assertEqual(plain[key], recorded[key])
        trace = recorded["trajectory"]
        self.assertEqual(trace[0]["minutes"], 0.)
        self.assertAlmostEqual(trace[-1]["minutes"], 2.)
        self.assertAlmostEqual(trace[-1]["distance"], 120.)
        self.assertAlmostEqual(recorded["used_Wh"], (13/.625+5)*2/60)
        self.assertAlmostEqual(recorded["human_net_Wh"], recorded["human_Wh"]-1.2*65*2/60)
        self.assertAlmostEqual(recorded["net_mechanical_Wh"], 13*2/60)
        self.assertAlmostEqual(trace[-1]["human_net_Wh"], recorded["human_net_Wh"])
        self.assertAlmostEqual(trace[-1]["net_mechanical_Wh"], recorded["net_mechanical_Wh"])
        self.assertTrue(all(abs(row["battery_W"]-25.8) < 1e-10 for row in trace))


if __name__ == "__main__":
    unittest.main()
