"""Independent checks for units, missing measurements, and participant weighting."""
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from camargo_tables import read_subjects, read_table
from joint_reference import JointReference
from preprocess_biomechanics import resample_observed, summarize


class DataChecks(unittest.TestCase):
    def test_missing_region_is_not_invented(self):
        time = np.arange(7, dtype=float)
        values = np.array([0, 1, np.nan, np.nan, 4, 5, 6])
        result = resample_observed(time, values, np.arange(0, 6.1, .5))
        self.assertTrue(np.isnan(result[3:8]).all())
        self.assertEqual(result[9], 4.5)

    def test_participant_means_have_equal_weight(self):
        curves = []
        for subject, n, value in (("many_strides", 100, 1), ("few_strides", 1, 3)):
            for _ in range(n):
                c = dict(subject=subject, activity="rampascent", condition_value=5.2, joint="hip")
                for signal in ("moment", "angle", "power", "power_reconstructed", "angular_velocity"):
                    c[signal] = np.full(101, value)
                curves.append(c)
        _, rows = summarize(curves)
        self.assertEqual(rows[50]["moment_mean_Nm_kg"], 2)

    def test_load_units_and_unsupported_conditions(self):
        reference = JointReference.__new__(JointReference)
        reference.profiles = {("rampascent", 5.0, "hip"): np.ones(101),
                              ("rampascent", 10.0, "hip"): np.full(101, 2.0)}
        result = reference.moment("rampascent", 7.5, "hip", 75, 18)
        np.testing.assert_allclose(result, 1.5*(75+18))
        with self.assertRaises(ValueError):
            reference.moment("rampascent", 30, "hip", 75)
        with self.assertRaises(ValueError):
            reference.moment("rampascent", 4.8, "hip", 75)
        np.testing.assert_allclose(reference.moment("rampascent", 4.8, "hip", 75,
            allow_boundary_approximation=True), 75)

    @unittest.skipUnless((ROOT / "data/biomechanics/raw/SubjectInfo.mat").exists(), "Download original data first")
    def test_original_subject_metadata(self):
        subjects = read_subjects(ROOT / "data/biomechanics/raw/SubjectInfo.mat")
        self.assertEqual(len(subjects), 22)
        self.assertAlmostEqual(subjects["AB06"]["mass_kg"], 74.84)

    def test_original_stair_condition_is_inches(self):
        file = next((ROOT / "data/biomechanics/raw/AB06").glob("*/stair/conditions/stair_1_*.mat"), None)
        if file is None:
            self.skipTest("Download an original AB06 four-inch stair condition first")
        _, table, meta = read_table(file)
        self.assertAlmostEqual(float(meta["stairHeight"])*.0254, .1016)
        self.assertTrue(np.all(np.diff(table["Header"]) > 0))


if __name__ == "__main__":
    unittest.main()
