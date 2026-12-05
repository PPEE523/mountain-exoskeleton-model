"""M02 tests for endpoint policy, evidence bounds, robustness and safe replay."""

from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from src.coupled_model import simulate_coupled
from experiments import reference_speed as m02
from experiments import speed_evidence as speed
from src.biomechanics import GaitReference, safe_interval
from src.model import config


class ReferenceTests(unittest.TestCase):
    def test_close_only_missing_terminal_fields(self):
        curves = np.ones((3, 2, 101))
        curves[0, 0, -1] = np.nan
        curves[1, 1, -1] = 7.
        adjusted = m02.close_endpoint(curves)
        self.assertEqual(adjusted[0, 0, 100], curves[0, 0, 0])
        self.assertEqual(adjusted[1, 1, 100], 7.)
        np.testing.assert_array_equal(adjusted[..., :100], curves[..., :100])
        self.assertTrue(np.isnan(curves[0, 0, 100]))

    def test_internal_missing_anchor_is_never_closed(self):
        curves = np.ones((3, 2, 101))
        curves[0, 0, 12] = np.nan
        curves[1, 1, 100] = np.nan
        self.assertTrue(np.isnan(m02.close_endpoint(curves)[1, 1, 100]))
        curves[0, 0, 12] = 0.
        curves[0, 0, -1] = np.inf
        self.assertTrue(np.isnan(m02.close_endpoint(curves)[1, 1, 100]))

    def test_known_routes_and_out_of_range(self):
        strict = GaitReference()
        periodic = m02.PeriodicReference(strict)
        rows = m02.coverage_comparison(m02.all_segments(strict), m02.all_segments(periodic), periodic)
        fixes = {(r["route"], r["segment"]) for r in rows if r["P1_policy_label"]}
        self.assertEqual(fixes, {("S2", 8), ("S3", 8)})
        outside = next(r for r in rows if (r["route"], r["segment"]) == ("S3", 10))
        self.assertEqual(outside["P0_status"], "unsupported")
        self.assertEqual(outside["P1_status"], "unsupported")
        self.assertEqual(sum(r["shared_waveforms_identical"] is True for r in rows), 28)

    def test_masking_native_grid_preserves_safety_and_power(self):
        curves = np.ones((3, 2, 101))
        curves[2, 0, -1] = 3.
        rows = list(m02.sample_masking(curves, "ramp", 6., "synthetic", "rampascent", 6.))
        native = [r for r in rows if r["phase_nodes"] == 100]
        self.assertTrue(all(r["peak_delta_Nm"] == 0. and
                            r["bilateral_demand_positive_delta_W"] == 0. and
                            not r["interval_changed"] for r in native))
        dense = [r for r in rows if r["joint"] == "ankle" and r["phase_nodes"] == 400]
        self.assertTrue(all(r["peak_delta_Nm"] < 0. and r["interval_changed"] for r in dense))

    def test_interpolation_retains_internal_missing_values(self):
        curve = np.arange(101, dtype=float)
        curve[4] = np.nan
        self.assertTrue(np.isnan(m02.interpolate_phase(curve, 200)[7:10]).all())
        np.testing.assert_array_equal(m02.interpolate_phase(curve, 100), curve[:100])


class SpeedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.external = speed.ExternalPeaks(m02.OLD / "sources/rsos2018_moment_peaks.csv")

    def test_external_in_domain_and_unity_ratio(self):
        ankle = next(key for key in self.external.rows if key[0] == "ankle")
        target, sd = self.external.peak(ankle, 6., 1.)
        baseline = self.external.peak(ankle, 6., 1.25)[0]
        self.assertEqual((target, sd), (1.52, .21))
        self.assertAlmostEqual(speed.peak_ratio(target, baseline)[0], 1.52/1.73)
        self.assertEqual(speed.peak_ratio(baseline, baseline), (1., "ok"))
        self.assertAlmostEqual(self.external.peak(ankle, 6., 1.125)[0], (1.52+1.73)/2)

    def test_external_no_extrapolation_and_keeps_knee_sign(self):
        key = next(key for key in self.external.rows if key[0] == "knee" and "Extension" in key[1])
        self.assertIsNone(self.external.peak(key, 9.01, 1.))
        self.assertIsNone(self.external.peak(key, 0., .99))
        self.assertIsNone(self.external.peak(key, 0., 1.51))
        self.assertEqual(self.external.peak(key, 6., 1.25), (-2.05, 1.83))
        self.assertEqual(speed.peak_ratio(.001, .001), (None, "near_zero_review"))
        self.assertEqual(speed.peak_ratio(-1., 1.), (None, "opposite_published_signs"))

    def test_raw_timestamps_and_progression(self):
        time = np.arange(201)*.005+10
        self.assertEqual(speed.align_stride(time, 10.005, .995), (1, 200))
        self.assertIsNone(speed.align_stride(time, 10.007, .993))
        self.assertIsNone(speed.align_stride(time, 10., 2.))
        angle = np.deg2rad(9.)
        delta = np.array([.8*np.cos(angle), np.sin(angle), .6*np.cos(angle)])
        result = speed.project_stride(np.array([[0., 0., 0.], delta]), 1., np.array([.8, .6]), 9.)
        self.assertAlmostEqual(result["speed_m_s"], 1.)
        self.assertAlmostEqual(result["horizontal_speed_m_s"], np.cos(angle))
        self.assertAlmostEqual(result["cross_track_m"], 0.)

    def test_heading_uses_raw_ascent_epoch_and_retains_lateral_excursion(self):
        time = np.arange(11)/10
        positions = np.column_stack((time, time/5, .05*np.cos(2*np.pi*time)))
        labels = np.array(["walk", *(["rampascent"]*9), "walk"])
        start, end, heading = next(speed.ascent_epochs(time, positions, labels))
        self.assertEqual((start, end), (1, 10))
        np.testing.assert_allclose(heading, [1., 0.], atol=1e-12)
        result = speed.project_stride(positions[1:10], .8, heading, 9.)
        self.assertAlmostEqual(result["cross_track_m"], 0., places=12)
        self.assertGreater(result["cross_track_excursion_m"], .08)

    def test_speed_rank_requires_within_subject_variation(self):
        cross_subject_only = [speed.Trial(str(subject), 6., "ankle", 1.+subject*.05, np.ones(100), 3)
                              for subject, _ in product(range(7), range(3))]
        self.assertIsNone(speed.fit_pair(cross_subject_only))

    def test_missing_release_returns_unknown_in_every_speed_output(self):
        with TemporaryDirectory() as directory:
            result, sources = speed.evaluate(Path(directory))
        self.assertEqual(sources, [])
        self.assertEqual(result["status"]["legacy_reference_speed"], "unknown")
        self.assertEqual(len(result["tables"]), 6)
        self.assertTrue(all(rows == [{"status": "unknown_missing_processed_release"}]
                            for rows in result["tables"].values()))

    def test_speed_fit_and_subject_holdout(self):
        data = [speed.Trial(str(s), g, "ankle", v, np.full(100, g/5+2*(v-1.)+(4. if s == 6 else 0.)), 1)
                for s, g, v in product(range(7), (3., 6., 9.), (.9, 1., 1.2))]
        fit = speed.fit_pair([r for r in data if r.grade == 6. and r.subject != "6"])
        np.testing.assert_allclose(fit[2], 2., atol=1e-12)
        self.assertIsNone(speed.prediction_at(fit, .75))
        folds, _, _ = speed.validation(data)
        matching = [r for r in folds if r["held_out_subject"] == "6" and r["grade_deg"] == 6.]
        self.assertEqual(len(matching), 2)
        for result in matching:
            self.assertEqual(result["n_training_subjects"], 6)
            self.assertAlmostEqual(result["speed_MAE_Nm_kg"], 4.)
        withholding = next(r for r in matching if r["scheme"] == "LOSO_and_hold_out_grade")
        self.assertEqual((withholding["train_grade_lo"], withholding["train_grade_hi"]), (3., 9.))


class LoadAndDynamicsTests(unittest.TestCase):
    def test_individually_feasible_does_not_imply_fixed_amplitude(self):
        demand = [np.array([[10.]]), np.array([[300.]])]
        basis = np.ones((1, 1))
        caps = [200., 200.]
        self.assertTrue(all(safe_interval(d, basis, 120., cap) is not None for d,cap in zip(demand,caps)))
        self.assertIsNone(m02.fixed_corner_interval(demand, basis, caps)[-1])

    def test_corner_diagnostics_on_tourist_boundary(self):
        geometry = config["routes"]["S1"]["segments"][0]
        segment = m02.m01.prepare_segment(GaitReference(), "S1", 1, geometry)
        out = m02.robust_scenarios(segment, 65., 2., 5.5, "hip")
        self.assertTrue(out["adaptive_any_scenario_pass"])
        self.assertFalse(out["adaptive_all_scenarios_pass"])
        self.assertFalse(out["fixed_amplitude_pass"])
        self.assertLess(out["adaptive_best_peak_Nm"], 120.)
        self.assertGreater(out["adaptive_worst_peak_Nm"], 120.)

    def test_task_comparison_rejects_stops_and_wrong_identity(self):
        a = dict(event="arrival", distance=3000., task_identity=("T", "S1"))
        self.assertTrue(m02.compare_full_task(a, dict(a)))
        self.assertFalse(m02.compare_full_task(a, dict(a, event="fatigue")))
        self.assertFalse(m02.compare_full_task(a, dict(a, task_identity=("T", "S2"))))
        self.assertFalse(m02.compare_full_task(a, dict(a, distance=2999.)))

    def test_targeted_dynamic_preserves_baseline_safety_stop(self):
        ref = GaitReference()
        baseline = simulate_coupled(ref, "T", "S1", "D", mass=1., alpha=1., safe=True)
        self.assertEqual((baseline["event"], baseline["stop_segment"], baseline["distance"]),
                         ("torque_infeasible", 0, 0.))
        candidate = simulate_coupled(ref, "T", "S1", "D", mass=1., alpha=.5, safe=True, soc=1., reserve=.15)
        self.assertGreater(candidate["distance"], 0.)
        self.assertLessEqual(candidate["peak_Nm"], 120.+1e-8)

    def test_lookahead_reports_future_static_failure_without_execution(self):
        ref = GaitReference()
        simple = simulate_coupled(ref, "T", "S1", "D", mass=1., alpha=.6, safe=True, budget=False)
        lookahead = simulate_coupled(ref, "T", "S1", "D", mass=1., alpha=.6, safe=True, budget=True)
        self.assertEqual((simple["event"], simple["stop_segment"]), ("torque_infeasible", 1))
        self.assertEqual((lookahead["event"], lookahead["stop_segment"]), ("budget_reference_unavailable", 0))
        self.assertEqual(lookahead["distance"], 0.)


if __name__ == "__main__":
    unittest.main()
