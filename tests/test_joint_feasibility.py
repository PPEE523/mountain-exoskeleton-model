"""Acceptance checks for the M01 diagnosis."""

from itertools import product
import unittest
from unittest.mock import patch

import numpy as np

from src.coupled_model import simulate_coupled
from experiments import joint_evidence as evidence
from experiments import joint_feasibility as m01
from src.biomechanics import GaitReference, JOINTS, power_coefficients, safe_interval
from src.model import config


class SegmentDiagnosisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = GaitReference()
        cls.segments = [m01.prepare_segment(cls.reference, route, i, geometry)
                        for route, data in config["routes"].items()
                        for i, geometry in enumerate(data["segments"], 1)]

    def test_negative_alpha_is_rejected(self):
        for coefficients in ((-0.1, 1.), (1., -0.1), (float("nan"), 1.)):
            with self.subTest(coefficients=coefficients), self.assertRaises(ValueError):
                m01.effective_mass(65, 2, 5.5, *coefficients)

    def test_critical_alpha_zero_q_or_external_mass(self):
        self.assertEqual(m01.critical_alpha(0., 75., 23.5), (None, "all_nonnegative"))
        self.assertEqual(m01.critical_alpha(2., 60., 0.), (None, "all_nonnegative"))
        self.assertEqual(m01.critical_alpha(2., 61., 0.), (None, "none_nonnegative"))
        self.assertEqual(m01.critical_alpha(2., 60., 4.), (0., "bounded"))

    def test_analytic_critical_alpha_and_limit_equality(self):
        curve = np.array([-.21, 2., -1.99])
        q = max(abs(curve))
        alpha, status = m01.critical_alpha(q, 54., 8.)
        self.assertEqual(status, "bounded")
        self.assertAlmostEqual(alpha, .75, delta=1e-8)
        at_critical = curve * m01.effective_mass(54., 2., 6., alpha, alpha)
        self.assertAlmostEqual(max(abs(at_critical)), 120., delta=1e-8)
        self.assertLess(max(abs(curve*(54. + (alpha-1e-6)*8.))), 120.)
        self.assertGreater(max(abs(curve*(54. + (alpha+1e-6)*8.))), 120.)
        self.assertEqual(safe_interval(np.array([[120., -120.]]), np.zeros((1, 2)), 120., 0.), (0., 0.))

    def test_rescue_start_still_over_limit_at_alpha_zero(self):
        first = self.segments[0]
        out, state = m01.joint_state(first, 75., 23.5, 75., "hip")
        peak = np.max(abs(state[0][2]))
        self.assertAlmostEqual(peak, 127.663686, delta=1e-6)
        self.assertFalse(out["ankle_necessary_pass"])
        self.assertIn("unactuated_joint", out["failure_reasons"])

    def test_e07_baseline_certificates(self):
        rows = m01.baseline_comparison(self.segments)
        self.assertEqual(len(rows), 12)
        self.assertTrue(all(abs(r["delta_Nm"]) <= .01 and r["passes"] for r in rows))

    def test_unsupported_and_boundary_mapping(self):
        self.assertEqual(self.segments[0].mapping["condition_lo"], 5.2)
        self.assertEqual(self.segments[0].mapping["reference_status"], "boundary")
        self.assertEqual(self.segments[0].mapping["requested_condition"], 5.)
        unknown = [s for s in self.segments if s.curves is None]
        self.assertEqual([(s.route, s.index, s.mapping["reference_status"]) for s in unknown],
                         [("S2", 8, "missing_phase"), ("S3", 8, "missing_phase"),
                          ("S3", 10, "unsupported")])
        out, state = m01.joint_state(unknown[0], 65., 0., 65., "hip")
        self.assertIsNone(state)
        self.assertIsNone(out["amplitude_interval_pass"])
        self.assertEqual(out["lp_status"], "unknown_reference")

    def test_missing_phase_is_distinct_from_out_of_range(self):
        reference = GaitReference.__new__(GaitReference)
        reference.data = {("rampascent", 5.2, j): np.ones((2, 101)) for j in JOINTS}
        reference.data["rampascent", 5.2, "knee"][0, -1] = np.nan
        geometry = dict(terrain="ramp", slope_deg=5.2, step_height_m=0)
        segment = m01.prepare_segment(reference, "synthetic", 1, geometry)
        self.assertIsNone(segment.curves)
        self.assertEqual(segment.mapping["reference_status"], "missing_phase")

    def test_model_and_diagnosis_share_physical_cap_and_interval(self):
        for segment, layout in product((self.segments[0], self.segments[3]), m01.LAYOUTS):
            with self.subTest(segment=segment.index, layout=layout):
                person = config["users"]["T"]
                body = person["body_mass_kg"]
                external = person["carried_load_kg"] + 4.5 + 2.5
                out, state = m01.joint_state(segment, body, external, body+external, layout)
                with patch("src.coupled_model.safe_interval", wraps=safe_interval) as original:
                    simulate_coupled(self.reference, "T", segment.route, "D", layout=layout, safe=True)
                demand, basis, limit, cap = original.call_args_list[2*(segment.index-1)].args
                self.assertEqual(limit, m01.LIMIT)
                self.assertAlmostEqual(cap, out["amplitude_cap_Nm"], delta=1e-12)
                np.testing.assert_array_equal(demand, state[0])
                np.testing.assert_array_equal(basis, state[1])
                self.assertEqual(safe_interval(demand, basis, limit, cap), state[3])

    def test_opposite_joint_signs_split_before_bilateral_power_sum(self):
        basis = np.array([[1., 1.], [-1., -1.]])
        omega = np.ones((2, 2))
        self.assertEqual(power_coefficients(basis, omega), (2., 2.))
        demand = np.array([[75., -75.], [75., -75.]])
        out, _, _ = m01.constraint_details(demand, np.zeros_like(demand), 0.)
        self.assertTrue(out["amplitude_interval_pass"])

    def test_unactuated_and_zero_template_phases_are_distinguished(self):
        demand = np.array([[100., 121.], [122., 90.]])
        basis = np.array([[1., 0.], [0., 0.]])
        out, violations, interval = m01.constraint_details(demand, basis, 20.)
        self.assertEqual(out["failure_reasons"], "unactuated_joint|zero_basis_phase")
        np.testing.assert_array_equal(violations, [[False, True], [True, False]])
        self.assertIsNone(interval)

    def test_cap_conflict_and_signed_interval_conflict(self):
        demand = np.array([[135., -135.]])
        correct = np.array([[1., -1.]])
        wrong = np.array([[1., 1.]])
        out, _, interval = m01.constraint_details(demand, correct, 10.)
        self.assertEqual(out["safety_lower_Nm"], 15.)
        self.assertEqual(out["safety_upper_Nm"], 10.)
        self.assertEqual(out["failure_reasons"], "cap_conflict")
        self.assertIsNone(interval)
        out, _, interval = m01.constraint_details(demand, wrong, 20.)
        self.assertEqual(out["failure_reasons"], "interval_conflict")
        self.assertIsNone(interval)

    def test_lp_at_limits_both_signs_and_failed_solver(self):
        demand = np.array([[130., -130.], [10., -10.], [0., 0.]])
        basis = np.array([[1., -1.], [0., 0.], [0., 0.]])
        for cap, expected in ((9., 121.), (10., 120.), (20., 110.)):
            with self.subTest(cap=cap):
                answer = m01.minimax_residual(demand, basis, cap)
                self.assertAlmostEqual(answer["lp_amplitude_Nm"], cap, delta=m01.TOL)
                self.assertAlmostEqual(answer["lp_peak_abs_Nm"], expected, delta=m01.TOL)
                self.assertEqual(answer["lp_limiting_joint"], "hip")
                self.assertEqual(safe_interval(demand, basis, m01.LIMIT, cap) is not None,
                                 expected <= m01.LIMIT)
        with patch("experiments.joint_feasibility.linprog") as solve:
            solve.return_value.success = False
            solve.return_value.status = 4
            solve.return_value.message = "Synthetic numerical failure"
            answer = m01.minimax_residual(demand, basis, 20.)
        self.assertEqual(answer["lp_status"], "unknown_highs_4")
        self.assertNotIn("lp_peak_abs_Nm", answer)

    def test_route_requires_all_segments_and_preserves_unknown(self):
        key = "amplitude_interval_pass"
        a = dict(segment=1, failure_reasons="", **{key: True})
        b = dict(segment=2, failure_reasons="unsupported", **{key: None})
        c = dict(segment=3, failure_reasons="cap_conflict", **{key: False})
        self.assertEqual(m01.route_result([a], key)["status"], "necessary_pass")
        self.assertEqual(m01.route_result([a, b], key)["status"], "unknown")
        result = m01.route_result([a, b, c], key)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(result["first_failed_segment"], 3)
        self.assertEqual(result["first_unknown_segment"], 2)


class EvidenceTests(unittest.TestCase):
    def test_equal_subject_peaks_preserve_sign_and_missingness(self):
        curves = np.array([[1., 2.], [-2., -1.], [50., np.nan]])
        out = evidence.subject_statistics(curves, 75.)
        self.assertEqual(out["n_complete"], 2)
        self.assertEqual(out["n_incomplete"], 1)
        self.assertEqual(out["equal_subject_complete_mean_peak_Nm"], 37.5)
        self.assertEqual(out["subject_peak_median_Nm"], 150.)
        self.assertEqual(out["percent_sample_over_120"], 100.)

    def test_finer_phase_grid_does_not_bridge_missing_nodes(self):
        curve = np.arange(101, dtype=float)
        curve[50] = np.nan
        np.testing.assert_array_equal(evidence.phase_grid(curve, 100), curve[:100])
        result = evidence.phase_grid(curve, 200)
        self.assertTrue(np.isnan(result[99:102]).all())
        self.assertEqual(result[-1], 99.5)

    def test_progression_is_along_grade_and_uses_timestamps(self):
        time = np.array([4., 4.1, 5.])
        axis = np.array([.8, 0., .6])
        angle = np.deg2rad(18.)
        axis *= np.cos(angle)
        axis[1] = np.sin(angle)
        result = evidence.progression_estimate(time, (time-4.)[:, None]*axis, 18.)
        self.assertAlmostEqual(result["along_slope_progression_m_s"], 1.)
        self.assertAlmostEqual(result["horizontal_speed_m_s"], np.cos(angle))
        self.assertAlmostEqual(result["pelvis_observed_ascent_angle_deg"], 18.)
        self.assertIsNone(evidence.progression_estimate(time[::-1], time[:, None]*axis, 18.))
        self.assertIsNone(evidence.progression_estimate(time, np.zeros((3, 3)), 18.))

    def test_source_tables_have_complete_speed_grade_grid(self):
        rows = m01.read_csv(evidence.RSOS_PEAKS)
        self.assertEqual(len(rows), 105)
        ankle = [r for r in rows if r["joint"] == "ankle"]
        self.assertEqual(len({(r["speed_m_s"], r["slope_deg"]) for r in ankle}), 21)
        cell = next(r for r in ankle if r["slope_deg"] == "9" and float(r["speed_m_s"]) == 1.25)
        self.assertEqual(float(cell["peak_mean"]), 1.81)
        self.assertEqual(float(cell["peak_sd"]), .27)


if __name__ == "__main__":
    unittest.main()
