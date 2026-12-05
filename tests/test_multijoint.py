"""Independent invariants and synthetic counterexamples for M03."""
import unittest

import numpy as np

from src.coupled_model import simulate_coupled
from src import multijoint as m
from src.biomechanics import GaitReference, assist_basis, safe_interval, power_coefficients
from src.model import config


class VectorTests(unittest.TestCase):
    def synthetic(self, d, b, w=None, caps=(300., 300., 300.), pcap=1e5, **kw):
        d, b = np.asarray(d, float), np.asarray(b, float)
        return m.VectorProblem(d[None] if d.ndim == 2 else d,
                               b[None] if b.ndim == 2 else b,
                               np.ones(d.shape[-2:]) if w is None else w,
                               caps, [pcap], **kw)

    def test_split_signs_before_bilateral_sum(self):
        p, n = m.coefficients(np.array([[40.], [-30.], [0.]]), np.ones((3, 1)))
        self.assertEqual((p.sum(), n.sum()), (80., 60.))

    def test_torque_is_per_side(self):
        d = np.full((3, 1), 100.)
        self.assertEqual(self.synthetic(d, np.zeros_like(d)).solve()["status"], "feasible")

    def test_zero_basis_and_empty_interval_fail(self):
        d = np.array([[0.], [0.], [121.]])
        p = self.synthetic(d, np.zeros_like(d))
        self.assertEqual(p.solve()["status"], "infeasible")
        self.assertAlmostEqual(p.minimax()["peak"], 121.)

    def test_shared_power_cap_is_not_per_joint(self):
        d = np.array([[130.], [130.], [0.]])
        b = np.array([[1.], [1.], [0.]])
        p = self.synthetic(d, b, pcap=30.)
        self.assertEqual(p.solve()["status"], "infeasible")
        self.assertAlmostEqual(p.minimax()["peak"], 122.5)

    def test_ideal_positive_power_bound(self):
        d = np.array([[130., -130.], [0., 0.], [0., 0.]])
        out = m.ideal_bound(d, np.ones((3, 2)), [30., 0., 0.])
        self.assertEqual((out["min_positive_W"], out["min_negative_W"]), (10., 10.))
        self.assertEqual(m.ideal_bound(d, np.ones((3, 2)), [5., 0., 0.])["status"], "peak_infeasible")

    def test_relaxed_pass_template_fail(self):
        d = np.array([[0.], [0.], [-130.]])
        b = np.array([[0.], [0.], [1.]])
        self.assertEqual(m.ideal_bound(d, np.ones((3, 1)), [0., 0., 30.])["status"], "relaxed_feasible")
        self.assertEqual(self.synthetic(d, b).solve()["status"], "infeasible")

    def test_robust_same_vector_stricter_than_adjustable(self):
        d = np.array([[[10.], [0.], [0.]], [[300.], [0.], [0.]]])
        b = np.array([[1.], [0.], [0.]])
        self.assertTrue(all(self.synthetic(x, b).solve()["status"] == "feasible" for x in d))
        self.assertEqual(self.synthetic(d, b).solve()["status"], "infeasible")

    def test_lp_l1_projection_and_nonnegative_command(self):
        d = np.array([[130.], [0.], [0.]])
        b = np.array([[1.], [0.], [0.]])
        p = self.synthetic(d, b)
        result = p.solve(target=[0., 0., 0.])
        np.testing.assert_allclose(result["amplitude"], [10., 0., 0.])
        self.assertLessEqual(result["peak"], 120.+m.TOL)

    def test_mass_coupling_and_54Nm_robust_impossibility(self):
        q = 1.70218248
        peak = q*(75.+1.5*(18.+4.5+1.))
        self.assertGreater(peak-54., 120.)
        a = m.Design(hardware=0.)
        b = m.Design(hardware=2.4)
        self.assertAlmostEqual(b.device-a.device, 2.4)
        self.assertGreater(m.activity(75., 18.+b.device, 5.), m.activity(75., 18.+a.device, 5.))

    def test_shifted_template_not_renormalized(self):
        x = np.zeros((3, 2, 100))
        x[:, 1] = 1.
        x[2, 0, 3] = 1.
        b = m.templates(x, "ramp", "hip_ankle", phases=(0., 0., .005))
        self.assertAlmostEqual(b[2].max(), .5)

    def test_finite_phase_common_amplitude_and_negative_cap(self):
        d = np.array([[130.], [0.], [0.]])
        bases = np.array([[[1.], [0.], [0.]], [[-1.], [0.], [0.]]])
        self.assertEqual(self.synthetic(d, bases).solve()["status"], "infeasible")
        p = self.synthetic(d, np.array([[1.], [0.], [0.]]),
                           w=-np.ones((3, 1)), negative_cap=10.)
        self.assertEqual(p.solve()["status"], "infeasible")

    def test_shared_HK_recovers_legacy_interval(self):
        ref = GaitReference()
        for seg in config["routes"]["S1"]["segments"]:
            curves, _ = ref.segment(seg["terrain"], seg["slope_deg"], seg["step_height_m"])
            design = m.Design(layout="hip_knee", hardware=0.)
            p = m.problem(curves, seg["terrain"], seg["slope_deg"], "T", design,
                          ((.5, .5),), shared=True)
            old = assist_basis(curves, seg["terrain"], 0., "hip_knee")
            cp, _ = power_coefficients(old, curves[:, 1])
            interval = safe_interval(p.d[0], old, 120., min(60., p.pcap/cp))
            result = p.solve()
            self.assertEqual(result["status"] == "feasible", interval is not None)
            if interval is not None:
                self.assertAlmostEqual(result["amplitude"][0]*2, interval[0], places=7)
                self.assertAlmostEqual(result["amplitude"][1]*2, interval[0], places=7)
            self.assertEqual(p.minimax()["peak"] <= 120.+m.TOL, interval is not None)


class DynamicTests(unittest.TestCase):
    def test_unsupported_never_executes(self):
        class Missing:
            def segment(self, *args):
                return None, "unsupported"
        out = m.simulate_vector(Missing(), "T", "S1", m.Design())
        self.assertEqual((out["event"], out["distance"]), ("unsupported_terrain", 0.))

    def test_mass_identical_P_and_active_and_no_device_excludes_hardware(self):
        ref = GaitReference()
        a = m.simulate_vector(ref, "T", "S1", m.Design(hardware=0.), "N", alpha=.5, record=False)
        b = m.simulate_vector(ref, "T", "S1", m.Design(hardware=3.6), "N", alpha=.5, record=False)
        self.assertEqual(a, b)
        old = simulate_coupled(ref, "T", "S1", "N", mass=1., alpha=.5, safe=True)
        self.assertAlmostEqual(a["human_Wh"], old["human_Wh"], places=5)

    def test_dynamic_energy_balance_and_refusal(self):
        out = m.simulate_vector(GaitReference(), "T", "S1",
                                m.Design(layout="hip", hardware=0.), alpha=.5, record=False)
        self.assertIn("arrival", out["event"])
        self.assertLess(abs(out["energy_balance_Wh"]), 1e-9)
        expected = out["positive_Wh"]/.625+5.*out["minutes"]/60
        self.assertAlmostEqual(out["used_Wh"], expected, places=8)
        refused = m.simulate_vector(GaitReference(), "R", "S1",
                                    m.Design(layout="hip", hardware=0.))
        self.assertEqual((refused["event"], refused["distance"]), ("torque_infeasible", 0.))

    def test_reserve_initial_and_actual_phase_without_oracle(self):
        out = m.simulate_vector(GaitReference(), "T", "S1", m.Design(), soc=.15, reserve=.15)
        self.assertEqual(out["event"], "reserve")
        d = m.Design(layout="hip", hardware=0.)
        nominal = m.simulate_vector(GaitReference(), "T", "S1", d, alpha=.5, actual_error=.05)
        self.assertTrue(nominal["event"] in ("phase_stress_rejected", "arrival", "fatigue"))
        if nominal["distance"]:
            self.assertLessEqual(nominal["peak_Nm"], 120.+m.TOL)

    def test_passive_energy_counterfactual_keeps_mass_and_discloses_violation(self):
        ref, d = GaitReference(), m.Design(hardware=1.2)
        safe = m.simulate_vector(ref, "T", "S1", d, "P", alpha=1., record=False)
        diagnostic = m.simulate_vector(ref, "T", "S1", d, "P", alpha=1., record=False,
                                       diagnostic_nonactive=True)
        self.assertEqual(safe["event"], "torque_infeasible")
        self.assertEqual(diagnostic["event"], "arrival")
        self.assertGreater(diagnostic["peak_Nm"], 120.)
        self.assertTrue(diagnostic["diagnostic_nonactive"])
        with self.assertRaises(ValueError):
            m.simulate_vector(ref, "T", "S1", d, diagnostic_nonactive=True)


if __name__ == "__main__":
    unittest.main()
