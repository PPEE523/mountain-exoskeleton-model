import unittest
from math import isnan
from unittest.mock import patch

import numpy as np

from src.coupled_model import Drive, simulate_coupled
from src.deployment import Cost, Day, Pool, Request, Service, Turnover, assess_fleet, run_day, select_fleet
from src.joint_design import Design, search_designs
from src.model import config
from src.risk_framework import operation_score, risk_sensitivity, summarize_risks


class Reference:
    def __init__(self, tau=.8, omega=None):
        self.curves = np.zeros((3, 2, 100))
        self.curves[0, 0] = tau
        self.curves[0, 1] = 1. if omega is None else omega

    def segment(self, *_, **__):
        return self.curves, "interpolation"


class TheoryChecks(unittest.TestCase):
    def setUp(self):
        self.seg = dict(length_m=120., slope_deg=8., step_height_m=0., terrain="ramp")
        p = patch.dict(config["routes"], tiny=dict(segments=[self.seg], length_m=120.))
        p.start()
        self.addCleanup(p.stop)

    def simulate(self, ref=None, **options):
        return simulate_coupled(ref or Reference(), "T", "tiny", **options)

    def test_positive_safety_lower_bound_and_failure(self):
        t = self.simulate(Reference(tau=1.77), safe=True, controller=(0., 0., 0., 0.))
        self.assertEqual(t["event"], "arrival")
        self.assertGreater(t["positive_Wh"], 0.)
        self.assertLessEqual(t["peak_Nm"], 120.+1e-8)
        p = self.simulate(Reference(tau=1.77), mode="P", safe=True)
        self.assertEqual(p["event"], "torque_infeasible")
        self.assertAlmostEqual(p["distance"], 0.)
        self.assertGreater(p["infeasible_min_excess"], 0.)

    def test_regeneration_full_and_active_braking_balance(self):
        ref = Reference(omega=np.r_[np.full(50, .2), np.full(50, -20.)])
        regenerative = self.simulate(ref, mode="C", mass=1., soc=.999, phase_error=.25,
                                     drive=Drive(kappa_minus=-.8, charge_limit_W=12.))
        self.assertAlmostEqual(regenerative["remaining_Wh"], 180.)
        self.assertAlmostEqual(regenerative["recovered_Wh"], .18, places=6)
        self.assertAlmostEqual(regenerative["used_Wh"], regenerative["discharged_Wh"]
                               -regenerative["recovered_Wh"], places=7)
        braking = self.simulate(ref, mode="C", phase_error=.25, drive=Drive(kappa_minus=.3))
        self.assertAlmostEqual(braking["used_Wh"], braking["positive_Wh"]/.625
                               +.3*braking["negative_Wh"]+5*braking["minutes"]/60)
        self.assertGreater(braking["mismatch_Wh"], 0.)
        self.assertAlmostEqual(self.simulate(ref, phase=.25)["mismatch_Wh"], 0.)

    def test_budget_rest_and_rescue_pace(self):
        self.seg["length_m"] = 1860.
        t = self.simulate(mass=1., soc=.21, reserve=.15, safe=True, budget=True, mode="C")
        self.assertIn("arrival", t["event"])
        self.assertAlmostEqual(t["minutes"], 36.)
        self.assertGreaterEqual(t["remaining_Wh"], 27.-1e-7)
        fail = self.simulate(mass=1., soc=.16, reserve=.15, safe=True, budget=True)
        self.assertEqual(fail["event"], "budget_infeasible")
        t = simulate_coupled(Reference(), "R", "tiny", mode="N", task_pace=True)
        self.assertAlmostEqual(t["minutes"], 1860/66.)

    def test_weighted_risk_priority_and_censoring(self):
        ref = Reference(omega=np.r_[np.full(50, .2), np.full(50, -20.)])
        gait = self.simulate(ref, phase_error=.25, mode="C")
        dead = self.simulate(soc=0.)
        tol = dict(E=.01, G=.01, J=.01)
        scores = summarize_risks([gait, dead], gait_tolerance=.001, tolerances=tol, weights=(3, 1))
        self.assertAlmostEqual(scores["metrics"]["E"]["probability"], .25)
        self.assertGreater(scores["metrics"]["G"]["risk"], 0.)
        self.assertTrue(scores["dominant"])
        unsafe = self.simulate(Reference(tau=3.), safe=True)
        scores = summarize_risks([gait, unsafe], gait_tolerance=0., tolerances=tol)
        self.assertEqual(scores["priority"], "joint_safety")
        self.assertTrue(isnan(scores["metrics"]["G"]["risk"]))
        self.assertEqual(scores["metrics"]["G"]["probability_bounds"], (.5, 1.))
        ranks = risk_sensitivity([dead, gait, unsafe], {"soc": [0., .8, 1.]}, gait_tolerance=0.)
        self.assertEqual({r["observed"] for r in ranks}, {2})

    def test_no_feasible_grid_returns_safe_prefix(self):
        segments = config["routes"]["tiny"]["segments"]
        segments.append(dict(self.seg, slope_deg=9.))

        class LaterBlocked(Reference):
            def segment(self, terrain, slope, height):
                return (Reference(tau=3.).curves if slope == 9. else self.curves), "interpolation"

        design = Design(1., (.5, 0., 0., 0.), 0., "hip")
        _, result = search_designs(LaterBlocked(), [design], [(1., {})], user="R", route="tiny",
                                   reference_policy=(design.controller, 0., "hip"), reserve=.15,
                                   gait_tolerance=.02, tolerances=dict(E=.01, G=.01, J=.01))
        self.assertEqual(result["sequential"]["status"], "no_feasible_reference_pack")
        self.assertEqual(result["joint"]["status"], "no_feasible_candidate")
        self.assertGreater(result["joint"]["fallback"][0], 0.)

    def test_design_to_fleet_and_dedicated_rescue(self):
        baseline = (.5, 0., 0., 0.)
        ref = Reference()
        designs = [Design(1., baseline, 0., "hip"), Design(2., (.8, .1, 0., 0.), 0., "hip")]
        rows, comparison = search_designs(ref, designs, [(1., {})], user="T", route="tiny",
                                          reference_policy=(baseline, 0., "hip"), reserve=.15,
                                          gait_tolerance=.02, tolerances=dict(E=.01, G=.01, J=.01))
        self.assertEqual(comparison["joint"]["status"], "feasible")
        self.assertEqual(comparison["reference_mass"], 1.)
        assisted = rows[0]["trips"][0]
        no_device = self.simulate(mode="N")
        service = Service.from_trip(assisted, no_device, hours=1., additional_hours=1.-assisted["minutes"]/60,
                                    additional_net_Wh=0., additional_discharge_Wh=0.,
                                    additional_benefit_Wh=0., additional_minimum_Wh=assisted["remaining_Wh"],
                                    risk=operation_score(rows[0]["risk"]), reserve=.15)
        mission = Service(2., 25., 25., None, 0.)
        visitors = tuple(Request(h, service) for h in (0., 1., 2.))
        rescue = (Request(.2, mission), Request(.3, mission))
        turnover = Turnover(65., .9, 0.)
        cost = Cost(300., 75., 30., 10., .8, .5, 10., 0., 0., 80.)
        self.assertEqual(run_day(Pool(1, 0, 1), visitors, turnover, close_h=10.)["served"], 2)
        self.assertEqual(run_day(Pool(1, 1, 1), visitors, turnover, close_h=10.)["served"], 3)
        rows = [assess_fleet(Pool(1, 1, 1), Pool(n, 0, 2), [Day(10., visitors, rescue)],
                             visitor_turnover=turnover, rescue_turnover=turnover, visitor_cost=cost,
                             rescue_cost=cost, close_h=10., response_h=.25, epsilon_R=0.)
                for n in (1, 2)]
        self.assertEqual(rows[0]["shortage_probability"], 1.)
        self.assertEqual(rows[1]["shortage_probability"], 0.)
        self.assertEqual(select_fleet(rows)["rescue"], [Pool(2, 0, 2)])
