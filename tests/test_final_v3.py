import unittest
from dataclasses import replace

import numpy as np
from scipy.integrate import solve_ivp

from experiments.m03_solver import Design
from experiments.v3_control import Controller, Envelope
from experiments.v3_m06 import evaluations, wilson
from experiments.v3_m07 import service_from_vector
from experiments.v3_trip import RouteModel, Trip, fatigue_parameters, fatigue_step, nominal_integral, schedule
from gait_coupling import GaitReference
from model import config


class FinalV3Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = GaitReference()
        cls.design = Design('hip_ankle', 1., 1.2, 30., 'signed')

    def test_exact_held_fatigue_and_energy_against_adaptive_ode(self):
        for base, relief, nominal in ((380., 42., 35.), (100., 100., 105.), (100., 108., 111.)):
            initial, minutes, body = .35, 2., 65.
            ticket = Trip()
            power, slope, coefficient, _ = fatigue_parameters(initial, base, relief, body, ticket)
            def rhs(t, state):
                actual = max(0., (1+.15*state[0])*base-relief)
                counterfactual = max(0., (1+.15*state[0])*base-nominal)
                return coefficient*actual**1.5, actual/60, counterfactual/60
            exact = solve_ivp(rhs, (0., minutes), (initial, 0., 0.), rtol=1e-11, atol=1e-13).y[:, -1]
            actual = (*fatigue_step(initial, power, slope, coefficient, minutes),
                      nominal_integral(initial, base, nominal, power, slope, coefficient, minutes))
            np.testing.assert_allclose(actual, exact, atol=1e-9)

    def test_exact_fatigue_threshold_time(self):
        ticket = Trip()
        initial, base, relief = .45, 420., 25.
        power, slope, coefficient, duration = fatigue_parameters(initial, base, relief, 65., ticket)
        last, _ = fatigue_step(initial, power, slope, coefficient, duration)
        self.assertAlmostEqual(last, 1.)
        earlier, _ = fatigue_step(initial, power, slope, coefficient, duration*.99)
        self.assertLess(earlier, 1.)

    def test_zero_charge_for_both_reserve_settings(self):
        route = RouteModel(self.reference, 'T', 'S1', self.design)
        for reserve in (0., .15):
            result = route.run(Trip(soc=0., reserve=reserve))
            self.assertEqual(result['event'], 'depletion')
            self.assertGreater(result['dead_load_severity'], 0.)

    def test_exact_energy_and_fatigue_ties(self):
        route = RouteModel(self.reference, 'T', 'S1', self.design)
        result = route.run(Trip(), strategy='weighted', lookahead=True)
        self.assertLess(abs(result['energy_balance_Wh']), 1e-9)
        self.assertGreater(result['known_exposure_minutes'], 0.)
        self.assertLessEqual(result['peak_Nm'], 120.+1e-7)

    def test_independent_power_and_no_oracle(self):
        route = RouteModel(self.reference, 'T', 'S1', self.design, independent=True)
        first = route.run(Trip(phase=(.05, 0., .05), load=(.5, 1.5)), record=True)
        second = route.run(Trip(phase=(-.05, .05, 0.), load=(1.5, .5)), record=True)
        for joint in ('hip', 'knee', 'ankle'):
            key = f'command_{joint}_Nm'
            self.assertAlmostEqual(first['trajectory'][0][key], second['trajectory'][0][key])

    def test_direction_limit_tightens_safe_set(self):
        segment = config['routes']['S1']['segments'][0]
        curves, _ = self.reference.segment(segment['terrain'], segment['slope_deg'], segment['step_height_m'])
        control = Controller(curves, segment, 'T', self.design,
                             envelope=Envelope(positive_torque_Nm=0., negative_torque_Nm=0.))
        self.assertIsNone(control.optimize('min_battery')[1])

    def test_refusal_has_unknown_risks_and_no_exposure(self):
        result = RouteModel(self.reference, 'R', 'S1', self.design).run(Trip())
        self.assertEqual(result['known_exposure_minutes'], 0.)
        self.assertEqual({v[0] for v in evaluations(result).values()}, {None})
        self.assertAlmostEqual(wilson(0, 1000)[1], .00382676)

    def test_repeat_route_keeps_accumulated_time(self):
        trip = Trip(repeats=2, deadline=90., step_minutes=30.)
        steps = list(schedule(config['routes']['S1']['segments'], trip))
        self.assertTrue(any(i >= len(config['routes']['S1']['segments']) for i, *_ in steps))
        self.assertAlmostEqual(sum(s[-1] for s in steps), 90.)

    def test_service_rejects_missing_return_evidence(self):
        with self.assertRaises(ValueError):
            service_from_vector({}, {}, identity=(), independent_admission=True, capacity=180., reserve=.15,
                                additional_hours=2., additional_net_Wh=40., additional_benefit_Wh=0.,
                                complete_service_evidence=False, risk=None)


if __name__ == '__main__':
    unittest.main()
