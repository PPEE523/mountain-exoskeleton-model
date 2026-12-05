import unittest

import numpy as np

from experiments.m03_solver import Design, positive_cap, gravity_power, TOL
from experiments.v3_control import error_breakpoints, powers, sample_grid, sampled_waveforms
from experiments.v3_rc2 import evidence, policy_key, phase_audit
from experiments.v3_trip import RouteModel, Trip
from gait_coupling import GaitReference


class SafetyAndIdentity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.design = Design('hip_ankle',1.5,1.2,30.,'signed')
        cls.model = RouteModel(GaitReference(),'T','S1',cls.design,independent=True,dense=True)

    def test_gravity_term_changes_with_speed_and_default_matches(self):
        q, w = np.ones((3,100))*100,np.ones((3,100))
        base = positive_cap(q,w,65,9,.8)
        self.assertAlmostEqual(base,gravity_power(65,9,.8,1.))
        self.assertEqual(base,positive_cap(q,w,65,9,.8,speed=1.))
        self.assertAlmostEqual(positive_cap(q,w,65,9,.8,speed=.8),.8*base)
        self.assertAlmostEqual(positive_cap(q,w,65,9,.8,speed=1.4),1.4*base)
        self.assertEqual(positive_cap(q,w,65,9,25.,speed=1.4),26.)

    def test_breakpoints_bound_dense_common_and_independent_errors(self):
        design_phase = (-.023,.017,.042)
        angles = np.arange(100)/100
        wave = np.array([np.sin((j+1)*2*np.pi*angles) for j in range(3)])
        omega = sample_grid(np.array([np.cos((j+1)*2*np.pi*angles+.1) for j in range(3)]),400)
        a = np.array([15.,20.,30.])
        samples = error_breakpoints(400,design_phase,-.05,.05,100)
        p,n = powers(sampled_waveforms(wave,design_phase,samples,400),omega)
        target = np.linspace(-.05,.05,701)
        tested_p,tested_n = powers(sampled_waveforms(wave,design_phase,target,400),omega)
        for coeff,check in ((p,tested_p),(p/.625+.3*n,tested_p/.625+.3*tested_n)):
            self.assertLessEqual((check@a).max(),(coeff@a).max()+1e-11)
            self.assertTrue(np.all(check.max(axis=0)<=coeff.max(axis=0)+1e-11))

    def test_every_executed_command_respects_dense_caps_and_energy_allowance(self):
        ticket = Trip(soc=.25,load=(1.5,.5),phase=(.05,0.,-.05),braking=.3)
        result = self.model.run(ticket,strategy='nominal',lookahead=True,record=True)
        self.assertIn('arrival',result['event'].split('+'))
        self.assertLess(abs(result['energy_balance_Wh']),TOL)
        audit = list(phase_audit(self.model,ticket,result,'test','hold',{}))
        self.assertEqual(len(audit)//3,sum(not r['resting'] and r['interval_minutes']>0 for r in result['trajectory']))
        self.assertGreater(len({r['step'] for r in audit}),9)
        self.assertLess(max(r['independent_positive_W'] for r in audit),26.)
        self.assertLessEqual(max(r['allowance_excess_W'] for r in audit),TOL)
        self.assertLessEqual(max(r['residual_Nm'] for r in audit),120.+TOL)
        self.assertGreaterEqual(result['remaining_Wh'],.15*270-TOL)

    def test_policy_identifier_distinguishes_same_hardware_and_controls(self):
        base = policy_key('T','S1',self.design,'nominal',True)
        self.assertNotEqual(base,policy_key('T','S1',self.design,'nominal',False))
        self.assertNotEqual(base,policy_key('T','S1',self.design,'weighted',True))
        other = Design('hip_ankle',1.5,1.2,30.,'signed',phases=(.01,0.,0.))
        self.assertNotEqual(base,policy_key('T','S1',other,'nominal',True))


class RiskSeverity(unittest.TestCase):
    def setUp(self):
        self.row = dict(event='arrival',peak_Nm=150.,known_exposure_minutes=10.,
                        overload_minutes=2.,overload_excess_Nm_min=60.,overload_phase_minutes=.25,
                        gait_loss_Wh=3.,gait_nominal_Wh=100.,dead_load_severity=None)

    def test_severity_denominators_are_distinct(self):
        result = evidence(self.row)
        self.assertEqual(result['J_peak_loss'],.25)
        self.assertAlmostEqual(result['J_time_loss'],.05)
        self.assertAlmostEqual(result['J_phase_fraction_loss'],.025)
        self.assertEqual(result['J_phase_minutes_loss'],.25)
        self.assertEqual(result['G_loss'],.03)

    def test_refusal_does_not_turn_prefix_overload_into_a_nonevent(self):
        result = evidence(dict(self.row,event='exposure_stress_rejected'))
        self.assertTrue(result['J_event'])
        self.assertTrue(result['safety_refusal'])
        self.assertIsNone(result['J_peak_loss'])
        self.assertEqual(result['prefix_peak_excess'],.25)
        self.assertIsNone(result['G_event'])

    def test_empty_execution_has_no_gait_denominator(self):
        result = evidence(dict(self.row,event='reserve',peak_Nm=None,known_exposure_minutes=0.,
                               overload_minutes=0.,overload_excess_Nm_min=0.,
                               overload_phase_minutes=0.,gait_loss_Wh=0.,gait_nominal_Wh=0.))
        self.assertIsNone(result['G_event'])
        self.assertFalse(result['J_event'])
        self.assertFalse(result['E_event'])


if __name__ == '__main__':
    unittest.main()
