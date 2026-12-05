import unittest

import numpy as np

from src.coupled_model import Drive
from src.energy_accounting import (battery_power_from_components, electrical_power, integrate_energy,
                               metabolic_power, split_mechanical_power)
from src.biomechanics import power_coefficients


class EnergyAccountingTests(unittest.TestCase):
    def test_power_split(self):
        self.assertEqual(split_mechanical_power(12), (12, 0))
        self.assertEqual(split_mechanical_power(-7), (0, 7))
        self.assertEqual(split_mechanical_power(0), (0, 0))

    def test_power_split_before_bilateral_aggregation(self):
        basis = np.array([[20., 20.], [-15., -15.]])
        plus, minus = power_coefficients(basis, np.ones_like(basis))
        self.assertEqual((plus, minus), (40., 30.))
        self.assertAlmostEqual(battery_power_from_components(plus, minus, .625, 0., 5.), 69.)

    def test_battery_no_regeneration_default(self):
        self.assertAlmostEqual(electrical_power(-10, .625, 0, 5), 5)
        self.assertAlmostEqual(electrical_power(100, .625, 0, 5), 165)

    def test_regeneration_explicit_only(self):
        self.assertAlmostEqual(electrical_power(-10, .625, .7, 5), -2)
        self.assertAlmostEqual(electrical_power(-10, .625, 0, 5), 5)

    def test_component_battery_balance(self):
        self.assertAlmostEqual(battery_power_from_components(100, 20, .5, .25, 5), 200)
        self.assertAlmostEqual(battery_power_from_components(0, 20, .5, 0, 5), 5)
        self.assertAlmostEqual(Drive(eta=.5, kappa_minus=.4).power(100, 20, 0, 100), 213)
        regenerative = Drive(eta=.5, kappa_minus=-.5, charge_limit_W=7.)
        self.assertEqual(regenerative.power(0, 40, 99, 100), -7.)
        self.assertEqual(regenerative.power(0, 40, 100, 100), 0.)
        self.assertEqual(regenerative.power(5, 20, 100, 100), 5.)

    def test_energy_balance(self):
        b = integrate_energy(100, 36, .5, .8, 10)
        self.assertAlmostEqual(b.positive_mechanical_Wh, 1)
        self.assertAlmostEqual(b.battery_draw_Wh, 2)
        self.assertAlmostEqual(b.auxiliary_Wh, .1)
        self.assertAlmostEqual(b.net_mechanical_Wh, 1)

    def test_metabolic_floor_and_phase_wrap(self):
        matched = metabolic_power(80, 100, .2, .15, 20, 2)
        wrapped = metabolic_power(80, 100, .2, .15, 20, 2,
                                  phase_error_cycles=1.0, phase_penalty_gain=.5)
        shifted = metabolic_power(80, 100, .2, .15, 20, 2,
                                  phase_error_cycles=.25, phase_penalty_gain=.5)
        self.assertAlmostEqual(matched, wrapped)
        self.assertGreater(shifted, matched)
        self.assertEqual(metabolic_power(80, 100, .2, .15, 100, 2), 80.)
