import unittest
from energy_accounting import (split_mechanical_power, electrical_power,
                               integrate_energy, metabolic_power)


class EnergyAccountingTests(unittest.TestCase):
    def test_power_split(self):
        self.assertEqual(split_mechanical_power(12), (12, 0))
        self.assertEqual(split_mechanical_power(-7), (0, 7))
        self.assertEqual(split_mechanical_power(0), (0, 0))

    def test_battery_no_regeneration_default(self):
        self.assertAlmostEqual(electrical_power(-10, .625, 0, 5), 5)
        self.assertAlmostEqual(electrical_power(100, .625, 0, 5), 165)

    def test_regeneration_explicit_only(self):
        self.assertAlmostEqual(electrical_power(-10, .625, .7, 5), -2)
        self.assertAlmostEqual(electrical_power(-10, .625, 0, 5), 5)

    def test_component_battery_balance(self):\n        self.assertAlmostEqual(battery_power_from_components(100, 20, .5, .25, 5), 200)\n        self.assertAlmostEqual(battery_power_from_components(0, 20, .5, 0, 5), 5)\n\n    def test_energy_balance(self):
        b = integrate_energy(100, 36, .5, .8, 10)
        self.assertAlmostEqual(b.positive_mechanical_Wh, 1)
        self.assertAlmostEqual(b.battery_draw_Wh, 2)
        self.assertAlmostEqual(b.auxiliary_Wh, .1)
        self.assertAlmostEqual(b.net_mechanical_Wh, 1)

    def test_metabolic_floor_and_phase_wrap(self):
        a = metabolic_power(80, 100, .2, .15, 20, 2)
        b = metabolic_power(80, 100, .2, .15, 20, 2,
                            phase_error_cycles=1.0, phase_penalty_gain=0)
        self.assertAlmostEqual(a, b)
        self.assertGreaterEqual(a, 80)


if __name__ == "__main__":
    unittest.main()
