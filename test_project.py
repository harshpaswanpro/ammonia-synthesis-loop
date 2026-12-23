import unittest

import numpy as np

from run import BASE, equilibrium_constant, reactor, solve_loop

FEED = np.array([75., 25., 0., 0.])


class TestLoop(unittest.TestCase):
    def test_equilibrium_constant_matches_published(self):
        # Published K for N2 + 3H2 = 2NH3 (Wikipedia, Haber process)
        for temp_c, k in {400: 1.64e-4, 450: 4.51e-5, 500: 1.45e-5}.items():
            self.assertAlmostEqual(equilibrium_constant(temp_c + 273.15) ** 2 / k, 1, delta=.06)

    def test_atoms_are_conserved_in_reactor(self):
        out = reactor(FEED, 450, 200)
        self.assertAlmostEqual(2 * out[0] + 3 * out[2], 150)
        self.assertAlmostEqual(2 * out[1] + out[2], 50)

    def test_le_chatelier(self):
        nh3 = lambda t, p: reactor(FEED, t, p)[2]
        self.assertGreater(nh3(400, 200), nh3(500, 200))
        self.assertGreater(nh3(450, 250), nh3(450, 150))

    def test_loop_mass_balance_closes(self):
        self.assertLess(solve_loop(**BASE)["mass_error"], 1e-5)

    def test_less_purge_builds_up_inerts(self):
        self.assertGreater(solve_loop(**{**BASE, "purge": .01})["inert_inlet"], solve_loop(**{**BASE, "purge": .10})["inert_inlet"])


if __name__ == "__main__":
    unittest.main()
