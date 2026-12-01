"""Tests for fitting.py. Run: python3 -m unittest -v test_fitting"""

import math
import unittest

import numpy as np

from fitting import fit_exponential, fit_runs
from gillespie import gillespie


class TestFitExponential(unittest.TestCase):

    def test_recovers_an_exact_curve(self):
        t = np.linspace(0, 300, 1001)
        for p_inf, p_start, k in [(400, 20, 0.05), (10, 500, 0.3), (1e4, 0, 0.002)]:
            with self.subTest(p_inf=p_inf, p_start=p_start, k=k):
                fit = fit_exponential(t, p_inf + (p_start - p_inf) * np.exp(-k * t))
                self.assertAlmostEqual(fit["p_inf"], p_inf, delta=1e-6 * max(p_inf, 1))
                self.assertAlmostEqual(fit["p_start"], p_start, delta=1e-6 * max(p_inf, 1))
                self.assertAlmostEqual(fit["k"], k, delta=1e-6 * k)
                self.assertAlmostEqual(fit["half_time"], math.log(2) / k, delta=1e-4 / k)
                self.assertAlmostEqual(fit["r_squared"], 1.0, places=9)

    def test_recovers_parameters_through_noise(self):
        rng = np.random.default_rng(0)
        t = np.linspace(0, 300, 1001)
        y = 400 - 400 * np.exp(-0.05 * t) + rng.normal(0, 20, t.size)
        y[0] = 0.0                                        # a run starts from known counts
        fit = fit_exponential(t, y)
        self.assertAlmostEqual(fit["p_inf"], 400, delta=5)
        self.assertAlmostEqual(fit["k"], 0.05, delta=0.005)
        self.assertGreater(fit["r_squared"], 0.9)

    def test_average_of_many_cells_matches_the_paper(self):
        # one cell is noisy, but the average of many cells follows the paper's exact
        # mean curve (noise_theory.moments), so their fits must agree
        from noise_theory import moments
        t = np.linspace(0, 300, 301)
        _, exact_mean, _, _ = moments(1, 0.5, 10, 0.05, t)
        exact = fit_exponential(t, np.array(exact_mean))
        self.assertAlmostEqual(exact["p_inf"], 400, delta=0.01 * 400)   # Eq. 1 level
        runs = [gillespie(1, 0.5, 10, 0.05, 300, seed=s, n_points=301)[2] for s in range(200)]
        fit = fit_exponential(t, np.mean(runs, axis=0))
        self.assertAlmostEqual(fit["p_inf"], exact["p_inf"], delta=0.03 * 400)
        self.assertAlmostEqual(fit["k"], exact["k"], delta=0.12 * exact["k"])

    def test_rate_is_gamma_p_when_mrna_is_short_lived(self):
        # the average rises like 1 - exp(-gamma_p t) once mRNA settles much faster than
        # protein; with slower mRNA the start is delayed and the fitted k is lower
        from noise_theory import moments
        t = np.linspace(0, 300, 301)
        fast = fit_exponential(t, np.array(moments(1, 50, 1000, 0.05, t)[1]))
        slow = fit_exponential(t, np.array(moments(1, 0.5, 10, 0.05, t)[1]))
        self.assertAlmostEqual(fast["k"], 0.05, delta=0.01 * 0.05)
        self.assertLess(slow["k"], fast["k"])

    def test_short_run_is_flagged_as_not_settled(self):
        t = np.linspace(0, 10, 101)                       # 0.5 of 1/k
        fit = fit_exponential(t, 400 - 400 * np.exp(-0.05 * t))
        self.assertFalse(fit["settled"])
        t = np.linspace(0, 300, 101)                      # 15 / k
        self.assertTrue(fit_exponential(t, 400 - 400 * np.exp(-0.05 * t))["settled"])

    def test_flat_curve(self):
        t = np.linspace(0, 10, 11)
        fit = fit_exponential(t, np.full(11, 7.0))
        np.testing.assert_allclose(fit["curve"], 7.0)
        self.assertEqual(fit["r_squared"], 1.0)

    def test_start_is_the_first_value_not_negative(self):
        # a single exponential can't follow the delay while the first mRNA is made; with
        # a free start the fit went negative (about -90 proteins) to make up for it
        for seed in range(1, 11):
            t, _, p = gillespie(1, 0.5, 10, 0.05, 300, seed=seed, n_points=1001)
            fit = fit_exponential(t, p)
            self.assertEqual(fit["p_start"], 0.0)
            self.assertGreaterEqual(min(fit["curve"]), 0.0)

    def test_times_need_not_start_at_zero(self):
        t = np.linspace(50, 350, 601)
        fit = fit_exponential(t, 400 + (20 - 400) * np.exp(-0.05 * (t - 50)))
        self.assertAlmostEqual(fit["p_start"], 20, places=4)

    def test_one_curve_through_several_runs(self):
        # three exact curves with the same p_inf and k but different starts and lengths
        runs = []
        for start, length in [(0, 300), (100, 200), (600, 400)]:
            t = np.linspace(0, length, 201)
            runs.append((t, 400 + (start - 400) * np.exp(-0.05 * t)))
        fit = fit_runs(runs)
        self.assertAlmostEqual(fit["p_inf"], 400, delta=1e-6)
        self.assertAlmostEqual(fit["k"], 0.05, delta=1e-8)
        self.assertEqual(len(fit["curves"]), 3)
        for (t, y), curve in zip(runs, fit["curves"]):
            np.testing.assert_allclose(curve, y, atol=1e-6)    # each from its own start

    def test_one_run_is_the_same_as_fit_exponential(self):
        t, _, p = gillespie(1, 0.5, 10, 0.05, 300, seed=1, n_points=1001)
        single, pooled = fit_exponential(t, p), fit_runs([(t, p)])
        self.assertEqual(single["p_inf"], pooled["p_inf"])
        self.assertEqual(single["k"], pooled["k"])

    def test_pooling_many_cells_finds_the_average_curve(self):
        # one curve through 50 simulated cells agrees with the fit to the paper's exact mean
        from noise_theory import moments
        t = np.linspace(0, 300, 301)
        exact = fit_exponential(t, np.array(moments(1, 0.5, 10, 0.05, t)[1]))
        runs = [gillespie(1, 0.5, 10, 0.05, 300, seed=s, n_points=301)[::2] for s in range(50)]
        fit = fit_runs([(t_run, p_run) for t_run, p_run in runs])
        self.assertAlmostEqual(fit["p_inf"], exact["p_inf"], delta=0.04 * 400)
        self.assertAlmostEqual(fit["k"], exact["k"], delta=0.2 * exact["k"])

    def test_rejects_bad_input(self):
        for times, values in [([0, 1], [0, 1]),                    # too few points
                              ([0, 1, 1], [0, 1, 2]),              # not increasing
                              ([0, 1, 2], [0, 1]),                 # lengths differ
                              ([0, 1, 2], [0, float("nan"), 2])]:  # not finite
            with self.subTest(times=times, values=values):
                with self.assertRaises(ValueError):
                    fit_exponential(times, values)
        with self.assertRaises(ValueError):
            fit_runs([])


if __name__ == "__main__":
    unittest.main()
