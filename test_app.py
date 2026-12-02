"""Tests for app.py (the web API). Run: python3 -m unittest -v test_app

Three groups:
  TestConnection  - each endpoint returns exactly what calling the model module
                    directly returns, so the API is wired to the real code.
  TestBehaviour   - answers are right, bad input gives a clear 400/422, limits hold.
  TestLiveServer  - real HTTP requests to a running server. By default it starts
                    uvicorn locally; set APP_URL to test a deployed site instead:
                        APP_URL=https://your-app.vercel.app python3 -m unittest -v test_app

Needs: fastapi, httpx, uvicorn (pip install -r requirements.txt httpx uvicorn).
"""

import json
import math
import os
import socket
import subprocess
import sys
import time
import unittest
import urllib.error
import urllib.request

import numpy as np
from fastapi.testclient import TestClient

import app as app_module
from app import MAX_TRAJECTORY_POINTS, app
from cascade import cascade_stats
from gene_expression import (
    ACTIVATOR,
    REPRESSOR,
    hill,
    mrna_steady_state,
    protein_steady_state,
    transcription_rate,
)
from gillespie import gillespie, steady_state_stats
from noise_theory import moments, predict

client = TestClient(app)

R, GAMMA_M, BETA, GAMMA_P = 1, 0.5, 1, 0.5
FACTORS = [
    {"x": 2.0, "K": 1.0, "n": 2.0, "kind": REPRESSOR},
    {"x": 5.0, "K": 3.0, "n": 1.5, "kind": ACTIVATOR},
]


def as_tuples(factors):
    return [(f["x"], f["K"], f["n"], f["kind"]) for f in factors]


def post_ok(test, path, body):
    response = client.post(path, json=body)
    test.assertEqual(response.status_code, 200, response.text)
    return response.json()


class TestConnection(unittest.TestCase):
    """API output == direct call into the existing modules."""

    def test_health(self):
        response = client.get("/api/health")
        self.assertEqual(response.status_code, 200)
        data = response.json()
        self.assertEqual(data["status"], "ok")
        self.assertEqual(data["model_check"], 1.0)  # repressor at x = 0 -> r = r_max
        self.assertEqual(data["kinds"], [REPRESSOR, ACTIVATOR])

    def test_steady_state_matches_gene_expression(self):
        # distinct rates, so a swapped argument (e.g. gamma_m <-> gamma_p) is caught
        gamma_m, beta, gamma_p = 0.5, 2.0, 0.2
        body = {"factors": FACTORS, "r_max": 1.0, "r_basal": 0.01,
                "gamma_m": gamma_m, "beta": beta, "gamma_p": gamma_p}
        data = post_ok(self, "/api/steady-state", body)

        factors = as_tuples(FACTORS)
        r = transcription_rate(factors, r_max=1.0, r_basal=0.01)
        m = mrna_steady_state(r, gamma_m)
        p = protein_steady_state(m, beta, gamma_p)
        self.assertEqual(data["hill"], [hill(*f) for f in factors])
        self.assertEqual(data["r"], r)
        self.assertEqual(data["m"], m)
        self.assertEqual(data["p"], p)

    def test_rate_curve_matches_gene_expression(self):
        body = {"factors": FACTORS, "sweep": 1, "x_min": 0, "x_max": 10, "n_points": 50}
        data = post_ok(self, "/api/rate-curve", body)

        x = np.linspace(0, 10, 50)
        factors = as_tuples(FACTORS)
        factors[1] = (x, 3.0, 1.5, ACTIVATOR)
        np.testing.assert_allclose(data["x"], x)
        np.testing.assert_allclose(data["r"], transcription_rate(factors), rtol=1e-12)

    def test_gillespie_matches_module_with_same_seed(self):
        body = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P,
                "t_max": 100, "seed": 7, "n_points": 201}
        data = post_ok(self, "/api/gillespie", body)

        times, ms, ps = gillespie(R, GAMMA_M, BETA, GAMMA_P, 100, seed=7, n_points=201)
        np.testing.assert_allclose(data["t"], times)
        self.assertEqual(data["m"], ms.tolist())
        self.assertEqual(data["p"], ps.tolist())

    def test_gillespie_autorepression_matches_module(self):
        body = {"r": 5, "gamma_m": GAMMA_M, "beta": 2, "gamma_p": GAMMA_P, "t_max": 50,
                "seed": 3, "n_points": 101,
                "autorepression": {"K": 10, "n": 2, "r_basal": 0.1}}
        data = post_ok(self, "/api/gillespie", body)

        _, ms, ps = gillespie(5, GAMMA_M, 2, GAMMA_P, 50, seed=3, n_points=101,
                              autorepression=(10, 2, 0.1))
        self.assertEqual(data["m"], ms.tolist())
        self.assertEqual(data["p"], ps.tolist())

    def test_gillespie_stats_matches_module(self):
        body = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P,
                "t_max": 2000, "t_burn": 50, "seed": 1}
        data = post_ok(self, "/api/gillespie-stats", body)

        stats = steady_state_stats(R, GAMMA_M, BETA, GAMMA_P, 2000, t_burn=50, seed=1)
        for key, value in stats.items():
            self.assertAlmostEqual(data["simulated"][key], value, places=12)

    def test_cascade_matches_module(self):
        body = {"k_r1": 0.01, "k_r_max": 0.02, "k_d": 50, "b": [5, 5],
                "mrna_half_life": 120, "protein_half_life": 3600,
                "t_max": 20000, "t_burn": 1000, "seed": 2}
        data = post_ok(self, "/api/cascade", body)

        means, fanos = cascade_stats(0.01, 0.02, 50, [5, 5], 120, 3600, 20000, 1000, seed=2)
        np.testing.assert_allclose(data["mean"], means, rtol=1e-12)
        np.testing.assert_allclose(data["fano"], fanos, rtol=1e-12)


class TestTimeCourse(unittest.TestCase):
    """/api/time-course: the data behind the graphing page."""

    BODY = {"r": 1.0, "gamma_m": 0.5, "beta": 10.0, "gamma_p": 0.05,
            "t_max": 100.0, "seed": 3, "n_points": 201}

    def test_trajectory_matches_gillespie_module(self):
        data = post_ok(self, "/api/time-course", self.BODY)
        b = self.BODY
        t, m, p = gillespie(b["r"], b["gamma_m"], b["beta"], b["gamma_p"], b["t_max"],
                            seed=b["seed"], n_points=b["n_points"])
        self.assertEqual(data["t"], t.tolist())
        self.assertEqual(data["m"], m.tolist())
        self.assertEqual(data["p"], p.tolist())

    def test_deterministic_curve_matches_exact_solution(self):
        data = post_ok(self, "/api/time-course", self.BODY)
        t = np.array(data["t"])
        gm, gp, r, beta = 0.5, 0.05, 1.0, 10.0
        m_exact = r / gm * (1 - np.exp(-gm * t))
        p_exact = r * beta / (gm * gp) * (
            1 - (gp * np.exp(-gm * t) - gm * np.exp(-gp * t)) / (gp - gm))
        np.testing.assert_allclose(data["det_m"], m_exact, rtol=1e-6, atol=1e-9)
        np.testing.assert_allclose(data["det_p"], p_exact, rtol=1e-6, atol=1e-6)
        self.assertAlmostEqual(data["theory"]["mean_p"], 400.0)
        self.assertAlmostEqual(data["theory"]["fano_p"], 1 + 10 / 0.55)

    def test_paper_theory_band_without_feedback(self):
        data = post_ok(self, "/api/time-course", self.BODY)
        self.assertEqual(data["curve"], "paper")
        t = np.array(data["t"])
        _, mean_p, var_m, var_p = moments(1.0, 0.5, 10.0, 0.05, t)
        np.testing.assert_allclose(data["sd_p"], np.sqrt(var_p), rtol=1e-12)
        np.testing.assert_allclose(data["sd_m"], np.sqrt(var_m), rtol=1e-12)
        self.assertEqual(data["sd_p"][0], 0.0)  # every cell starts with no molecules

    def test_feedback_settles_at_self_consistent_level(self):
        body = dict(self.BODY, t_max=400.0,
                    autorepression={"K": 100.0, "n": 2.0, "r_basal": 0.0})
        data = post_ok(self, "/api/time-course", body)
        self.assertNotIn("theory", data)
        self.assertEqual(data["curve"], "deterministic")
        self.assertIsNone(data["sd_p"])
        p = data["det_p"][-1]
        r_of_p = transcription_rate([(p, 100.0, 2.0, REPRESSOR)], r_max=1.0, r_basal=0.0)
        # at the fixed point p = beta * r(p) / (gamma_m * gamma_p)
        self.assertAlmostEqual(p, 10.0 * r_of_p / (0.5 * 0.05), delta=0.01 * p)
        self.assertLess(p, 400.0)  # repression lowers the level

    def test_bad_values_give_400(self):
        for label, change in {"negative r": {"r": -1}, "zero t_max": {"t_max": 0},
                              "basal above r": {"autorepression":
                                                {"K": 1, "n": 2, "r_basal": 5}}}.items():
            with self.subTest(label):
                response = client.post("/api/time-course", json=dict(self.BODY, **change))
                self.assertEqual(response.status_code, 400)
                self.assertIn("error", response.json())

    def test_zero_degradation_has_no_theory(self):
        data = post_ok(self, "/api/time-course", dict(self.BODY, gamma_p=0))
        self.assertNotIn("theory", data)


class TestParameterUpload(unittest.TestCase):
    """/api/parse-parameters: the page's "Load from text file" button."""

    def test_returns_parsed_values_and_feedback_flag(self):
        data = post_ok(self, "/api/parse-parameters", {"text": "r = 2\nbeta = 5\n"})
        self.assertEqual(data, {"values": {"r": 2.0, "beta": 5.0}, "feedback": None})
        data = post_ok(self, "/api/parse-parameters", {"text": "feedback = 0"})
        self.assertIs(data["feedback"], False)
        data = post_ok(self, "/api/parse-parameters", {"text": "K = 100\nn = 2"})
        self.assertTrue(data["feedback"])

    def test_bad_file_gives_400_with_line_number(self):
        response = client.post("/api/parse-parameters", json={"text": "r = 1\nbogus = 2"})
        self.assertEqual(response.status_code, 400)
        self.assertIn("line 2", response.json()["error"])

    def test_size_cap(self):
        response = client.post("/api/parse-parameters", json={"text": "#" * 10_001})
        self.assertEqual(response.status_code, 422)

    def test_page_has_upload_button(self):
        self.assertIn("/api/parse-parameters", client.get("/simulator").text)


class TestNoiseCheck(unittest.TestCase):
    """/api/noise-check: measured protein noise vs the paper's formula."""

    LN2 = math.log(2)
    PAPER = {"r": 0.01, "gamma_m": LN2 / 120, "beta": 20 * LN2 / 120, "gamma_p": LN2 / 3600}

    def test_paper_parameters_match_eq1(self):
        data = post_ok(self, "/api/noise-check", self.PAPER)
        self.assertEqual(data["formula"], "Eq. 1")
        self.assertAlmostEqual(data["fano"]["paper"], 20.3548, places=3)
        self.assertTrue(data["fano"]["match"], data)
        self.assertTrue(data["mean"]["match"], data)
        self.assertLess(data["fano"]["se"], 0.5)  # runs are long enough to be informative

    def test_feedback_uses_eq3(self):
        body = dict(self.PAPER, r=1200 * self.LN2 / 3600 / 10, beta=10 * self.LN2 / 120,
                    autorepression={"K": 800, "n": 2, "r_basal": 0})
        data = post_ok(self, "/api/noise-check", body)
        self.assertEqual(data["formula"], "Eq. 3")
        self.assertAlmostEqual(data["fano"]["paper"], 5.781, places=3)
        self.assertTrue(data["fano"]["match"], data)

    def test_same_seed_same_answer(self):
        # empty the server's memory of answers before each call, so the simulation
        # really runs twice (otherwise the second answer is just the remembered first)
        app_module._noise_check.cache_clear()
        a = post_ok(self, "/api/noise-check", dict(self.PAPER, seed=5))
        app_module._noise_check.cache_clear()
        b = post_ok(self, "/api/noise-check", dict(self.PAPER, seed=5))
        self.assertEqual(a, b)
        c = post_ok(self, "/api/noise-check", dict(self.PAPER, seed=6))
        self.assertNotEqual(a["fano"]["simulated"], c["fano"]["simulated"])

    def test_answers_are_remembered(self):
        app_module._noise_check.cache_clear()
        post_ok(self, "/api/noise-check", dict(self.PAPER, seed=7))
        post_ok(self, "/api/noise-check", dict(self.PAPER, seed=7))
        info = app_module._noise_check.cache_info()
        self.assertEqual((info.misses, info.hits), (1, 1))

    def test_formulas_not_applicable(self):
        for change in ({"gamma_p": 0}, {"r": 0}, {"beta": 0}):
            with self.subTest(change):
                response = client.post("/api/noise-check", json=dict(self.PAPER, **change))
                self.assertEqual(response.status_code, 400)

    def test_too_fast_to_measure(self):
        response = client.post("/api/noise-check", json={"r": 1e6, "gamma_m": 1, "beta": 1e3, "gamma_p": 1})
        self.assertEqual(response.status_code, 400)
        self.assertIn("too many reactions", response.json()["error"])

    def test_page_has_compare_and_noise_check(self):
        page = client.get("/simulator").text
        self.assertIn("/api/noise-check", page)
        self.assertIn("Keep this run", page)
        self.assertIn("Show Thattai et al. predicted curve", page)


class TestBehaviour(unittest.TestCase):
    """Correct answers, error handling, and limits."""

    # ----- correctness -----

    def test_repressor_curve_limits(self):
        # r(0) = r_max, r(K) = midpoint, r(large x) -> r_basal
        body = {"factors": [{"x": 0, "K": 2, "n": 4, "kind": REPRESSOR}],
                "x_min": 0, "x_max": 2, "n_points": 3, "r_max": 1.0, "r_basal": 0.0}
        data = post_ok(self, "/api/rate-curve", body)
        self.assertAlmostEqual(data["r"][0], 1.0)
        self.assertAlmostEqual(data["r"][2], 0.5)

    def test_log_x_curve(self):
        body = {"factors": FACTORS[:1], "x_min": 0.01, "x_max": 100,
                "n_points": 5, "log_x": True}
        data = post_ok(self, "/api/rate-curve", body)
        np.testing.assert_allclose(data["x"], [0.01, 0.1, 1, 10, 100])

    def test_gillespie_stats_close_to_theory(self):
        body = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P,
                "t_max": 20000, "t_burn": 100, "seed": 1}
        data = post_ok(self, "/api/gillespie-stats", body)
        sim, theory = data["simulated"], data["theory"]
        self.assertEqual(theory, {"mean_m": 2.0, "fano_m": 1.0, "mean_p": 4.0, "fano_p": 2.0})
        for key in theory:
            self.assertAlmostEqual(sim[key], theory[key], delta=0.1 * theory[key], msg=key)

    def test_no_theory_with_autorepression(self):
        body = {"r": 5, "gamma_m": GAMMA_M, "beta": 2, "gamma_p": GAMMA_P, "t_max": 100,
                "seed": 1, "autorepression": {"K": 10, "n": 2, "r_basal": 0.1}}
        self.assertNotIn("theory", post_ok(self, "/api/gillespie-stats", body))

    def test_trajectory_counts_are_nonnegative_integers(self):
        body = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P,
                "t_max": 200, "seed": 5}
        data = post_ok(self, "/api/gillespie", body)
        self.assertEqual(len(data["t"]), 1001)  # default n_points
        for values in (data["m"], data["p"]):
            self.assertTrue(all(v >= 0 and v == int(v) for v in values))

    def test_nan_becomes_null(self):
        # r = 0 from an empty start: nothing ever happens, mean 0 -> Fano is NaN,
        # which is not valid JSON; the API must send null instead.
        body = {"r": 0, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P, "t_max": 10}
        response = client.post("/api/gillespie-stats", json=body)
        self.assertEqual(response.status_code, 200)
        self.assertIsNone(response.json()["simulated"]["fano_m"])
        json.loads(response.text)  # strict JSON parse succeeds

    # ----- invalid values: the model's own checks -> 400 with a message -----

    def assert_400(self, path, body, words):
        response = client.post(path, json=body)
        self.assertEqual(response.status_code, 400, response.text)
        self.assertIn(words, response.json()["error"])

    def test_negative_hill_coefficient(self):
        bad = [{"x": 1, "K": 1, "n": -1, "kind": REPRESSOR}]
        self.assert_400("/api/steady-state",
                        {"factors": bad, "gamma_m": 1, "beta": 1, "gamma_p": 1},
                        "n must be positive")

    def test_basal_above_max(self):
        self.assert_400("/api/steady-state",
                        {"factors": FACTORS, "r_max": 0.1, "r_basal": 0.5,
                         "gamma_m": 1, "beta": 1, "gamma_p": 1},
                        "must be less than r_max")

    def test_zero_degradation_rate(self):
        self.assert_400("/api/steady-state",
                        {"factors": FACTORS, "gamma_m": 0, "beta": 1, "gamma_p": 1},
                        "gamma_m must be positive")

    def test_bad_axis_ranges(self):
        self.assert_400("/api/rate-curve", {"factors": FACTORS, "x_min": 5, "x_max": 1},
                        "x_min (5.0) must be less than x_max")
        self.assert_400("/api/rate-curve",
                        {"factors": FACTORS, "x_min": 0, "x_max": 1, "log_x": True},
                        "positive for a log x-axis")
        self.assert_400("/api/rate-curve", {"factors": FACTORS, "sweep": 2, "x_max": 1},
                        "sweep must be less than")

    def test_gillespie_bad_values(self):
        base = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P}
        self.assert_400("/api/gillespie", {**base, "t_max": -5}, "t_max must be positive")
        self.assert_400("/api/gillespie-stats", {**base, "t_max": 10, "t_burn": 20},
                        "t_burn must be in")
        self.assert_400("/api/gillespie",
                        {**base, "r": 1, "t_max": 10,
                         "autorepression": {"K": 1, "n": 1, "r_basal": 2}},
                        "r_basal (2.0) must be less than r")

    def test_cascade_bad_values(self):
        base = {"k_r1": 0.01, "k_r_max": 0.02, "k_d": 50, "b": [5],
                "mrna_half_life": 120, "protein_half_life": 3600, "t_max": 100, "t_burn": 0}
        self.assert_400("/api/cascade", {**base, "k_r1": 0}, "k_r1 must be positive")
        self.assert_400("/api/cascade", {**base, "b": [5, -1]}, "burst sizes")
        self.assert_400("/api/cascade", {**base, "t_burn": 100}, "t_burn must be in")

    # ----- malformed requests: rejected before reaching the model -> 422 -----

    def test_malformed_requests(self):
        cases = {
            "missing field": {"factors": FACTORS, "beta": 1, "gamma_p": 1},
            "unknown kind": {"factors": [{"x": 1, "K": 1, "n": 1, "kind": "enhancer"}],
                             "gamma_m": 1, "beta": 1, "gamma_p": 1},
            "text for a number": {"factors": FACTORS, "gamma_m": "fast",
                                  "beta": 1, "gamma_p": 1},
            "no factors": {"factors": [], "gamma_m": 1, "beta": 1, "gamma_p": 1},
        }
        for label, body in cases.items():
            with self.subTest(label):
                self.assertEqual(client.post("/api/steady-state", json=body).status_code, 422)

    def test_point_cap(self):
        body = {"r": R, "gamma_m": GAMMA_M, "beta": BETA, "gamma_p": GAMMA_P,
                "t_max": 10, "n_points": MAX_TRAJECTORY_POINTS + 1}
        self.assertEqual(client.post("/api/gillespie", json=body).status_code, 422)

    def test_simulator_serves_graphing_page(self):
        response = client.get("/simulator")
        self.assertEqual(response.status_code, 200)
        self.assertIn("text/html", response.headers["content-type"])
        self.assertIn("/api/time-course", response.text)  # the page calls this endpoint
        self.assertEqual(client.get("/docs").status_code, 200)

    def test_unknown_route_and_wrong_method(self):
        self.assertEqual(client.get("/api/nope").status_code, 404)
        self.assertEqual(client.get("/api/steady-state").status_code, 405)

    def test_all_endpoints_listed(self):
        paths = set(client.get("/openapi.json").json()["paths"])
        self.assertEqual(paths, {"/api/health", "/api/steady-state", "/api/rate-curve",
                                 "/api/gillespie", "/api/gillespie-stats", "/api/cascade",
                                 "/api/time-course", "/api/parse-parameters",
                                 "/api/noise-check", "/api/fit"})


class TestBugFixes(unittest.TestCase):
    """Inputs that used to hang the server or crash it with a 500 (found 2026-11-29)."""

    BODY = {"r": 1, "gamma_m": 0.5, "beta": 10, "gamma_p": 0.05, "t_max": 300, "seed": 1}
    STEEP = {"K": 200, "n": 500, "r_basal": 0}   # K^500 overflows a float

    def test_huge_runs_refused_instead_of_hanging(self):
        for change in ({"r": 1000, "beta": 1000, "gamma_m": 0.01}, {"t_max": 1e12}):
            with self.subTest(change):
                start = time.perf_counter()
                response = client.post("/api/time-course", json=dict(self.BODY, **change))
                self.assertEqual(response.status_code, 400)
                self.assertIn("reactions", response.json()["error"])
                self.assertLess(time.perf_counter() - start, 1)

    def test_slider_extremes_still_allowed(self):
        # the largest run the page's sliders can ask for must stay under the limit
        body = dict(self.BODY, r=5, gamma_m=0.01, beta=50, t_max=2000)
        response = client.post("/api/time-course", json=body)
        self.assertEqual(response.status_code, 200, response.text)

    def test_infinity_and_nan_rejected(self):
        for bad in ("Infinity", "NaN"):
            with self.subTest(bad):
                text = json.dumps(self.BODY).replace('"t_max": 300', f'"t_max": {bad}')
                response = client.post("/api/time-course", content=text,
                                       headers={"Content-Type": "application/json"})
                self.assertIn(response.status_code, (400, 422))

    def test_huge_start_count_rejected(self):
        response = client.post("/api/time-course", json=dict(self.BODY, p0=10 ** 30))
        self.assertEqual(response.status_code, 422)

    def test_noise_check_with_zero_K_is_a_400(self):
        body = dict(self.BODY, autorepression=dict(self.STEEP, K=0, n=2))
        response = client.post("/api/noise-check", json=body)
        self.assertEqual(response.status_code, 400)

    def test_steep_feedback_does_not_overflow(self):
        body = dict(self.BODY, autorepression=self.STEEP)
        data = post_ok(self, "/api/time-course", body)
        # a near-switch: protein rises until it reaches K = 200, then stays there
        self.assertAlmostEqual(data["det_p"][-1], 200, delta=5)
        self.assertGreater(max(data["p"]), 150)  # used to stay at 0 (NaN rate)
        noise = post_ok(self, "/api/noise-check", body)
        self.assertAlmostEqual(noise["mean"]["simulated"], 200, delta=5)


class TestBugFixes2(unittest.TestCase):
    """More inputs that crashed with a 500 or gave wrong curves (found 2026-11-30)."""

    BODY = TestBugFixes.BODY
    CELL = {"gamma_m": 1, "beta": 1, "gamma_p": 1}

    def test_steep_or_tiny_K_hill_functions(self):
        # K^500 and 1e-200^2 used to overflow / underflow: 500 errors or NaN
        steep = {"x": 300, "K": 200, "n": 500, "kind": REPRESSOR}
        data = post_ok(self, "/api/steady-state", dict(self.CELL, factors=[steep]))
        self.assertAlmostEqual(data["r"], 0.001)          # fully repressed: r_basal
        tiny = {"x": 0, "K": 1e-200, "n": 2, "kind": ACTIVATOR}
        data = post_ok(self, "/api/steady-state", dict(self.CELL, factors=[tiny]))
        self.assertAlmostEqual(data["r"], 0.001)          # activator absent: r_basal
        curve = post_ok(self, "/api/rate-curve", {"factors": [dict(steep, x=0)], "x_max": 1000})
        self.assertNotIn(None, curve["r"])
        curve = post_ok(self, "/api/rate-curve",
                        {"factors": [dict(tiny, kind=REPRESSOR)], "x_max": 1000})
        self.assertEqual(curve["r"][0], 1.0)              # x = 0: no repression
        self.assertNotIn(None, curve["r"])

    def test_seed_out_of_range_is_rejected(self):
        for path, body in (("/api/time-course", self.BODY), ("/api/noise-check", self.BODY)):
            for seed in (-5, 10 ** 30):
                with self.subTest(path=path, seed=seed):
                    response = client.post(path, json=dict(body, seed=seed))
                    self.assertEqual(response.status_code, 422)
        with self.assertRaises(ValueError):
            gillespie(1, 0.5, 10, 0.05, 10, seed=-1)

    def test_stats_without_mrna_decay(self):
        # the analytic formulas divide by gamma_m, which used to crash with a 500
        data = post_ok(self, "/api/gillespie-stats", dict(self.BODY, gamma_m=0, t_max=100))
        self.assertNotIn("theory", data)

    def test_feedback_curve_with_fast_decay_stays_right(self):
        # RK4 steps were too long for gamma_m = 10 over t = 20000 and det_m went negative
        feedback = {"K": 200, "n": 2, "r_basal": 0}
        body = dict(self.BODY, gamma_m=10, t_max=20000, autorepression=feedback)
        data = post_ok(self, "/api/time-course", body)
        self.assertGreaterEqual(min(data["det_m"]), 0)
        r, gamma_m, beta, gamma_p = body["r"], body["gamma_m"], body["beta"], body["gamma_p"]
        p_star, _ = predict(r, gamma_m, beta, gamma_p, (200, 2, 0))
        self.assertAlmostEqual(data["det_p"][-1], p_star, delta=0.01 * p_star)
        self.assertAlmostEqual(data["det_m"][-1], p_star * gamma_p / beta, delta=0.001)


class TestPages(unittest.TestCase):
    """The three web pages, their navigation, and every local file they link to."""

    # in the order the top rail lists them
    PAGES = {"/": "The scientific question and the paper",
             "/methods": "The functions and the Gillespie algorithm",
             "/simulator": "Gene expression grapher"}

    def test_home_page_is_the_question_page(self):
        self.assertIn("The scientific question and the paper", client.get("/").text)
        old = client.get("/question", follow_redirects=False)   # earlier address
        self.assertEqual(old.status_code, 301)
        self.assertEqual(old.headers["location"], "/")

    def test_same_top_rail_on_every_page(self):
        import re
        rails = set()
        for path in self.PAGES:
            html = client.get(path).text
            rail = re.search(r'<nav class="topnav">.*?</nav>', html, re.S).group(0)
            # the headline on the left goes to the question & paper page
            self.assertIn('<a class="brand" href="/">Gene Expression Simulator</a>', rail)
            links = re.findall(r'<a href="([^"]+)"', rail)
            self.assertEqual(links, list(self.PAGES))   # question, functions, simulator
            current = re.findall(r'<a href="([^"]+)" aria-current="page"', rail)
            self.assertEqual(current, [path])            # this page is highlighted
            rails.add(rail.replace(' aria-current="page"', ""))
        self.assertEqual(len(rails), 1)                   # otherwise identical

    def test_pages_load_and_link_to_each_other(self):
        for path, heading in self.PAGES.items():
            with self.subTest(path):
                response = client.get(path)
                self.assertEqual(response.status_code, 200)
                self.assertIn("text/html", response.headers["content-type"])
                self.assertIn(heading, response.text)
                for other in self.PAGES:
                    self.assertIn(f'href="{other}"', response.text)

    def test_every_local_link_and_image_works(self):
        import re
        targets = set()
        for path in self.PAGES:
            html = client.get(path).text
            targets |= {t for t in re.findall(r'(?:href|src)="(/[^"#]*)', html)}
        self.assertIn("/figures/fig2_replication.png", targets)
        self.assertIn("/parameter_files/paper_parameters.txt", targets)
        for target in sorted(targets):
            with self.subTest(target):
                self.assertEqual(client.get(target).status_code, 200)

    def test_parameter_file_download_is_the_file(self):
        response = client.get("/parameter_files/paper_parameters.txt")
        self.assertIn("text/plain", response.headers["content-type"])
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(here, "parameter_files", "paper_parameters.txt"), encoding="utf-8") as f:
            self.assertEqual(response.text, f.read())

    def test_only_listed_files_can_be_downloaded(self):
        for path in ("/figures/nope.png", "/figures/..%2Fapp.py", "/parameter_files/..%2Fapp.py",
                     "/parameter_files/app.py", "/static/../app.py"):
            with self.subTest(path):
                response = client.get(path)
                self.assertEqual(response.status_code, 404)
                self.assertNotIn("FastAPI", response.text)


class TestExponentialFit(unittest.TestCase):
    """/api/fit: one exponential curve through all the runs on the simulator's graph."""

    BODY = {"r": 1.0, "gamma_m": 0.5, "beta": 10.0, "gamma_p": 0.05,
            "t_max": 300.0, "n_points": 201}
    MODEL = {"r": 1.0, "gamma_m": 0.5, "beta": 10.0, "gamma_p": 0.05}

    def runs(self, seeds):
        out = []
        for seed in seeds:
            data = post_ok(self, "/api/time-course", dict(self.BODY, seed=seed))
            out.append({"t": data["t"], "p": data["p"]})
        return out

    def test_one_curve_through_several_runs_matches_fitting_module(self):
        from fitting import fit_runs
        runs = self.runs([1, 2, 3])
        data = post_ok(self, "/api/fit", {"runs": runs, "model": self.MODEL})
        direct = fit_runs([(r["t"], r["p"]) for r in runs])
        self.assertEqual(data["runs"], 3)
        for key in ("p_inf", "k", "half_time", "r_squared", "settled"):
            self.assertEqual(data[key], direct[key], key)
        self.assertEqual(len(data["curve"]), 201)            # one curve to draw
        self.assertEqual(data["curve"][0], 0.0)              # every run starts empty
        self.assertEqual(data["paper_p_inf"], 400.0)          # Eq. 1

    def test_more_runs_give_a_steadier_fit(self):
        # spread of p_inf over 5 different single runs vs over 5 fits of 4 runs each
        single = [post_ok(self, "/api/fit", {"runs": self.runs([s])})["p_inf"] for s in range(5)]
        pooled = [post_ok(self, "/api/fit", {"runs": self.runs(range(4 * j, 4 * j + 4))})["p_inf"]
                  for j in range(5)]
        self.assertLess(np.std(pooled), np.std(single))

    def test_feedback_model_compares_with_eq3(self):
        model = dict(self.MODEL, autorepression={"K": 200.0, "n": 2.0, "r_basal": 0.0})
        data = post_ok(self, "/api/fit", {"runs": self.runs([1]), "model": model})
        self.assertAlmostEqual(data["paper_p_inf"], 200.0, delta=1)

    def test_no_paper_value_without_shared_model(self):
        self.assertIsNone(post_ok(self, "/api/fit", {"runs": self.runs([1])})["paper_p_inf"])

    def test_bad_requests(self):
        run = {"t": [0, 1, 2], "p": [0, 1, 2]}
        for label, body, code in [
            ("no runs", {"runs": []}, 422),
            ("too many runs", {"runs": [run] * 6}, 422),
            ("too few points", {"runs": [{"t": [0, 1], "p": [0, 1]}]}, 422),
            ("lengths differ", {"runs": [{"t": [0, 1, 2], "p": [0, 1, 2, 3]}]}, 400),
            ("times not increasing", {"runs": [{"t": [0, 2, 1], "p": [0, 1, 2]}]}, 400),
        ]:
            with self.subTest(label):
                self.assertEqual(client.post("/api/fit", json=body).status_code, code)

    def test_simulator_has_fit_checkbox(self):
        page = client.get("/simulator").text
        self.assertIn('id="fitbox"', page)
        self.assertIn("/api/fit", page)


class TestBugFixes3(unittest.TestCase):
    """Bugs found 2026-12-01 by reading all the code and sending extreme inputs."""

    def test_nan_run_size_estimate_is_refused_not_run_forever(self):
        # beta = 0 times an infinite mRNA estimate is NaN, which slipped past the guard
        body = {"r": 1.7e308, "gamma_m": 1e-12, "beta": 0, "gamma_p": 50,
                "t_max": 1.7e308, "seed": 1}
        start = time.perf_counter()
        response = client.post("/api/time-course", json=body)
        self.assertEqual(response.status_code, 400)
        self.assertLess(time.perf_counter() - start, 1)

    def test_overflowing_rates_are_refused_not_run_forever(self):
        # gamma_m = beta = 1.7e308: once an mRNA exists the rates add up to infinity,
        # the waiting time became 0 and time stopped advancing
        body = {"r": 0.01, "gamma_m": 1.7e308, "beta": 1.7e308, "gamma_p": 1e-300,
                "t_max": 1e6, "seed": 1}
        start = time.perf_counter()
        response = client.post("/api/gillespie", json=body)
        self.assertEqual(response.status_code, 400)
        self.assertIn("overflow", response.json()["error"])
        self.assertLess(time.perf_counter() - start, 2)

    def test_tiny_decay_rates_do_not_crash_the_theory(self):
        body = {"r": 0.5, "gamma_m": 1e-300, "beta": 0, "gamma_p": 1e-300, "seed": 1,
                "t_max": 1, "t_burn": 0.5}
        data = post_ok(self, "/api/gillespie-stats", body)
        self.assertEqual(data["theory"]["mean_p"], 0.0)

    def test_enormous_decay_rate_does_not_crash(self):
        # the number of integration steps overflowed to infinity (500 error)
        body = {"r": 0, "gamma_m": 1.7e308, "beta": 1e-12, "gamma_p": 1e-12,
                "t_max": 1, "n_points": 3, "seed": 1}
        self.assertEqual(client.post("/api/time-course", json=body).status_code, 200)
        body["autorepression"] = {"K": 1, "n": 2, "r_basal": 0}
        body["r"] = 1
        self.assertEqual(client.post("/api/time-course", json=body).status_code, 200)

    def test_noise_check_with_slow_mrna_matches_exact_theory(self):
        # mRNA living 50x longer than protein: Eq. 1 is exact, but the burn-in only
        # lasted 10 protein lifetimes and the start-up inflated the Fano factor
        # (4.60 measured vs 2.96 exact)
        app_module._noise_check.cache_clear()
        data = post_ok(self, "/api/noise-check",
                       {"r": 1, "gamma_m": 0.01, "beta": 1, "gamma_p": 0.5, "seed": 0})
        self.assertTrue(data["fano"]["match"], data)
        self.assertTrue(data["mean"]["match"], data)

    def test_cascade_size_limit(self):
        body = {"k_r1": 1e3, "k_r_max": 1e3, "k_d": 50, "b": [20] * 6,
                "mrna_half_life": 120, "protein_half_life": 3600, "t_max": 1e9, "t_burn": 0}
        start = time.perf_counter()
        response = client.post("/api/cascade", json=body)
        self.assertEqual(response.status_code, 400)
        self.assertIn("reactions", response.json()["error"])
        self.assertLess(time.perf_counter() - start, 1)

    def test_plain_python_simulation_handles_steep_feedback(self):
        # without numba, (p/K)^n raised OverflowError when p started far above K
        import gillespie as g
        simulate = getattr(g._simulate, "py_func", g._simulate)   # the uncompiled code
        grid = np.linspace(0.0, 5.0, 3)
        ms, ps, _ = simulate(1.0, True, 200.0, 500.0, 0.0, 0.5, 10.0, 0.05,
                             0, 1000, 0.0, grid, 1)
        self.assertEqual(ps[0], 1000)
        self.assertTrue((ps >= 0).all())

    def test_parameter_file_with_byte_order_mark(self):
        import tempfile
        from parameter_file import parse_parameters, read_parameter_file
        self.assertEqual(parse_parameters("\ufeffr = 1\nbeta = 2"), {"r": 1.0, "beta": 2.0})
        with tempfile.NamedTemporaryFile("wb", suffix=".txt", delete=False) as f:
            f.write("r = 3\n".encode("utf-8-sig"))   # what Notepad writes
        try:
            self.assertEqual(read_parameter_file(f.name), {"r": 3.0})
        finally:
            os.remove(f.name)

    def test_interactive_rejects_nan_and_infinity(self):
        import io
        from contextlib import redirect_stdout
        from interactive import ask_float
        answers = iter(["nan", "inf", "-inf", "2.5"])
        with redirect_stdout(io.StringIO()) as out:
            value = ask_float("K", input_fn=lambda prompt="": next(answers))
        self.assertEqual(value, 2.5)
        self.assertEqual(out.getvalue().count("finite"), 3)

    def test_reset_restores_slider_ranges(self):
        page = client.get("/simulator").text
        self.assertIn("inp.slider.min = inp.lo", page)


class TestBugFixes4(unittest.TestCase):
    """Bugs found 2026-12-01 (second pass)."""

    def test_fit_with_bad_feedback_model_is_400_not_500(self):
        body = {"runs": [{"t": [0, 1, 2], "p": [1, 2, 3]}],
                "model": {"r": 1, "gamma_m": 1, "beta": 1, "gamma_p": 1,
                          "autorepression": {"K": 1, "n": 1, "r_basal": 5}}}
        self.assertEqual(client.post("/api/fit", json=body).status_code, 400)

    def test_predicted_curve_with_very_fast_decay(self):
        body = {"r": 1, "gamma_m": 0.5, "beta": 10, "gamma_p": 1e19, "t_max": 300, "seed": 1}
        data = post_ok(self, "/api/time-course", body)
        self.assertAlmostEqual(data["det_m"][-1], 2, places=6)   # was null
        self.assertIsNotNone(data["sd_p"][-1])

    def test_rate_curve_rejects_negative_x_min(self):
        body = {"factors": [{"x": 0, "K": 1, "n": 1, "kind": "activator"}],
                "x_min": -1e308, "x_max": 1e308}
        self.assertEqual(client.post("/api/rate-curve", json=body).status_code, 400)

    def test_simulator_page_drops_stale_answers(self):
        page = client.get("/simulator").text
        self.assertIn("++requestId; ++noiseId;", page)
        self.assertIn("kept.some(k => JSON.stringify(k.body) === JSON.stringify(current.body))", page)


def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class TestLiveServer(unittest.TestCase):
    """Real HTTP over the network: a local uvicorn server, or APP_URL if set."""

    @classmethod
    def setUpClass(cls):
        cls.server = None
        cls.base = os.environ.get("APP_URL", "").rstrip("/")
        if cls.base:
            return
        import importlib.util
        if importlib.util.find_spec("uvicorn") is None:
            raise RuntimeError("uvicorn is not installed, so the local server can't start: "
                               "pip install uvicorn (see README), or set APP_URL")
        port = _free_port()
        cls.base = f"http://127.0.0.1:{port}"
        cls.server = subprocess.Popen(
            [sys.executable, "-m", "uvicorn", "app:app", "--port", str(port)],
            cwd=os.path.dirname(os.path.abspath(__file__)),
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        deadline = time.time() + 30
        while time.time() < deadline:
            if cls.server.poll() is not None:   # the server exited: show why, now
                raise RuntimeError("uvicorn exited while starting:\n" + cls.server.stderr.read()[-2000:])
            try:
                urllib.request.urlopen(cls.base + "/api/health", timeout=1)
                return
            except (urllib.error.URLError, ConnectionError):
                time.sleep(0.2)
        cls.server.kill()
        raise RuntimeError("uvicorn did not start within 30 s")

    @classmethod
    def tearDownClass(cls):
        if cls.server is not None:
            cls.server.terminate()
            cls.server.wait(timeout=10)
            cls.server.stderr.close()

    def request(self, path, body=None):
        data = None if body is None else json.dumps(body).encode()
        req = urllib.request.Request(self.base + path, data=data,
                                     headers={"Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=60) as response:
                return response.status, json.loads(response.read())
        except urllib.error.HTTPError as err:
            return err.code, json.loads(err.read())

    def test_page_and_time_course_over_http(self):
        with urllib.request.urlopen(self.base + "/simulator", timeout=60) as response:
            self.assertEqual(response.status, 200)
            self.assertIn(b"/api/time-course", response.read())
        status, data = self.request("/api/time-course", {
            "r": 1, "gamma_m": 0.5, "beta": 10, "gamma_p": 0.05, "t_max": 300, "seed": 1})
        self.assertEqual(status, 200)
        self.assertEqual(len(data["p"]), 1001)

    def test_health_over_http(self):
        status, data = self.request("/api/health")
        self.assertEqual(status, 200)
        self.assertEqual(data["status"], "ok")

    def test_steady_state_over_http(self):
        status, data = self.request("/api/steady-state", {
            "factors": [{"x": 0, "K": 1, "n": 1, "kind": REPRESSOR}],
            "r_max": 1, "r_basal": 0, "gamma_m": 0.5, "beta": 2, "gamma_p": 0.25})
        self.assertEqual(status, 200)
        self.assertEqual((data["r"], data["m"], data["p"]), (1.0, 2.0, 16.0))

    def test_gillespie_over_http(self):
        # also exercises numba on the server (compile or cache load)
        status, data = self.request("/api/gillespie", {
            "r": 1, "gamma_m": 0.5, "beta": 1, "gamma_p": 0.5, "t_max": 50,
            "seed": 1, "n_points": 51})
        self.assertEqual(status, 200)
        self.assertEqual(len(data["p"]), 51)

    def test_error_over_http(self):
        status, data = self.request("/api/steady-state", {
            "factors": [{"x": 1, "K": -1, "n": 1, "kind": REPRESSOR}],
            "gamma_m": 1, "beta": 1, "gamma_p": 1})
        self.assertEqual(status, 400)
        self.assertIn("K must be positive", data["error"])


if __name__ == "__main__":
    unittest.main()
