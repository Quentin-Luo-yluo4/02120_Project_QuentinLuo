"""Fit an exponential approach to a steady level through simulated trajectories.

    p(t) = p_inf + (p_start - p_inf) * exp(-k * t)

p_inf is the level the curve settles at, p_start where it starts, and k how fast it
gets there (half-time ln 2 / k). For the gene model without feedback, the average
protein level follows almost exactly this shape when mRNA is short-lived: it settles
at r * beta / (gamma_m * gamma_p) with k close to gamma_p.

fit_runs() fits ONE curve (one p_inf and one k) through several runs at once, using
every point of every run. One simulated cell is noisy; several cells with the same
parameters give a much steadier p_inf and k. fit_exponential() is the one-run case.

p_start is not fitted: each run starts from its own first value, since a simulation
starts from known numbers of molecules. (Fitting it as well let it go negative, e.g.
-90 proteins, to make up for the short delay at the start while the first mRNA is
made, which one exponential cannot follow.)

How the fit works (least squares, numpy only, no scipy):
  - For a fixed k, p(t) - p_start exp(-k t) = p_inf (1 - exp(-k t)) is a straight
    line through the origin in p_inf, so the best p_inf has a one-line formula.
  - That leaves a search over k alone: a coarse scan over many orders of magnitude,
    then a golden-section search around the best value.
"""

import math

import numpy as np

GOLDEN = (math.sqrt(5) - 1) / 2


def _linear_fit(t, y, start, k):
    """Best p_inf for this k, and the sum of squared residuals. t, y and start are
    the points of all runs joined together; start is each point's run's first value."""
    decay = np.exp(-k * t)
    rise = 1.0 - decay
    target = y - start * decay
    denom = float(np.sum(rise * rise))
    p_inf = float(np.sum(rise * target)) / denom if denom > 0 else float(np.mean(start))
    residuals = target - p_inf * rise
    return p_inf, float(np.sum(residuals * residuals))


def _check_run(times, values):
    t = np.asarray(times, dtype=float)
    y = np.asarray(values, dtype=float)
    if t.ndim != 1 or t.shape != y.shape or len(t) < 3:
        raise ValueError("each run needs matching 1-D times and values with at least 3 points")
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(y))):
        raise ValueError("times and values must be finite numbers")
    if np.any(np.diff(t) <= 0):
        raise ValueError("times must be strictly increasing")
    return t - t[0], y


def fit_runs(runs):
    """Least-squares fit of ONE curve p(t) = p_inf + (p_start - p_inf) exp(-k t)
    through every point of several runs.

    runs: list of (times, values) pairs; times need not match between runs, and
    each run's time is counted from its own first point.
    Returns a dict with p_inf, k, half_time, r_squared (fraction of the variation
    the fit explains), settled (whether the longest run lasted at least 3 / k, long
    enough to see the level rather than extrapolate it), p_start (the runs' average
    first value) and curves (each run's fitted values at its own times).
    """
    if len(runs) == 0:
        raise ValueError("need at least one run")
    checked = [_check_run(times, values) for times, values in runs]
    t = np.concatenate([t_run for t_run, _ in checked])
    y = np.concatenate([y_run for _, y_run in checked])
    start = np.concatenate([np.full(len(y_run), y_run[0]) for _, y_run in checked])
    span = max(t_run[-1] for t_run, _ in checked)
    step = min(float(np.min(np.diff(t_run))) for t_run, _ in checked)

    def sse(log_k):
        return _linear_fit(t, y, start, math.exp(log_k))[1]

    # k from "far slower than the longest run" to "far faster than one sample"
    grid = np.linspace(math.log(0.01 / span), math.log(100.0 / step), 120)
    errors = [sse(g) for g in grid]
    i = int(np.argmin(errors))

    # golden-section search between the neighbours of the best grid point
    a, b = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    c, d = b - GOLDEN * (b - a), a + GOLDEN * (b - a)
    fc, fd = sse(c), sse(d)
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - GOLDEN * (b - a)
            fc = sse(c)
        else:
            a, c, fc = c, d, fd
            d = a + GOLDEN * (b - a)
            fd = sse(d)
    log_k = (a + b) / 2
    if errors[i] < sse(log_k):            # never worse than the grid
        log_k = grid[i]
    k = math.exp(log_k)
    p_inf, best = _linear_fit(t, y, start, k)

    total = float(((y - y.mean()) ** 2).sum())
    curves = [p_inf + (y_run[0] - p_inf) * np.exp(-k * t_run) for t_run, y_run in checked]
    return {
        "p_inf": p_inf,
        "p_start": float(np.mean([y_run[0] for _, y_run in checked])) + 0.0,  # -0.0 -> 0.0
        "k": k,
        "half_time": math.log(2) / k,
        "r_squared": 1.0 - best / total if total > 0 else 1.0,
        "settled": bool(k * span >= 3),
        "curves": curves,
    }


def fit_exponential(times, values):
    """fit_runs() for a single run; returns the same dict with "curve" (that run's
    fitted values) instead of "curves"."""
    fit = fit_runs([(times, values)])
    fit["curve"] = fit.pop("curves")[0]
    return fit
