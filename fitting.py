"""Fit an exponential approach to a steady level through a simulated trajectory.

    p(t) = p_inf + (p_start - p_inf) * exp(-k * t)

p_inf is the level the curve settles at, p_start where it starts, and k how fast it
gets there (half-time ln 2 / k). p_start is not fitted: it is the curve's first value,
since a simulation starts from known numbers of molecules. (Fitting it as well let it
go negative, e.g. -90 proteins, to make up for the short delay at the start while the
first mRNA is made, which one exponential cannot follow.) For the gene model without feedback, the average
protein level follows almost exactly this shape when mRNA is short-lived: it settles
at r * beta / (gamma_m * gamma_p) with k close to gamma_p.

How the fit works (least squares, numpy only, no scipy):
  - For a fixed k, p(t) - p_start exp(-k t) = p_inf (1 - exp(-k t)) is a straight
    line through the origin in p_inf, so the best p_inf has a one-line formula.
  - That leaves a search over k alone: a coarse scan over many orders of magnitude,
    then a golden-section search around the best value.
"""

import math

import numpy as np

GOLDEN = (math.sqrt(5) - 1) / 2


def _linear_fit(t, y, k):
    """Best p_inf for this k (p_start = y[0]), and the sum of squared residuals."""
    decay = np.exp(-k * t)
    rise = 1.0 - decay
    target = y - y[0] * decay
    denom = float(np.sum(rise * rise))
    p_inf = float(np.sum(rise * target)) / denom if denom > 0 else float(y[0])
    residuals = target - p_inf * rise
    return p_inf, float(y[0]), float(np.sum(residuals * residuals))


def fit_exponential(times, values):
    """Least-squares fit of p(t) = p_inf + (p_start - p_inf) * exp(-k t).

    times: increasing; values: the trajectory at those times (p_start = values[0]).
    Returns a dict with p_inf, p_start, k, half_time, r_squared (fraction of the
    variation the fit explains), settled (whether the run lasted at least 3 / k,
    long enough to see the level it settles at, rather than extrapolate it) and
    curve (the fitted values at times).
    """
    t = np.asarray(times, dtype=float)
    y = np.asarray(values, dtype=float)
    if t.ndim != 1 or t.shape != y.shape or len(t) < 3:
        raise ValueError("need matching 1-D times and values with at least 3 points")
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(y))):
        raise ValueError("times and values must be finite numbers")
    span = t[-1] - t[0]
    if not span > 0 or np.any(np.diff(t) <= 0):
        raise ValueError("times must be strictly increasing")
    t = t - t[0]

    # k from "far slower than the run" to "far faster than one sample"
    step = float(np.min(np.diff(t)))
    log_lo, log_hi = math.log(0.01 / span), math.log(100.0 / step)
    grid = np.linspace(log_lo, log_hi, 120)
    sse = [_linear_fit(t, y, math.exp(g))[2] for g in grid]
    i = int(np.argmin(sse))

    # golden-section search for the minimum between the neighbours of the best grid point
    a, b = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    c, d = b - GOLDEN * (b - a), a + GOLDEN * (b - a)
    fc, fd = _linear_fit(t, y, math.exp(c))[2], _linear_fit(t, y, math.exp(d))[2]
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - GOLDEN * (b - a)
            fc = _linear_fit(t, y, math.exp(c))[2]
        else:
            a, c, fc = c, d, fd
            d = a + GOLDEN * (b - a)
            fd = _linear_fit(t, y, math.exp(d))[2]
    k = math.exp((a + b) / 2)
    p_inf, p_start, best = _linear_fit(t, y, k)
    if sse[i] < best:            # never worse than the grid
        k = math.exp(grid[i])
        p_inf, p_start, best = _linear_fit(t, y, k)

    total = float(((y - y.mean()) ** 2).sum())
    curve = p_inf + (p_start - p_inf) * np.exp(-k * t)
    return {
        "p_inf": float(p_inf),
        "p_start": float(p_start) + 0.0,   # + 0.0 turns -0.0 into 0.0
        "k": k,
        "half_time": math.log(2) / k,
        "r_squared": 1.0 - best / total if total > 0 else 1.0,
        "settled": bool(k * span >= 3),
        "curve": curve,
    }
