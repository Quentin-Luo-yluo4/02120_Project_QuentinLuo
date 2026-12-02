"""Web API for the gene expression model. Every calculation is done by the existing
modules (gene_expression.py, gillespie.py, cascade.py); this file only turns web
requests into function calls and the results into JSON.

Run locally:   uvicorn app:app --reload      then open http://127.0.0.1:8000/docs
Deploy:        Vercel detects the FastAPI `app` object automatically.

Pages:  /  the question and the paper (the home page; /question redirects here)
        /methods  the functions and the Gillespie algorithm
        /simulator  the interactive simulator
        (plus /static/*, /figures/*.png and /parameter_files/*.txt that they link to)

Endpoints (all return JSON):
    GET  /api/health             is the server up, and can it reach the model code?
    POST /api/steady-state       Levels 1-3: h_i, r(x), m*, p*   (same as interactive.py)
    POST /api/rate-curve         r(x) while one TF's x is swept   (for plotting)
    POST /api/gillespie          one stochastic trajectory m(t), p(t)
    POST /api/time-course        trajectory + predicted m(t), p(t) and spread (for the web page)
    POST /api/parse-parameters   read "name = value" lines from an uploaded text file
    POST /api/noise-check        measured protein mean/Fano (several long runs) vs the paper
    POST /api/gillespie-stats    time-weighted mean / variance / Fano of m and p
    POST /api/cascade            mean and Fano of each protein in a gene cascade
    POST /api/fit                one exponential curve fitted through one or more runs

Bad values (e.g. n <= 0) are rejected by the model's own checks and come back as
HTTP 400 with {"error": "<message>"}.
"""

import math
import os
from functools import lru_cache

# Vercel's file system is read-only except /tmp, and numba's cache=True writes a
# cache file next to the code. Point it at /tmp before numba is imported.
if os.environ.get("VERCEL"):
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba_cache")

from typing import List, Literal, Optional  # noqa: E402  (must follow the env setup)

import numpy as np  # noqa: E402
from fastapi import FastAPI, HTTPException, Request  # noqa: E402
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, RedirectResponse  # noqa: E402
from fastapi.staticfiles import StaticFiles  # noqa: E402
from pydantic import BaseModel as _PydanticModel, ConfigDict, Field  # noqa: E402

from cascade import cascade_stats  # noqa: E402
from fitting import fit_runs  # noqa: E402
from gene_expression import (  # noqa: E402
    ACTIVATOR,
    R_BASAL,
    R_MAX,
    REPRESSOR,
    hill,
    mrna_steady_state,
    protein_steady_state,
    transcription_rate,
)
from gillespie import MAX_SEED, gillespie, steady_state_stats  # noqa: E402
from noise_theory import feedback_rate, moments, predict  # noqa: E402
from parameter_file import parse_parameters, uses_feedback  # noqa: E402

# Caps that keep one request inside Vercel's time and 4.5 MB response limits.
MAX_CURVE_POINTS = 2000
MAX_TRAJECTORY_POINTS = 5000
MAX_CASCADE_GENES = 10
MAX_ODE_STEPS = 50_000
MAX_PARAMETER_FILE_CHARS = 10_000
MAX_START_MOLECULES = 10_000_000
MAX_FIT_RUNS = 5          # the current run plus up to 4 kept runs
# A Gillespie run costs one loop step per reaction (roughly 15-60 ns each locally).
# Refuse runs expected to need more than this instead of letting e.g. t_max = 1e12
# tie up the server for hours. The largest run the page's sliders allow is ~1e8.
MAX_EVENTS = 2e8

# /api/noise-check: like replicate_figures.py, several independent long runs give a
# mean and a standard error (SE); a result "matches" if within MATCH_SE of the paper.
NOISE_RUNS = 8
NOISE_BURN_LIFETIMES = 10      # paper: steady state after ~10 protein half-lives
NOISE_MAX_LIFETIMES = 2000     # length of each run, in protein lifetimes 1/gamma_p ...
NOISE_EVENT_BUDGET = 3e7       # ... shortened so all runs together stay under ~0.5 s
NOISE_MIN_LIFETIMES = 20       # below this the estimate is meaningless; refuse
MATCH_SE = 3

HERE = os.path.dirname(os.path.abspath(__file__))
STATIC = os.path.join(HERE, "static")


def _files(folder, extension):
    """{name: path} for the files in folder with this extension. Only these names
    can be downloaded, so a request can never reach any other file on the server."""
    folder = os.path.join(HERE, folder)
    return {name: os.path.join(folder, name) for name in sorted(os.listdir(folder))
            if name.endswith(extension)}


# the replication plots shown on /question (fig2_replication.png sits in the project root)
FIGURES = dict(_files("figures", ".png"),
               **{"fig2_replication.png": os.path.join(HERE, "fig2_replication.png")})
PARAMETER_FILES = _files("parameter_files", ".txt")

app = FastAPI(title="Gene expression simulator")
app.mount("/static", StaticFiles(directory=STATIC), name="static")


@app.exception_handler(ValueError)
async def model_error(request: Request, err: ValueError):
    """The model raises ValueError for invalid parameters; report it as a 400."""
    return JSONResponse(status_code=400, content={"error": str(err)})


def _num(value):
    """Plain float for JSON; NaN/inf (not valid JSON) become null."""
    value = float(value)
    return value if math.isfinite(value) else None


def _nums(array):
    return [_num(v) for v in np.asarray(array, dtype=float)]


# ---------- request bodies ----------

class BaseModel(_PydanticModel):
    """Every request body: NaN and infinity are rejected (422) rather than reaching
    the simulation, where t_max = inf would never finish."""
    model_config = ConfigDict(allow_inf_nan=False)


class Factor(BaseModel):
    x: float
    K: float
    n: float
    kind: Literal["repressor", "activator"]

    def as_tuple(self):
        return (self.x, self.K, self.n, self.kind)


class SteadyStateRequest(BaseModel):
    factors: List[Factor] = Field(min_length=1)
    r_max: float = R_MAX
    r_basal: float = R_BASAL
    gamma_m: float
    beta: float
    gamma_p: float


class RateCurveRequest(BaseModel):
    factors: List[Factor] = Field(min_length=1)
    sweep: int = Field(0, ge=0, description="index of the factor whose x is swept")
    x_min: float = 0.0
    x_max: float
    n_points: int = Field(500, ge=2, le=MAX_CURVE_POINTS)
    log_x: bool = False
    r_max: float = R_MAX
    r_basal: float = R_BASAL


class Autorepression(BaseModel):
    K: float
    n: float
    r_basal: float


class GillespieRequest(BaseModel):
    r: float
    gamma_m: float
    beta: float
    gamma_p: float
    t_max: float
    m0: int = Field(0, ge=0, le=MAX_START_MOLECULES)
    p0: int = Field(0, ge=0, le=MAX_START_MOLECULES)
    seed: Optional[int] = Field(None, ge=0, le=MAX_SEED)
    autorepression: Optional[Autorepression] = None
    n_points: int = Field(1001, ge=2, le=MAX_TRAJECTORY_POINTS)


class GillespieStatsRequest(BaseModel):
    r: float
    gamma_m: float
    beta: float
    gamma_p: float
    t_max: float
    t_burn: float = 0.0
    m0: int = Field(0, ge=0, le=MAX_START_MOLECULES)
    p0: int = Field(0, ge=0, le=MAX_START_MOLECULES)
    seed: Optional[int] = Field(None, ge=0, le=MAX_SEED)
    autorepression: Optional[Autorepression] = None


class CascadeRequest(BaseModel):
    k_r1: float
    k_r_max: float
    k_d: float
    b: List[float] = Field(min_length=1, max_length=MAX_CASCADE_GENES)
    mrna_half_life: float
    protein_half_life: float
    t_max: float
    t_burn: float
    seed: int = Field(0, ge=0, le=MAX_SEED)


class NoiseCheckRequest(BaseModel):
    r: float
    gamma_m: float
    beta: float
    gamma_p: float
    autorepression: Optional[Autorepression] = None
    seed: int = Field(0, ge=0, le=MAX_SEED - NOISE_RUNS + 1)  # runs use seed, seed + 1, ...


class FitRun(BaseModel):
    t: List[float] = Field(min_length=3, max_length=MAX_TRAJECTORY_POINTS)
    p: List[float] = Field(min_length=3, max_length=MAX_TRAJECTORY_POINTS)


class FitModel(BaseModel):
    """The parameters shared by all the runs, if they share them: used only to report
    the paper's steady level next to the fitted one."""
    r: float
    gamma_m: float
    beta: float
    gamma_p: float
    autorepression: Optional[Autorepression] = None


class FitRequest(BaseModel):
    runs: List[FitRun] = Field(min_length=1, max_length=MAX_FIT_RUNS)
    model: Optional[FitModel] = None


class ParameterFileRequest(BaseModel):
    text: str = Field(max_length=MAX_PARAMETER_FILE_CHARS)


def _autorepression_tuple(a):
    return None if a is None else (a.K, a.n, a.r_basal)


def _check_run_size(r, gamma_m, beta, t_max, m0=0, p0=0):
    """Refuse a run expected to need more than MAX_EVENTS reactions.

    mRNA never averages more than m_high (r / gamma_m, or the start m0; with no
    mRNA decay it keeps growing up to m0 + r * t_max). Every mRNA and protein made
    can also be destroyed, hence the factors of 2. With feedback r is the
    unrepressed rate, so this is an upper bound."""
    if gamma_m > 0:
        m_high = max(m0, r / gamma_m)
    else:
        m_high = m0 + r * t_max
    events = 2 * t_max * (r + beta * m_high) + m0 + p0
    # "not <=" rather than ">": extreme inputs can make the estimate NaN (e.g. beta = 0
    # times an infinite m_high), and NaN > MAX_EVENTS is False, which let a run that
    # never finishes through
    if not events <= MAX_EVENTS:
        raise ValueError(f"this run would simulate about {events:.2g} reactions (limit "
                         f"{MAX_EVENTS:.0e}); use a shorter t or smaller r or beta")


def _theory(r, gamma_m, beta, gamma_p):
    """Analytic steady state for constant r (see gillespie.py docstring)."""
    return {
        "mean_m": _num(r / gamma_m),
        "fano_m": 1.0,
        # (r / gamma_m) first: gamma_m * gamma_p can underflow to 0 (e.g. 1e-300 each),
        # and with beta = 0 that made 0 / 0, a ZeroDivisionError (500)
        "mean_p": _num(r / gamma_m * beta / gamma_p),
        "fano_p": _num(1 + beta / (gamma_m + gamma_p)),
    }


# ---------- endpoints ----------

def _page(name):
    with open(os.path.join(STATIC, name), encoding="utf-8") as f:
        return HTMLResponse(f.read())


@app.get("/", include_in_schema=False)
def home():
    """The home page: the scientific question and the research paper."""
    return _page("question.html")


@app.get("/question", include_in_schema=False)
def question_page():
    """The question page's earlier address; links to it still work."""
    return RedirectResponse("/", status_code=301)


@app.get("/simulator", include_in_schema=False)
def simulator_page():
    """The interactive graphing page (static/index.html)."""
    return _page("index.html")


@app.get("/methods", include_in_schema=False)
def methods_page():
    """The model's functions and the Gillespie algorithm."""
    return _page("methods.html")


@app.get("/figures/{name}", include_in_schema=False)
def figure(name: str):
    if name not in FIGURES:
        raise HTTPException(status_code=404, detail="no such figure")
    return FileResponse(FIGURES[name], media_type="image/png")


@app.get("/parameter_files/{name}", include_in_schema=False)
def parameter_file_download(name: str):
    """The example parameter files, for the simulator's "Load from text file"."""
    if name not in PARAMETER_FILES:
        raise HTTPException(status_code=404, detail="no such parameter file")
    return FileResponse(PARAMETER_FILES[name], media_type="text/plain; charset=utf-8",
                        filename=name)


@app.get("/api/health")
def health():
    """Checks that the model modules are importable and give a known answer."""
    r = transcription_rate([(0.0, 1.0, 1.0, REPRESSOR)], r_max=1.0, r_basal=0.0)
    return {"status": "ok", "model_check": _num(r), "kinds": [REPRESSOR, ACTIVATOR]}


@app.post("/api/steady-state")
def steady_state(req: SteadyStateRequest):
    factors = [f.as_tuple() for f in req.factors]
    r = transcription_rate(factors, r_max=req.r_max, r_basal=req.r_basal)
    m = mrna_steady_state(r, req.gamma_m)
    p = protein_steady_state(m, req.beta, req.gamma_p)
    return {
        "hill": [_num(hill(*f)) for f in factors],
        "r": _num(r),
        "m": _num(m),
        "p": _num(p),
    }


@app.post("/api/rate-curve")
def rate_curve(req: RateCurveRequest):
    if req.sweep >= len(req.factors):
        raise ValueError(f"sweep must be less than the number of factors ({len(req.factors)})")
    # checked here rather than left to the model: with x_min = -1e308, x_max = 1e308
    # the spacing overflows, every x becomes NaN, and NaN slips past "x < 0" (a 200
    # full of nulls instead of an error)
    if req.x_min < 0:
        raise ValueError(f"x_min must be non-negative, got {req.x_min}")
    if req.x_min >= req.x_max:
        raise ValueError(f"x_min ({req.x_min}) must be less than x_max ({req.x_max})")
    if req.log_x:
        if req.x_min <= 0:
            raise ValueError("x_min must be positive for a log x-axis")
        x = np.logspace(np.log10(req.x_min), np.log10(req.x_max), req.n_points)
    else:
        x = np.linspace(req.x_min, req.x_max, req.n_points)

    factors = [f.as_tuple() for f in req.factors]
    _, K, n, kind = factors[req.sweep]
    factors[req.sweep] = (x, K, n, kind)  # the model accepts an array for x
    r = transcription_rate(factors, r_max=req.r_max, r_basal=req.r_basal)
    return {"x": _nums(x), "r": _nums(r)}


@app.post("/api/gillespie")
def gillespie_trajectory(req: GillespieRequest):
    _check_run_size(req.r, req.gamma_m, req.beta, req.t_max, req.m0, req.p0)
    times, ms, ps = gillespie(req.r, req.gamma_m, req.beta, req.gamma_p, req.t_max,
                              m0=req.m0, p0=req.p0, seed=req.seed,
                              autorepression=_autorepression_tuple(req.autorepression),
                              n_points=req.n_points)
    return {"t": _nums(times), "m": _nums(ms), "p": _nums(ps)}


def _deterministic(r, gamma_m, beta, gamma_p, times, m0, p0, autorepression):
    """Integrate dm/dt = r(p) - gamma_m m and dp/dt = beta m - gamma_p p (the
    equations of gene_expression.py) with RK4, recording at times.

    With autorepression r(p) is the Level 1 repressor formula with x = p and r as
    r_max, written as in noise_theory.feedback_rate so a steep Hill function (large
    n) cannot overflow. The inputs were already checked by the simulation, so this
    inner loop (run tens of thousands of times) uses plain arithmetic instead of
    the validating functions in gene_expression.py.
    """
    if autorepression is None:
        def rate(p):
            return r
    else:
        K, n, r_basal = autorepression.K, autorepression.n, autorepression.r_basal

        def rate(p):
            return feedback_rate(p, r, K, n, r_basal)

    def deriv(m, p):
        m, p = max(m, 0.0), max(p, 0.0)
        return rate(p) - gamma_m * m, beta * m - gamma_p * p

    interval = times[1] - times[0]
    # about 20 steps per decay time keeps RK4 accurate; cap the total work
    fastest = max(gamma_m, gamma_p, 1e-12)
    # (min before ceil: with an enormous decay rate the product is infinite, and
    # math.ceil(inf) raises OverflowError)
    per_interval = math.ceil(min(interval * fastest * 20, MAX_ODE_STEPS))
    per_interval = max(1, min(per_interval, MAX_ODE_STEPS // (len(times) - 1)))
    h = interval / per_interval
    # RK4 is only stable while h * gamma < 2.78. When the cap above forces longer
    # steps (fast decay over a long t, typed into the boxes), RK4 oscillates and
    # went negative; use backward Euler instead, which is stable for any step and
    # still settles on the exact steady state. Such fast transients last less than
    # one plotted point, so its lower accuracy there doesn't show.
    stable_rk4 = h * fastest <= 2
    m, p = float(m0), float(p0)
    ms, ps = [m], [p]
    for _ in range(len(times) - 1):
        for _ in range(per_interval):
            if stable_rk4:
                k1 = deriv(m, p)
                k2 = deriv(m + h / 2 * k1[0], p + h / 2 * k1[1])
                k3 = deriv(m + h / 2 * k2[0], p + h / 2 * k2[1])
                k4 = deriv(m + h * k3[0], p + h * k3[1])
                m += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
                p += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            else:
                # m_new = m + h (r(p) - gamma_m m_new), p_new = p + h (beta m_new - gamma_p p_new)
                m = (m + h * rate(p)) / (1 + h * gamma_m)
                p = (p + h * beta * m) / (1 + h * gamma_p)
        ms.append(m)
        ps.append(p)
    return ms, ps


@app.post("/api/time-course")
def time_course(req: GillespieRequest):
    """Everything the graphing page needs: one stochastic run plus the predicted
    curves from the same starting point.

    Without feedback the prediction is Thattai et al.'s theory: the exact mean and
    standard deviation (sd_m, sd_p) of m and p over time, from the moment equations
    (curve = "paper"). With feedback the paper only gives the steady state (Eq. 3),
    so det_m / det_p are the model's deterministic equations instead and there is no
    spread (curve = "deterministic")."""
    _check_run_size(req.r, req.gamma_m, req.beta, req.t_max, req.m0, req.p0)
    times, ms, ps = gillespie(req.r, req.gamma_m, req.beta, req.gamma_p, req.t_max,
                              m0=req.m0, p0=req.p0, seed=req.seed,
                              autorepression=_autorepression_tuple(req.autorepression),
                              n_points=req.n_points)
    if req.autorepression is None:
        det_m, det_p, var_m, var_p = moments(req.r, req.gamma_m, req.beta, req.gamma_p,
                                             times, req.m0, req.p0)
        curve, sd_m, sd_p = "paper", _nums(np.sqrt(var_m)), _nums(np.sqrt(var_p))
    else:
        det_m, det_p = _deterministic(req.r, req.gamma_m, req.beta, req.gamma_p, times,
                                      req.m0, req.p0, req.autorepression)
        curve, sd_m, sd_p = "deterministic", None, None
    result = {"t": _nums(times), "m": _nums(ms), "p": _nums(ps),
              "det_m": _nums(det_m), "det_p": _nums(det_p),
              "sd_m": sd_m, "sd_p": sd_p, "curve": curve}
    if req.autorepression is None and req.gamma_m > 0 and req.gamma_p > 0:
        result["theory"] = _theory(req.r, req.gamma_m, req.beta, req.gamma_p)
    return result


@app.post("/api/fit")
def fit(req: FitRequest):
    """ONE exponential curve p(t) = p_inf + (p_start - p_inf) e^(-k t) through every
    point of all the runs given (fitting.py), e.g. the current run and the kept runs.
    curve_t / curve: the fitted curve to draw, over the longest run's times, starting
    from the runs' average first value. paper_p_inf: Eq. 1 (Eq. 3 with feedback) for
    the shared parameters in model; None if not given or the formulas don't apply."""
    for run in req.runs:
        if len(run.t) != len(run.p):
            raise ValueError("each run needs the same number of t and p values")
    result = fit_runs([(run.t, run.p) for run in req.runs])
    longest = max(req.runs, key=lambda run: run.t[-1] - run.t[0])
    t = np.asarray(longest.t, dtype=float)
    curve = result["p_inf"] + (result["p_start"] - result["p_inf"]) * np.exp(-result["k"] * (t - t[0]))
    paper = None
    if req.model is not None:
        m = req.model
        paper = predict(m.r, m.gamma_m, m.beta, m.gamma_p, _autorepression_tuple(m.autorepression))
    return {"runs": len(req.runs), "p_inf": _num(result["p_inf"]), "p_start": _num(result["p_start"]),
            "k": _num(result["k"]), "half_time": _num(result["half_time"]),
            "r_squared": _num(result["r_squared"]), "settled": result["settled"],
            "curve_t": _nums(t), "curve": _nums(curve),
            "paper_p_inf": None if paper is None else _num(paper[0])}


@app.post("/api/parse-parameters")
def parse_parameter_file(req: ParameterFileRequest):
    """The page sends the uploaded file's text; the rules are in parameter_file.py."""
    values = parse_parameters(req.text)
    return {"values": values, "feedback": uses_feedback(values)}


@app.post("/api/noise-check")
def noise_check(req: NoiseCheckRequest):
    """Measure the steady-state protein mean and Fano factor from NOISE_RUNS long
    runs and compare them with the paper's Eq. 1 (or Eq. 3 with feedback).

    This is the slowest request, so results are remembered: the runs are seeded, so
    the same inputs always give the same answer (e.g. after dragging a slider back)."""
    return _noise_check(req.r, req.gamma_m, req.beta, req.gamma_p,
                        _autorepression_tuple(req.autorepression), req.seed)


@lru_cache(maxsize=256)
def _noise_check(r, gamma_m, beta, gamma_p, autorep, seed):
    theory = predict(r, gamma_m, beta, gamma_p, autorep)
    if theory is None:
        raise ValueError("the paper's formulas need r, beta, gamma_m and gamma_p all > 0")

    # Burn-in and run length are counted in lifetimes of the SLOWER molecule. Usually
    # that is the protein, but if the mRNA lives longer, 10 protein lifetimes is not
    # enough for the mRNA to settle and the start-up got counted as steady state
    # (gamma_m = 0.01, gamma_p = 0.5 measured Fano 4.60 vs the exact 2.96).
    slow = min(gamma_m, gamma_p)
    # events per lifetime ~ 2 * r * (1 + b) / slow (every molecule made is also
    # destroyed); pick the longest run that fits the budget
    b = beta / gamma_m
    events_per_lifetime = 2 * r * (1 + b) / slow
    lifetimes = min(NOISE_MAX_LIFETIMES,
                    NOISE_EVENT_BUDGET / (NOISE_RUNS * max(events_per_lifetime, 1e-12)))
    if not lifetimes >= NOISE_MIN_LIFETIMES:
        raise ValueError("measuring the noise would take too many reactions (too many "
                         "molecules made per molecule lifetime); try smaller r or beta, "
                         "or larger decay rates")
    t_burn = NOISE_BURN_LIFETIMES / slow
    t_max = t_burn + lifetimes / slow

    means, fanos = [], []
    for k in range(NOISE_RUNS):
        s = steady_state_stats(r, gamma_m, beta, gamma_p, t_max,
                               t_burn=t_burn, seed=seed + k, autorepression=autorep)
        means.append(s["mean_p"])
        fanos.append(s["fano_p"])

    def summary(values, predicted):
        mean = float(np.mean(values))
        se = float(np.std(values, ddof=1) / math.sqrt(len(values)))
        return {"simulated": _num(mean), "se": _num(se), "paper": _num(predicted),
                "match": bool(abs(mean - predicted) <= MATCH_SE * se)}

    return {"mean": summary(means, theory[0]),
            "fano": summary(fanos, theory[1]),
            "formula": "Eq. 1" if autorep is None else "Eq. 3",
            "runs": NOISE_RUNS, "lifetimes_per_run": _num(lifetimes * gamma_p / slow)}  # in protein lifetimes, as the page says


@app.post("/api/gillespie-stats")
def gillespie_stats(req: GillespieStatsRequest):
    _check_run_size(req.r, req.gamma_m, req.beta, req.t_max, req.m0, req.p0)
    stats = steady_state_stats(req.r, req.gamma_m, req.beta, req.gamma_p, req.t_max,
                               t_burn=req.t_burn, m0=req.m0, p0=req.p0, seed=req.seed,
                               autorepression=_autorepression_tuple(req.autorepression))
    result = {"simulated": {k: _num(v) for k, v in stats.items()}}
    # the analytic formulas only hold for constant r, and divide by gamma_m and gamma_p
    if req.autorepression is None and req.gamma_m > 0 and req.gamma_p > 0:
        result["theory"] = _theory(req.r, req.gamma_m, req.beta, req.gamma_p)
    return result


@app.post("/api/cascade")
def cascade(req: CascadeRequest):
    # cascade.py does not validate its inputs, so check them here. k_r1 must be
    # positive: with k_r1 = 0 every reaction rate is 0 and the simulation divides by 0.
    for name in ("k_r1", "k_d", "mrna_half_life", "protein_half_life", "t_max"):
        if getattr(req, name) <= 0:
            raise ValueError(f"{name} must be positive, got {getattr(req, name)}")
    if req.k_r_max < 0:
        raise ValueError(f"k_r_max must be non-negative, got {req.k_r_max}")
    if min(req.b) < 0:
        raise ValueError(f"burst sizes b must be non-negative, got {req.b}")
    if not 0 <= req.t_burn < req.t_max:
        raise ValueError(f"t_burn must be in [0, t_max), got {req.t_burn}")
    # each gene makes at most max(k_r1, k_r_max) mRNAs per second, each giving b
    # proteins, all later destroyed; each step of the loop also costs one pass over
    # all genes
    genes = len(req.b)
    events = 2 * req.t_max * genes * max(req.k_r1, req.k_r_max) * (1 + max(req.b))
    if not events * genes <= MAX_EVENTS:   # also refuses NaN, as in _check_run_size
        raise ValueError(f"this cascade would simulate about {events:.2g} reactions; "
                         "use a shorter t_max, fewer genes or smaller rates")
    means, fanos = cascade_stats(req.k_r1, req.k_r_max, req.k_d, req.b,
                                 req.mrna_half_life, req.protein_half_life,
                                 req.t_max, req.t_burn, seed=req.seed)
    return {"mean": _nums(means), "fano": _nums(fanos)}
