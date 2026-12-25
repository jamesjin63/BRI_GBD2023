"""Shared settings, data loaders and trend models for the BRI communicable disease analysis (GBD 2023)."""
import itertools
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("BRI_DATA_DIR", ROOT / "data")).resolve()
OUTPUT_DIR = Path(os.environ.get("BRI_OUTPUT_DIR", ROOT / "results")).resolve()
CORE = DATA_DIR / "core"
GBD = DATA_DIR / "gbd"
PREPARED = OUTPUT_DIR / "prepared"
OUT = str(OUTPUT_DIR / "tables")
FIG = str(OUTPUT_DIR / "figures")
for _d in (PREPARED, Path(OUT), Path(FIG)):
    _d.mkdir(parents=True, exist_ok=True)

REGIONAL_FILE = PREPARED / "regional_age_specific.parquet"
COUNTRY_FILE = PREPARED / "country_all_ages_asr.parquet"

AGES18 = ["<5 years"] + [f"{a}-{a + 4} years" for a in range(5, 85, 5)] + ["85+ years"]
# GBD world standard population, collapsed to 18 groups (85+ = 85-89 + 90-94 + 95+)
W18 = np.array([10.0417962, 9.6582400, 8.9936100, 8.2891300, 7.8012200, 7.5914400,
                7.3217100, 6.8280500, 6.1473500, 5.5113300, 4.9131200, 4.3458600,
                3.6822300, 2.9850900, 2.2652600, 1.5975800, 1.0972900,
                0.6045190 + 0.2466630 + 0.0785092])
W18 = W18 / W18.sum()

MEASURES = [("Incidence", "ASIR"), ("Prevalence", "ASPR"), ("Deaths", "ASMR"), ("DALYs", "ASDR")]
L2_SHORT = {
    "Respiratory infections and tuberculosis": "Resp+TB",
    "Neglected tropical diseases and malaria": "NTD+malaria",
    "Enteric infections": "Enteric",
    "HIV/AIDS and sexually transmitted infections": "HIV/STI",
    "Other infectious diseases": "Other inf.",
}
FONT = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "pdf.fonttype": 42, "ps.fonttype": 42}


def _require(path):
    if not Path(path).exists():
        raise SystemExit(f"Missing input: {path}. Run 'python run.py' (which prepares the data first); "
                         f"see data/README.md for the required GBD downloads.")


def load_r8():
    """Age-specific estimates for Global, the BRI aggregate and the six BRI regions."""
    _require(REGIONAL_FILE)
    return pd.read_parquet(REGIONAL_FILE)


def load_r205():
    """All-age and age-standardised estimates for 203 countries and territories and Global."""
    _require(COUNTRY_FILE)
    return pd.read_parquet(COUNTRY_FILE)


def bri_ids():
    return pd.read_csv(CORE / "bri_locations.csv")[["location_id", "location_name"]]


def bri_locations():
    return pd.read_csv(CORE / "bri_locations.csv")


def cause_hierarchy():
    return pd.read_csv(CORE / "cause_hierarchy.csv")


def load_sdi():
    _require(PREPARED / "sdi.csv")
    return pd.read_csv(PREPARED / "sdi.csv")


# ---------------------------------------------------------------- joinpoint-type regression
def _basis(t, knots):
    cols = [np.ones_like(t), t]
    for k in knots:
        cols.append(np.clip(t - k, 0, None))
    return np.column_stack(cols)


def _fit(t, y, knots):
    X = _basis(t, knots)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    sse = float(resid @ resid)
    return beta, sse, X


def joinpoint(years, rates, max_jp=3, min_end=3, min_gap=3):
    """Continuous piecewise log-linear model of ln(rate) on year. Joinpoints are placed at integer
    years by grid search (at least `min_end` years from either end and `min_gap` years apart); the
    number of joinpoints (0..max_jp) is selected by BIC = ln(SSE/n) + 2(k+1)ln(n)/n."""
    t = np.asarray(years, float)
    y = np.log(np.asarray(rates, float))
    n = len(t)
    cand = [k for k in t if (k - t.min() >= min_end) and (t.max() - k >= min_end)]
    best = None
    for k in range(0, max_jp + 1):
        best_k = None
        for knots in itertools.combinations(cand, k):
            if any(b - a < min_gap for a, b in zip(knots[:-1], knots[1:])):
                continue
            beta, sse, X = _fit(t, y, knots)
            if best_k is None or sse < best_k[1]:
                best_k = (knots, sse, beta, X)
        if best_k is None:
            continue
        knots, sse, beta, X = best_k
        bic = np.log(max(sse, 1e-300) / n) + 2 * (k + 1) * np.log(n) / n
        if best is None or bic < best["bic"]:
            best = dict(k=k, knots=knots, sse=sse, beta=beta, X=X, bic=bic)
    # covariance of the regression coefficients, conditional on the selected joinpoints
    k = best["k"]
    p = 2 + k
    df_res = max(n - p - k, 1)
    sigma2 = best["sse"] / df_res
    cov = sigma2 * np.linalg.pinv(best["X"].T @ best["X"])
    best.update(df=df_res, cov=cov, t=t, y=y)
    return best


def segment_slopes(jp):
    k = jp["k"]
    b = jp["beta"]
    slopes, edges = [], [jp["t"].min()] + list(jp["knots"]) + [jp["t"].max()]
    for j in range(k + 1):
        slopes.append(b[1] + sum(b[2:2 + j]))
    return slopes, edges


def aapc(jp, start, end):
    """AAPC over [start, end]: length-weighted mean of segment slopes, transformed to %/year,
    with a t-based 95% CI. Returns (aapc, lower, upper, p)."""
    slopes, edges = segment_slopes(jp)
    k = jp["k"]
    w = np.zeros(2 + k)
    for j in range(k + 1):
        lo, hi = max(edges[j], start), min(edges[j + 1], end)
        if hi > lo:
            frac = (hi - lo) / (end - start)
            w[1] += frac
            for m in range(j):
                w[2 + m] += frac
    est = w @ jp["beta"]
    se = np.sqrt(w @ jp["cov"] @ w)
    tc = stats.t.ppf(0.975, jp["df"])
    f = lambda x: (np.exp(x) - 1) * 100
    return f(est), f(est - tc * se), f(est + tc * se), 2 * (1 - stats.t.cdf(abs(est / se), jp["df"])) if se > 0 else 0.0


def apc_loglin(years, vals):
    """Period-specific APC from a log-linear regression within a prespecified window."""
    t = np.asarray(years, float)
    y = np.log(np.asarray(vals, float))
    r = stats.linregress(t, y)
    tc = stats.t.ppf(0.975, len(t) - 2)
    f = lambda x: (np.exp(x) - 1) * 100
    return f(r.slope), f(r.slope - tc * r.stderr), f(r.slope + tc * r.stderr), r.pvalue


def fmt(v, lo, hi, d=2):
    return f"{v:.{d}f} ({lo:.{d}f} to {hi:.{d}f})"
