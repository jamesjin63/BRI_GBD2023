"""Illustrative 2030 projections of BRI age-standardised incidence for HIV/AIDS, tuberculosis and
malaria (benchmarked against disease-specific targets) and, descriptively, measles and acute
hepatitis: log-linear extrapolation with autocorrelation-inflated prediction intervals, propagation
of GBD input uncertainty, and back-testing from a 2015 origin."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from common import *

r8 = load_r8()
b = r8[(r8.sex_id == 3) & (r8.age_name == "Age-standardized") & (r8.measure_name == "Incidence")
       & (r8.location_name == "BRI (synthetic)")]
DIS = {"HIV/AIDS": 298, "Tuberculosis": 297, "Malaria": 345, "Measles": 341, "Acute hepatitis": 400}
# disease-specific global targets (incidence-type indicators available in GBD)
TARGETS = {
    "HIV/AIDS": dict(base=2010, red=0.90, src="UNAIDS Fast-Track / Global AIDS Strategy 2021–2026: 90% fewer new HIV infections by 2030 vs 2010 (SDG indicator 3.3.1)"),
    "Tuberculosis": dict(base=2015, red=0.80, src="WHO End TB Strategy: 80% reduction in TB incidence rate by 2030 vs 2015 (SDG indicator 3.3.2)"),
    "Malaria": dict(base=2015, red=0.90, src="WHO Global Technical Strategy for Malaria 2016–2030: ≥90% reduction in case incidence by 2030 vs 2015 (SDG indicator 3.3.3)"),
}
RNG = np.random.default_rng(20261209)
NDRAW = 2000
RHO_INPUT = 0.9  # assumed year-to-year correlation of GBD input errors (sensitivity: 0 and 1)


def fit_predict(years, y, target_years):
    """OLS on ln(rate); 95% prediction interval inflated for lag-1 residual autocorrelation."""
    X = np.column_stack([np.ones_like(years), years])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n = len(y)
    s2 = resid @ resid / (n - 2)
    rho = np.corrcoef(resid[:-1], resid[1:])[0, 1] if n > 3 else 0.0
    infl = (1 + max(rho, 0)) / (1 - max(rho, 0)) if rho < 0.99 else 100
    XtXi = np.linalg.inv(X.T @ X)
    Xp = np.column_stack([np.ones_like(target_years), target_years])
    mean = Xp @ beta
    var = s2 * infl * (1 + np.einsum("ij,jk,ik->i", Xp, XtXi, Xp))
    return mean, np.sqrt(var), n - 2, rho, beta


def project(years, vals, lo, hi, window, horizon, rho_in=RHO_INPUT, draws=NDRAW):
    a, z = window
    m = (years >= a) & (years <= z)
    yrs, v, l, h = years[m], vals[m], lo[m], hi[m]
    sig = (np.log(h) - np.log(l)) / (2 * 1.96)
    # point projection
    mean, sd, df, rho, beta = fit_predict(yrs.astype(float), np.log(v), horizon.astype(float))
    # Monte Carlo: correlated input noise (AR(1) across years) + model prediction error
    k = len(yrs)
    cov = rho_in ** np.abs(np.subtract.outer(np.arange(k), np.arange(k))) if rho_in < 1 else np.ones((k, k))
    L = np.linalg.cholesky(cov + 1e-9 * np.eye(k))
    sims = np.empty((draws, len(horizon)))
    for i in range(draws):
        e = L @ RNG.standard_normal(k)
        yy = np.log(v) + e * sig
        mu, s, dff, _, _ = fit_predict(yrs.astype(float), yy, horizon.astype(float))
        sims[i] = mu + s * RNG.standard_t(dff, len(horizon))
    pi_model = (np.exp(mean - stats.t.ppf(0.975, df) * sd), np.exp(mean + stats.t.ppf(0.975, df) * sd))
    return dict(point=np.exp(mean), model_lo=pi_model[0], model_hi=pi_model[1],
                lo=np.exp(np.percentile(sims, 2.5, axis=0)), hi=np.exp(np.percentile(sims, 97.5, axis=0)),
                sims=np.exp(sims), rho_resid=rho, apc=(np.exp(beta[1]) - 1) * 100)


summary, backtest, series_out = [], [], []
H = np.arange(2024, 2031)
for dname, cid in DIS.items():
    s = b[b.cause_id == cid].sort_values("year")
    yrs, val, lo, hi = s.year.values, s.val.values, s.lower.values, s.upper.values
    for mname, win in [("Full period (1990–2023)", (1990, 2023)), ("Recent decade (2014–2023)", (2014, 2023))]:
        pr = project(yrs, val, lo, hi, win, H)
        i30 = -1
        row = dict(disease=dname, model=mname, apc=pr["apc"], resid_rho=pr["rho_resid"],
                   asir_2015=val[yrs == 2015][0], asir_2023=val[-1],
                   proj_2030=pr["point"][i30], model_pi_lo=pr["model_lo"][i30], model_pi_hi=pr["model_hi"][i30],
                   full_pi_lo=pr["lo"][i30], full_pi_hi=pr["hi"][i30])
        if dname in TARGETS:
            t = TARGETS[dname]
            basev = val[yrs == t["base"]][0]
            tgt = basev * (1 - t["red"])
            row.update(target_base_year=t["base"], target_reduction=t["red"], baseline_value=basev, target_2030=tgt,
                       proj_pct_change_vs_base=(pr["point"][i30] / basev - 1) * 100,
                       prob_meet_target=float((pr["sims"][:, i30] <= tgt).mean()),
                       observed_pct_change_base_to_2023=(val[-1] / basev - 1) * 100)
            # rho sensitivity
            for rr in [0.0, 1.0]:
                p2 = project(yrs, val, lo, hi, win, H, rho_in=rr, draws=1000)
                row[f"full_pi_rho{rr:.0f}"] = f"{p2['lo'][i30]:.2f}–{p2['hi'][i30]:.2f}"
        else:
            row.update(proj_pct_change_vs_2015=(pr["point"][i30] / val[yrs == 2015][0] - 1) * 100)
        summary.append(row)
        for j, yy in enumerate(H):
            series_out.append(dict(disease=dname, model=mname, year=yy, proj=pr["point"][j], lo=pr["lo"][j], hi=pr["hi"][j]))
        # back-test: same window length, origin 2015, evaluate 2016-2019 and 2016-2023
        span = win[1] - win[0]
        bt_win = (max(1990, 2015 - span), 2015)
        bt = project(yrs, val, lo, hi, bt_win, np.arange(2016, 2024), draws=1000)
        obs = val[(yrs >= 2016) & (yrs <= 2023)]
        ape = np.abs(bt["point"] / obs - 1) * 100
        cover = (obs >= bt["lo"]) & (obs <= bt["hi"])
        backtest.append(dict(disease=dname, model=mname, train=f"{bt_win[0]}–{bt_win[1]}",
                             mape_2016_2019=ape[:4].mean(), mape_2016_2023=ape.mean(),
                             error_2023_pct=(bt["point"][-1] / obs[-1] - 1) * 100,
                             coverage_2016_2023=f"{cover.sum()}/{len(cover)}"))
    for yy, v_, l_, h_ in zip(yrs, val, lo, hi):
        series_out.append(dict(disease=dname, model="Observed", year=yy, proj=v_, lo=l_, hi=h_))

summ = pd.DataFrame(summary)
bt = pd.DataFrame(backtest)
summ.to_csv(OUT + "/03_projection_summary.csv", index=False)
bt.to_csv(OUT + "/03_projection_backtest.csv", index=False)
ser = pd.DataFrame(series_out)
ser.to_csv(OUT + "/03_projection_series.csv", index=False)

# ----------------------------------------------------------------- figures
def panel(ax, dname, letter, tgt=None):
    o = ser[(ser.disease == dname) & (ser.model == "Observed")]
    ax.fill_between(o.year, o.lo, o.hi, color="#9e9e9e", alpha=0.35, lw=0)
    ax.plot(o.year, o.proj, color="black", lw=1.6, label="Observed (95% UI)")
    cols = {"Full period (1990–2023)": ("#c0392b", "--"), "Recent decade (2014–2023)": ("#1e8449", ":")}
    for m, (c, ls) in cols.items():
        p = ser[(ser.disease == dname) & (ser.model == m)]
        p0 = pd.concat([o[o.year == 2023].assign(lo=o[o.year == 2023].proj, hi=o[o.year == 2023].proj), p])
        ax.plot(p0.year, p0.proj, color=c, ls=ls, lw=1.8, label=f"{m} projection")
        ax.fill_between(p.year, p.lo, p.hi, color=c, alpha=0.15, lw=0)
    if tgt is not None:
        t = TARGETS[dname]
        basev = o[o.year == t["base"]].proj.iloc[0]
        ax.plot([t["base"], 2030], [basev, basev * (1 - t["red"])], color="#555555", ls="-.", lw=1.2,
                label="Disease-specific 2030 target path")
        ax.text(2029.6, basev * (1 - t["red"]), f"{int(t['red']*100)}% reduction\nvs {t['base']}", ha="right", va="bottom", fontsize=8, color="#555555")
        ax.scatter([2030], [basev * (1 - t["red"])], marker="*", s=90, color="#555555", zorder=5)
    ax.set_xlim(1990, 2030.5)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Year")
    ax.set_ylabel("ASIR (per 100 000)")
    ax.text(-0.13, 1.04, letter, transform=ax.transAxes, fontsize=13, fontweight="bold")
    ax.set_title(dname, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)


plt.rcParams.update({**FONT, "font.size": 9})
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
for ax, (dn, lt) in zip(axes, [("HIV/AIDS", "a"), ("Tuberculosis", "b"), ("Malaria", "c")]):
    panel(ax, dn, lt, tgt=True)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.04))
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(FIG + "/Fig7_Projection_HIV_TB_Malaria.pdf", bbox_inches="tight")
fig.savefig(FIG + "/Fig7_Projection_HIV_TB_Malaria.png", dpi=200, bbox_inches="tight")

fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
for ax, (dn, lt) in zip(axes, [("Measles", "a"), ("Acute hepatitis", "b")]):
    panel(ax, dn, lt, tgt=None)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.04))
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(FIG + "/SuppFig_Projection_Measles_AcuteHepatitis.pdf", bbox_inches="tight")
fig.savefig(FIG + "/SuppFig_Projection_Measles_AcuteHepatitis.png", dpi=200, bbox_inches="tight")

print("03_projections: done")
