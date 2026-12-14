"""Uncertainty-interval checks (independent simulation vs official GBD intervals; bounds under
perfect correlation between countries), separate Level 2 / Level 3 rankings,
and Table 1."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import *

RNG = np.random.default_rng(7)
res = {}
r8 = load_r8()
b = r8[r8.sex_id == 3]
h = cause_hierarchy()

# ---------------------------------------------------------------- 1. UI validation
# (a) Global: official L2 count UI vs independent Monte Carlo sum of official L3 counts
rows = []
for m, lab in MEASURES:
    if m == "Prevalence":
        continue
    d = b[(b.location_name == "Global") & (b.measure_name == m) & (b.metric_name == "Number")
          & (b.age_name == "All ages") & (b.year == 2023)]
    for cid in [344, 955, 956, 957, 961]:
        kids = d[d.cause_id.isin(h[h.parent_id == cid].cause_id) & (d.val > 0)].sort_values("cause_id")
        mu, L, U = kids.val.values, kids.lower.values, kids.upper.values
        cv = (U - L) / (2 * 1.96 * mu)
        sims = np.clip(RNG.normal(mu, mu * cv, size=(10000, len(mu))), 0, None).sum(1)
        w_mc = np.percentile(sims, 97.5) - np.percentile(sims, 2.5)
        p = d[d.cause_id == cid].iloc[0]
        w_off = p.upper - p.lower
        w_corr = U.sum() - L.sum()
        rows.append(dict(metric=lab, cause=L2_SHORT[p.cause_name], official_width=w_off, mc_independent_width=w_mc,
                         perfectly_correlated_width=w_corr, ratio_mc_to_official=w_mc / w_off,
                         ratio_corr_to_official=w_corr / w_off))
uv = pd.DataFrame(rows)
uv.to_csv(OUT + "/A4_UI_validation_global_L3toL2.csv", index=False)
res["ui_validation"] = uv.groupby("metric")[["ratio_mc_to_official", "ratio_corr_to_official"]].median().round(2).to_dict("index")

# (b) BRI L1 counts 2023: reported UI vs independence vs perfect correlation across countries
d205 = load_r205()
ids = set(bri_ids().location_id)
c = d205[(d205.level == 1) & (d205.sex_id == 3) & (d205.age_name == "All ages") & (d205.metric_name == "Number")
         & (d205.year == 2023) & (d205.location_id.isin(ids))]
rows = []
for m, lab in MEASURES:
    x = c[c.measure_name == m]
    mu, L, U = x.val.values, x.lower.values, x.upper.values
    sig = (np.log(U) - np.log(L)) / (2 * 1.96)
    sims = (mu * np.exp(RNG.standard_normal((2000, len(mu))) * sig)).sum(1)
    rep = b[(b.location_name == "BRI (synthetic)") & (b.measure_name == m) & (b.metric_name == "Number")
            & (b.age_name == "All ages") & (b.year == 2023) & (b.level == 1)].iloc[0]
    rows.append(dict(metric=lab, point=mu.sum(), reported=f"{rep.lower:.4g}–{rep.upper:.4g}",
                     independent=f"{np.percentile(sims, 2.5):.4g}–{np.percentile(sims, 97.5):.4g}",
                     correlated=f"{L.sum():.4g}–{U.sum():.4g}",
                     rel_halfwidth_reported=(rep.upper - rep.lower) / 2 / rep.val * 100,
                     rel_halfwidth_correlated=(U.sum() - L.sum()) / 2 / mu.sum() * 100))
cb = pd.DataFrame(rows)
cb.to_csv(OUT + "/A4_UI_bounds_BRI_counts_2023.csv", index=False)
res["bri_ui_bounds"] = cb.round(2).to_dict("records")

# ---------------------------------------------------------------- 2. separate L2 / L3 rankings
bri = b[(b.location_name == "BRI (synthetic)") & (b.age_name == "Age-standardized")]
rk = []
for m, lab in MEASURES:
    for lvl in [2, 3]:
        x = bri[(bri.measure_name == m) & (bri.level == lvl) & (bri.year.isin([1990, 2013, 2023]))]
        for yr, g in x.groupby("year"):
            g = g[g.val > 0].sort_values("val", ascending=False).reset_index(drop=True)
            for i, r in g.iterrows():
                rk.append(dict(metric=lab, level=f"L{lvl}", year=yr, cause=r.cause_name, rank=i + 1, asr=r.val))
rk = pd.DataFrame(rk)
rk.to_csv(OUT + "/A4_rankings_L2_L3_separate.csv", index=False)
w = rk[rk.metric == "ASIR"].pivot_table(index=["level", "cause"], columns="year", values=["rank", "asr"])
w.to_csv(OUT + "/A4_rankings_ASIR_wide.csv")
res["asir_L2_ranks"] = rk[(rk.metric == "ASIR") & (rk.level == "L2")].pivot(index="cause", columns="year", values="rank").to_dict("index")
l3 = rk[(rk.metric == "ASIR") & (rk.level == "L3")].pivot(index="cause", columns="year", values="rank")
res["asir_L3_ranks_selected"] = l3.loc[[c for c in ["Upper respiratory infections", "COVID-19", "Diarrheal diseases",
     "Sexually transmitted infections excluding HIV", "Otitis media", "Lower respiratory infections", "Tuberculosis",
     "Measles", "Typhoid and paratyphoid", "Tetanus", "Diphtheria", "Guinea worm disease", "Dengue", "Malaria",
     "Zika virus", "Ebola"] if c in l3.index]].to_dict("index")
res["L3_top5_2023"] = rk[(rk.metric == "ASIR") & (rk.level == "L3") & (rk.year == 2023)].head(6)[["cause", "rank", "asr"]].round(2).values.tolist()


# ---------------------------------------------------------------- 3. Table 1
jp = pd.read_csv(OUT + "/A1_joinpoint_AAPC_L1L2_8regions.csv")


def cell(v, lo, hi, d=1, big=False):
    if big:
        return f"{v / 1e6:,.2f} ({lo / 1e6:,.2f}–{hi / 1e6:,.2f})"
    return f"{v:,.{d}f} ({lo:,.{d}f}–{hi:,.{d}f})"


RNG_T1 = np.random.default_rng(20231)  # dedicated stream for Table 1 percentage-change intervals


def pct_change_ui(v0, l0, h0, v1, l1, h1, n=10000):
    s0 = (np.log(h0) - np.log(l0)) / 3.92
    s1 = (np.log(h1) - np.log(l1)) / 3.92
    a = v0 * np.exp(RNG_T1.standard_normal(n) * s0)
    c = v1 * np.exp(RNG_T1.standard_normal(n) * s1)
    ch = (c / a - 1) * 100
    return (v1 / v0 - 1) * 100, np.percentile(ch, 2.5), np.percentile(ch, 97.5)


ROWS = [("Global", "Global", 9999), ("BRI locations (151)", "BRI (synthetic)", 9999),
        ("Africa", "Africa (synthetic)", 9999), ("Asia", "Asia (synthetic)", 9999), ("Europe", "Europe (synthetic)", 9999),
        ("North America", "North America (synthetic)", 9999), ("South America", "South America (synthetic)", 9999),
        ("Oceania", "Oceania (synthetic)", 9999)] + \
       [(f"  {L2_SHORT[n]}", "BRI (synthetic)", cid) for cid, n in
        [(956, "Respiratory infections and tuberculosis"), (957, "Enteric infections"),
         (344, "Neglected tropical diseases and malaria"), (955, "HIV/AIDS and sexually transmitted infections"),
         (961, "Other infectious diseases")]]
tab = []
for label, loc, cid in ROWS:
    row = {"Location / cause": label}
    for m, lab in MEASURES:
        g = b[(b.location_name == loc) & (b.measure_name == m) & (b.cause_id == cid)]
        n90 = g[(g.year == 1990) & (g.metric_name == "Number") & (g.age_name == "All ages")].iloc[0]
        n23 = g[(g.year == 2023) & (g.metric_name == "Number") & (g.age_name == "All ages")].iloc[0]
        a90 = g[(g.year == 1990) & (g.age_name == "Age-standardized")].iloc[0]
        a23 = g[(g.year == 2023) & (g.age_name == "Age-standardized")].iloc[0]
        row[f"{m} count 2023, millions (95% UI)"] = cell(n23.val, n23.lower, n23.upper, big=True)
        row[f"{lab} 1990 (95% UI)"] = cell(a90.val, a90.lower, a90.upper)
        row[f"{lab} 2023 (95% UI)"] = cell(a23.val, a23.lower, a23.upper)
        ch = pct_change_ui(a90.val, a90.lower, a90.upper, a23.val, a23.lower, a23.upper)
        row[f"{lab} change 1990–2023, % (95% UI)"] = cell(*ch)
        j = jp[(jp.location == loc.replace(" (synthetic)", "")) & (jp.metric == lab) &
               (jp.cause == ("Communicable diseases" if cid == 9999 else g.cause_name.iloc[0]))].iloc[0]
        row[f"{lab} AAPC 1990–2023, % (95% CI)"] = f"{j.aapc:.2f} ({j.aapc_lo:.2f} to {j.aapc_hi:.2f})"
    tab.append(row)
# update53 fills these cells from direct estimates and simulations.
tab.insert(2, {"Location / cause": "Non-BRI locations (53)†"})
pd.DataFrame(tab).to_csv(OUT + "/Table1_base.csv", index=False)

json.dump(res, open(OUT + "/A4_summary.json", "w"), indent=1, default=str)
print("04_uncertainty_rankings_table1: done")
