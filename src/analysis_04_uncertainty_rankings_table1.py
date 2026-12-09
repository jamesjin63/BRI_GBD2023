"""Uncertainty-interval checks (independent simulation vs official GBD intervals; bounds under
perfect correlation between countries), separate Level 2 / Level 3 rankings and rank-flow charts,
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
uv.to_csv(OUT + "/04_UI_validation_global_L3toL2.csv", index=False)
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
cb.to_csv(OUT + "/04_UI_bounds_BRI_counts_2023.csv", index=False)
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
rk.to_csv(OUT + "/04_rankings_L2_L3_separate.csv", index=False)
w = rk[rk.metric == "ASIR"].pivot_table(index=["level", "cause"], columns="year", values=["rank", "asr"])
w.to_csv(OUT + "/04_rankings_ASIR_wide.csv")
res["asir_L2_ranks"] = rk[(rk.metric == "ASIR") & (rk.level == "L2")].pivot(index="cause", columns="year", values="rank").to_dict("index")
l3 = rk[(rk.metric == "ASIR") & (rk.level == "L3")].pivot(index="cause", columns="year", values="rank")
res["asir_L3_ranks_selected"] = l3.loc[[c for c in ["Upper respiratory infections", "COVID-19", "Diarrheal diseases",
     "Sexually transmitted infections excluding HIV", "Otitis media", "Lower respiratory infections", "Tuberculosis",
     "Measles", "Typhoid and paratyphoid", "Tetanus", "Diphtheria", "Guinea worm disease", "Dengue", "Malaria",
     "Zika virus", "Ebola"] if c in l3.index]].to_dict("index")
res["L3_top5_2023"] = rk[(rk.metric == "ASIR") & (rk.level == "L3") & (rk.year == 2023)].head(6)[["cause", "rank", "asr"]].round(2).values.tolist()


MACARON_DEEP = [
    "#E8847C", "#E89BB1", "#B589CC", "#6FA8DC", "#5DC4B5", "#7FBC8C", "#E8C547", "#E8965A",
    "#E89B6A", "#9DA4A8", "#E18A9A", "#C291D6", "#7AB4E0", "#5BB8A8", "#82C28C", "#E0BE5E",
    "#D9994A", "#A8AFB3", "#D67367", "#A06FB8", "#5095CC", "#3FA593", "#62A977", "#D6A23F",
    "#C28A55", "#B05A3A", "#888E92", "#C75046", "#8E5AA8", "#3479B0", "#2E8E78", "#4A8C5C",
    "#B88A1F", "#A8721E", "#8C4A18", "#6E7478", "#A03C32", "#6E2F8C", "#1F5A8E", "#1A6E5A",
    "#175C3C", "#7E5D14", "#7E5114", "#6E2F0E", "#3E464E", "#7A1F18", "#3E1F5A", "#0F3A5E",
]
RANK_YEARS = [1990, 2013, 2023]


def _smooth(x0, y0, x1, y1):
    from matplotlib.path import Path
    cx = (x0 + x1) / 2
    return Path([(x0, y0), (cx, y0), (cx, y1), (x1, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])


def rankflow(ax, sub, lab, letter, title, color_offset=0, l2=False):
    """Bump chart of within-level ranks at 1990, 2013 and 2023 (causes with zero estimates are
    shown only from the year they enter the data)."""
    import matplotlib.patches as mpatches
    piv = sub.pivot_table(index="cause", columns="year", values="rank").reindex(columns=RANK_YEARS)
    causes = sorted(piv.index)
    colors = {c: MACARON_DEEP[(color_offset + i) % len(MACARON_DEEP)] for i, c in enumerate(causes)}
    xp = {y: i for i, y in enumerate(RANK_YEARS)}
    lw, ms, fs = (2.6, 9, 9.5) if l2 else (1.4, 6, 7.5)
    ls = (0, (6, 3)) if l2 else "-"
    for c in causes:
        pts = [(xp[y], piv.loc[c, y]) for y in RANK_YEARS if pd.notna(piv.loc[c, y])]
        for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
            ax.add_patch(mpatches.PathPatch(_smooth(x0, y0, x1, y1), fill=False, edgecolor=colors[c],
                                            linewidth=lw, alpha=0.95, zorder=2, linestyle=ls))
        for x, y in pts:
            ax.plot(x, y, "o", color=colors[c], markersize=ms, markeredgecolor="white", markeredgewidth=0.8, zorder=3)
        fw = "bold" if l2 else "normal"
        x0, y0 = pts[0]
        ax.text(x0 - 0.04, y0, c, ha="right", va="center", fontsize=fs, color=colors[c], fontweight=fw)
        x1, y1 = pts[-1]
        if len(pts) > 1:
            ax.text(x1 + 0.04, y1, c, ha="left", va="center", fontsize=fs, color=colors[c], fontweight=fw)
    n_max = int(np.nanmax(piv.values))
    for y in RANK_YEARS:
        ax.text(xp[y], 0.25 if l2 else -0.3, str(y), ha="center", va="bottom", fontsize=13, fontweight="bold")
    ax.set_xlim(-0.95, len(RANK_YEARS) - 0.05)
    ax.set_ylim(n_max + 0.6, 0.2 if l2 else 0.0)
    ax.set_yticks(range(1, n_max + 1))
    ax.set_ylabel(f"Rank ({lab})", fontsize=11)
    ax.set_xticks([])
    for sp in ["bottom", "top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35)
    ax.tick_params(axis="both", length=0)
    ax.text(-0.06, 1.0, f"{letter}   {title}", transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")
    entering = []
    for i, y in enumerate(RANK_YEARS[1:], 1):
        e = [c for c in causes if pd.notna(piv.loc[c, y]) and piv.loc[c, RANK_YEARS[:i]].isna().all()]
        if e:
            entering.append(f"{y}: {', '.join(e)}")
    return entering


plt.rcParams.update(FONT)
MEASURE_WORD = {"ASIR": "incidence", "ASPR": "prevalence", "ASMR": "deaths", "ASDR": "DALYs"}
for lab in ["ASIR", "ASPR", "ASMR", "ASDR"]:
    s2 = rk[(rk.metric == lab) & (rk.level == "L2")]
    s3 = rk[(rk.metric == lab) & (rk.level == "L3")]
    n3 = int(s3["rank"].max())
    fig, axes = plt.subplots(2, 1, figsize=(15, 3.2 + 0.36 * n3), gridspec_kw=dict(height_ratios=[6.2, n3 + 1.2]))
    rankflow(axes[0], s2, lab, "a", "Level 2 causes", l2=True)
    entering = rankflow(axes[1], s3, lab, "b", "Level 3 causes", color_offset=5)
    if entering:
        fig.text(0.5, 0.0, f"Note: Level 2 and Level 3 causes are ranked separately. Causes with zero estimated "
                 f"{MEASURE_WORD[lab]} in earlier years are shown only from the year they enter the data.\n"
                 f"Newly entering causes \u2014 " + "; ".join(entering) + ".", ha="center", va="top", fontsize=8.5, color="#444")
    fig.tight_layout(h_pad=2.5)
    name = "Fig4_RankFlow_L2_L3_ASIR" if lab == "ASIR" else f"SuppFig_RankFlow_L2_L3_{lab}"
    fig.savefig(FIG + f"/{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG + f"/{name}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 3. Table 1
jp = pd.read_csv(OUT + "/01_joinpoint_AAPC_L1L2_8regions.csv")
cmp = pd.read_csv(OUT + "/01_BRI_vs_nonBRI_global18_series.csv")
trn = pd.read_csv(OUT + "/01_BRI_vs_nonBRI_trends.csv")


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


ROWS = [("Global", "Global", 9999), ("BRI countries (151)", "BRI (synthetic)", 9999),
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
# non-BRI row (point estimates only; derived as Global minus BRI)
row = {"Location / cause": "Non-BRI locations (53)†"}
for m, lab in MEASURES:
    x = cmp[cmp.metric == lab].set_index("year")
    t = trn[(trn.metric == lab) & (trn.series == "nonbri")].iloc[0]
    row[f"{m} count 2023, millions (95% UI)"] = f"{x.loc[2023, 'nonbri_count'] / 1e6:,.2f}"
    row[f"{lab} 1990 (95% UI)"] = f"{x.loc[1990, 'nonbri']:,.1f}"
    row[f"{lab} 2023 (95% UI)"] = f"{x.loc[2023, 'nonbri']:,.1f}"
    row[f"{lab} change 1990–2023, % (95% UI)"] = f"{t.change:.1f}"
    row[f"{lab} AAPC 1990–2023, % (95% CI)"] = f"{t.aapc:.2f} ({t.lo:.2f} to {t.hi:.2f})"
tab.insert(2, row)
tab = pd.DataFrame(tab)
tab.to_csv(OUT + "/Table1.csv", index=False)

with pd.ExcelWriter(OUT + "/Table1.xlsx") as xw:
    for m, lab in MEASURES:
        cols = ["Location / cause"] + [c for c in tab.columns if c.startswith(m + " ") or c.startswith(lab + " ")]
        tab[cols].to_excel(xw, sheet_name=lab, index=False)

json.dump(res, open(OUT + "/04_summary.json", "w"), indent=1, default=str)
print("04_uncertainty_rankings_table1: done")
