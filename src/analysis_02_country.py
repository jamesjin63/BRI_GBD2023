"""Country-level analyses for the 151 BRI locations: period-specific APCs and country-by-country
cross-tabulation of changes in direction, empirical joinpoints, SDI quintile summaries and
correlations, incidence excluding upper respiratory infections and COVID-19, and country-set
sensitivity analyses."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import *

d = load_r205()
bri = bri_ids()
ids = set(bri.location_id)
asr = d[(d.sex_id == 3) & (d.age_name == "Age-standardized")]
res = {}

# ----------------------------------------------------------------- 1. country two-period cross-tab
inc = asr[(asr.measure_name == "Incidence") & (asr.location_id.isin(ids))]
piv = inc.pivot_table(index=["location_id", "location_name", "year"], columns="cause_id", values="val").reset_index()
piv["resp_excl_covid"] = piv[956] - piv.get(1048, 0).fillna(0)
piv["L1_excl_uri_covid"] = piv[9999] - piv[328] - piv[1048].fillna(0)
SERIES = {"Resp+TB": 956, "Resp+TB excl. COVID-19": "resp_excl_covid", "NTD+malaria": 344, "Enteric": 957,
          "HIV/STI": 955, "Other inf.": 961, "All communicable": 9999,
          "All communicable excl. URI & COVID-19": "L1_excl_uri_covid"}
PERIODS = {"1990-2013": (1990, 2013), "2013-2019": (2013, 2019), "2013-2023": (2013, 2023), "2019-2023": (2019, 2023)}
rows = []
for (lid, lname), g in piv.groupby(["location_id", "location_name"]):
    g = g.sort_values("year")
    for s, col in SERIES.items():
        for p, (a, b) in PERIODS.items():
            x = g[(g.year >= a) & (g.year <= b)]
            v = x[col].values
            if np.any(v <= 0) or len(v) < 3:
                continue
            apc, lo, hi, pv = apc_loglin(x.year.values, v)
            rows.append(dict(location_id=lid, location=lname, series=s, period=p, apc=apc, lo=lo, hi=hi))
cp = pd.DataFrame(rows)
cp.to_csv(OUT + "/A2_country_period_APC_ASIR.csv", index=False)


def crosstab(series, p1, p2, sig=False):
    a = cp[(cp.series == series) & (cp.period == p1)].set_index("location_id")
    b = cp[(cp.series == series) & (cp.period == p2)].set_index("location_id")
    j = a.join(b, lsuffix="_1", rsuffix="_2", how="inner")
    if sig:
        dec1 = j.hi_1 < 0
        inc2 = j.lo_2 > 0
    else:
        dec1 = j.apc_1 < 0
        inc2 = j.apc_2 > 0
    n = len(j)
    return dict(series=series, p1=p1, p2=p2, criterion="95% CI excludes 0" if sig else "point estimate",
                n=n, declining_p1=int(dec1.sum()), increasing_p2=int(inc2.sum()),
                reversed_dec_to_inc=int((dec1 & inc2).sum()),
                reversed_pct=round((dec1 & inc2).sum() / n * 100, 2),
                median_apc_p1=round(j.apc_1.median(), 2), median_apc_p2=round(j.apc_2.median(), 2))


ct = []
for s in SERIES:
    for p2 in ["2013-2023", "2013-2019"]:
        for sig in [False, True]:
            ct.append(crosstab(s, "1990-2013", p2, sig))
ct = pd.DataFrame(ct)
ct.to_csv(OUT + "/A2_reversal_crosstab.csv", index=False)
res["crosstab"] = ct.to_dict("records")

# NTD+malaria extremes 2013-2019 and 2013-2023
for p in ["2013-2023", "2013-2019"]:
    x = cp[(cp.series == "NTD+malaria") & (cp.period == p)].sort_values("apc")
    res[f"ntd_{p}"] = dict(n_inc=int((x.apc > 0).sum()), n_dec=int((x.apc < 0).sum()),
                           top=x.tail(3)[["location", "apc"]].round(2).values.tolist(),
                           bottom=x.head(3)[["location", "apc"]].round(2).values.tolist())
for s in ["Enteric", "HIV/STI", "Other inf."]:
    for p in ["1990-2013", "2013-2019", "2013-2023"]:
        x = cp[(cp.series == s) & (cp.period == p)]
        res[f"{s}_{p}"] = dict(n_neg=int((x.apc < 0).sum()), median=round(x.apc.median(), 2))

# ----------------------------------------------------------------- 2. empirical joinpoints (BRI region)
r8 = load_r8()
b8 = r8[(r8.sex_id == 3) & (r8.age_name == "Age-standardized") & (r8.measure_name == "Incidence")
        & (r8.location_name == "BRI (synthetic)")]
p8 = b8.pivot_table(index="year", columns="cause_id", values="val")
p8["resp_excl_covid"] = p8[956] - p8[1048].fillna(0)
p8["L1_excl_uri_covid"] = p8[9999] - p8[328] - p8[1048].fillna(0)
jrows = []
for s, col in SERIES.items():
    y = p8[col]
    jp = joinpoint(y.index.values, y.values)
    slopes, edges = segment_slopes(jp)
    segs = "; ".join(f"{int(edges[j])}–{int(edges[j + 1])}: {(np.exp(sl) - 1) * 100:.2f}%" for j, sl in enumerate(slopes))
    a = aapc(jp, 1990, 2023)
    a19 = aapc(jp, 1990, 2019)
    jrows.append(dict(series=s, joinpoints=",".join(str(int(k)) for k in jp["knots"]), segments=segs,
                      aapc_1990_2023=fmt(*a[:3]), aapc_1990_2019=fmt(*a19[:3])))
jrows = pd.DataFrame(jrows)
jrows.to_csv(OUT + "/A2_BRI_joinpoints_ASIR_L2.csv", index=False)
res["bri_joinpoints"] = jrows.to_dict("records")

# count of countries whose Resp+TB joinpoint model places a joinpoint in 2012-2014 vs 2018-2020
jp_c = []
for (lid, lname), g in piv.groupby(["location_id", "location_name"]):
    g = g.sort_values("year")
    jp = joinpoint(g.year.values, g[956].values)
    jp_c.append(dict(location=lname, knots=list(map(int, jp["knots"]))))
jp_c = pd.DataFrame(jp_c)
res["country_resp_joinpoints"] = dict(
    n=len(jp_c),
    any_2012_2014=int(jp_c.knots.apply(lambda k: any(2012 <= x <= 2014 for x in k)).sum()),
    any_2018_2020=int(jp_c.knots.apply(lambda k: any(2018 <= x <= 2020 for x in k)).sum()),
    last_jp_hist=jp_c.knots.apply(lambda k: k[-1] if k else None).value_counts().sort_index().to_dict())
jp_c.to_csv(OUT + "/A2_country_joinpoints_RespTB_ASIR.csv", index=False)

# ----------------------------------------------------------------- 3. SDI quintiles, ratios
sdi = load_sdi()
sdi = sdi[sdi.year == 2023][["location_id", "sdi"]].dropna()
locs = bri_locations()
l1_23 = asr[(asr.level == 1) & (asr.year == 2023) & (asr.location_id.isin(ids))]
s4 = l1_23.pivot_table(index="location_id", columns="measure_name", values="val").reset_index()
s4 = s4.merge(sdi, on="location_id").merge(locs[["location_id", "location_name", "region"]], on="location_id")
s4 = s4.rename(columns={"Incidence": "ASIR", "Prevalence": "ASPR", "Deaths": "ASMR", "DALYs": "ASDR",
                        "region": "region_RBI"})
# quintile cut-offs: SDI quintile boundaries across all 204 GBD countries and territories in 2023
all204 = d[(d.level == 1) & (d.year == 2023) & (d.location_id != 1)].location_id.unique()
sall = sdi[sdi.location_id.isin(all204)]
assert len(sall) == sall.location_id.nunique() == len(all204) == 204
qcuts = np.quantile(sall.sdi, [0.2, 0.4, 0.6, 0.8])
labels = ["Low", "Low-middle", "Middle", "High-middle", "High"]
s4["sdi_quintile"] = pd.cut(s4.sdi, [-1] + list(qcuts) + [2], labels=labels)
s4["sdi_tertile"] = pd.qcut(s4.sdi, 3, labels=["Low", "Middle", "High"])
qtab = s4.groupby("sdi_quintile", observed=False)[["ASIR", "ASPR", "ASMR", "ASDR"]].median()
qtab["n"] = s4.groupby("sdi_quintile", observed=False).size()
qtab.to_csv(OUT + "/A2_SDI_quintile_medians.csv")
res["sdi_quintile_cuts"] = qcuts.round(4).tolist()
res["sdi_quintile_medians"] = qtab.round(2).reset_index().astype({"sdi_quintile": str}).to_dict("records")
corr = {}
for m in ["ASIR", "ASPR", "ASMR", "ASDR"]:
    r, p = stats.pearsonr(s4.sdi, s4[m])
    rl, pl = stats.pearsonr(s4.sdi, np.log10(s4[m]))
    rs, ps = stats.spearmanr(s4.sdi, s4[m])
    corr[m] = dict(r=round(r, 3), p=p, r_log=round(rl, 3), p_log=pl, rho=round(rs, 3))
res["sdi_corr"] = corr
# ratio low vs high quintile medians and ecological "incidence-standardised" ratios (ASMR/ASIR, ASDR/ASIR)
s4["mort_per_inc"] = s4.ASMR / s4.ASIR * 1e5
s4["daly_per_inc"] = s4.ASDR / s4.ASIR * 1e5
ratio = {}
for grp, col in [("quintile", "sdi_quintile"), ("tertile", "sdi_tertile")]:
    med = s4.groupby(col, observed=False)[["ASIR", "ASMR", "ASDR", "mort_per_inc", "daly_per_inc"]].median()
    lo_, hi_ = med.index[0], med.index[-1]
    ratio[grp] = {k: round(med.loc[lo_, k] / med.loc[hi_, k], 2) for k in med.columns}
res["low_high_ratios"] = ratio
s4.to_csv(OUT + "/A2_SDI_country_table.csv", index=False)

# ----------------------------------------------------------------- 4. country ASIR excl. URI & COVID: SDI and deciles
x23 = piv[piv.year == 2023][["location_id", "location_name", 9999, "L1_excl_uri_covid"]].merge(s4[["location_id", "sdi", "region_RBI"]], on="location_id")
r1, p1 = stats.pearsonr(x23.sdi, x23[9999])
r2, p2 = stats.pearsonr(x23.sdi, x23.L1_excl_uri_covid)
x23["dec_total"] = pd.qcut(x23[9999], 10, labels=False) + 1
x23["dec_excl"] = pd.qcut(x23.L1_excl_uri_covid, 10, labels=False) + 1
res["asir_excl_country"] = dict(r_total=round(r1, 3), p_total=p1, r_excl=round(r2, 3), p_excl=p2,
                                spearman_rank_total_vs_excl=round(stats.spearmanr(x23[9999], x23.L1_excl_uri_covid)[0], 3),
                                max_country=x23.loc[x23.L1_excl_uri_covid.idxmax(), "location_name"],
                                max_val=round(x23.L1_excl_uri_covid.max(), 1),
                                min_country=x23.loc[x23.L1_excl_uri_covid.idxmin(), "location_name"],
                                min_val=round(x23.L1_excl_uri_covid.min(), 1),
                                ratio=round(x23.L1_excl_uri_covid.max() / x23.L1_excl_uri_covid.min(), 2),
                                africa_median=round(x23[x23.region_RBI == "Africa"].L1_excl_uri_covid.median(), 1),
                                other_median=round(x23[x23.region_RBI != "Africa"].L1_excl_uri_covid.median(), 1),
                                hi_inc_examples=x23[x23.location_name.isin(["New Zealand", "Republic of Korea", "Singapore", "Qatar"])][["location_name", "dec_total", "dec_excl"]].values.tolist())
x23.to_csv(OUT + "/A2_country_ASIR_excl_URI_COVID_2023.csv", index=False)

# ----------------------------------------------------------------- 5. country-set sensitivity
gf = pd.read_csv(CORE / "gfdc_bri_list.csv").rename(columns={"gfdc_country": "country"})
gf["country"] = gf.country.replace({"Bolivia": "Bolivia (Plurinational State of)"})
lst = bri.merge(gf, left_on="location_name", right_on="country", how="left")
loc_names = d[["location_id", "location_name"]].drop_duplicates()
not_ours = gf[~gf.country.isin(bri.location_name)].merge(loc_names, left_on="country", right_on="location_name", how="left")
lst.to_csv(OUT + "/A2_country_list_with_GFDC_status.csv", index=False)
res["not_in_gfdc"] = lst[lst.country.isna()].location_name.tolist()
res["gfdc_not_in_ours"] = not_ours[["country", "mou_year", "location_id"]].values.tolist()
res["undated_in_ours"] = lst[lst.country.notna() & lst.mou_year.isna()].location_name.tolist()

# approximation: subset ASR = BRI ASR x (pop-weighted mean of country ASRs in subset / same in full set)
allages = d[(d.sex_id == 3) & (d.age_name == "All ages") & (d.level == 1)]
num = allages[allages.metric_name == "Number"].pivot_table(index=["location_id", "year"], columns="measure_name", values="val")
rate = allages[allages.metric_name == "Rate"].pivot_table(index=["location_id", "year"], columns="measure_name", values="val")
pop = (num["Deaths"] / rate["Deaths"] * 1e5).rename("pop")
a1 = asr[asr.level == 1].pivot_table(index=["location_id", "year"], columns="measure_name", values="val")
base = a1.join(pop).reset_index()
r8a = r8[(r8.sex_id == 3) & (r8.age_name == "Age-standardized") & (r8.level == 1) & (r8.location_name == "BRI (synthetic)")]
bri_asr = r8a.pivot_table(index="year", columns="measure_name", values="val")

sets = {
    "Main (151 GBD locations)": ids,
    "S1: excl. Taiwan, Brazil, Palestine, Burkina Faso, Nauru, Sao Tome and Principe (not in GFDC list)":
        set(lst[lst.country.notna()].location_id),
    "S2: MoU documented before 2019 (GFDC)": set(lst[(lst.mou_year < 2019)].location_id),
    "S3: S1 plus Colombia, Philippines, Estonia, Latvia, Lithuania": set(lst[lst.country.notna()].location_id) | set(not_ours.location_id.dropna().astype(int)),
}
sens = []
for name, S in sets.items():
    for m, lab in MEASURES:
        vals = {}
        for yr in [1990, 2023]:
            bb = base[base.year == yr]
            full = bb[bb.location_id.isin(ids)]
            sub = bb[bb.location_id.isin(S)]
            pw_full = np.average(full[m], weights=full["pop"])
            pw_sub = np.average(sub[m], weights=sub["pop"])
            vals[yr] = bri_asr.loc[yr, m] * pw_sub / pw_full
        sens.append(dict(set=name, n=len(S), metric=lab, asr_1990=vals[1990], asr_2023=vals[2023],
                         change=(vals[2023] / vals[1990] - 1) * 100))
sens = pd.DataFrame(sens)
sens.to_csv(OUT + "/A2_country_set_sensitivity.csv", index=False)
res["country_set_sensitivity"] = sens.round(2).to_dict("records")

json.dump(res, open(OUT + "/A2_summary.json", "w"), indent=1, default=str)
print("02_country: done")
