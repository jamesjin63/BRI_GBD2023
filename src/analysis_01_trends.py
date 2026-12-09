"""Joinpoint AAPCs for Level 1/2 series in Global, the BRI aggregate and six BRI regions; BRI versus
non-BRI and global comparison on a common 18-group standard; validation of the age standardisation
and cause additivity; prevalence combination bounds; incidence excluding upper respiratory
infections and COVID-19."""
import json

import numpy as np
import pandas as pd

from common import *

r8 = load_r8()
both = r8[r8.sex_id == 3]
REG = ["Global", "BRI (synthetic)", "Asia (synthetic)", "Africa (synthetic)", "Europe (synthetic)",
       "North America (synthetic)", "South America (synthetic)", "Oceania (synthetic)"]
YEARS = list(range(1990, 2024))
res = {}


def series(loc, measure, cause_id):
    d = both[(both.location_name == loc) & (both.measure_name == measure) & (both.cause_id == cause_id)
             & (both.age_name == "Age-standardized")].sort_values("year")
    return d.year.values, d.val.values, d.lower.values, d.upper.values


# ---------- 1. joinpoint AAPC for L1 and L2 (8 regions)
rows = []
causes = [(9999, "Communicable diseases")] + [(c, n) for c, n in
          both[both.level == 2][["cause_id", "cause_name"]].drop_duplicates().values]
for loc in REG:
    for cid, cname in causes:
        if cid != 9999 and loc not in ("Global", "BRI (synthetic)"):
            continue
        for m, lab in MEASURES:
            yr, v, lo, hi = series(loc, m, cid)
            if len(v) == 0:
                continue
            jp = joinpoint(yr, v)
            a, al, ah, p = aapc(jp, 1990, 2023)
            chg = (v[-1] / v[0] - 1) * 100
            slopes, edges = segment_slopes(jp)
            segs = "; ".join(f"{int(edges[j])}–{int(edges[j+1])}: {(np.exp(s)-1)*100:.2f}"
                             for j, s in enumerate(slopes))
            rows.append(dict(location=loc.replace(" (synthetic)", ""), cause=cname, metric=lab,
                             asr_1990=v[0], asr_2023=v[-1], change_pct=chg,
                             aapc=a, aapc_lo=al, aapc_hi=ah, aapc_p=p,
                             n_joinpoints=jp["k"], joinpoints=",".join(str(int(k)) for k in jp["knots"]),
                             segment_apcs=segs, sign_agrees_with_change=np.sign(a) == np.sign(chg)))
jp_df = pd.DataFrame(rows)
jp_df.to_csv(OUT + "/01_joinpoint_AAPC_L1L2_8regions.csv", index=False)
res["n_series"] = len(jp_df)
res["aapc_sign_differs_from_change"] = jp_df.loc[~jp_df.sign_agrees_with_change, ["location", "cause", "metric", "change_pct", "aapc", "aapc_lo", "aapc_hi"]].round(2).to_dict("records")

# ---------- 2. like-for-like Global (18-group) and non-BRI
def age_table(loc, measure, cause_id, year):
    d = both[(both.location_name == loc) & (both.measure_name == measure) & (both.cause_id == cause_id) & (both.year == year)]
    num = d[d.metric_name == "Number"].set_index("age_name").val
    rate = d[d.metric_name == "Rate"].set_index("age_name").val
    return num, rate


def asr_from(num, pop):
    r = np.array([num[a] / pop[a] * 1e5 for a in AGES18])
    return float((r * W18).sum())


cmp_rows = []
for m, lab in MEASURES:
    for cid in [9999]:
        for yr in YEARS:
            gn, gr = age_table("Global", m, cid, yr)
            bn, br = age_table("BRI (synthetic)", m, cid, yr)
            gpop = {a: gn[a] / gr[a] * 1e5 for a in AGES18}
            bpop = {a: bn[a] / br[a] * 1e5 for a in AGES18}
            npop = {a: gpop[a] - bpop[a] for a in AGES18}
            nn = {a: gn[a] - bn[a] for a in AGES18}
            g18 = asr_from(gn, gpop)
            b18 = asr_from(bn, bpop)
            n18 = asr_from(nn, npop)
            gofficial = both[(both.location_name == "Global") & (both.measure_name == m) & (both.cause_id == cid)
                             & (both.year == yr) & (both.age_name == "Age-standardized")].val.iloc[0]
            cmp_rows.append(dict(metric=lab, year=yr, global_official=gofficial, global_18grp=g18, bri=b18, nonbri=n18,
                                 bri_count=sum(bn[a] for a in AGES18), global_count=sum(gn[a] for a in AGES18),
                                 bri_pop=sum(bpop.values()), global_pop=sum(gpop.values())))
cmp = pd.DataFrame(cmp_rows)
cmp["nonbri_count"] = cmp.global_count - cmp.bri_count
cmp["bri_share_count"] = cmp.bri_count / cmp.global_count * 100
cmp["bri_share_pop"] = cmp.bri_pop / cmp.global_pop * 100
cmp["ratio_bri_nonbri"] = cmp.bri / cmp.nonbri
cmp["ratio_bri_global18"] = cmp.bri / cmp.global_18grp
cmp["ratio_bri_globalofficial"] = cmp.bri / cmp.global_official
cmp.to_csv(OUT + "/01_BRI_vs_nonBRI_global18_series.csv", index=False)
# trends for non-BRI and global18
tr = []
for lab in ["ASIR", "ASPR", "ASMR", "ASDR"]:
    c = cmp[cmp.metric == lab].sort_values("year")
    for col in ["global_official", "global_18grp", "bri", "nonbri"]:
        jp = joinpoint(c.year.values, c[col].values)
        a = aapc(jp, 1990, 2023)
        tr.append(dict(metric=lab, series=col, v1990=c[col].iloc[0], v2023=c[col].iloc[-1],
                       change=(c[col].iloc[-1] / c[col].iloc[0] - 1) * 100, aapc=a[0], lo=a[1], hi=a[2],
                       joinpoints=",".join(str(int(k)) for k in jp["knots"])))
tr = pd.DataFrame(tr)
tr.to_csv(OUT + "/01_BRI_vs_nonBRI_trends.csv", index=False)
res["cmp_1990_2023"] = cmp[cmp.year.isin([1990, 2023])].round(3).to_dict("records")
res["cmp_trends"] = tr.round(3).to_dict("records")

# ---------- 3. reconstruction validation: Global L2 (official ASR) vs 18-group reconstruction
val = []
for m, lab in MEASURES:
    for cid, cname in causes[1:]:
        for yr in [1990, 2013, 2023]:
            gn, gr = age_table("Global", m, cid, yr)
            off = both[(both.location_name == "Global") & (both.measure_name == m) & (both.cause_id == cid)
                       & (both.year == yr) & (both.age_name == "Age-standardized")].val.iloc[0]
            rec = float((np.array([gr[a] for a in AGES18]) * W18).sum())
            val.append(dict(metric=lab, cause=L2_SHORT[cname], year=yr, official=off, reconstructed=rec,
                            pct_diff=(rec / off - 1) * 100))
val = pd.DataFrame(val)
val.to_csv(OUT + "/01_validation_global_L2_official_vs_18group.csv", index=False)
res["validation_summary"] = val.groupby("metric").pct_diff.agg(["mean", "min", "max", lambda x: np.mean(np.abs(x))]).round(2).to_dict("index")

# additivity: sum of Level 3 counts vs Level 2 count (Global and BRI, 1990 and 2023)
add = []
h = cause_hierarchy()
for loc in ["Global", "BRI (synthetic)"]:
    for m, lab in MEASURES:
        for yr in [1990, 2023]:
            d = both[(both.location_name == loc) & (both.measure_name == m) & (both.metric_name == "Number")
                     & (both.age_name == "All ages") & (both.year == yr)]
            for cid in [344, 955, 956, 957, 961]:
                kids = h[h.parent_id == cid].cause_id
                s3 = d[d.cause_id.isin(kids)].val.sum()
                s2 = d[d.cause_id == cid].val.sum()
                add.append(dict(location=loc.replace(" (synthetic)", ""), metric=lab, year=yr, l2=cid,
                                sumL3=s3, L2=s2, ratio=s3 / s2))
add = pd.DataFrame(add)
add.to_csv(OUT + "/01_validation_L3_to_L2_additivity.csv", index=False)
res["additivity"] = add.groupby(["location", "metric"]).ratio.agg(["min", "max"]).round(4).reset_index().to_dict("records")

# L1 vs sum of L2 (BRI) to document composite construction
l1chk = []
for m, lab in MEASURES:
    for yr in [1990, 2023]:
        d = both[(both.location_name == "BRI (synthetic)") & (both.measure_name == m) & (both.metric_name == "Number")
                 & (both.age_name == "All ages") & (both.year == yr)]
        l1chk.append(dict(metric=lab, year=yr, L1=d[d.level == 1].val.sum(), sumL2=d[d.level == 2].val.sum()))
l1chk = pd.DataFrame(l1chk)
l1chk["ratio"] = l1chk.L1 / l1chk.sumL2
res["L1_vs_sumL2_BRI"] = l1chk.round(4).to_dict("records")

# prevalence combination bounds at BRI age level: lower=max_d P_d (complete overlap), upper=min(1,sum P_d)
pb = []
for yr in YEARS:
    d = both[(both.location_name == "BRI (synthetic)") & (both.measure_name == "Prevalence") & (both.metric_name == "Rate")
             & (both.year == yr) & (both.age_name.isin(AGES18))]
    l2 = d[d.level == 2].pivot(index="age_name", columns="cause_id", values="val").loc[AGES18] / 1e5
    l1 = d[d.level == 1].set_index("age_name").val.loc[AGES18]
    lower = l2.max(axis=1) * 1e5
    upper = np.minimum(1, l2.sum(axis=1)) * 1e5
    pb.append(dict(year=yr, main=float((l1.values * W18).sum()), lower_bound=float((lower.values * W18).sum()),
                   upper_bound=float((upper.values * W18).sum())))
pb = pd.DataFrame(pb)
for col in ["main", "lower_bound", "upper_bound"]:
    jp = joinpoint(pb.year.values, pb[col].values)
    a = aapc(jp, 1990, 2023)
    res[f"prev_bounds_{col}"] = dict(v1990=round(pb[col].iloc[0], 1), v2023=round(pb[col].iloc[-1], 1),
                                     change=round((pb[col].iloc[-1] / pb[col].iloc[0] - 1) * 100, 2),
                                     aapc=round(a[0], 2), lo=round(a[1], 2), hi=round(a[2], 2))
pb.to_csv(OUT + "/01_prevalence_combination_bounds.csv", index=False)

# ---------- 4. incidence excluding URI (328) and COVID-19 (1048)
inc = []
for loc in REG:
    d = both[(both.location_name == loc) & (both.measure_name == "Incidence") & (both.age_name == "Age-standardized")]
    for yr in YEARS:
        x = d[d.year == yr]
        tot = x[x.cause_id == 9999].val.iloc[0]
        uri = x[x.cause_id == 328].val.sum()
        cov = x[x.cause_id == 1048].val.sum()
        inc.append(dict(location=loc.replace(" (synthetic)", ""), year=yr, total=tot, uri=uri, covid=cov,
                        excl_uri_covid=tot - uri - cov, excl_covid=tot - cov))
inc = pd.DataFrame(inc)
inc.to_csv(OUT + "/01_ASIR_excl_URI_COVID_series.csv", index=False)
irows = []
for loc, g in inc.groupby("location", sort=False):
    g = g.sort_values("year")
    for col in ["total", "excl_uri_covid", "excl_covid"]:
        jp = joinpoint(g.year.values, g[col].values)
        a = aapc(jp, 1990, 2023)
        irows.append(dict(location=loc, series=col, v1990=g[col].iloc[0], v2023=g[col].iloc[-1],
                          change=(g[col].iloc[-1] / g[col].iloc[0] - 1) * 100, aapc=a[0], lo=a[1], hi=a[2],
                          joinpoints=",".join(str(int(k)) for k in jp["knots"]),
                          share_uri_covid_2023=(g.uri.iloc[-1] + g.covid.iloc[-1]) / g.total.iloc[-1] * 100,
                          share_uri_2023=g.uri.iloc[-1] / g.total.iloc[-1] * 100))
irows = pd.DataFrame(irows)
irows.to_csv(OUT + "/01_ASIR_excl_URI_COVID_trends.csv", index=False)
res["inc_excl"] = irows.round(2).to_dict("records")

json.dump(res, open(OUT + "/01_summary.json", "w"), indent=1, default=float)
print("01_trends: done")
