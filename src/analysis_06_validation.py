#!/usr/bin/env python3
"""8IDP V1 calculations. New: SDG-indicator-aligned trajectories (App 26d-e), external validation (App 20e-i),
COVID-19 provenance (App 23d-e), updated membership evidence (App 18, 28), three-period APCs for ASPR/ASMR/ASDR (App 15-17).
Uses the tables produced by the preceding analysis stages."""
from v1_common import *
from scipy import stats

qcr = []


def qc(check, detail, diff, tol):
    qcr.append(
        dict(
            check=check,
            detail=detail,
            difference=float(diff),
            tolerance=tol,
            **{"pass": bool(abs(diff) <= tol)},
        )
    )


def rel(a, b):
    return float(np.nanmax(np.abs(np.asarray(a, float) / np.asarray(b, float) - 1)))


T = {}  # supplementary tables, key = file stem


def out(k, d):
    T[k] = d
    d.to_csv(TAB_S / f"{k}.csv", index=False, encoding="utf-8-sig")
    print("table", k, d.shape, flush=True)


bri_ids = set(pd.read_csv(CORE / "bri_locations.csv").location_id)
r8 = regional(sex_id=3)
d = country(sex_id=3)
assert len(bri_ids) == 151 and d[d.location_id != 1].location_id.nunique() == 204

# ================================================================ App 26: SDG-aligned indicators
def fit(years, y, H):
    X = np.column_stack([np.ones(len(years)), years])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ b
    n = len(y)
    s2 = e @ e / (n - 2)
    rho = np.corrcoef(e[:-1], e[1:])[0, 1]
    infl = (1 + max(rho, 0)) / (1 - max(rho, 0)) if rho < 0.99 else 100
    P = np.column_stack([np.ones(len(H)), H])
    return (
        P @ b,
        np.sqrt(s2 * infl * (1 + np.einsum("ij,jk,ik->i", P, np.linalg.inv(X.T @ X), P))),
        n - 2,
        rho,
        b,
    )


def project(v, lo, hi, win, H, rng, draws=2000, rho_in=0.9):
    m = (YEARS >= win[0]) & (YEARS <= win[1])
    t = YEARS[m].astype(float)
    ly = np.log(v[m])
    sig = (np.log(hi[m]) - np.log(lo[m])) / 3.92
    mean, sd, df, rho, b = fit(t, ly, H.astype(float))
    k = len(t)
    L = np.linalg.cholesky(rho_in ** np.abs(np.subtract.outer(np.arange(k), np.arange(k))) + 1e-9 * np.eye(k))
    S = np.empty((draws, len(H)))
    for i in range(draws):
        mu, s, f, _, _ = fit(t, ly + (L @ rng.standard_normal(k)) * sig, H.astype(float))
        S[i] = mu + s * rng.standard_t(f, len(H))
    return np.exp(mean), *np.exp(np.percentile(S, [2.5, 97.5], axis=0)), rho, 100 * (np.exp(b[1]) - 1)


def ser(cid, meas, metric, age):
    x = r8[
        (r8.location == "BRI")
        & (r8.cause_id == cid)
        & (r8.measure_id == meas)
        & (r8.metric_id == metric)
        & (r8.age_name == age)
    ].sort_values("year")
    assert len(x) == 34
    return x[["val", "lower", "upper"]].to_numpy()


hivN, hivR, hivP = ser(298, 6, 1, "All ages"), ser(298, 6, 3, "All ages"), ser(298, 5, 1, "All ages")
popB = hivN[:, 0] / hivR[:, 0] * 1e5
tbR, maR = ser(297, 6, 3, "All ages"), ser(345, 6, 3, "All ages")
qc(
    "Population recovered from HIV = TB = malaria",
    "BRI 1990-2023",
    rel(ser(297, 6, 1, "All ages")[:, 0] / tbR[:, 0] * 1e5, popB),
    1e-9,
)
unin = popB - hivP[:, 0]
IND = {
    "HIV: new infections (millions)": (
        "HIV/AIDS",
        hivN / 1e6,
        2010,
        0.90,
        "UNAIDS 2030: 90% fewer new HIV infections than 2010",
        "Same quantity as the target (count)",
    ),
    "HIV: new infections per 1000 uninfected population": (
        "HIV/AIDS",
        hivN / unin[:, None] * 1e3,
        2010,
        0.90,
        "SDG indicator 3.3.1; the 90% reduction is applied as a reference",
        "Same denominator as SDG 3.3.1 (all ages)",
    ),
    "Tuberculosis: incidence per 100 000 population": (
        "Tuberculosis",
        tbR,
        2015,
        0.80,
        "WHO End TB 2030: 80% lower incidence rate than 2015; SDG indicator 3.3.2",
        "Same denominator; GBD cause 297 excludes HIV-associated tuberculosis",
    ),
    "Malaria: incidence per 1000 total population": (
        "Malaria",
        maR / 100,
        2015,
        0.90,
        "WHO GTS 2030: at least 90% lower case incidence than 2015; SDG indicator 3.3.3",
        "Target uses population at risk; GBD provides total population only",
    ),
}
asirT = {"HIV/AIDS": (298, 2010, 0.9), "Tuberculosis": (297, 2015, 0.8), "Malaria": (345, 2015, 0.9)}
H = np.arange(2024, 2031)
MOD = {"1990–2023": (1990, 2023), "2014–2023": (2014, 2023)}
rng = np.random.default_rng(20261214)
rows, srows, brows = [], [], []
for name, (dis, v, by, red, tsrc, match) in {
    **IND,
    **{
        f"{k}: ASIR per 100 000 (Fig. 7)": (
            k,
            ser(c, 6, 3, "Age-standardized"),
            y,
            r,
            "As above, applied to the ASIR",
            "Age-standardised; relative reference only",
        )
        for k, (c, y, r) in asirT.items()
    },
}.items():
    i0 = by - 1990
    base = v[i0, 0]
    ref = base * (1 - red)
    for y, q in zip(YEARS, v):
        srows.append(
            dict(indicator=name, disease=dis, model="Observed", year=y, value=q[0], lower=q[1], upper=q[2])
        )
    for mod, w in MOD.items():
        p, l, h, rho, apc = project(v[:, 0], v[:, 1], v[:, 2], w, H, rng)
        for j, y in enumerate(H):
            srows.append(
                dict(indicator=name, disease=dis, model=mod, year=y, value=p[j], lower=l[j], upper=h[j])
            )
        rows.append(
            dict(
                Disease=dis,
                Indicator=name.split(": ", 1)[1],
                Model=mod,
                **{
                    "Base year": by,
                    "Base value": base,
                    "Value 2023": v[-1, 0],
                    "Change base–2023 (%)": 100 * (v[-1, 0] / base - 1),
                    "APC (%/year)": apc,
                    "Projected 2030": p[-1],
                    "PI low": l[-1],
                    "PI high": h[-1],
                    "Change base–2030 (%)": 100 * (p[-1] / base - 1),
                    "Reference reduction (%)": 100 * red,
                    "Reference value 2030": ref,
                    "Projected / reference": p[-1] / ref,
                    "Annual change needed 2023–2030 (%)": 100 * ((ref / v[-1, 0]) ** (1 / 7) - 1),
                    "Residual lag-1 autocorrelation": rho,
                    "Reference source": tsrc,
                    "Match to official indicator": match,
                },
            )
        )
        tw = (1990, 2015) if w[0] == 1990 else (2006, 2015)
        yb = np.arange(2016, 2024)
        p, l, h, _, _ = project(v[:, 0], v[:, 1], v[:, 2], tw, yb, rng, 1000)
        ob = v[26:, 0]
        brows.append(
            dict(
                Disease=dis,
                Indicator=name.split(": ", 1)[1],
                Model=mod,
                Training=f"{tw[0]}–{tw[1]}",
                **{
                    "MAPE 2016–2023 (%)": np.mean(abs(p / ob - 1)) * 100,
                    "Error 2023 (%)": 100 * (p[-1] / ob[-1] - 1),
                    "PI coverage": f"{int(((ob >= l) & (ob <= h)).sum())}/8",
                },
            )
        )
ind = pd.DataFrame(rows)
_a3 = pd.read_csv(O / "A3_projection_summary.csv")
_z = ind.Indicator.str.startswith("ASIR")
_k = _a3[_a3.disease.isin(asirT)]
assert (ind[_z].Disease.values == _k.disease.values).all() and all(
    a in b for a, b in zip(ind[_z].Model, _k.model)
)
print(
    "ASIR PI, re-simulated vs R1, max relative difference",
    rel(ind.loc[_z, ["PI low", "PI high"]], _k[["full_pi_lo", "full_pi_hi"]]),
)
ind.loc[_z, ["PI low", "PI high"]] = _k[["full_pi_lo", "full_pi_hi"]].values
brows = [q for q in brows if not q["Indicator"].startswith("ASIR")]
srows = [q for q in srows if "ASIR" not in q["indicator"]]
out("SuppTable26d_SDG_aligned_indicators", ind)
out("SuppTable26e_SDG_aligned_backtest", pd.DataFrame(brows))
out("SuppTable26f_SDG_aligned_series", pd.DataFrame(srows))
a3 = pd.read_csv(O / "A3_projection_summary.csv")
x = a3[a3.disease.isin(asirT)]
z = ind[ind.Indicator.str.startswith("ASIR")]
qc("ASIR projections reproduce R1 (point 2030)", "6 model fits", rel(z["Projected 2030"], x.proj_2030), 1e-9)
out(
    "SuppTable26a_Projection_ASIR",
    a3.rename(
        columns={
            "target_2030": "reference_level_2030",
            "target_reduction": "reference_reduction",
            "target_base_year": "reference_base_year",
        }
    ),
)

# ================================================================ App 20e-i: external validation
L2id = list(L2)
g = d[d.metric_id.eq(1) & d.age_name.eq("All ages") & d.level.isin([2, 3])]
idx = ["measure_id", "cause_id", "year"]
S = g[g.location_id != 1].assign(s=lambda q: (q.upper - q.lower) / 3.92)
S = (
    S.assign(s2=S.s**2)
    .groupby(idx)
    .agg(sum204=("val", "sum"), ss2=("s2", "sum"), ss=("s", "sum"), n=("val", "size"))
    .reset_index()
)
m = S.merge(g[g.location_id == 1][idx + ["cause_name", "level", "val", "lower", "upper"]], on=idx)
m = m[m.val > 0]
m["rel_error"] = m.sum204 / m.val - 1
m["soff"] = (m.upper - m.lower) / 3.92
m["ratio_independent"], m["ratio_perfect"] = np.sqrt(m.ss2) / m.soff, m.ss / m.soff
m["implied_rho"] = ((m.soff**2 - m.ss2) / (m.ss**2 - m.ss2)).clip(0, 1)
lab = {v: k for k, v in MID.items()}
m["metric"] = m.measure_id.map(lab)
out(
    "SuppTable20e_Countries_to_Global_counts",
    m.groupby(["level", "metric"])
    .agg(
        comparisons=("val", "size"),
        median_abs_error_pct=("rel_error", lambda q: 100 * q.abs().median()),
        p95_abs_error_pct=("rel_error", lambda q: 100 * q.abs().quantile(0.95)),
        max_abs_error_pct=("rel_error", lambda q: 100 * q.abs().max()),
    )
    .reset_index(),
)
u = (
    m[m.level == 2]
    .groupby(["metric", "cause_id"])
    .agg(
        years=("year", "size"),
        ratio_independent=("ratio_independent", "median"),
        ratio_perfect=("ratio_perfect", "median"),
        implied_rho=("implied_rho", "median"),
    )
    .reset_index()
)
u.insert(1, "cause", u.cause_id.map(L2))
out("SuppTable20f_Cross_country_UI_calibration", u.drop(columns="cause_id"))
# BRI count UIs, 2023, with the calibrated between-country correlation (causes independent, App 20c)
rr = []
cal = {}


def spread(k, sel):
    q = g[sel & (g.year == 2023) & (g.measure_id == MID[k]) & g.cause_id.isin(L2id)].assign(
        s=lambda q: (q.upper - q.lower) / 3.92
    )
    V = np.zeros(3)
    for c, w in q.groupby("cause_id"):
        a, b = (w.s**2).sum(), w.s.sum() ** 2
        r_ = u[(u.metric == k) & (u.cause_id == c)].implied_rho.item()
        V += [a, a + r_ * (b - a), b]
    return np.sqrt(V) / q.val.sum()


pub = r8[
    (r8.location == "BRI")
    & (r8.level == 1)
    & (r8.metric_id == 1)
    & (r8.age_name == "All ages")
    & (r8.year == 2023)
].set_index("measure_id")
for k in ["ASIR", "ASMR", "ASDR"]:
    q = g[
        g.location_id.isin(bri_ids) & (g.year == 2023) & (g.measure_id == MID[k]) & g.cause_id.isin(L2id)
    ].assign(s=lambda q: (q.upper - q.lower) / 3.92)
    mu = q.val.sum()
    vi = vc = vp = 0
    for c, w in q.groupby("cause_id"):
        r = u[(u.metric == k) & (u.cause_id == c)].implied_rho.item()
        a, b = (w.s**2).sum(), w.s.sum() ** 2
        vi += a
        vc += a + r * (b - a)
        vp += b
    P = pub.loc[MID[k]]
    qc("BRI composite count = sum of 151 countries", k, mu / P.val - 1, 1e-6)
    rr.append(
        dict(
            metric=k,
            count_2023=mu,
            R1_low=P.lower,
            R1_high=P.upper,
            **{
                f"{n}_{e}": mu + sg * 1.96 * np.sqrt(v)
                for n, v in [("independent", vi), ("calibrated", vc), ("perfect_within_cause", vp)]
                for e, sg in [("low", -1), ("high", 1)]
            },
            halfwidth_R1_pct=50 * (P.upper - P.lower) / mu,
            halfwidth_calibrated_pct=196 * np.sqrt(vc) / mu,
        )
    )
out("SuppTable20g_BRI_count_UI_calibrated", pd.DataFrame(rr))
# does the BRI / non-BRI contrast survive the wider intervals? (relative count SDs applied to the ASRs; groups independent)
sx = pd.read_csv(O / "A1_BRI_vs_nonBRI_global18_series.csv")
sx = sx[sx.year == 2023].set_index("metric")
cr = []
for k in ["ASIR", "ASMR", "ASDR"]:
    b, o = spread(k, g.location_id.isin(bri_ids)), spread(k, ~g.location_id.isin(bri_ids | {1}))
    R = sx.loc[k, "bri"] / sx.loc[k, "nonbri"]
    for i, nme in enumerate(
        ["Independent countries", "Calibrated to published Global UIs", "Perfect correlation within cause"]
    ):
        z = 1.96 * np.hypot(b[i], o[i])
        cr.append(
            dict(
                metric=k,
                scenario=nme,
                BRI_ASR=sx.loc[k, "bri"],
                nonBRI_ASR=sx.loc[k, "nonbri"],
                BRI_halfwidth_pct=196 * b[i],
                nonBRI_halfwidth_pct=196 * o[i],
                ratio=R,
                ratio_low=R * np.exp(-z),
                ratio_high=R * np.exp(z),
            )
        )
cr = pd.DataFrame(cr)
out("SuppTable20k_BRI_nonBRI_ratio_UI_scenarios", cr)
print(cr.round(3).to_string())
# full pipeline: BRI (151) + non-BRI (53) age-specific counts and populations -> Global L2 ASR vs official ASR
raw = pd.concat(
    [
        pd.read_csv(
            f, usecols=["measure_id", "location_id", "age_id", "cause_id", "metric_id", "year", "val"]
        )
        for f in sorted((GBD / "nonbri").rglob("*.csv"))
    ]
)
A_ID = [1, *range(6, 21), 30, 160]
age = dict(zip(A_ID, AGES18))
N = (
    raw[raw.metric_id == 1]
    .groupby(["measure_id", "cause_id", "year", "age_id"])
    .val.sum()
    .unstack("age_id")[A_ID]
)
pr = raw.pivot_table(
    index=["location_id", "year", "age_id", "measure_id", "cause_id"], columns="metric_id", values="val"
)
pr = pr[pr[3] > 0]
pN = (
    (pr[1] / pr[3] * 1e5)
    .groupby(["location_id", "year", "age_id"])
    .median()
    .groupby(["year", "age_id"])
    .sum()
    .unstack("age_id")[A_ID]
)
bA = r8[(r8.location == "BRI") & r8.age_name.isin(AGES18) & r8.level.eq(2)]
BN = bA[bA.metric_id == 1].pivot_table(
    index=["measure_id", "cause_id", "year"], columns="age_name", values="val"
)[AGES18]
BR = bA[bA.metric_id == 3].pivot_table(
    index=["measure_id", "cause_id", "year"], columns="age_name", values="val"
)[AGES18]
pB = (BN / BR * 1e5).xs((6, 956))
off = (
    r8[(r8.location == "Global") & r8.level.eq(2) & (r8.age_name == "Age-standardized")]
    .set_index(["measure_id", "cause_id", "year"])
    .val
)
fr = []
for (me, c, y), b in BN.iterrows():
    v = float(
        ((b.values + N.loc[(me, c, y)].values) / (pB.loc[y].values + pN.loc[y].values) * 1e5 * W18).sum()
    )
    fr.append((lab[me], L2[c], y, v, off[(me, c, y)]))
fr = pd.DataFrame(fr, columns=["metric", "cause", "year", "reconstructed_ASR", "official_ASR"])
fr["difference_pct"] = 100 * (fr.reconstructed_ASR / fr.official_ASR - 1)
fr.to_csv(QC / "full_pipeline_global_L2_680.csv", index=False)
out(
    "SuppTable20h_Full_pipeline_Global_ASR",
    fr.groupby(["metric", "cause"])
    .difference_pct.agg(
        comparisons="size", mean_difference_pct="mean", min_difference_pct="min", max_difference_pct="max"
    )
    .reset_index(),
)
# African Union (GBD standard regional set), NTD and malaria: age-specific country estimates -> official regional values
mp = pd.read_csv(GBD / "locations.csv")
nm = dict(zip(mp.location_name, mp.location_id))
AU = {
    "Northern Africa": (254, "Algeria|Egypt|Libya|Mauritania|Morocco|Tunisia"),
    "Central Africa": (
        94365,
        "Burundi|Cameroon|Central African Republic|Chad|Congo|Democratic Republic of the Congo|Equatorial Guinea|Gabon|Sao Tome and Principe",
    ),
    "Southern Africa": (
        261,
        "Angola|Botswana|Eswatini|Lesotho|Malawi|Mozambique|Namibia|South Africa|Zambia|Zimbabwe",
    ),
    "Eastern Africa": (
        248,
        "Comoros|Djibouti|Eritrea|Ethiopia|Kenya|Madagascar|Mauritius|Rwanda|Seychelles|Somalia|South Sudan|Sudan|United Republic of Tanzania|Uganda",
    ),
    "Western Africa": (
        263,
        "Benin|Burkina Faso|Cabo Verde|Côte d'Ivoire|Gambia|Ghana|Guinea|Guinea-Bissau|Liberia|Mali|Niger|Nigeria|Senegal|Sierra Leone|Togo",
    ),
}
AU["African Union"] = (44587, "|".join(v[1] for v in AU.values()))
nd = GBD / "validation"
if (nd / "countries.csv").exists():
    n = pd.read_csv(nd / "countries.csv").rename(
        columns={k + "_id": k for k in ["measure", "location", "age", "sex", "metric"]}
    )
else:
    n = pd.read_parquet(nd / "344_Neglected_tropical_diseases_and_malaria.parquet")
if "cause_id" in n and not n.cause_id.eq(344).all():
    raise ValueError("The regional validation requires only cause 344")
n = n[(n.sex == 3) & n.metric.isin([1, 3])]
k6 = ["measure", "location", "age", "metric", "year"]
nd0 = len(n)
qc(
    "Repeated NTD rows are identical",
    f"{int(n.duplicated(k6).sum())} repeats",
    (n.groupby(k6).val.max() - n.groupby(k6).val.min()).max(),
    0,
)
n = n.drop_duplicates(k6)
of = pd.read_csv(nd / "African Union.csv")
if "cause_id" in of and not of.cause_id.eq(344).all():
    raise ValueError("The regional reference file must contain only cause 344")
of = (
    of[(of.sex_id == 3)]
    .set_index(["measure_id", "location_id", "age_id", "metric_id", "year"])[["val", "lower", "upper"]]
    .sort_index()
)
ag5 = [1, *range(6, 21), 30, 31, 32, 235]
cnt = n[n.metric == 1].pivot_table(index=["measure", "location", "year"], columns="age", values="val")
rt = n[n.metric == 3].pivot_table(index=["measure", "location", "year"], columns="age", values="val")
pc = (cnt[ag5] / rt[ag5].where(rt[ag5] > 0) * 1e5).groupby(["location", "year"]).median()
nall = (
    n[(n.metric == 1) & (n.age == 22)]
    .assign(s=lambda q: (q.upper - q.lower) / 3.92)
    .set_index(["measure", "location", "year"])
    .sort_index()
)


def c18(x):
    return np.column_stack([x[ag5[:17]].values, x[[31, 32, 235]].sum(axis=1).values])


ar = []
for rg, (lid, mem) in AU.items():
    ids = [nm[q] for q in mem.split("|")]
    assert len(set(ids)) == len(ids)
    pp = c18(pc.loc[pc.index.get_level_values(0).isin(ids)].groupby("year").sum())
    for k, me in MID.items():
        x = c18(cnt.loc[me].loc[lambda q: q.index.get_level_values(0).isin(ids)].groupby("year").sum())
        asr = (x / pp * 1e5 * W18).sum(1)
        w = nall.loc[me].loc[lambda q: q.index.get_level_values(0).isin(ids)]
        s2 = (w.s**2).groupby("year").sum().values
        s1 = w.s.groupby("year").sum().values
        for i, y in enumerate(YEARS):
            a, c = of.loc[(me, lid, 27, 3, y)], of.loc[(me, lid, 22, 1, y)]
            so = (c.upper - c.lower) / 3.92
            ar.append(
                (
                    rg,
                    len(ids),
                    k,
                    y,
                    x[i].sum(),
                    c.val,
                    100 * (x[i].sum() / c.val - 1),
                    asr[i],
                    a.val,
                    100 * (asr[i] / a.val - 1),
                    np.sqrt(s2[i]) / so,
                    s1[i] / so,
                )
            )
ar = pd.DataFrame(
    ar,
    columns="region countries metric year count_reconstructed count_official count_difference_pct ASR_reconstructed ASR_official ASR_difference_pct UI_width_ratio_independent UI_width_ratio_perfect".split(),
)
out("SuppTable20i_African_Union_NTD_malaria", ar)
out(
    "SuppTable20j_African_Union_summary",
    ar.groupby(["region", "metric"])
    .agg(
        years=("year", "size"),
        max_abs_count_difference_pct=("count_difference_pct", lambda q: q.abs().max()),
        mean_abs_ASR_difference_pct=("ASR_difference_pct", lambda q: q.abs().mean()),
        max_abs_ASR_difference_pct=("ASR_difference_pct", lambda q: q.abs().max()),
        median_UI_ratio_independent=("UI_width_ratio_independent", "median"),
        median_UI_ratio_perfect=("UI_width_ratio_perfect", "median"),
    )
    .reset_index(),
)

# ================================================================ App 23d-e: COVID-19 values before 2020
c19 = d[(d.cause_id == 1048) & d.metric_id.eq(1) & d.age_name.eq("All ages") & d.year.between(2015, 2020)]
P = (
    c19.assign(grp=np.where(c19.location_id == 1, "Global (published)", "Sum of 204 countries"))
    .groupby(["grp", "measure_name", "year"])
    .val.sum()
    .unstack("year")
    .reset_index()
)
nz = (
    c19[(c19.location_id != 1) & (c19.val > 0)]
    .groupby(["measure_name", "year"])
    .size()
    .unstack("year")
    .reindex(columns=range(2015, 2021), fill_value=0)
    .fillna(0)
    .reset_index()
)
nz.insert(0, "grp", "Countries with a non-zero value")
# independent confirmation: separately downloaded Level 2 totals (non-BRI 53) minus the other Level 3 causes
ids53 = set(raw.location_id)
L3r = d[
    d.location_id.isin(ids53)
    & d.metric_id.eq(1)
    & d.age_name.eq("All ages")
    & d.cause_id.isin([297, 322, 328, 329, 1048])
    & d.year.between(2015, 2020)
    & d.measure_id.eq(6)
]
tot = raw[(raw.cause_id == 956) & (raw.measure_id == 6) & (raw.metric_id == 1)].groupby("year").val.sum()
L3s = L3r.assign(c=L3r.cause_id.eq(1048)).groupby(["year", "c"]).val.sum().unstack()
res = tot.loc[2015:2020] - L3s[False]
conf = pd.DataFrame(
    [
        [
            "Non-BRI 53: separately downloaded Level 2 total minus other Level 3 causes",
            "Incidence",
            *res.values,
        ],
        ["Non-BRI 53: COVID-19 in the country file", "Incidence", *L3s[True].values],
    ],
    columns=["grp", "measure_name", *range(2015, 2021)],
)
out("SuppTable23d_COVID19_before_2020", pd.concat([P, nz, conf]).rename(columns={"grp": "series"}))
asr = d[d.age_name.eq("Age-standardized") & d.measure_id.eq(6) & d.location_id.isin(bri_ids)]
pv = asr.pivot_table(index=["location_id", "year"], columns="cause_id", values="val")
bb = r8[(r8.location == "BRI") & (r8.age_name == "Age-standardized") & (r8.measure_id == 6)].pivot_table(
    index="year", columns="cause_id", values="val"
)


def zero(x):
    x = x.copy()
    yy = x.index.get_level_values("year")
    c = x[1048].where(yy < 2020, 0.0)
    x[956] -= c
    x[9999] -= c
    x[1048] = x[1048].where(yy >= 2020, 0.0)
    return x


er = []
for tag, b, p in [("As published", bb, pv), ("2016–2019 COVID-19 set to zero", zero(bb), zero(pv))]:
    for nme, f in {
        "Resp+TB": lambda q: q[956],
        "Resp+TB excl. COVID-19": lambda q: q[956] - q[1048].fillna(0),
        "Composite": lambda q: q[9999],
        "Composite excl. URI and COVID-19": lambda q: q[9999] - q[328] - q[1048].fillna(0),
    }.items():
        j = joinpoint(YEARS, f(b).values)
        a = aapc(j, 1990, 2023)
        Y = f(p).unstack("year")
        r = {}
        for s, e in [(1990, 2013), (2013, 2023), (2013, 2019)]:
            t = np.arange(s, e + 1) - (s + e) / 2
            r[s, e] = np.log(Y.loc[:, s:e].values) @ t
        er.append(
            dict(
                scenario=tag,
                series=nme,
                joinpoints=",".join(str(int(k)) for k in j["knots"]),
                AAPC_1990_2023=a[0],
                AAPC_low=a[1],
                AAPC_high=a[2],
                **{
                    "decline then increase, 2013–2023 (n)": int(
                        ((r[1990, 2013] < 0) & (r[2013, 2023] > 0)).sum()
                    ),
                    "decline then increase, 2013–2019 (n)": int(
                        ((r[1990, 2013] < 0) & (r[2013, 2019] > 0)).sum()
                    ),
                },
            )
        )
er = pd.DataFrame(er)
out("SuppTable23e_COVID19_zero_sensitivity", er)
ct = pd.read_csv(O / "A2_reversal_crosstab.csv")
ct = ct[ct.criterion == "point estimate"].set_index(["series", "p2"]).reversed_dec_to_inc
qc("Reversal counts reproduce R1", "Resp+TB 2013-2023", er.iloc[0, 6] - ct["Resp+TB", "2013-2023"], 0)
qc("Reversal counts reproduce R1", "Resp+TB 2013-2019", er.iloc[0, 7] - ct["Resp+TB", "2013-2019"], 0)
qc(
    "Reversal counts reproduce R1",
    "excl. COVID-19",
    er.iloc[1, 6] - ct["Resp+TB excl. COVID-19", "2013-2023"],
    0,
)

# ================================================================ App 18 and 28: membership evidence and set sensitivity
c18t = pd.read_csv(O / "A2_country_list_with_GFDC_status.csv")
M = "https://www.mfa.gov.cn/"
EV = {  # location: (status, evidence, source, level)
    "Taiwan": (
        "Not a separate signatory",
        "Estimated separately by GBD; counted as part of China",
        "",
        "Analytical convention",
    ),
    "Brazil": (
        "No BRI cooperation document",
        "November 2024 cooperation plan on synergies with the BRI; Brazil did not formally join",
        M
        + "eng/zy/jj/xjpcxapecg20/202411/t20241121_11530421.html; https://en.mercopress.com/2024/11/26/lula-avoids-the-dragon-s-belt-and-road-initiative-and-agrees-with-china-s-xi-on-a-neutral-shared-future",
        "Official + press",
    ),
    "Palestine": (
        "Signed, December 2022",
        "MoU on BRI cooperation, December 2022",
        "https://www.china-briefing.com/news/china-palestine-relations-trade-investment-diplomacy/; https://news.cgtn.com/news/2023-06-14/Chinese-Palestinian-presidents-hold-talks-1kD9hpaaTlu/share_amp.html",
        "Press; primary text not located",
    ),
    "Burkina Faso": (
        "Signed, 17 November 2021",
        "MoU listed on the Chinese Ministry of Foreign Affairs country page",
        M + "eng/gjhdq_665435/2913_665441/bf/",
        "Official",
    ),
    "Sao Tome and Principe": (
        "Signed, 9 December 2021",
        "MoU listed on the Chinese Ministry of Foreign Affairs country page",
        M + "eng/gjhdq_665435/2913_665441/3069_664164/",
        "Official",
    ),
    "Nauru": (
        "Signed, March 2024",
        "BRI document signed during the state visit of 24–29 March 2024",
        "https://www.chinadaily.com.cn/a/202403/25/WS6601935da31082fc043be92e.html; https://eng.yidaiyilu.gov.cn/p/064GTDDA.html",
        "Press + official portal",
    ),
    "Congo": (
        "Signed, September 2018",
        "MoU on BRI cooperation listed by the Chinese Ministry of Foreign Affairs",
        M + "web/gjhdq_676201/gj_676203/fz_677316/1206_677656/sbgx_677660/",
        "Official",
    ),
    "Russian Federation": (
        "Joint statement, 8 May 2015",
        "Joint statement linking the Silk Road Economic Belt and the Eurasian Economic Union; not an MoU",
        M + "web/gjhdq_676201/gj_676203/oz_678770/1206_679110/1207_679122/201505/t20150509_9337149.shtml",
        "Official",
    ),
    "Austria": (
        "Disputed",
        "April 2018 ministry-level document; sources disagree on whether it was a BRI MoU",
        "https://industriemagazin.at/artikel/neue-seidenstrasse-oesterreich-hat-schon-2018-ein-memorandum-fixiert/; https://en.wikipedia.org/wiki/Austria%E2%80%93China_relations",
        "Secondary, conflicting",
    ),
    "Republic of Korea": (
        "Tracker year 2018; official document not located",
        "November 2018 consultation on linking the New Southern and Northern Policies with the BRI",
        "https://www.mofa.go.kr/eng/brd/m_5676/view.do?seq=320207",
        "Official for the consultation only",
    ),
    "Niger": (
        "Signed, 28 May 2019",
        "MoU listed on the Chinese Ministry of Foreign Affairs country page",
        M + "eng/gjhdq_665435/2913_665441/3054_664134/",
        "Official",
    ),
}
e = pd.DataFrame(
    [(k, *v) for k, v in EV.items()],
    columns=[
        "location_name",
        "additional_evidence_status",
        "additional_evidence",
        "additional_source",
        "evidence_level",
    ],
)
assert set(e.location_name) <= set(c18t.location_name)
c18t = c18t.rename(
    columns={"country": "tracker_name", "mou_year": "tracker_year", "note": "tracker_note"}
).merge(e, how="left")
c18t["additional_access_date"] = np.where(c18t.additional_source.fillna("") != "", "14 Dec 2026", "")
# official country pages of the Chinese Ministry of Foreign Affairs (all 188 pages read on 14 Dec 2026; qc/mfa_bri_documents.csv is the curated extract)
mfa = pd.read_csv(CORE / "mfa_bri_documents.csv")
allm = c18t[["location_id", "location_name", "tracker_year"]]
assert set(mfa[mfa.in_set].location_name) <= set(allm.location_name) and not set(
    mfa[~mfa.in_set].location_name
) & set(allm.location_name)
mfa = mfa.merge(allm, how="left")
mfa["year_difference"] = mfa.official_year - mfa.tracker_year
c18t["mfa_page_lists_BRI_document"] = np.where(
    c18t.location_name.isin(mfa.location_name), "Yes", "No document listed"
)
out("SuppTable18_Location_list", c18t)
out(
    "SuppTable18b_MFA_BRI_documents",
    mfa[
        [
            "location_id",
            "location_name",
            "in_set",
            "document",
            "official_date",
            "official_year",
            "tracker_year",
            "year_difference",
            "source",
            "access_date",
        ]
    ],
)
al = d[d.age_name.eq("All ages") & d.level.eq(1) & d.measure_id.eq(1)].pivot_table(
    index=["location_id", "year"], columns="metric_id", values="val"
)
pop = al[1] / al[3] * 1e5
CA = d[d.age_name.eq("Age-standardized") & d.level.eq(1)].set_index(["measure_id", "year", "location_id"]).val
BA = (
    r8[(r8.location == "BRI") & r8.level.eq(1) & (r8.age_name == "Age-standardized")]
    .set_index(["measure_id", "year"])
    .val
)
tr = set(c18t[c18t.tracker_name.notna()].location_id)
old = set(c18t[c18t.tracker_year < 2019].location_id)
ida = dict(zip(c18t.location_name, c18t.location_id))
add = {nm[q] for q in ["Colombia", "Philippines", "Estonia", "Latvia", "Lithuania"]}
BF = ida["Brazil"]
SETS = {
    "Main (151 GBD locations)": bri_ids,
    "S1: locations with a tracker match": tr,
    "S2: tracker year before 2019": old,
    "S3: S1 plus five omitted tracker entries": tr | add,
    "S4: main set without Brazil": bri_ids - {BF},
    "S5: S4 without Austria and Republic of Korea (document unverified)": bri_ids
    - {BF, ida["Austria"], ida["Republic of Korea"]},
    "S6: S4 plus five omitted tracker entries": (bri_ids - {BF}) | add,
}


def wmean(v, w):
    return float((v * w).sum() / w.sum())


sr = []
for nme, st in SETS.items():
    for k, me in MID.items():
        z = {}
        for y in (1990, 2023):
            w = pop.xs(y, level="year")
            v = CA.loc[(me, y)]
            z[y] = (
                BA[(me, y)]
                * wmean(v.loc[sorted(st)], w.loc[sorted(st)])
                / wmean(v.loc[sorted(bri_ids)], w.loc[sorted(bri_ids)])
            )
        sr.append(
            dict(
                set=nme,
                n=len(st),
                metric=k,
                ASR_1990=z[1990],
                ASR_2023=z[2023],
                change_pct=100 * (z[2023] / z[1990] - 1),
            )
        )
sr = pd.DataFrame(sr)
out("SuppTable28a_Country_set_sensitivity", sr)
r1s = pd.read_csv(O / "A2_country_set_sensitivity.csv")
qc(
    "Set sensitivity reproduces R1 (main, S1-S3)",
    "16 rows",
    rel(sr.change_pct[:16].values, r1s.change.values),
    1e-6,
)
# how good is the ratio approximation? exact age-specific aggregation is possible for NTD and malaria
vr = []
Cn = (
    d[d.age_name.eq("Age-standardized") & d.cause_id.eq(344)]
    .set_index(["measure_id", "year", "location_id"])
    .val.sort_index()
)
for nme, st in SETS.items():
    for k, me in MID.items():
        q = {}
        for y in (1990, 2023):

            def ex(s):
                s = sorted(s)
                return float(
                    (
                        c18(cnt.loc[me].xs(y, level="year").loc[s]).sum(0)
                        / c18(pc.xs(y, level="year").loc[s]).sum(0)
                        * 1e5
                        * W18
                    ).sum()
                )

            w = pop.xs(y, level="year")
            v = Cn.loc[(me, y)]
            q[y] = (
                ex(st),
                ex(bri_ids)
                * wmean(v.loc[sorted(st)], w.loc[sorted(st)])
                / wmean(v.loc[sorted(bri_ids)], w.loc[sorted(bri_ids)]),
            )
        E, A = [100 * (q[2023][i] / q[1990][i] - 1) for i in (0, 1)]
        vr.append(
            dict(
                set=nme,
                metric=k,
                exact_ASR_2023=q[2023][0],
                approximate_ASR_2023=q[2023][1],
                ASR_error_pct=100 * (q[2023][1] / q[2023][0] - 1),
                exact_change_pct=E,
                approximate_change_pct=A,
                change_difference_pp=A - E,
            )
        )
out("SuppTable28b_Approximation_check_NTD_malaria", pd.DataFrame(vr))

# ================================================================ App 15-17: three-period APCs
PER = {"1990–2013": (1990, 2013), "2013–2019": (2013, 2019), "2019–2023": (2019, 2023)}
reg = dict(zip(c18t.location_id, c18t.region))
hp = []
al2 = pd.concat(
    [
        d[d.age_name.eq("Age-standardized") & d.cause_id.isin(L2id) & d.location_id.isin(bri_ids)].assign(
            location=lambda q: q.location_name, region=lambda q: q.location_id.map(reg)
        ),
        r8[r8.age_name.eq("Age-standardized") & r8.cause_id.isin(L2id) & (r8.location != "Global")].assign(
            region="Aggregate"
        ),
    ]
)
for (mid, loc, rgn, c), x in al2.groupby(["measure_id", "location", "region", "cause_id"]):
    x = x.sort_values("year")
    for p, (s, t) in PER.items():
        q = x[x.year.between(s, t)]
        v = apc_loglin(q.year, q.val)[:3] if (q.val > 0).all() else (np.nan,) * 3
        hp.append((lab[mid], loc, rgn, L2[c], p, *v))
hp = pd.DataFrame(hp, columns="metric location region cause period APC low high".split())
hp.to_csv(QC / "APC_3periods_all_metrics.csv", index=False)
for i, k in zip((15, 16, 17), ("ASPR", "ASMR", "ASDR")):
    out(f"SuppTable{i}_APC_3periods_{k}", hp[hp.metric == k].drop(columns="metric"))
o5 = (
    pd.read_csv(O / "A5_heatmap_data_3periods.csv")
    .rename(columns={"series": "cause"})
    .merge(hp[hp.metric == "ASIR"], on=["location", "cause", "period"])
)
qc("ASIR three-period APCs reproduce R1", f"{len(o5)} cells", (o5.apc - o5.APC).abs().max(), 1e-8)
qc("ASIR APC cells matched", "158 x 5 x 3", len(o5) - 2370, 0)

# ================================================================ unchanged appendices: copy from R1 after re-deriving the key values
jp = pd.read_csv(O / "A1_joinpoint_AAPC_L1L2_8regions.csv", keep_default_na=False)
mx = 0
for k, me in MID.items():
    for l in ["BRI", *REG]:
        v = (
            r8[
                (r8.location == l)
                & (r8.cause_id == 9999)
                & (r8.measure_id == me)
                & (r8.age_name == "Age-standardized")
            ]
            .sort_values("year")
            .val.values
        )
        a = aapc(joinpoint(YEARS, v), 1990, 2023)[0]
        mx = max(
            mx,
            abs(
                a
                - float(
                    jp[
                        (jp.location == l) & (jp.metric == k) & (jp.cause == "Communicable diseases")
                    ].aapc.iloc[0]
                )
            ),
        )
qc("Composite AAPCs reproduce R1", "7 locations x 4 metrics", mx, 1e-8)
q5 = pd.read_csv(O / "A2_SDI_quintile_medians.csv").set_index("sdi_quintile")
s4 = pd.read_csv(O / "A2_SDI_country_table.csv")
qc(
    "SDI quintile medians reproduce R1",
    "20 medians",
    rel(
        s4.groupby("sdi_quintile")[["ASIR", "ASPR", "ASMR", "ASDR"]].median().loc[q5.index],
        q5[["ASIR", "ASPR", "ASMR", "ASDR"]],
    ),
    1e-9,
)
COPY = {
    "1_Location_rates": "App1_BRI151_rates",
    "19_Cause_list": "Cause_hierarchy_L1L2L3_corrected",
    "20a_L3_to_L2_additivity": "A1_validation_L3_to_L2_additivity",
    "20b_ASR_18_groups_Global": "A1_validation_global_L2_official_vs_18group",
    "20c_UI_causes_Global": "A4_UI_validation_global_L3toL2",
    "20d_UI_bounds_BRI_2023": "A4_UI_bounds_BRI_counts_2023",
    "21a_Joinpoint_regions": "A1_joinpoint_AAPC_L1L2_8regions",
    "21b_Joinpoint_BRI_L2": "A2_BRI_joinpoints_ASIR_L2",
    "22a_BRI_nonBRI_trends": "A1_BRI_vs_nonBRI_trends",
    "22b_BRI_nonBRI_series": "A1_BRI_vs_nonBRI_global18_series",
    "22c_UI_sensitivity": "validation53/UI_sensitivity",
    "22d_All_age_validation": "validation53/all_age_validation",
    "22e_Age_holdout": "validation53/age_holdout",
    "22f_Age_scenario": "validation53/age_scenario",
    "22g_Change_UI": "validation53/change_UI",
    "22h_Prevalence_counts": "validation53/prevalence_counts",
    "23a_ASIR_excl_URI_COVID_trends": "A1_ASIR_excl_URI_COVID_trends",
    "23b_ASIR_excl_URI_COVID_series": "A1_ASIR_excl_URI_COVID_series",
    "23c_Country_ASIR_excl_2023": "A2_country_ASIR_excl_URI_COVID_2023",
    "24a_Period_APC_country": "A2_country_period_APC_ASIR",
    "24b_Reversal_crosstab": "A2_reversal_crosstab",
    "24c_Country_joinpoints": "A2_country_joinpoints_RespTB_ASIR",
    "24d_APC_3periods_ASIR": "A5_heatmap_data_3periods",
    "25a_SDI_quintiles": "A2_SDI_quintile_medians",
    "25b_SDI_locations": "A2_SDI_country_table",
    "26b_Backtest_ASIR": "A3_projection_backtest",
    "26c_Projection_series_ASIR": "A3_projection_series",
    "29_Prevalence_bounds": "A1_prevalence_combination_bounds",
    "30_Rankings_L2_L3": "A4_rankings_L2_L3_separate",
}


def tidy(x):  # drop columns that only document the superseded analysis; readable names
    x = x.drop(columns=[c for c in x.columns if c.startswith("old_") or c == "sign_agree_old"])
    return x.rename(
        columns={
            "sign_agree_new": "AAPC_sign_matches_change",
            "9999": "ASIR_composite",
            "knots": "joinpoints",
            "p1": "period_1",
            "p2": "period_2",
        }
        if "reversed_pct" not in x.columns
        else {}
    )


for k, f in COPY.items():
    out(f"SuppTable{k}", tidy(pd.read_csv(O / f"{f}.csv", keep_default_na=False)))
w = s4.groupby("sdi_quintile")[["ASIR", "ASMR", "ASDR", "mort_per_inc", "daly_per_inc"]].median()
w3 = s4.groupby("sdi_tertile")[w.columns.tolist()].median()
out(
    "SuppTable25c_SDI_ratios",
    pd.DataFrame(
        [
            (gname, c, (t.loc["Low"] / t.loc["High"])[c])
            for gname, t in [("quintile", w), ("tertile", w3)]
            for c in w.columns
        ],
        columns=["grouping", "measure", "low_to_high_ratio"],
    ),
)
m7 = (
    a3[a3.disease.isin(["Measles", "Acute hepatitis"])]
    .dropna(axis=1, how="all")
    .drop(columns=["prob_meet_target"], errors="ignore")
)
out("SuppTable27_Measles_acute_hepatitis", m7)
out("SuppTable31_GATHER", pd.read_csv(CORE / "gather.csv"))
# interval logic
for k in ("SuppTable26d_SDG_aligned_indicators",):
    qc(
        "PI contains point",
        k,
        (~((T[k]["PI low"] <= T[k]["Projected 2030"]) & (T[k]["Projected 2030"] <= T[k]["PI high"]))).sum(),
        0,
    )
# An exact match (1e-6) was expected first and failed: the published Global is not the exact sum of the 204 published locations (max 0.145%).
qc(
    "Countries sum to published Global (L2), within 0.2%",
    "max relative error",
    m[m.level == 2].rel_error.abs().max(),
    2e-3,
)
qc("African Union counts", "max % difference", ar.count_difference_pct.abs().max(), 1e-6)
Q = pd.DataFrame(qcr)
Q.to_csv(QC / "qc_analysis.csv", index=False, encoding="utf-8-sig")
print(Q.to_string())
pd.set_option("display.width", 250, "display.max_columns", 40)
if not Q["pass"].all():
    raise ValueError(Q.loc[~Q["pass"]].to_string())
