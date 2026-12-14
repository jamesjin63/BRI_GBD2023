"""Merge direct comparator estimates and simulation intervals into trend and Table 1 outputs."""
from nonbri53 import *
from common import segment_slopes
import json


def read(x):
    return pd.read_csv(dest / (x + ".csv"))


s = read("direct_vs_prior").filter(regex="^(?!.*prior|global_official|ratio_bri_globalofficial)")
u = read("NonBRI_annual_UI")
s = s.merge(
    u.drop(columns=["population", "count", "ASR"]).rename(
        columns=lambda x: "nonbri_" + x if x not in ["metric", "year"] else x
    ),
    on=["metric", "year"],
    validate="1:1",
)
p = read("prevalence_counts").set_index(["location_id", "year"])
c = read("change_UI").set_index("metric")
a1 = "A1_joinpoint_AAPC_L1L2_8regions.csv"
j = pd.read_csv(out / a1, keep_default_na=False)
a4 = "A4_UI_bounds_BRI_counts_2023.csv"
b = pd.read_csv(out / a4)
b = b[b.metric != "ASPR"]
b.to_csv(out / a4, index=False)
t = pd.read_csv(out / "Table1_base.csv", dtype=str)
t.iloc[1, 0] = "BRI locations (151)"


def fmt(v, l, h, k=1):
    return f"{v:,.{k}f} ({l:,.{k}f}–{h:,.{k}f})"


for i, l in enumerate([1, 9999, None, 9992, 9991, 9993, 9994, 9995, 9996]):
    if l:
        t.iloc[i, 6] = fmt(*(p.loc[l, 2023].values[:3] / 1e6), 2)
d = pd.read_parquet(
    core / "composite_regional_aggregates.parquet",
    filters=[("level", "=", 1), ("sex_id", "=", 3), ("age_id", "=", 27), ("metric_id", "=", 3)],
)
tr = []
y = np.array(years)
for i, (m, k) in enumerate(metrics.items()):
    z = s[s.metric == k].sort_values("year")
    for name, l, col, style, label in [
        ("global_18grp", 1, "#46566c", ":", "Global"),
        ("bri", 9999, "#b44223", "-", "BRI (151)"),
        ("nonbri", 0, "#00796f", "--", "Non-BRI (53)"),
    ]:
        v = z[name].values
        if not l:
            low, high = z.nonbri_ASR_lo.values, z.nonbri_ASR_hi.values
        elif l == 1 and m == 5:
            low, high = p.loc[1].sort_index().values[:, 3:].T
        else:
            prev, low, high = (
                d[(d.location_id == l) & (d.measure_id == m)]
                .sort_values("year")[["val", "lower", "upper"]]
                .values.T
            )
            assert np.allclose(prev, v), (k, prev[-1], v[-1])
        assert ((low < v) & (v < high)).all()
        s.loc[z.index, name + "_lo"] = low
        s.loc[z.index, name + "_hi"] = high
        jp = joinpoint(y, v)
        a, al, ah, pv = aapc(jp, 1990, 2023)
        chg = (v[-1] / v[0] - 1) * 100
        knots = ",".join(str(int(n)) for n in jp["knots"])
        tr.append([k, name, v[0], v[-1], chg, a, al, ah, knots])
        if not l or (m == 5 and l == 1):
            row = 2 if not l else 0
            h = 1 + 5 * i
            if not l:
                q = z.iloc[-1]
                t.iloc[row, h] = fmt(
                    q.nonbri_count / 1e6, q.nonbri_count_lo / 1e6, q.nonbri_count_hi / 1e6, 2
                )
            r = c.loc[k if not l else "Global ASPR"]
            t.iloc[row, h + 1 : h + 5] = [fmt(v[ix], low[ix], high[ix]) for ix in [0, -1]] + [
                f"{chg:.1f} ({r.lo:.1f} to {r.hi:.1f})",
                f"{a:.2f} ({al:.2f} to {ah:.2f})",
            ]
            if l:
                sl, e = segment_slopes(jp)
                seg = "; ".join(
                    f"{int(e[ii])}–{int(e[ii+1])}: {np.expm1(w)*100:.2f}" for ii, w in enumerate(sl)
                )
                j.loc[
                    (j.location == "Global") & (j.metric == k) & (j.cause == "Communicable diseases"),
                    j.columns[3:],
                ] = [v[0], v[-1], chg, a, al, ah, pv, jp["k"], knots, seg, a * chg > 0]
j.to_csv(out / a1, index=False)
tr = pd.DataFrame(tr, columns="metric series v1990 v2023 change aapc lo hi joinpoints".split())
s = s.drop(columns=["nonbri_ASR_lo", "nonbri_ASR_hi"])
s.to_csv(out / "A1_BRI_vs_nonBRI_global18_series.csv", index=False)
tr.to_csv(out / "A1_BRI_vs_nonBRI_trends.csv", index=False)
t.to_csv(out / "Table1_revised.csv", index=False)
for tag in ["A1", "A4"]:
    f = out / (tag + "_summary.json")
    x = json.load(open(f))
    if tag == "A1":
        x.update(
            cmp_1990_2023=s[s.year.isin([1990, 2023])].to_dict("records"), cmp_trends=tr.to_dict("records")
        )
        for r in x["L1_vs_sumL2_BRI"]:
            if r["metric"] == "ASPR":
                r["L1"] = s.loc[(s.year == r["year"]) & (s.metric == "ASPR"), "bri_count"].item()
                r["ratio"] = r["L1"] / r["sumL2"]
    else:
        x["bri_ui_bounds"] = b.to_dict("records")
    f.write_text(json.dumps(x, ensure_ascii=False, indent=2))
print(t.iloc[2].tolist())
