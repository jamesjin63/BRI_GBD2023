from nonbri53 import *

# Independent benchmark: age-specific Number summed within each non-BRI location x L2.
# Compare with separate GBD All ages records, using unclipped normal width as diagnostic.
n, r, p = inputs()
ref = pd.read_parquet(
    COUNTRY_FILE,
    filters=[
        ("location_id", "in", ids),
        ("sex_id", "=", 3),
        ("metric_id", "=", 1),
        ("level", "=", 2),
        ("age_id", "=", 22),
    ],
)
v = (
    ref.set_index(["measure_id", "year", "location_id", "cause_id"])[["val", "lower", "upper"]]
    .reindex(pd.MultiIndex.from_product([metrics.keys(), years, ids, causes]))
    .to_numpy()
    .reshape(4, 34, 53, 5, 3)
)
assert np.isfinite(v).all()
a = n[..., 0].sum(3)
w = n[..., 2] - n[..., 1]
q = v[..., 2] - v[..., 1]
rows = []
for i, (m, lab) in enumerate(metrics.items()):
    rel = abs(a[i] - v[i, ..., 0]) / np.maximum(v[i, ..., 0], 1e-15)
    ww = w[i]
    j = q[i] > 0
    ind = np.sqrt((ww**2).sum(2))[j] / q[i][j]
    dep = np.sqrt(0.5 * (ww**2).sum(2) + 0.5 * ww.sum(2) ** 2)[j] / q[i][j]
    rows.append([lab, rel.size, rel.max(), len(ind), *np.percentile(ind, [25, 50, 75]), np.median(dep)])
print(rows)
pd.DataFrame(
    rows, columns="metric n_count max_rel_error n_width ind_p25 ind_median ind_p75 rho50_median".split()
).to_csv(dest / "all_age_validation.csv", index=False)
assert max(row[2] for row in rows) < 1e-8
# Fit a common within-cause age correlation by measure in 1990–2006.
# Check it in 2007–2023 using separate L2 all-age estimates, not composite UIs.
cal = []
alt = []
for i, (m, lab) in enumerate(metrics.items()):
    ww = w[i]
    sq = (ww**2).sum(2)
    cross = ww.sum(2) ** 2 - sq
    raw = np.divide(q[i] ** 2 - sq, cross, out=np.full_like(sq, np.nan), where=cross > 0)
    rho = float(np.clip(np.nanmedian(raw[:17]), 0, 1))
    ind = (np.sqrt(sq) / q[i])[17:]
    fit = (np.sqrt(sq + rho * cross) / q[i])[17:]
    cal.append(
        [lab, rho, fit.size, np.median(ind), np.median(fit), np.median(abs(ind - 1)), np.median(abs(fit - 1))]
    )
    for t in (0, 33):
        rng = np.random.default_rng(314159 + m + t)
        mc = []
        for k in range(10):
            z = np.sqrt(rho) * rng.standard_normal((100, 53, 1, 5)) + np.sqrt(1 - rho) * rng.standard_normal(
                (100, 53, 18, 5)
            )
            if m == 5:
                u, l, h = r[i, t].transpose(3, 0, 1, 2) / 1e5
                sig = np.sqrt(np.log1p((np.divide(h - l, 3.92 * u, out=np.zeros_like(u), where=u > 0)) ** 2))
                prob = np.minimum(u * np.exp(z * sig - sig**2 / 2), 1)
                age = (p[t] * (1 - (1 - prob).prod(-1))).sum(1)
            else:
                age = np.maximum(n[i, t, ..., 0] + ww[t] / 3.92 * z, 0).sum((1, 3))
            mc.append(age)
        a = np.concatenate(mc)
        alt.append(
            [
                lab,
                years[t],
                rho,
                *np.percentile(a.sum(1), [2.5, 97.5]),
                *np.percentile(asr(a, p[t].sum(0)), [2.5, 97.5]),
            ]
        )
pd.DataFrame(
    cal,
    columns="metric fitted_rho test_n median_ind median_fitted median_abs_error_ind median_abs_error_fitted".split(),
).to_csv(dest / "age_holdout.csv", index=False)
pd.DataFrame(alt, columns="metric year fitted_rho count_lo count_hi ASR_lo ASR_hi".split()).to_csv(
    dest / "age_scenario.csv", index=False
)
print(cal)
