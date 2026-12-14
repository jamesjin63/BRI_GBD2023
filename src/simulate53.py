"""Fixed denominators and simulated marginal UIs. 1,000 draws; endpoint checks with distinct streams."""
from nonbri53 import *


def summary(a):
    return np.percentile(a, [2.5, 97.5])


def draws(mu, se, shape, rng, rho):
    z = rng.standard_normal(shape)
    if rho:
        z *= np.sqrt(1 - rho)
        z += np.sqrt(rho) * rng.standard_normal((shape[0], shape[1], 1, 1))
    return np.maximum(mu + se * z, 0)


def mc(n, rate, pop, i, y, count, seed, rho=0):
    # Paired numbers and rates describe the same estimate. Sample one only.
    rng = np.random.default_rng(seed)
    mu, L, U = n[i, y].transpose(3, 0, 1, 2)
    sd = (U - L) / 3.92
    if i == 1:
        prob, lo, hi = rate[i, y].transpose(3, 0, 1, 2) / 1e5
        # Moment-matched lognormal, upper cap one.
        sig = np.sqrt(
            np.log1p((np.divide(hi - lo, 3.92 * prob, out=np.zeros_like(prob), where=prob > 0)) ** 2)
        )
        loc = np.log(np.maximum(prob, 1e-300)) - sig**2 / 2
    age = []
    for j in range(0, count, 100):
        shape = (min(100, count - j),) + mu.shape
        if i == 1:
            v = rng.standard_normal(shape)
            if rho:
                v = np.sqrt(1 - rho) * v + np.sqrt(rho) * rng.standard_normal((shape[0], shape[1], 1, 1))
            pr = np.minimum(np.exp(loc + sig * v), 1)
            a = (pop[y] * (1 - (1 - pr).prod(-1))).sum(1)
        else:
            a = draws(mu, sd, shape, rng, rho).sum((1, 3))
        age.append(a)
    a = np.concatenate(age)
    return a.sum(1), asr(a, pop[y].sum(0)), a


def simulate():
    n, rate, pop = inputs()
    series = calc(n, rate, pop)
    d = regions()
    rows = []
    checks = []
    pv = []
    change = []
    aval = []
    for i, (m, lab) in enumerate(metrics.items()):
        sub = series[series.metric == lab].reset_index(drop=True)
        for y, yr in enumerate(years):
            c, s, a = mc(n, rate, pop, i, y, 1000, 20261214 + m * 100 + yr)
            pt = sub.loc[y]
            cl, ch = summary(c)
            sl, sh = summary(s)
            rows.append([lab, yr, pt.nonbri_count, cl, ch, pt.nonbri, sl, sh, pt.nonbri_pop])
            if y == 0:
                first = s.copy()
            if y == 33:
                change.append([lab, 100 * (pt.nonbri / sub.nonbri[0] - 1), *summary(100 * (s / first - 1))])
            if y in [0, 33]:
                c2, s2, _ = mc(n, rate, pop, i, y, 4000, 20261215 + m * 100 + yr)
                cc, sc, _ = mc(n, rate, pop, i, y, 1000, 20261214 + m * 100 + yr, 0.5)
                for metric, main, ext, dep in [("ASR", s, s2, sc), ("Count", c, c2, cc)]:
                    l, h = summary(main)
                    el, eh = summary(np.r_[main, ext])
                    dl, dh = summary(dep)
                    checks.append(
                        [
                            lab,
                            yr,
                            metric,
                            l,
                            h,
                            el,
                            eh,
                            dl,
                            dh,
                            100 * ((eh - el) / (h - l) - 1),
                            (dh - dl) / (h - l),
                        ]
                    )
            if m == 5:
                mu = pop[y] * (1 - np.prod(1 - rate[i, y, ..., 0] / 1e5, axis=-1))
                aval.extend(
                    [
                        [yr, k, num, den, *summary(a[:, j])]
                        for j, (k, num, den) in enumerate(zip(ag, mu.sum(0), pop[y].sum(0)))
                    ]
                )
                for lid in [9999, *range(9991, 9997), 1]:
                    if y == 0 and lid == 9999:
                        D = {k: regional(d, k, 5) for k in [9999, *range(9991, 9997)]}
                        BP = regional(d, 9999, 5)[..., 0] / regional(d, 9999, 5, 3)[..., 0] * 1e5
                    if lid != 1:
                        u, lo, hi = D[lid][y].T
                        z = np.random.default_rng(870000 + 100 * lid + y).standard_normal((1000, 18))
                        sim = np.maximum(u + z * (hi - lo) / 3.92, 0)
                        if lid == 9999:
                            bri = sim
                    else:
                        u = D[9999][y, :, 0] + mu.sum(0)
                        sim = bri + a
                        gs = asr(sim, BP[y] + pop[y].sum(0))
                        if y == 0:
                            gstart = gs
                        if y == 33:
                            change.append(
                                [
                                    "Global ASPR",
                                    100 * (pt.global_18grp / sub.global_18grp[0] - 1),
                                    *summary(100 * (gs / gstart - 1)),
                                ]
                            )
                    pv.append(
                        [
                            lid,
                            yr,
                            u.sum(),
                            *summary(sim.sum(1)),
                            *(summary(gs) if lid == 1 else [np.nan, np.nan]),
                        ]
                    )
        print(lab, rows[-1], change[-1], flush=True)
    result = pd.DataFrame(
        rows, columns="metric year count count_lo count_hi ASR ASR_lo ASR_hi population".split()
    )
    result.to_csv(dest / "NonBRI_annual_UI.csv", index=False)
    pd.DataFrame(
        checks,
        columns="metric year quantity primary_lo primary_hi draws5000_lo draws5000_hi rho50_lo rho50_hi width_change_pct rho50_width_ratio".split(),
    ).to_csv(dest / "UI_sensitivity.csv", index=False)
    pd.DataFrame(change, columns="metric change lo hi".split()).to_csv(dest / "change_UI.csv", index=False)
    pd.DataFrame(pv, columns="location_id year count lo hi global_asr_lo global_asr_hi".split()).to_csv(
        dest / "prevalence_counts.csv", index=False
    )
    pd.DataFrame(aval, columns="year age_id count population lo hi".split()).to_csv(
        dest / "nonbri_prevalence_age.csv", index=False
    )
    for k in ["count", "ASR"]:
        assert result[k].between(result[k + "_lo"], result[k + "_hi"]).all()


if __name__ == "__main__":
    simulate()
