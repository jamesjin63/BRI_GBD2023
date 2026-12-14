"""Direct aggregation of 53 non-BRI locations from age-specific counts and rates."""
from pathlib import Path
import numpy as np, pandas as pd
from common import W18, joinpoint, aapc
from common import CORE as core, GBD, OUTPUT_DIR as R, PREPARED, COUNTRY_FILE

out = R / "tables"
dest = out / "validation53"
dest.mkdir(exist_ok=True)
ag = [1, *range(6, 21), 30, 160]
years = list(range(1990, 2024))
metrics = {6: "ASIR", 5: "ASPR", 1: "ASMR", 2: "ASDR"}
causes = [344, 955, 956, 957, 961]
ids = sorted(pd.read_csv(core / "nonbri_locations.csv").location_id)
bids = set(pd.read_csv(core / "bri_locations.csv").location_id)
assert len(set(ids)) == 53 and len(bids) == 151 and bids.isdisjoint(ids)
idx = ["measure_id", "year", "location_id", "age_id", "cause_id", "metric_id"]


def inputs():
    fs = sorted((GBD / "nonbri").rglob("*.csv"))
    if not fs:
        raise SystemExit("Missing non-BRI files. See data/README.md.")
    ds = []
    for f in fs:
        z = pd.read_csv(f, usecols=idx + ["val", "lower", "upper", "sex_id"])
        if not z.sex_id.eq(3).all():
            raise ValueError(f"Expected both sexes combined in {f}")
        ds.append(z)
    df = pd.concat(ds, ignore_index=True)
    assert len(df) == 1297440 and not df.duplicated(idx).any()
    x = (
        df.set_index(idx)[["val", "lower", "upper"]]
        .reindex(pd.MultiIndex.from_product([metrics.keys(), years, ids, ag, causes, [1, 3]], names=idx))
        .to_numpy()
        .reshape(4, 34, 53, 18, 5, 2, 3)
    )
    assert (
        np.isfinite(x).all()
        and (x[..., 1] >= 0).all()
        and (x[..., 1] <= x[..., 0]).all()
        and (x[..., 2] >= x[..., 0]).all()
    )
    n = x[..., 0, :]
    rate = x[..., 1, :]
    pp = np.divide(n[..., 0] * 1e5, rate[..., 0], where=rate[..., 0] > 0, out=np.full(n.shape[:-1], np.nan))
    pop = np.nanmedian(pp, axis=(0, 4))
    assert np.isfinite(pop).all() and np.nanmax(abs(pp / pop[None, ..., None] - 1)) < 1e-9
    assert np.allclose(n[..., 0], rate[..., 0] * pop[None, ..., None] / 1e5)
    assert rate[1, ..., 0].max() <= 1e5
    print(
        "rows",
        len(df),
        "zero",
        np.sum(n[..., 0] == 0),
        "prev upper max",
        rate[1, ..., 2].max(),
        "pop max relative spread",
        np.nanmax(abs(pp / pop[None, ..., None] - 1)),
        flush=True,
    )
    return n, rate, pop


def regions():
    d = pd.read_parquet(
        core / "composite_regional_aggregates.parquet", filters=[("level", "=", 1), ("sex_id", "=", 3)]
    )
    return d[d.age_id.isin(ag)]


def regional(d, l, m, k=1):
    z = d[(d.location_id == l) & (d.measure_id == m) & (d.metric_id == k)].set_index(["year", "age_id"])
    return (
        z.reindex(pd.MultiIndex.from_product([years, ag]))[["val", "lower", "upper"]]
        .to_numpy()
        .reshape(34, 18, 3)
    )


def asr(x, p):
    return ((x / p) * W18).sum(-1) * 1e5


def calc(n, rate, pop):
    d = regions()
    rows = []
    for i, (m, lab) in enumerate(metrics.items()):
        x = n[i, ..., 0].sum(-1) if m != 5 else pop * (1 - np.prod(1 - rate[i, ..., 0] / 1e5, axis=-1))
        b = regional(d, 9999, m)[..., 0]
        g = regional(d, 1, m)[..., 0]
        bp = b / regional(d, 9999, m, 3)[..., 0] * 1e5
        gp = g / regional(d, 1, m, 3)[..., 0] * 1e5
        un = x.sum(1)
        up = pop.sum(1)
        print(lab, "max age count diff", abs(g - b - un).max(), "max age pop diff", abs(gp - bp - up).max())
        r = pd.DataFrame(dict(metric=lab, year=years))
        for k, v in dict(
            bri=asr(b, bp),
            nonbri=asr(un, up),
            global_18grp=asr(b + un, bp + up),
            bri_count=b.sum(1),
            nonbri_count=un.sum(1),
            global_count=(b + un).sum(1),
            global_pop=(bp + up).sum(1),
            bri_pop=bp.sum(1),
        ).items():
            r[k] = v
        r["nonbri_pop"] = up.sum(1)
        r["global_asr_prior"] = asr(g, gp)
        r["nonbri_asr_prior"] = asr(g - b, gp - bp)
        r["nonbri_count_prior"] = (g - b).sum(1)
        r["ratio_bri_nonbri"] = r.bri / r.nonbri
        r["ratio_bri_global18"] = r.bri / r.global_18grp
        r["bri_share_pop"] = r.bri_pop / r.global_pop * 100
        r["bri_share_count"] = r.bri_count / r.global_count * 100
        rows.append(r.drop(columns=["global_official", "ratio_bri_globalofficial"], errors="ignore"))
        print(
            r.iloc[[0, -1]][
                [
                    "year",
                    "bri",
                    "nonbri",
                    "nonbri_asr_prior",
                    "global_18grp",
                    "nonbri_count",
                    "nonbri_count_prior",
                    "nonbri_pop",
                ]
            ].to_string(index=False),
            flush=True,
        )
    z = pd.concat(rows)
    z.to_csv(dest / "direct_vs_prior.csv", index=False)
    return z


if __name__ == "__main__":
    calc(*inputs())
