"""Build the analysis datasets from GBD Results Tool exports (data/gbd/) and the derived
composite estimates distributed with this repository (data/core/).

Outputs (in <output-dir>/prepared/):
  regional_age_specific.parquet  Global (GBD) + BRI aggregate and six BRI regions (derived)
  country_all_ages_asr.parquet   203 countries and territories + Global, Level 2/3 (GBD) and the
                                 Level 1 composite (derived)
  sdi.csv                        Socio-demographic Index by location and year
"""
import glob
import io
import zipfile

import pandas as pd

from common import CORE, COUNTRY_FILE, GBD, PREPARED, REGIONAL_FILE, cause_hierarchy

KEY = ["location_id", "cause_id", "measure_id", "metric_id", "sex_id", "age_id", "year"]
COLS = ["location_id", "location_name", "level", "cause_id", "cause_name", "measure_id", "measure_name",
        "metric_id", "metric_name", "sex_id", "sex_name", "age_id", "age_name", "year", "val", "upper", "lower"]
REQUIRED = ["measure_id", "measure_name", "location_id", "location_name", "sex_id", "sex_name", "age_id",
            "age_name", "cause_id", "cause_name", "metric_id", "metric_name", "year", "val", "upper", "lower"]
MEASURE_IDS = {1: "Deaths", 2: "DALYs", 5: "Prevalence", 6: "Incidence"}
METRIC_IDS = {1: "Number", 3: "Rate"}
YEARS = set(range(1990, 2024))


def _read_any(path):
    if path.lower().endswith(".zip"):
        frames = []
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                if name.lower().endswith(".csv"):
                    frames.append(pd.read_csv(io.BytesIO(z.read(name))))
        return frames
    return [pd.read_csv(path)]


def read_gbd_exports():
    files = sorted(glob.glob(str(GBD / "*.csv")) + glob.glob(str(GBD / "*.zip")))
    frames = []
    for f in files:
        for df in _read_any(f):
            if "measure_id" not in df.columns:  # skip non-results files (e.g. SDI, citation)
                continue
            miss = [c for c in REQUIRED if c not in df.columns]
            if miss:
                raise SystemExit(f"{f}: missing columns {miss}. Download with ID and name columns "
                                 f"(see data/README.md).")
            frames.append(df[REQUIRED])
    if not frames:
        raise SystemExit(f"No GBD Results Tool exports found in {GBD}. See data/README.md.")
    return pd.concat(frames, ignore_index=True)


def read_sdi():
    for f in sorted(glob.glob(str(GBD / "*"))):
        if f.lower().endswith((".csv", ".zip")):
            for df in _read_any(f):
                cols = {c.lower(): c for c in df.columns}
                if "measure_id" in cols:
                    continue
                ycol = cols.get("year") or cols.get("year_id")
                vcol = cols.get("sdi") or cols.get("mean_value")
                if "location_id" in cols and ycol and vcol:
                    out = df.rename(columns={cols["location_id"]: "location_id", ycol: "year", vcol: "sdi"})
                    return out[["location_id", "year", "sdi"]].dropna()
    raise SystemExit(f"No SDI file found in {GBD}. See data/README.md.")


def main():
    h = cause_hierarchy()
    lvl = h.set_index("cause_id").level
    gbd = read_gbd_exports()
    gbd = gbd[gbd.sex_id.eq(3) & gbd.measure_id.isin(MEASURE_IDS) & gbd.metric_id.isin(METRIC_IDS)
              & gbd.cause_id.isin(h[h.level.isin([2, 3])].cause_id) & gbd.year.isin(YEARS)].copy()
    gbd["level"] = gbd.cause_id.map(lvl).astype(int)
    dup = gbd.duplicated(KEY, keep=False)
    if dup.any():
        g = gbd[dup].groupby(KEY).val
        spread = (g.max() - g.min()) / g.max().abs().clip(lower=1e-12)
        if (spread > 1e-9).any():
            raise SystemExit(f"Conflicting duplicate GBD rows for {int((spread > 1e-9).sum())} keys.")
        gbd = gbd.drop_duplicates(KEY)
    gbd = gbd[COLS]

    agg = pd.read_parquet(CORE / "composite_regional_aggregates.parquet")
    cl1 = pd.read_parquet(CORE / "composite_country_L1.parquet")

    # regional file: GBD Global (age-specific, Level 2/3) + derived composites
    glob_rows = gbd[gbd.location_id == 1]
    need_ages = set(agg.age_name.unique())
    miss = need_ages - set(glob_rows.age_name.unique())
    if miss:
        raise SystemExit(f"Global export lacks age groups: {sorted(miss)}")
    regional = pd.concat([glob_rows[glob_rows.age_name.isin(need_ages)], agg[COLS]], ignore_index=True)

    # country file: GBD all-ages and age-standardised Level 2/3 + derived Level 1 composite
    cty = gbd[gbd.age_name.isin(["All ages", "Age-standardized"])]
    locs = set(cl1.location_id)
    miss = locs - set(cty.location_id)
    if miss:
        raise SystemExit(f"Country export lacks {len(miss)} locations, e.g. {sorted(miss)[:10]}")
    country = pd.concat([cty[cty.location_id.isin(locs)], cl1[COLS]], ignore_index=True)

    for name, df in [("regional", regional), ("country", country)]:
        if df.duplicated(KEY).any():
            raise SystemExit(f"Duplicate keys in prepared {name} data.")
        if df.val.isna().any():
            raise SystemExit(f"Missing values in prepared {name} data.")
        if set(df.year) != YEARS:
            raise SystemExit(f"Prepared {name} data do not cover 1990-2023.")

    regional.to_parquet(REGIONAL_FILE, index=False)
    country.to_parquet(COUNTRY_FILE, index=False)
    read_sdi().to_csv(PREPARED / "sdi.csv", index=False)
    print(f"Prepared {len(regional):,} regional rows and {len(country):,} country rows in {PREPARED}")


if __name__ == "__main__":
    main()
