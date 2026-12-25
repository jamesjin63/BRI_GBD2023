from nonbri46 import *
import json

loc = pd.read_csv(core / "bri_locations.csv")
f = out / "A2_country_list_with_GFDC_status.csv"
ls = pd.read_csv(f).iloc[:, :5].merge(loc[["location_id", "region", "new_in_this_version"]], on="location_id", validate="1:1")
assert len(ls) == 157 and ls.region.notna().all()
ls["tracker_status"] = np.select(
    [ls.country.isna(), ls.mou_year.isna(), ls.location_name.eq("China")],
    ["No separate match", "Listed without year", "Initiator"],
    default="Year recorded",
)
ls["cross_check"] = "GFDC (ref. 45)"
ls["access_date"] = "9 Dec 2026"
ls.to_csv(f, index=False)
s = pd.read_csv(PREPARED / "sdi.csv")
s = s[(s.year == 2023) & s.location_id.isin(bids | set(ids))]
assert s.location_id.nunique() == len(s) == 203
q = np.quantile(s.sdi, [0.2, 0.4, 0.6, 0.8])
print(q)
a = pd.read_csv(out / "A2_SDI_country_table.csv")
assert (
    pd.cut(a.sdi, [-1, *q, 2], labels=pd.read_csv(out / "A2_SDI_quintile_medians.csv").sdi_quintile).astype(
        str
    )
    == a.sdi_quintile
).all()
z = out / "A2_summary.json"
js = json.loads(z.read_text())
js["sdi_quintile_cuts"] = q.round(4).tolist()
z.write_text(json.dumps(js, indent=2, ensure_ascii=False))
d = pd.read_parquet(
    core / "composite_country_L1.parquet",
    filters=[("sex_id", "=", 3), ("age_id", "=", 27), ("metric_id", "=", 3), ("year", "in", [1990, 2023])],
)
d = d[d.location_id.isin(bids)]
x = ls[["location_id", "location_name"]].set_index("location_id")
for m, k in metrics.items():
    for y in [1990, 2023]:
        x[k + " " + str(y)] = d[(d.measure_id == m) & (d.year == y)].set_index("location_id").val
        if y == 2023:
            assert np.allclose(x[k + " 2023"], a.set_index("location_id").loc[x.index, k])
assert not x.isna().any().any()
x.to_csv(out / "App1_BRI157_rates.csv")
