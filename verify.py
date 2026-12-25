"""Check the archived R1 aggregates or compare them with a new full run. Standard library only."""
import argparse
from collections import Counter
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "data/derived"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def same(a, b):
    try:
        return math.isclose(float(a), float(b), rel_tol=1e-7, abs_tol=1e-7)
    except (TypeError, ValueError):
        return a == b


def check(folder):
    def table(number):
        return read(next(folder.glob("SuppTable" + number + "_*.csv")))

    bri, other = [
        {int(r["location_id"]) for r in read(ROOT / "data/core" / name)}
        for name in ("bri_locations.csv", "nonbri_locations.csv")
    ]
    require(
        len(bri) == 157 and len(other) == 46 and len(bri | other) == 203 and 1 not in bri | other,
        "Invalid location partition",
    )
    roster = read(ROOT / "data/core/bri_locations.csv")
    require(len(roster) == len({r["name_cn"] for r in roster}) == 157, "Duplicate roster entries")
    require(len(read(ROOT / "data/core/nonbri_locations.csv")) == 46, "Duplicate comparison entries")
    portal = Counter(r["region"] for r in roster if r["role"] == "Portal listing")
    require(portal == {"Asia": 41, "Africa": 52, "Europe": 27, "North America": 13,
                       "South America": 11, "Oceania": 12}, "Portal counts by region")
    require([(r["location_name"], r["region"], r["location_id"]) for r in roster
             if r["role"] == "Initiator"] == [("China", "Asia", "6")], "Initiator")
    print("Roster verified: 156 portal listings + China = 157 countries.")
    annual = table("22b")
    series = {(r["metric"], int(r["year"])): r for r in annual}
    require(len(annual) == len(series) == 136, "Missing or repeated annual records")
    for key, r in series.items():
        for suffix in ("count", "pop"):
            require(
                same(float(r["bri_" + suffix]) + float(r["nonbri_" + suffix]), r["global_" + suffix]),
                (key, suffix),
            )
        for k in ("global_18grp", "bri", "nonbri", "nonbri_count"):
            require(0 < float(r[k + "_lo"]) < float(r[k]) < float(r[k + "_hi"]), (key, k))
        require(same(float(r["bri"]) / float(r["nonbri"]), r["ratio_bri_nonbri"]), key)
    for k, target in zip(("ASIR", "ASPR", "ASMR", "ASDR"), (25.26, -23.32, -51.57, -56.00)):
        values = [float(series[k, year]["bri"]) for year in range(1990, 2024)]
        change = 100 * (values[-1] / values[0] - 1)
        require(round(change, 2) == target, k)
        print(f"{k}: BRI change {change:+.2f}%, 2023 ratio {float(series[k,2023]['ratio_bri_nonbri']):.2f}")
    for row in table("22a"):
        for year in (1990, 2023):
            require(same(row["v" + str(year)], series[row["metric"], year][row["series"]]), row)
    require(len(table("28a")) == 28, "Expected seven sets and four metrics")
    require(
        [
            int(r["reversed_dec_to_inc"])
            for r in table("24b")
            if r["series"] == "Resp+TB" and r["p2"] == "2013-2023"
        ]
        == [143, 124],
        "Reversal counts",
    )
    for row in table("26d"):
        forecast = float(row["Projected 2030"])
        require(float(row["PI low"]) < forecast < float(row["PI high"]), row)
        require(same(100 * (forecast / float(row["Base value"]) - 1), row["Change base–2030 (%)"]), row)
    if folder != ARCHIVE:
        for f in sorted(ARCHIVE.glob("*.csv")):
            x, y = read(f), read(folder / f.name)
            require(len(x) == len(y), f.name)
            for i, (a, b) in enumerate(zip(x, y), 2):
                for key in a:
                    require(same(a[key], b.get(key)), (f.name, i, key, a[key], b.get(key)))
        require(len(list(folder.glob("SuppTable*.csv"))) == 52, "Incomplete supplement")
        print("All seven archived tables agree with the new analysis.")
    print("PASS: 157 + 46 locations, 136 annual estimates, intervals, trends, reversals and projections.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, help="directory produced by run.py")
    args = parser.parse_args()
    check(args.results / "supplementary_tables" if args.results else ARCHIVE)
