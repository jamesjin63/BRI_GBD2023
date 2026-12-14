"""Run the full analysis: data preparation followed by the R1 analyses, validation, tables and figures.

Usage:
    python run.py [--data-dir DATA_DIR] [--output-dir OUTPUT_DIR] [--skip-prepare]
"""
import argparse
import os
import gc
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = [
    "prepare_data.py",
    "analysis_01_trends.py",
    "analysis_02_country.py",
    "analysis_03_projections.py",
    "analysis_04_uncertainty_rankings_table1.py",
    "analysis_05_heatmap.py",
    "simulate53.py",
    "check53.py",
    "location53.py",
    "update53.py",
    "analysis_06_validation.py",
    "tables.py",
    "figures.py",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=str(ROOT / "data"))
    ap.add_argument("--output-dir", default=str(ROOT / "results"))
    ap.add_argument(
        "--skip-prepare", action="store_true", help="reuse <output-dir>/prepared from a previous run"
    )
    ap.add_argument(
        "--example",
        action="store_true",
        help="Refit 12 archived trends and draw Figure 1 without GBD downloads",
    )
    a = ap.parse_args()
    if not __debug__:
        sys.exit("Validation requires Python without the -O option.")
    data, out = Path(a.data_dir).resolve(), Path(a.output_dir).resolve()
    if data == out or data in out.parents or out in data.parents:
        sys.exit("Input and output directories must be separate and not nested.")
    for f in [
        "core/bri_locations.csv",
        "core/cause_hierarchy.csv",
        "core/gfdc_bri_list.csv",
        "core/composite_regional_aggregates.parquet",
        "core/composite_country_L1.parquet",
    ]:
        if not (data / f).exists():
            sys.exit(f"Missing input file {data / f}; see data/README.md.")
    env = dict(os.environ, BRI_DATA_DIR=str(data), BRI_OUTPUT_DIR=str(out), MPLBACKEND="Agg")
    steps = STEPS[1:] if a.skip_prepare else STEPS
    import runpy

    os.environ.update(env)
    sys.path.insert(0, str(ROOT / "src"))
    if a.example:
        from common import joinpoint, aapc
        import pandas as pd
        import shutil

        series = next((data / "derived").glob("SuppTable22b_*.csv"))
        df = pd.read_csv(series)
        folder = out / "supplementary_tables"
        folder.mkdir(parents=True, exist_ok=True)
        shutil.copy2(series, folder / series.name)
        rows = []
        for metric, group in df.groupby("metric", sort=False):
            group = group.sort_values("year")
            for column in ("global_18grp", "bri", "nonbri"):
                fit = joinpoint(group.year.values, group[column].values)
                estimate, low, high, _ = aapc(fit, 1990, 2023)
                rows.append([metric, column, estimate, low, high])
        result = pd.DataFrame(rows, columns=["metric", "series", "aapc", "lo", "hi"])
        reference = pd.read_csv(next((data / "derived").glob("SuppTable22a_*.csv")))
        pd.testing.assert_frame_equal(
            result, reference[result.columns], check_exact=False, atol=1e-7, rtol=1e-7
        )
        result.to_csv(out / "tables/example_trends.csv", index=False)
        print("All 12 AAPCs and conditional confidence intervals match.")
        sys.argv = ["figures.py", "Fig1"]
        runpy.run_path(str(ROOT / "src/figures.py"), run_name="__main__")
        return
    downloads = data / "gbd"
    required = ["locations.csv", "validation/African Union.csv"]
    missing = [name for name in required if not (downloads / name).is_file()]
    if not any((downloads / "nonbri").rglob("*.csv")):
        missing.append("nonbri/*.csv")
    if not any(
        (downloads / "validation" / name).is_file()
        for name in ("countries.csv", "344_Neglected_tropical_diseases_and_malaria.parquet")
    ):
        missing.append("validation/countries.csv")
    if missing:
        sys.exit(
            f"Missing inputs under {downloads}: {', '.join(missing)}. See data/README.md or try --example."
        )
    for s in steps:
        print(f"== {s}", flush=True)
        gc.collect()
        sys.argv = [s]
        runpy.run_path(str(ROOT / "src" / s), run_name="__main__")
    print(f"Finished. Tables: {out / 'tables'}  Figures: {out / 'figures'}")


if __name__ == "__main__":
    main()
