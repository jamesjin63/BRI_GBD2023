"""Run the full analysis: data preparation followed by the five analysis scripts.

Usage:
    python run.py [--data-dir DATA_DIR] [--output-dir OUTPUT_DIR] [--skip-prepare]
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = ["prepare_data.py", "analysis_01_trends.py", "analysis_02_country.py", "analysis_03_projections.py",
         "analysis_04_uncertainty_rankings_table1.py", "analysis_05_heatmap.py"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=str(ROOT / "data"))
    ap.add_argument("--output-dir", default=str(ROOT / "results"))
    ap.add_argument("--skip-prepare", action="store_true", help="reuse <output-dir>/prepared from a previous run")
    a = ap.parse_args()
    data, out = Path(a.data_dir).resolve(), Path(a.output_dir).resolve()
    if data == out or data in out.parents or out in data.parents:
        sys.exit("Input and output directories must be separate and not nested.")
    for f in ["core/bri_locations.csv", "core/cause_hierarchy.csv", "core/gfdc_bri_list.csv",
              "core/composite_regional_aggregates.parquet", "core/composite_country_L1.parquet"]:
        if not (data / f).exists():
            sys.exit(f"Missing input file {data / f}; see data/README.md.")
    env = dict(os.environ, BRI_DATA_DIR=str(data), BRI_OUTPUT_DIR=str(out), MPLBACKEND="Agg")
    steps = STEPS[1:] if a.skip_prepare else STEPS
    for s in steps:
        print(f"== {s}", flush=True)
        r = subprocess.run([sys.executable, str(ROOT / "src" / s)], cwd=str(ROOT / "src"), env=env)
        if r.returncode != 0:
            sys.exit(f"Step failed: {s}")
    print(f"Finished. Tables: {out / 'tables'}  Figures: {out / 'figures'}")


if __name__ == "__main__":
    main()
