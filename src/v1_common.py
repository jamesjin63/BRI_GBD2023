"""Shared paths, data access, statistics and plotting style for 8IDP V1. All inputs are read-only."""
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys

from common import (
    CORE,
    GBD,
    OUTPUT_DIR,
    PREPARED,
    COUNTRY_FILE,
    REGIONAL_FILE,
    AGES18,
    W18,
    MEASURES,
    L2_SHORT,
    joinpoint,
    segment_slopes,
    aapc,
    apc_loglin,
)

O = OUTPUT_DIR / "tables"
FIG, FIG_S = OUTPUT_DIR / "figures", OUTPUT_DIR / "supplementary_figures"
TAB, TAB_S = O, OUTPUT_DIR / "supplementary_tables"
SD, QC = OUTPUT_DIR / "source_data", OUTPUT_DIR / "qc"
for path in (FIG, FIG_S, TAB, TAB_S, SD, QC):
    path.mkdir(exist_ok=True, parents=True)
L2 = {956: "Resp+TB", 957: "Enteric", 344: "NTD+malaria", 955: "HIV/STI", 961: "Other inf."}
L2_FULL = {v: k for k, v in L2_SHORT.items()}
REG = ["Asia", "Africa", "Europe", "North America", "South America", "Oceania"]
MID = {"ASIR": 6, "ASPR": 5, "ASMR": 1, "ASDR": 2}
YEARS = np.arange(1990, 2024)
# fixed palettes; a colour never has two meanings inside one figure
L2_COLOR = {
    "Resp+TB": "#3399FF",
    "Enteric": "#3DB37A",
    "NTD+malaria": "#E0284F",
    "HIV/STI": "#F5B067",
    "Other inf.": "#A050DC",
}
GROUP_COLOR = {"Global": "#7F7F7F", "BRI": "#C23B22", "Non-BRI": "#2A9D8F"}
REG_COLOR = {
    "Asia": "#3B4A6B",
    "Africa": "#C23B22",
    "Europe": "#A050DC",
    "North America": "#2A9D8F",
    "South America": "#E08B3A",
    "Oceania": "#3399FF",
}
SEX_COLOR = {"Male": "#3B4A6B", "Female": "#C23B22"}
INK = "#1B2A41"
plt.rcParams.update(
    {
        "font.family": ["sans-serif"],
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "legend.frameon": False,
    }
)


def regional(**kw):
    """BRI aggregate, six regions and Global; age-specific; from the upstream analytical parquet."""
    d = pd.read_parquet(
        REGIONAL_FILE,
        filters=[(k, "in" if isinstance(v, (list, tuple, set)) else "=", v) for k, v in kw.items()],
    )
    d["location"] = d.location_name.str.replace(" (synthetic)", "", regex=False)
    return d


def country(**kw):
    """204 countries and Global; all ages and age-standardised."""
    d = pd.read_parquet(
        COUNTRY_FILE,
        filters=[(k, "in" if isinstance(v, (list, tuple, set)) else "=", v) for k, v in kw.items()],
    )
    for c in d.select_dtypes("category"):
        d[c] = d[c].astype(str)
    return d


def panel(ax, letter, title="", x=0.0, y=1.03):
    ax.text(
        x, y, f"{letter}  {title}", transform=ax.transAxes, fontsize=10, color=INK, ha="left", va="bottom"
    )


def save(fig, name):
    folder = FIG_S if name.startswith("SuppFig") else FIG
    fig.savefig(folder / f"{name}.png")
    fig.savefig(folder / f"{name}.pdf")
    plt.close(fig)
    print("figure", name, flush=True)


def source(name, sheets):
    """One xlsx (sheet = panel letter) and one long csv (panel column) for each figure."""
    with pd.ExcelWriter(SD / f"{name}_SourceData.xlsx") as xw:
        for k, v in sheets.items():
            v.to_excel(xw, sheet_name=str(k)[:31], index=False)
    pd.concat([v.assign(panel=k)[["panel", *v.columns]] for k, v in sheets.items()]).to_csv(
        SD / f"{name}_SourceData.csv", index=False, encoding="utf-8-sig"
    )
