#!/usr/bin/env python3
"""Table 1a-d (CSV and Markdown), all-in-one supplementary workbook, sheet index."""
from v1_common import *
import importlib.util, re, shutil

# ---------- Table 1: same numbers as R1; interval punctuation unified to "a (b to c)"
t = pd.read_csv(O / "Table1_revised.csv", keep_default_na=False)
first = t.columns[0]


def norm(s):
    m = re.match(r"^(\S+) \((.+?)(?: to |–)(-?[\d.,]+)\)$", s)
    assert m, s
    return f"{m[1]} ({m[2]} to {m[3]})".replace("-", "−")


labels = [f"{L2_FULL[q.strip()]}, BRI" if q.strip() in L2_FULL else q.replace("†", "ᵃ") for q in t[first]]
KEY = [
    ("a", "Incidence", "ASIR", "episodes"),
    ("b", "Prevalence", "ASPR", "cases"),
    ("c", "Deaths", "ASMR", "deaths"),
    ("d", "DALYs", "ASDR", "DALYs"),
]
tn = []
for i, (p, nme, k, unit) in enumerate(KEY):
    c = t.columns[1 + 5 * i : 6 + 5 * i]
    assert nme in c[0] and all(k in q for q in c[1:]), c
    x = pd.DataFrame(
        {
            "Location or cause": labels,
            f"Number, 2023: Millions (95% UI)": t[c[0]].map(norm),
            f"{k} per 100,000: 1990 (95% UI)": t[c[1]].map(norm),
            f"{k} per 100,000: 2023 (95% UI)": t[c[2]].map(norm),
            "Trend, 1990–2023: Change, % (95% UI)": t[c[3]].map(norm),
            "Trend, 1990–2023: AAPC, % (95% CI)": t[c[4]].map(norm),
        }
    )
    f = f"Table1{p}_{k}"
    x.to_csv(TAB / f"{f}.csv", index=False, encoding="utf-8-sig")
    x.to_markdown(TAB / f"{f}.md", index=False)
    note = (
        f"Rates are standardised to the GBD world standard population over 18 age groups. "
        + {
            "a": "Incidence counts episodes, so rates above 100,000 mean more than one episode per person-year. ",
            "b": "Composite prevalence assumes independent co-occurrence of the five cause groups (bounds in Supplementary Table 29). ",
        }.get(p, "")
        + "UI, approximate 95% uncertainty interval from Monte Carlo propagation of GBD marginal intervals under independence; intervals for aggregates of countries are too narrow if errors are correlated between countries"
        + (" (calibrated intervals in Supplementary Table 20g). " if p != "b" else ". ")
        + "AAPC, average annual percentage change; its 95% CI is conditional on the fitted joinpoints and excludes GBD uncertainty. ᵃThe 53 non-BRI locations were aggregated directly by age (Supplementary Table 22)."
    )
    tn.append(
        dict(
            file=f,
            title=f"Table 1{p} | {['Incidence', 'Prevalence', 'Mortality', 'Disability-adjusted life-years (DALYs)'][i]} of infectious diseases in BRI, non-BRI and global populations, 1990–2023",
            note=note,
        )
    )
pd.DataFrame(tn).to_csv(TAB / "table_titles_notes.csv", index=False, encoding="utf-8-sig")
# ---------- workbook of all supplementary tables
def key(p):
    m = re.match(r"SuppTable(\d+)([a-z]?)", p.stem)
    return int(m[1]), m[2]


files = sorted(TAB_S.glob("SuppTable*.csv"), key=key)
TT = {
    "1": "Age-standardised rates for 151 BRI locations, 1990 and 2023",
    "15": "Period APCs, ASPR, five Level 2 causes",
    "16": "Period APCs, ASMR, five Level 2 causes",
    "17": "Period APCs, ASDR, five Level 2 causes",
    "18": "The 151 GBD locations: tracker status and additional membership evidence",
    "18b": "Belt and Road documents listed on the country pages of the Chinese Ministry of Foreign Affairs",
    "19": "GBD Level 1–3 causes (cause_id 9999 is the study's own identifier for the composite)",
    "20a": "Internal check: Level 3 sums against Level 2",
    "20b": "External check: global ASR from 18 age groups against the official ASR",
    "20c": "Interval widths after combining Level 3 causes, global",
    "20d": "BRI count intervals under independence and perfect correlation between countries",
    "20e": "External check: sum of 204 countries against published global counts, 1990–2023",
    "20f": "Interval width after summing 204 countries, relative to the official global interval",
    "20g": "BRI counts in 2023 with intervals calibrated to the published global intervals",
    "20h": "External check: BRI plus non-BRI through the full pipeline against official global ASRs",
    "20i": "External check: GBD African regions, NTDs and malaria, annual values",
    "20j": "External check: GBD African regions, summary",
    "20k": "BRI to non-BRI rate ratios in 2023 under three dependence scenarios",
    "21a": "Joinpoint AAPCs by region and cause",
    "21b": "Joinpoints in BRI ASIRs",
    "22a": "BRI, non-BRI and global trends",
    "22b": "Annual BRI, non-BRI and global series",
    "22c": "Non-BRI interval sensitivity",
    "22d": "Non-BRI all-age count validation",
    "22e": "Held-out check of fitted age correlation",
    "22f": "Intervals with fitted age correlation",
    "22g": "Change and its interval",
    "22h": "Pooled prevalence counts",
    "23a": "ASIR without upper respiratory infections and COVID-19: trends",
    "23b": "ASIR without upper respiratory infections and COVID-19: annual series",
    "23c": "Country ASIRs without the two causes, 2023",
    "23d": "COVID-19 estimates before 2020 in the GBD source",
    "23e": "Effect of setting 2016–2019 COVID-19 estimates to zero",
    "24a": "Country period APCs",
    "24b": "Direction of change in consecutive periods",
    "24c": "Country joinpoints, respiratory infections and tuberculosis",
    "24d": "Three-period APCs, ASIR",
    "25a": "Median rates by SDI quintile",
    "25b": "SDI and rates for 151 locations",
    "25c": "Low- to high-SDI ratios",
    "26a": "ASIR extrapolations for 2030",
    "26b": "Back-test of the ASIR models",
    "26c": "ASIR extrapolations, annual series",
    "26d": "Extrapolations on the denominators of the SDG indicators",
    "26e": "Back-test on the SDG denominators",
    "26f": "SDG-denominator series, annual values",
    "27": "Measles and acute hepatitis extrapolations",
    "28a": "Sensitivity to the country set",
    "28b": "Error of the subset approximation, tested on NTDs and malaria",
    "29": "Bounds for composite prevalence",
    "30": "Level 2 and Level 3 rankings, ranked separately",
    "31": "GATHER checklist",
}
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

with pd.ExcelWriter(TAB_S / "SupplementaryTables_All.xlsx", engine="openpyxl") as xw:
    idx = pd.DataFrame(
        [
            dict(
                Table=f"{key(p)[0]}{key(p)[1]}",
                Title=TT[f"{key(p)[0]}{key(p)[1]}"],
                Sheet=f"S{key(p)[0]}{key(p)[1]}",
                Rows=len(pd.read_csv(p, low_memory=False)),
                CSV=p.name,
            )
            for p in files
        ]
    )
    idx.to_excel(xw, sheet_name="Contents", index=False)
    for p, r in zip(files, idx.itertuples()):
        x = pd.read_csv(p, encoding="utf-8-sig", low_memory=False)
        x.to_excel(xw, sheet_name=r.Sheet, index=False, startrow=2)
        xw.sheets[r.Sheet]["A1"] = f"Supplementary Table {r.Table} | {r.Title}"
        if len(x) <= 160:
            x.to_markdown(p.with_suffix(".md"), index=False)
    for n, w in xw.sheets.items():
        hr = 1 if n == "Contents" else 3
        w.freeze_panes = w.cell(hr + 1, 1)
        if hr == 3:
            w["A1"].font = Font(bold=True)
        for j, c in enumerate(w[hr], 1):
            c.font = Font(bold=True)
            c.alignment = Alignment(wrap_text=True, vertical="top")
            w.column_dimensions[get_column_letter(j)].width = 14 if j > 2 else 24
idx.to_csv(QC / "supplementary_table_index.csv", index=False)
assert len(idx) == 52
