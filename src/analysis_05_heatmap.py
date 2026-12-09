"""Figure 5: period-specific APC of Level 2 ASIR (1990-2013, 2013-2019, 2019-2023) for seven
aggregated regions and 151 BRI locations."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

from common import *

cp = pd.read_csv(OUT + "/02_country_period_APC_ASIR.csv")
r8 = load_r8()
b = r8[(r8.sex_id == 3) & (r8.age_name == "Age-standardized") & (r8.measure_name == "Incidence") & (r8.level == 2)]
regs = ["BRI (synthetic)", "Asia (synthetic)", "Africa (synthetic)", "Europe (synthetic)", "North America (synthetic)",
        "South America (synthetic)", "Oceania (synthetic)"]
PER = {"1990–2013": (1990, 2013), "2013–2019": (2013, 2019), "2019–2023": (2019, 2023)}
COLS = ["Resp+TB", "NTD+malaria", "Enteric", "HIV/STI", "Other inf."]
rows = []
for reg in regs:
    for cid, nm in b[["cause_id", "cause_name"]].drop_duplicates().values:
        s = b[(b.location_name == reg) & (b.cause_id == cid)].sort_values("year")
        for p, (a, z) in PER.items():
            x = s[(s.year >= a) & (s.year <= z)]
            rows.append(dict(location=reg.replace(" (synthetic)", ""), series=L2_SHORT[nm], period=p,
                             apc=apc_loglin(x.year.values, x.val.values)[0]))
rg = pd.DataFrame(rows)
c = cp[cp.series.isin(COLS)].copy()
c["period"] = c.period.str.replace("-", "–")
c = c[c.period.isin(PER)]
order = c[(c.series == "Resp+TB") & (c.period == "2019–2023")].sort_values("apc", ascending=False).location.tolist()
allrows = [r.replace(" (synthetic)", "") for r in regs] + order
data = pd.concat([rg, c[["location", "series", "period", "apc"]]])
data.to_csv(OUT + "/05_heatmap_data_3periods.csv", index=False)

vmax = np.nanpercentile(np.abs(data.apc), 98)
norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
plt.rcParams.update({**FONT, "font.size": 6})
fig, axes = plt.subplots(1, 3, figsize=(10, 22), sharey=True)
for ax, p in zip(axes, PER):
    M = data[data.period == p].pivot_table(index="location", columns="series", values="apc").reindex(allrows)[COLS]
    im = ax.imshow(M.values, aspect="auto", cmap="RdBu_r", norm=norm)
    ax.set_xticks(range(len(COLS)))
    ax.set_xticklabels(COLS, rotation=45, ha="right", fontsize=7)
    ax.axhline(len(regs) - 0.5, color="black", lw=1.5)
    ax.set_title(p, fontsize=9)
axes[0].set_yticks(range(len(allrows)))
axes[0].set_yticklabels(allrows, fontsize=5)
for t in axes[0].get_yticklabels()[:len(regs)]:
    t.set_fontweight("bold")
cb = fig.colorbar(im, ax=axes, orientation="horizontal", fraction=0.015, pad=0.04)
cb.set_label("Annual percentage change in ASIR (%/year)", fontsize=8)
fig.savefig(FIG + "/Fig5_Heatmap_APC_3periods_L2_ASIR.pdf", bbox_inches="tight")
fig.savefig(FIG + "/Fig5_Heatmap_APC_3periods_L2_ASIR.png", dpi=150, bbox_inches="tight")
print("05_heatmap: done")
