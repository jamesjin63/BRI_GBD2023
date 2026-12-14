"""Figure 5: period-specific APC of Level 2 ASIR (1990-2013, 2013-2019, 2019-2023) for seven
aggregated regions and 151 BRI locations."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

from common import *

cp = pd.read_csv(OUT + "/A2_country_period_APC_ASIR.csv")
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
data.to_csv(OUT + "/A5_heatmap_data_3periods.csv", index=False)
