#!/usr/bin/env python3
"""All V1 figures in the template style (Helvetica 9 pt, lower-case panel letters, 300 dpi PNG + PDF, one source file per figure).
Run after run.py. Optional arguments: figure keys to draw (e.g. Fig4 Supp26)."""
from v1_common import *
import sys, json
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter, NullFormatter

WANT = sys.argv[1:]


def want(k):
    return not WANT or k in WANT


TS = lambda f: pd.read_csv(TAB_S / f"SuppTable{f}.csv")
comma = FuncFormatter(lambda v, p: f"{v:,.0f}" if abs(v) >= 1 or v == 0 else f"{v:g}")
NAME = {"ASIR": "Incidence", "ASPR": "Prevalence", "ASMR": "Mortality", "ASDR": "DALYs"}
RATE = {"ASIR": "Incidence rate", "ASPR": "Prevalence rate", "ASMR": "Mortality rate", "ASDR": "DALY rate"}
AG = ["<5", *[f"{a}–{a+4}" for a in range(5, 85, 5)], "85+"]
L3NAME = {
    "Sexually transmitted infections excluding HIV": "STIs excl. HIV",
    "Upper respiratory infections": "Upper respiratory inf.",
    "Lower respiratory infections": "Lower respiratory inf.",
    "Invasive Non-typhoidal Salmonella (iNTS)": "Invasive NTS",
    "Other neglected tropical diseases": "Other NTDs",
    "Other unspecified infectious diseases": "Other unspecified inf.",
    "Intestinal nematode infections": "Intestinal nematodes",
    "Other intestinal infectious diseases": "Other intestinal inf.",
    "African trypanosomiasis": "African trypanosom.",
}
cs = pd.read_csv(CORE / "cause_hierarchy.csv")
PAR = {a: L2[int(b)] for a, b, l in zip(cs.cause_name, cs.parent_id, cs.level) if l == 3}
short = lambda c: L3NAME.get(c, c)

if want("Fig1"):
    s = TS("22b_BRI_nonBRI_series")
    fig, ax = plt.subplots(2, 2, figsize=(9.6, 6.6))
    src = {}
    for a, k, l in zip(ax.flat, MID, "abcd"):
        z = s[s.metric == k].sort_values("year")
        for c, nme, ls in [
            ("global_18grp", "Global", (0, (1, 1.2))),
            ("nonbri", "Non-BRI", (0, (4, 2))),
            ("bri", "BRI", "-"),
        ]:
            a.fill_between(z.year, z[c + "_lo"], z[c + "_hi"], color=GROUP_COLOR[nme], alpha=0.15, lw=0)
            a.plot(z.year, z[c], color=GROUP_COLOR[nme], ls=ls, lw=1.8)
        panel(a, l, NAME[k])
        a.set_ylabel(f"{k} per 100,000")
        a.set_xlim(1990, 2023)
        a.set_xticks([1990, 2000, 2010, 2023])
        a.yaxis.set_major_formatter(comma)
        a.grid(axis="y", color="#EEEEEE")
        src[l] = z[
            [
                "metric",
                "year",
                *[c + e for c in ("global_18grp", "bri", "nonbri") for e in ("", "_lo", "_hi")],
            ]
        ]
    fig.legend(
        handles=[
            Line2D([], [], color=GROUP_COLOR[n], ls=q, lw=2, label=t)
            for n, q, t in [
                ("BRI", "-", "BRI (151 locations)"),
                ("Non-BRI", (0, (4, 2)), "Non-BRI (53 locations)"),
                ("Global", (0, (1, 1.2)), "Global (204 locations)"),
            ]
        ],
        loc="lower center",
        ncol=3,
    )
    fig.tight_layout(rect=(0, 0.05, 1, 1), h_pad=2)
    save(fig, "Fig1_BRI_nonBRI_trends_1990_2023")
    source("Fig1", src)

# ------------------------------------------------------------------ maps
if not (GBD / "map_polygons.csv.gz").exists():
    print("Map polygons unavailable. Skipping Figure 2 and supplementary maps 2–4.")
elif any(want(k) for k in ("Fig2", "Supp2", "Supp3", "Supp4")):
    mp = pd.read_csv(GBD / "map_polygons.csv.gz", dtype={"group": str})
    t1 = TS("1_Location_rates")
    tid = t1.set_index("location_name").location_id["Trinidad and Tobago"]
    mp.loc[
        mp.region.isin(["Trinidad", "Tobago"]), "location_id"
    ] = tid  # the original base layer lacked this identifier
    assert set(t1.location_id) <= set(mp.location_id.dropna())
    # The China layer contains the Taiwan polygon (1-483). Geometry and drawing order are kept; the fill uses the GBD estimate for Taiwan (location 8).
    mp.loc[(mp.region == "China") & (mp.group == "1-483"), "location_id"] = 8
    PG = [
        (i, r == "China", q[["long", "lat"]].to_numpy())
        for (i, r, _), q in mp.sort_values("order", kind="stable").groupby(
            ["location_id", "region", "group"], dropna=False, sort=False
        )
    ]
    DEC = matplotlib.colors.LinearSegmentedColormap.from_list(
        "d", ["#FFF4E6", "#F3B98A", "#D2603A", "#8B0000"]
    )(np.linspace(0, 1, 10))
    INS = [
        ("Caribbean and Central America", (-92, -58), (5, 27)),
        ("Persian Gulf", (45, 58), (19, 31)),
        ("Balkan Peninsula", (12, 32), (35, 53)),
        ("Southeast Asia", (96, 127), (-11, 9)),
        ("West Africa", (-18, -2), (4, 19)),
        ("Eastern Mediterranean", (31, 38.5), (29, 37.5)),
        ("Northern Europe", (5, 30), (48, 61)),
    ]

    def draw(fig, gs, k, l):
        v = t1.set_index("location_id")[f"{k} 2023"]
        b = np.quantile(v, np.linspace(0, 1, 11))
        dec = pd.Series(np.clip(np.searchsorted(b, v, side="left") - 1, 0, 9), v.index)
        sub = gs.subgridspec(
            2,
            7,
            height_ratios=[4.3, 1],
            hspace=0.12,
            wspace=0.08,
            width_ratios=[(q[1][1] - q[1][0]) / (q[2][1] - q[2][0]) for q in INS],
        )

        def put(a, lw):
            for ch in (False, True):
                a.add_collection(
                    PolyCollection(
                        [p for i, c, p in PG if c == ch],
                        facecolors=[
                            DEC[dec[i]] if i in dec.index else "#F2F2F2" for i, c, p in PG if c == ch
                        ],
                        edgecolors="#4A4A4A",
                        linewidths=lw,
                    )
                )
            a.set_xticks([])
            a.set_yticks([])

        A = fig.add_subplot(sub[0, :])
        put(A, 0.25)
        A.set_xlim(-170, 190)
        A.set_ylim(-57, 86)
        A.set_aspect(1.15)
        A.axis("off")
        panel(A, l, f"{NAME[k]} ({k} per 100,000), 2023", y=1.0)
        f = (lambda x: f"{x:,.0f}") if k != "ASMR" else (lambda x: f"{x:,.1f}")
        A.legend(
            handles=[
                Patch(fc=DEC[i], ec="#4A4A4A", lw=0.4, label=f"{f(b[i])}–{f(b[i+1])}") for i in range(10)
            ]
            + [Patch(fc="#F2F2F2", ec="#4A4A4A", lw=0.4, label="Not in BRI set")],
            ncol=1,
            loc="lower left",
            bbox_to_anchor=(-0.02, 0),
            fontsize=7.5,
            labelspacing=0.3,
            title="Deciles of 151 locations",
            title_fontsize=8,
            alignment="left",
        )
        for j, (t, xl, yl) in enumerate(INS):
            q = fig.add_subplot(sub[1, j])
            put(q, 0.35)
            q.set_xlim(xl)
            q.set_ylim(yl)
            q.set_title(
                t.replace(" and ", "\nand ")
                .replace("Eastern ", "Eastern\n")
                .replace("Northern ", "Northern\n")
                .replace("Southeast ", "Southeast\n")
                .replace("Balkan ", "Balkan\n")
                .replace("Persian ", "Persian\n")
                .replace("West ", "West\n"),
                fontsize=7.5,
            )
            for sp in q.spines.values():
                sp.set_visible(True)
                sp.set_linewidth(0.6)
        return t1[["location_id", "location_name", f"{k} 2023"]].assign(decile=t1.location_id.map(dec) + 1)

    if want("Fig2"):
        fig = plt.figure(figsize=(11, 13.2))
        G = fig.add_gridspec(2, 1, hspace=0.1)
        src = {l: draw(fig, G[i], k, l) for i, (k, l) in enumerate([("ASIR", "a"), ("ASDR", "b")])}
        save(fig, "Fig2_Maps_ASIR_ASDR_2023")
        source("Fig2", src)
    for i, k in ((2, "ASPR"), (3, "ASMR"), (4, "ASDR")):
        if want(f"Supp{i}"):
            fig = plt.figure(figsize=(11, 6.5))
            G = fig.add_gridspec(1, 1)
            src = {"a": draw(fig, G[0], k, "a")}
            save(fig, f"SuppFig{i}_Map_{k}_2023")
            source(f"SuppFig{i}", src)

# ------------------------------------------------------------------ age structure
age_need = [k for k in ("Fig3", *[f"Supp{i}" for i in range(5, 12)]) if want(k)]
if age_need:
    B23 = regional(location_id=9999, year=2023, metric_id=[1, 3])
    B23 = B23[B23.age_name.isin(AGES18)]
    xx = np.arange(18)

    def agefmt(a):
        a.set_xticks(xx)
        a.set_xticklabels(AG, rotation=90, fontsize=7.5)
        a.set_xlim(-0.6, 17.6)

    def stack(a, M, col, share, lmin):
        M = M.div(M.sum(1), axis=0) * 100 if share else M
        bot = np.zeros(18)
        for c in M.columns:
            a.bar(xx, M[c], 0.82, bottom=bot, color=col[c], ec="white", lw=0.3)
            if share:
                rgb = matplotlib.colors.to_rgb(col[c])
                tc = "white" if 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2] < 0.58 else "#222222"
                for i, v in enumerate(M[c]):
                    if v >= lmin:
                        a.text(
                            i, bot[i] + v / 2, f"{v:.0f}", ha="center", va="center", fontsize=6.5, color=tc
                        )
            bot += M[c].values
        assert not share or np.allclose(bot, 100), "stack does not reach 100%"
        agefmt(a)
        a.yaxis.set_major_formatter(comma)
        if share:
            a.set_ylim(0, 100)

    def mat(k, lev):
        return (
            B23[(B23.measure_id == MID[k]) & (B23.sex_id == 3) & (B23.metric_id == 3) & (B23.level == lev)]
            .pivot_table(index="age_name", columns="cause_name", values="val")
            .loc[AGES18]
            .fillna(0)
        )

    l2m = lambda k: mat(k, 2).rename(columns=L2_SHORT)[list(L2_COLOR)]
    l2leg = [Patch(color=v, label=k) for k, v in L2_COLOR.items()]
    if want("Fig3"):
        age_sex = pd.read_csv(CORE / "bri_age_sex_2023.csv")
        fig = plt.figure(figsize=(11, 12.6))
        G = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.15, 1], hspace=0.36, wspace=0.26)
        src = {}
        for j, (k, l) in enumerate(zip(MID, "abcd")):
            sg = G[j // 2, j % 2].subgridspec(2, 1, hspace=0.1)
            a, b = fig.add_subplot(sg[0]), fig.add_subplot(sg[1])
            keep = []
            for q, (sx, dx) in enumerate([("Male", -0.21), ("Female", 0.21)]):
                z = age_sex[(age_sex.metric == k) & (age_sex.sex == sx)].set_index("age").loc[AG]
                N, R = [
                    z[[v, v + "_low", v + "_high"]].set_axis(["val", "lower", "upper"], axis=1)
                    for v in ("number", "rate")
                ]
                a.bar(xx + dx, N.val / 1e6, 0.4, color=SEX_COLOR[sx], alpha=0.85)
                a.errorbar(
                    xx + dx,
                    N.val / 1e6,
                    [(N.val - N.lower) / 1e6, (N.upper - N.val) / 1e6],
                    fmt="none",
                    ecolor="#333333",
                    lw=0.6,
                )
                b.plot(
                    xx,
                    R.val,
                    color=SEX_COLOR[sx],
                    lw=1.6,
                    ls="-" if q == 0 else (0, (4, 2)),
                    marker="o",
                    ms=2.6,
                )
                b.fill_between(xx, R.lower, R.upper, color=SEX_COLOR[sx], alpha=0.15, lw=0)
                keep.append(
                    pd.DataFrame(
                        dict(
                            metric=k,
                            sex=sx,
                            age=AG,
                            number=N.val.values,
                            number_low=N.lower.values,
                            number_high=N.upper.values,
                            rate=R.val.values,
                            rate_low=R.lower.values,
                            rate_high=R.upper.values,
                        )
                    )
                )
            agefmt(b)
            a.set_xticks([])
            a.set_xlim(-0.6, 17.6)
            a.set_ylabel("Number (millions)")
            b.set_ylabel("Rate per 100,000")
            b.yaxis.set_major_formatter(comma)
            panel(a, l, NAME[k])
            a.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:,g}"))
            src[l] = pd.concat(keep)
            if k in ("ASMR", "ASDR"):
                b.set_ylim(bottom=0)
        M = l2m("ASIR")
        for j, l in enumerate("ef"):
            a = fig.add_subplot(G[2, j])
            stack(a, M, L2_COLOR, bool(j), 4)
            a.set_ylabel(["Incidence rate per 100,000", "Share of incidence (%)"][j])
            a.set_xlabel("Age (years)")
            panel(a, l, ["Incidence by Level 2 cause", "Share by Level 2 cause"][j])
            src[l] = (M if not j else M.div(M.sum(1), axis=0) * 100).reset_index()
        fig.legend(
            handles=[
                Line2D([], [], color=SEX_COLOR["Male"], marker="s", ls="-", label="Male"),
                Line2D([], [], color=SEX_COLOR["Female"], marker="s", ls="--", label="Female"),
                *l2leg,
            ],
            loc="lower center",
            ncol=7,
            bbox_to_anchor=(0.5, 0.035),
        )
        save(fig, "Fig3_Age_sex_and_L2_causes_2023")
        source("Fig3", src)
    LEAD = [
        "#3399FF",
        "#E0284F",
        "#3DB37A",
        "#F5B067",
        "#A050DC",
        "#FFD91A",
        "#22228C",
        "#FF78C8",
        "#FF851B",
        "#2CA6A4",
        "#B8664A",
        "#5B8BB9",
        "#8CA252",
        "#A3161F",
    ]

    def twopanel(i, k, M, col, name, leg, nc, what, lm):
        fig, ax = plt.subplots(1, 2, figsize=(12, 5.2))
        for j, l in enumerate("ab"):
            stack(ax[j], M, col, bool(j), lm)
            ax[j].set_xlabel("Age (years)")
            panel(ax[j], l, [f"{RATE[k]} by {what}", f"Share by {what}"][j])
        ax[0].set_ylabel(f"{RATE[k]} per 100,000")
        ax[1].set_ylabel("Share (%)")
        fig.tight_layout(rect=(0, 0.05 + 0.035 * np.ceil(len(leg) / nc), 1, 1), w_pad=2)
        fig.legend(handles=leg, loc="lower center", ncol=nc, fontsize=8.5)
        save(fig, name)
        source(f"SuppFig{i}", {"a": M.reset_index(), "b": (M.div(M.sum(1), axis=0) * 100).reset_index()})

    for i, k in ((5, "ASPR"), (6, "ASMR"), (7, "ASDR")):
        if want(f"Supp{i}"):
            twopanel(i, k, l2m(k), L2_COLOR, f"SuppFig{i}_Age_L2_{k}_2023", l2leg, 5, "Level 2 cause", 4)
    for i, k in ((8, "ASIR"), (9, "ASPR"), (10, "ASMR"), (11, "ASDR")):
        if want(f"Supp{i}"):
            full = mat(k, 3)
            o = full.div(full.sum(1), axis=0).mean().sort_values(ascending=False).index
            M = full[o[:14]].copy()
            rest = f"Other Level 3 causes ({int((full[o[14:]].sum() > 0).sum())})"
            M[rest] = full[o[14:]].sum(1)
            M.columns = [short(c) for c in M]
            col = dict(zip(M.columns, LEAD + ["#D0D0D0"]))
            twopanel(
                i,
                k,
                M,
                col,
                f"SuppFig{i}_Age_L3_{k}_2023",
                [Patch(color=v, label=c) for c, v in col.items()],
                5,
                "Level 3 cause",
                5,
            )
            source(
                f"SuppFig{i}",
                {"a": full[o].reset_index(), "b": (full[o].div(full.sum(1), axis=0) * 100).reset_index()},
            )

# ------------------------------------------------------------------ rankings (box style of the template)


def ranks(k, name, key):
    rk = TS("30_Rankings_L2_L3")
    r = rk[rk.metric == k]
    n3 = int(r[r.level == "L3"]["rank"].max())
    fig, ax = plt.subplots(
        2,
        1,
        figsize=(10.5, 2.6 + 0.262 * (n3 + 5)),
        gridspec_kw=dict(height_ratios=[6.4, n3 + 1.6], hspace=0.07),
    )
    src = {}
    for a, lev, l, t in zip(
        ax, ("L2", "L3"), "ab", ("Level 2 causes", "Level 3 causes (colour = Level 2 group)")
    ):
        q = r[r.level == lev]
        W, X = 2.55, [0, 3.6, 7.2]
        mx = int(q["rank"].max())
        pos = {}
        for x, y in zip(X, (1990, 2013, 2023)):
            a.text(x + W / 2, 0.1, str(y), ha="center", va="bottom", fontsize=10.5, color=INK)
            for _, z in q[q.year == y].iterrows():
                g = L2_SHORT[z.cause] if lev == "L2" else PAR[z.cause]
                c = L2_COLOR[g]
                pos[z.cause, y] = (x, z["rank"])
                a.add_patch(
                    Rectangle(
                        (x, z["rank"] - 0.4),
                        W,
                        0.8,
                        fc=matplotlib.colors.to_rgba(c, 0.32),
                        ec=matplotlib.colors.to_rgba(c, 0.8),
                        lw=0.9,
                    )
                )
                a.text(
                    x + 0.07,
                    z["rank"],
                    f"{z['rank']:>2}  {g if lev == 'L2' else short(z.cause)}",
                    va="center",
                    fontsize=8,
                )
                v = z.asr
                a.text(
                    x + W - 0.06,
                    z["rank"],
                    f"{v:,.0f}"
                    if v >= 100
                    else f"{v:,.1f}"
                    if v >= 1
                    else f"{v:.2f}"
                    if v >= 0.01
                    else "<0.01",
                    va="center",
                    ha="right",
                    fontsize=7.2,
                    color="#333333",
                )
        for c in q.cause.unique():
            for y0, y1 in ((1990, 2013), (2013, 2023)):
                if (c, y0) in pos and (c, y1) in pos:
                    (x0, r0), (x1, r1) = pos[c, y0], pos[c, y1]
                    a.plot(
                        [x0 + W, x1], [r0, r1], color=L2_COLOR[L2_SHORT[c] if lev == "L2" else PAR[c]], lw=1.2
                    )
        a.set_xlim(-0.05, 9.8)
        a.set_ylim(mx + 0.6, -0.9)
        a.axis("off")
        a.text(-0.05, -0.75, f"{l}  {t}", fontsize=10, color=INK, va="bottom")
        src[l] = q
    fig.legend(
        handles=[Patch(fc=matplotlib.colors.to_rgba(c, 0.4), ec=c, label=n) for n, c in L2_COLOR.items()],
        loc="lower center",
        ncol=5,
        bbox_to_anchor=(0.5, 0.075 if n3 < 32 else 0.085),
    )
    save(fig, name)
    source(key, src)


if want("Fig4"):
    ranks("ASIR", "Fig4_Rankings_L2_L3_ASIR", "Fig4")
for i, k in ((12, "ASPR"), (13, "ASMR"), (14, "ASDR")):
    if want(f"Supp{i}"):
        ranks(k, f"SuppFig{i}_Rankings_L2_L3_{k}", f"SuppFig{i}")

# ------------------------------------------------------------------ three-period APC heat maps
def heat(k, name, key):
    h = pd.read_csv(QC / "APC_3periods_all_metrics.csv")
    h = h[h.metric == k]
    C = list(L2_COLOR)
    P = ["1990–2013", "2013–2019", "2019–2023"]
    cols = [(p, c) for p in P for c in C]
    W = h.pivot_table(index=["region", "location"], columns=["period", "cause"], values="APC").reindex(
        columns=cols
    )
    agg = W.loc["Aggregate"].loc[["BRI", *REG]]
    blocks = [("BRI and regions", agg)] + [(r, W.loc[r].sort_index()) for r in REG]
    lim = float(np.nanpercentile(abs(W.values), 95))
    lim = max(5, np.ceil(lim))
    norm = TwoSlopeNorm(0, -lim, lim)
    cut = [
        blocks[:1]
        + [b for b in blocks if b[0] == "Africa"]
        + [b for b in blocks if b[0] in ("Oceania", "South America")],
        [b for b in blocks if b[0] in ("Asia", "Europe", "North America")],
    ]
    nr = [sum(len(b) for _, b in c) + 1.8 * len(c) for c in cut]
    H = max(nr)
    fig, ax = plt.subplots(1, 2, figsize=(13, 0.155 * H + 1.5))
    letters = iter("abcdefg")
    src = {}
    for a, c in zip(ax, cut):
        y = 0.0
        a.set_xlim(-0.5, 15.9)
        a.set_ylim(H + 0.2, -2.2)
        a.axis("off")
        for i, p in enumerate(P):
            a.text(i * 5.2 + 2, -1.5, p, ha="center", fontsize=9, color=INK)
        for t, b in c:
            l = next(letters)
            a.text(
                -6.6,
                y + 0.55,
                f"{l}  {t}" + ("" if t.startswith("BRI") else f" ({len(b)})"),
                fontsize=9,
                color=INK,
                va="center",
            )
            src[l] = (
                b.copy().set_axis([f"{p} {q}" for p, q in b.columns], axis=1).reset_index(names="location")
            )
            for i in range(3):
                for j, q in enumerate(C):
                    a.text(
                        i * 5.2 + j,
                        y + 0.9,
                        q.replace("NTD+malaria", "NTD+mal."),
                        fontsize=5,
                        ha="center",
                        va="center",
                        color="#555555",
                    )
            y += 1.4
            for i in range(3):
                im = a.imshow(
                    np.ma.masked_invalid(b.values[:, i * 5 : i * 5 + 5]),
                    cmap="RdBu_r",
                    norm=norm,
                    extent=(i * 5.2 - 0.5, i * 5.2 + 4.5, y + len(b), y),
                    aspect="auto",
                    interpolation="nearest",
                )
                for r_, c_ in zip(*np.where(np.isnan(b.values[:, i * 5 : i * 5 + 5]))):
                    a.text(
                        i * 5.2 + c_,
                        y + r_ + 0.5,
                        "–",
                        fontsize=5.5,
                        ha="center",
                        va="center",
                        color="#777777",
                    )
            for r_, nme in enumerate(b.index):
                a.text(
                    -0.7,
                    y + r_ + 0.5,
                    nme.replace("Micronesia (Federated States of)", "Micronesia (Fed. States)")
                    .replace("Democratic Republic of the Congo", "DR Congo")
                    .replace("Lao People's Democratic Republic", "Lao PDR")
                    .replace("Bolivia (Plurinational State of)", "Bolivia")
                    .replace("Venezuela (Bolivarian Republic of)", "Venezuela")
                    .replace("Iran (Islamic Republic of)", "Iran")
                    .replace("Saint Vincent and the Grenadines", "St Vincent and Grenadines"),
                    fontsize=6.6,
                    ha="right",
                    va="center",
                )
            y += len(b) + 0.4
        a.set_xlim(-6.8, 15.2)
        a.set_ylim(H + 0.2, -2.2)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.055, wspace=0.04)
    cb = fig.colorbar(
        im, cax=fig.add_axes([0.33, 0.035, 0.34, 0.008]), orientation="horizontal", extend="both"
    )
    cb.set_label(f"Annual percentage change in {k} (% per year)")
    save(fig, name)
    source(key, src)


if want("Fig5"):
    heat("ASIR", "Fig5_APC_3periods_L2_ASIR", "Fig5")
for i, k in ((15, "ASPR"), (16, "ASMR"), (17, "ASDR")):
    if want(f"Supp{i}"):
        heat(k, f"SuppFig{i}_APC_3periods_L2_{k}", f"SuppFig{i}")

if want("Fig6"):
    from scipy import stats

    s = TS("25b_SDI_locations")
    fig, ax = plt.subplots(2, 2, figsize=(9.8, 8))
    src = {}
    cuts = json.loads((O / "A2_summary.json").read_text())["sdi_quintile_cuts"]
    for a, k, l in zip(ax.flat, MID, "abcd"):
        for c in cuts:
            a.axvline(c, color="#E3E3E3", lw=0.8, zorder=0)
        for g in REG:
            z = s[s.region_RBI == g]
            a.scatter(z.sdi, z[k], s=20, color=REG_COLOR[g], ec="white", lw=0.4, alpha=0.9)
        t = np.linspace(s.sdi.min(), s.sdi.max(), 200)
        a.plot(t, 10 ** np.polyval(np.polyfit(s.sdi, np.log10(s[k]), 3), t), color="#444444", ls="--", lw=1.2)
        a.set_yscale("log")
        a.yaxis.set_major_formatter(comma)
        a.yaxis.set_minor_formatter(comma if k in ("ASIR", "ASPR") else NullFormatter())
        a.tick_params(axis="y", which="minor", labelsize=7.5)
        r1, r2 = stats.pearsonr(s.sdi, s[k])[0], stats.pearsonr(s.sdi, np.log10(s[k]))[0]
        a.text(
            0.98,
            0.97,
            f"r = {r1:.2f}\nr (log$_{{10}}$) = {r2:.2f}".replace("-", "−"),
            transform=a.transAxes,
            ha="right",
            va="top",
            fontsize=8.5,
        )
        panel(a, l, NAME[k])
        a.set_ylabel(f"{k} per 100,000 (log scale)")
        a.set_xlabel("Socio-demographic Index, 2023")
        src[l] = s[["location_id", "location_name", "region_RBI", "sdi", "sdi_quintile", k]]
    n = s.region_RBI.value_counts()
    fig.legend(
        handles=[Line2D([], [], marker="o", ls="", color=REG_COLOR[g], label=f"{g} ({n[g]})") for g in REG],
        loc="lower center",
        ncol=6,
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=2)
    save(fig, "Fig6_SDI_and_ASRs_2023")
    source("Fig6", src)

MC = {"1990–2023": ("#C23B22", (0, (4, 2))), "2014–2023": ("#2A9D8F", (0, (1, 1.2)))}


def traj(a, o, f, base, red, yl):
    a.fill_between(o.year, o.lower, o.upper, color="#7F7F7F", alpha=0.25, lw=0)
    a.plot(o.year, o.value, color="#222222", lw=1.8)
    for m, (c, ls) in MC.items():
        z = f[f.model == m].sort_values("year")
        a.plot([2023, *z.year], [o.value.iloc[-1], *z.value], color=c, ls=ls, lw=1.8)
        a.fill_between(z.year, z.lower, z.upper, color=c, alpha=0.14, lw=0)
    if red:
        b = o[o.year == base].value.item()
        a.plot([base, 2030], [b, b * (1 - red)], color="#3B4A6B", lw=1.1, ls="-.")
        a.plot(2030, b * (1 - red), "*", ms=9, color="#3B4A6B", clip_on=False)
        a.text(
            2026.3,
            b * (1 - red),
            f"−{red:.0%} vs {base}",
            ha="right",
            va="center",
            fontsize=8,
            color="#3B4A6B",
        )
    a.set_xlim(1990, 2030.5)
    a.set_ylim(0)
    a.set_xticks([1990, 2000, 2010, 2020, 2030])
    a.set_ylabel(yl)
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:,g}"))
    cap = max(o.upper.max(), f[f.model == "2014–2023"].upper.max(), o.value.max()) * 1.55
    if f.upper.max() > cap:
        a.set_ylim(0, cap)
        a.text(2030.4, cap * 0.985, "PI clipped", fontsize=7, ha="right", va="top", color="#C23B22")


def trajleg(fig, red=True):
    h = [Line2D([], [], color="#222222", lw=2, label="GBD estimate (95% UI)")] + [
        Line2D([], [], color=c, ls=l, lw=2, label=f"Extrapolation of {m} (95% PI)")
        for m, (c, l) in MC.items()
    ]
    if red:
        h.append(Line2D([], [], color="#3B4A6B", ls="-.", marker="*", label="Relative-reduction reference"))
    fig.legend(handles=h, loc="lower center", ncol=4)


if want("Fig7") or want("Supp27"):
    z = TS("26c_Projection_series_ASIR").rename(columns={"proj": "value", "lo": "lower", "hi": "upper"})
    z["model"] = z.model.str.extract(r"\((.+)\)")[0].fillna("Observed")
    for key, name, L, refs in [
        (
            "Fig7",
            "Fig7_ASIR_trajectories_HIV_TB_malaria",
            ["HIV/AIDS", "Tuberculosis", "Malaria"],
            [(2010, 0.9), (2015, 0.8), (2015, 0.9)],
        ),
        (
            "Supp27",
            "SuppFig27_ASIR_trajectories_measles_hepatitis",
            ["Measles", "Acute hepatitis"],
            [(None, None)] * 2,
        ),
    ]:
        if not want(key):
            continue
        fig, ax = plt.subplots(1, len(L), figsize=(4.1 * len(L), 4))
        src = {}
        for a, dn, (b, r), l in zip(ax, L, refs, "abc"):
            q = z[z.disease == dn]
            traj(
                a,
                q[q.model == "Observed"].sort_values("year"),
                q[q.model != "Observed"],
                b,
                r,
                "ASIR per 100,000",
            )
            panel(a, l, dn)
            src[l] = q
        fig.tight_layout(rect=(0, 0.08 if len(L) == 3 else 0.14, 1, 1), w_pad=2)
        trajleg(fig, len(L) == 3) if len(L) == 3 else fig.legend(
            handles=[
                Line2D([], [], color="#222222", lw=2, label="GBD estimate (95% UI)"),
                *[
                    Line2D([], [], color=c, ls=s_, lw=2, label=f"Extrapolation of {m}")
                    for m, (c, s_) in MC.items()
                ],
            ],
            loc="lower center",
            ncol=3,
        )
        save(fig, name)
        source(key.replace("Supp", "SuppFig"), src)
if want("Supp26"):
    z = TS("26f_SDG_aligned_series")
    I = list(z.indicator.unique())
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.4))
    src = {}
    for a, i, l, (b, r), yl in zip(
        ax.flat,
        I,
        "abcd",
        [(2010, 0.9), (2010, 0.9), (2015, 0.8), (2015, 0.9)],
        [
            "New HIV infections (millions)",
            "Per 1000 uninfected population",
            "Per 100,000 population",
            "Per 1000 total population",
        ],
    ):
        q = z[z.indicator == i]
        traj(a, q[q.model == "Observed"], q[q.model != "Observed"], b, r, yl)
        panel(
            a,
            l,
            [
                "HIV: new infections",
                "HIV: SDG 3.3.1 denominator",
                "Tuberculosis: crude incidence rate",
                "Malaria: crude incidence rate",
            ]["abcd".index(l)],
        )
        src[l] = q
    fig.tight_layout(rect=(0, 0.05, 1, 1), h_pad=2, w_pad=2)
    trajleg(fig)
    save(fig, "SuppFig26_SDG_aligned_indicator_trajectories")
    source("SuppFig26", src)

if want("Supp20"):
    f, u, au, cr = (
        pd.read_csv(QC / "full_pipeline_global_L2_680.csv"),
        TS("20f_Cross_country_UI_calibration"),
        TS("20j_African_Union_summary"),
        TS("20k_BRI_nonBRI_ratio_UI_scenarios"),
    )
    MK = dict(zip(MID, ["#3B4A6B", "#2A9D8F", "#C23B22", "#E08B3A"]))
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
    a = ax[0, 0]
    C = list(L2_COLOR)
    for i, k in enumerate(MID):
        for j, c in enumerate(C):
            v = f[(f.metric == k) & (f.cause == c)].difference_pct
            y = j + (i - 1.5) * 0.19
            a.plot([v.min(), v.max()], [y, y], color=MK[k], lw=1.5)
            a.plot(v.median(), y, "o", color=MK[k], ms=4)
    a.set_yticks(range(5))
    a.set_yticklabels(C)
    a.invert_yaxis()
    a.axvline(0, color="#999999", lw=0.8)
    a.set_xlabel("Reconstructed − official global ASR (%)")
    panel(a, "a", "Global, five Level 2 causes, 1990–2023")
    a = ax[0, 1]
    RG = [
        "African Union",
        "Northern Africa",
        "Western Africa",
        "Central Africa",
        "Eastern Africa",
        "Southern Africa",
    ]
    for i, k in enumerate(MID):
        q = au[au.metric == k].set_index("region").loc[RG]
        a.barh(np.arange(6) + (i - 1.5) * 0.19, q.max_abs_ASR_difference_pct, 0.17, color=MK[k])
    a.set_yticks(range(6))
    a.set_yticklabels(RG)
    a.invert_yaxis()
    a.set_xlabel("Largest absolute ASR difference, 1990–2023 (%)")
    panel(a, "b", "GBD African regions, NTDs and malaria")
    a = ax[1, 0]
    for i, k in enumerate(MID):
        q = u[u.metric == k].set_index("cause").loc[C]
        y = np.arange(5) + (i - 1.5) * 0.19
        a.hlines(y, q.ratio_independent, q.ratio_perfect, color=MK[k], lw=1.2)
        a.plot(q.ratio_independent, y, "o", color=MK[k], ms=4.5)
        a.plot(q.ratio_perfect, y, "o", mfc="white", color=MK[k], ms=4.5)
    a.axvline(1, color="#999999", lw=0.8)
    a.set_yticks(range(5))
    a.set_yticklabels(C)
    a.invert_yaxis()
    a.set_xlabel("Width relative to the official global 95% UI")
    panel(a, "c", "Summing 204 countries: interval width")
    a.legend(
        handles=[
            Line2D([], [], marker="o", ls="", color="#555555", label="Independent countries"),
            Line2D([], [], marker="o", mfc="white", ls="", color="#555555", label="Perfect correlation"),
        ],
        loc="lower right",
        fontsize=8,
    )
    a = ax[1, 1]
    SC = list(cr.scenario.unique())
    lab = []
    for i, k in enumerate(["ASIR", "ASMR", "ASDR"]):
        for j, s in enumerate(SC):
            q = cr[(cr.metric == k) & (cr.scenario == s)].iloc[0]
            y = i * 3.8 + j
            a.plot([q.ratio_low, q.ratio_high], [y, y], color=MK[k], lw=1.6)
            a.plot(q.ratio, y, "s", color=MK[k], ms=5)
            lab.append((y, ["Independent", "Calibrated", "Perfect"][j]))
            a.text(2.42, y, f"{q.ratio:.2f} ({q.ratio_low:.2f}–{q.ratio_high:.2f})", va="center", fontsize=8)
    a.axvline(1, color="#999999", lw=0.8)
    a.set_xlim(0.6, 3.15)
    a.set_xticks([0.75, 1, 1.5, 2])
    a.set_yticks([q[0] for q in lab])
    a.set_yticklabels([q[1] for q in lab])
    a.invert_yaxis()
    a.set_xlabel("BRI / non-BRI rate ratio, 2023 (95% UI)")
    panel(a, "d", "Contrast under three dependence scenarios")
    fig.tight_layout(rect=(0, 0.045, 1, 1), h_pad=2, w_pad=2)
    fig.legend(handles=[Patch(color=v, label=k) for k, v in MK.items()], loc="lower center", ncol=4)
    save(fig, "SuppFig20_External_validation")
    source("SuppFig20", {"a": f, "b": au, "c": u, "d": cr})
