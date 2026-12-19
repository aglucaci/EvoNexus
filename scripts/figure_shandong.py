"""Figure S1 -- Shandong, a third deposit with a non-built arm.

Says what the stratum-level data support and what carries it. The conclusion
is in the title of panel (b): the one contrast in this project that excludes
zero rests on a single pathogen, and removing it removes the effect.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.gridspec import GridSpec

OUT = Path("results/shandong_vector_surveillance")
STYLE = yaml.safe_load(open("config/figures.yaml"))["style"]
PAL = STYLE["palette"]
C = {"settlement": PAL["settlement"], "industrial": "#C9A227",
     "non_built": PAL["wild"]}
ORDER = ["settlement", "industrial", "non_built"]
NICE = {"settlement": "settlement", "industrial": "industrial",
        "non_built": "non-built\n(farmland + forest)"}


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def caption(ax, text):
    ax.text(0.0, -0.30, text, transform=ax.transAxes, fontsize=5.3,
            color="#50646C", va="top", ha="left", wrap=True)


def main() -> int:
    det = pd.read_parquet(OUT / "processed" / "shandong_table1_detections.parquet")
    sens = pd.read_parquet(OUT / "analysis" / "sensitivity.parquet")

    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": STYLE["font_family"],
                         "font.size": STYLE["font_size_pt"]})
    fig = plt.figure(figsize=(STYLE["width_mm"] / 25.4, STYLE["height_mm"] / 25.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.72, wspace=0.42,
                  top=0.845, bottom=0.155, left=0.11, right=0.96)
    fig.suptitle("Figure S1 \u00b7 Shandong: a non-built arm, and what carries it",
                 fontsize=9, fontweight="bold", y=0.955)
    fig.text(0.5, 0.905,
             "A third deposit, published as habitat strata rather than libraries, is the only one "
             "with a non-built arm. Its habitat\ndifference excludes zero \u2014 and disappears when "
             "hantavirus alone is removed.",
             ha="center", va="center", fontsize=7.6, color="#1F3A44", wrap=True,
             bbox={"boxstyle": "round,pad=0.55", "facecolor": "#EEF3F5",
                   "edgecolor": "#BBD0D6", "linewidth": 0.7})

    # (a) every cell, three states made visible
    ax = fig.add_subplot(gs[0, 0])
    ax.text(-0.18, 1.06, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")
    paths = sorted(det.pathogen.unique())
    y = np.arange(len(paths))
    w = 0.26
    # `settlement` covers two published strata (rural and urban residential),
    # so the cells are summed here exactly as the model pools them.
    agg = (det.groupby(["habitat", "pathogen"])
              .agg(n_screened=("n_screened", "sum"),
                   n_positive=("n_positive", "sum"),
                   untested=("detection", lambda s: (s == "unassessable").all()))
              .reset_index())
    for i, h in enumerate(ORDER):
        sub = agg[agg.habitat == h].set_index("pathogen")
        rates, los, his, miss = [], [], [], []
        for p in paths:
            r = sub.loc[p]
            if bool(r.untested):
                rates.append(np.nan)
                los.append(np.nan)
                his.append(np.nan)
                miss.append(paths.index(p))
                continue
            k, n = float(r.n_positive), float(r.n_screened)
            rates.append(100 * k / n)
            lo, hi = wilson(k, n)
            los.append(100 * lo)
            his.append(100 * hi)
        off = (i - 1) * w
        ax.barh(y + off, rates, height=w, color=C[h], label=NICE[h].split("\n")[0])
        tops = getattr(ax, "_wilson_tops", [])
        for yy, lo, hi in zip(y + off, los, his):
            if not np.isnan(lo):
                ax.plot([lo, hi], [yy, yy], color="#33444A", linewidth=0.7)
                tops.append((hi, yy))
        ax._wilson_tops = tops
        for m in miss:
            ax.text(0.15, m + off, "not tested", fontsize=4.6, va="center",
                    ha="left", color="#8A3324", style="italic")
    ax.set_yticks(y)
    ax.set_yticklabels([p.replace(" ", "\n", 1) for p in paths], fontsize=4.8)
    ax.invert_yaxis()
    ax.set_xlabel("Animals positive (%), with 95% Wilson interval")
    ax.set_title("Every cell has a denominator", pad=14, fontsize=7)
    XMAX = 15.0
    over = [(hi, yy) for hi, yy in getattr(ax, "_wilson_tops", []) if hi > XMAX]
    ax.set_xlim(0, XMAX)
    # Inside the axes the legend sat on top of the Wilson intervals, which run
    # the full width of the panel. Above the axes it covers nothing.
    ax.legend(frameon=False, fontsize=4.8, loc="lower center",
              bbox_to_anchor=(0.5, 1.005), ncols=3, handlelength=1.1,
              columnspacing=1.4, borderpad=0.0)
    if over:
        word = "interval extends" if len(over) == 1 else "intervals extend"
        ax.text(XMAX, len(paths) - 0.5, f"{len(over)} {word} past {XMAX:.0f}%",
                fontsize=4.3, ha="right", va="bottom", color="#8A3324", style="italic")
    caption(ax, "The authors published positives, the number screened, and one\n"
                "explicit 'no testing was conducted'. That last cell is carried as\n"
                "unassessable and dropped, never read as a zero.")

    # (b) the contrast, and the sensitivity that undoes it
    ax = fig.add_subplot(gs[0, 1])
    ax.text(-0.18, 1.06, "b", transform=ax.transAxes, fontsize=9, fontweight="bold")
    rows = sens.sort_values("variant", key=lambda s: s != "all pathogens (primary)")
    yy = np.arange(len(rows))
    span = max(abs(rows.low.min()), abs(rows.high.max())) or 1.0
    ax.axvspan(-span * 0.012, span * 0.012, color="#9AA7AD", alpha=0.25, zorder=0)
    ax.axvline(0, color="#5A6B72", linewidth=0.9, linestyle="--", zorder=1)
    for i, (_, r) in enumerate(rows.iterrows()):
        col = C["settlement"] if r.crosses_zero else C["non_built"]
        ax.plot([r.low, r.high], [i, i], linewidth=2.6, color=col, alpha=0.5,
                solid_capstyle="round", zorder=2)
        ax.plot([r.difference], [i], "o", markersize=4.4, color=col, zorder=3)
        ax.annotate("includes zero" if r.crosses_zero else "excludes zero",
                    (r.low, i), fontsize=4.6, va="bottom", ha="left",
                    xytext=(0, 5), textcoords="offset points", color=col,
                    annotation_clip=False)
    ax.set_yticks(yy)
    SHORT = {
        "all pathogens (primary)": "all pathogens\n(primary)",
        "drop Hantavirus": "drop\nhantavirus",
        "drop the two all-zero pathogens": "drop the two\nall-zero pathogens",
        "urban residential only as settlement": "urban residential\nas settlement",
        "rural residential only as settlement": "rural residential\nas settlement",
    }
    ax.set_yticklabels([SHORT.get(v, v) for v in rows.variant], fontsize=4.8)
    ax.invert_yaxis()
    ax.set_xlabel("settlement \u2212 non-built, in detection probability")
    ax.set_title("Remove hantavirus and the effect goes", fontsize=7)
    ax.margins(y=0.22)
    caption(ax, "Negative means settlement is LOWER, the opposite of the\n"
                "urbanisation hypothesis. The primary row's interval reaches\n"
                "to within 2\u00d710\u207b\u2076 of zero, so it is a hair from crossing even\n"
                "before the pathogen is dropped.")

    # (c) screening effort -- the denominators behind panel a
    ax = fig.add_subplot(gs[1, 0])
    ax.text(-0.18, 1.06, "c", transform=ax.transAxes, fontsize=9, fontweight="bold")
    piv = det.pivot_table(index="habitat_published", values="n_screened",
                          aggfunc="sum").reindex(
        ["Rural residential areas", "Urban residential areas",
         "Key industries", "Other habitats"])
    cols = [C["settlement"], C["settlement"], C["industrial"], C["non_built"]]
    ax.bar(range(len(piv)), piv.n_screened, color=cols)
    for i, v in enumerate(piv.n_screened):
        ax.text(i, v, f"{int(v):,}", ha="center", va="bottom", fontsize=5.2)
    ax.set_xticks(range(len(piv)))
    ax.set_xticklabels([s.replace(" areas", "").replace(" ", "\n")
                        for s in piv.index], fontsize=5)
    ax.set_ylabel("Animal-screenings, summed over pathogens")
    ax.set_title("The settlement arm is mostly rural", fontsize=7)
    caption(ax, "Urban residential contributes 324 screenings against rural\n"
                "residential's 5,284. 'Settlement' here is therefore carried by\n"
                "village housing, not by city blocks.")

    # (d) the driver, on its own
    ax = fig.add_subplot(gs[1, 1])
    ax.text(-0.18, 1.06, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
    hv = det[det.pathogen == "Hantavirus"].set_index("habitat_published").reindex(
        ["Rural residential areas", "Urban residential areas",
         "Key industries", "Other habitats"])
    rates = 100 * hv.n_positive / hv.n_screened
    ax.bar(range(len(hv)), rates, color=cols)
    for i, (k, n, r) in enumerate(zip(hv.n_positive, hv.n_screened, rates)):
        lo, hi = wilson(float(k), float(n))
        ax.plot([i, i], [100 * lo, 100 * hi], color="#33444A", linewidth=0.8)
        ax.text(i, 100 * hi, f"{int(k)}/{int(n)}", ha="center", va="bottom",
                fontsize=5.0)
    ax.set_xticks(range(len(hv)))
    ax.set_xticklabels([s.replace(" areas", "").replace(" ", "\n")
                        for s in hv.index], fontsize=5)
    ax.set_ylabel("Hantavirus positive (%)")
    ax.set_title("Hantavirus is the whole signal", fontsize=7)
    caption(ax, "9.6% in farmland and forest against 0 of 90 in urban housing.\n"
                "Field-dwelling Apodemus agrarius is the known HFRS reservoir, so\n"
                "this is a statement about one reservoir's habitat, not about\n"
                "urbanisation across pathogens.")

    figs = OUT / "report" / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(figs / f"FigureS1_shandong.{ext}", dpi=STYLE["dpi"],
                    bbox_inches="tight")
    print("wrote", figs / "FigureS1_shandong.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
