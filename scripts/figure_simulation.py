"""Figure S2 -- what a deposit would have to look like.

The study's finding is that no public deposit can answer the question. This
figure answers the question that raises: what would one need? Panel (a) shows
the estimator recovers a known effect, which is the precondition for reading
anything else here. Panels (b) and (c) give the requirement. Panel (d) places
the two real deposits against it.

Every number in this figure comes from synthetic data and none of it is an
estimate of a real habitat effect.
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

OUT = Path("results/simulation")
STYLE = yaml.safe_load(open("config/figures.yaml"))["style"]
PAL = STYLE["palette"]
CFG = yaml.safe_load(open("config/simulation.yaml"))
OVERLAP_C = {0.29: "#C2555A", 0.50: "#C9A227", 0.80: PAL["settlement"]}


def caption(ax, text):
    ax.text(0.0, -0.30, text, transform=ax.transAxes, fontsize=5.2,
            color="#50646C", va="top", ha="left", linespacing=1.45)


def main() -> int:
    rec = pd.read_parquet(OUT / "recover.parquet")
    des = pd.read_parquet(OUT / "design.parquet")

    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": STYLE["font_family"],
                         "font.size": STYLE["font_size_pt"]})
    fig = plt.figure(figsize=(STYLE["width_mm"] / 25.4, STYLE["height_mm"] / 25.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.95, wspace=0.42,
                  top=0.845, bottom=0.185, left=0.115, right=0.96)
    fig.suptitle("Figure S2 \u00b7 Synthetic deposits: what the comparison would require",
                 fontsize=9, fontweight="bold", y=0.955)
    fig.text(0.5, 0.905,
             "The estimator recovers a known effect, but no design in this grid detects a realistic one: "
             "at an effect\nthe size of He's own, 240 libraries at high host overlap still excludes zero "
             "in a third of replicates.\nAll data on this page are synthetic.",
             ha="center", va="center", fontsize=7.6, color="#1F3A44", wrap=True,
             bbox={"boxstyle": "round,pad=0.55", "facecolor": "#EEF3F5",
                   "edgecolor": "#BBD0D6", "linewidth": 0.7})

    # ---- (a) recovery ----------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    ax.text(-0.20, 1.06, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")
    betas = sorted(rec.beta_U_true.unique())
    for i, b in enumerate(betas):
        sub = rec[rec.beta_U_true == b]
        x = np.full(len(sub), b) + np.linspace(-0.055, 0.055, len(sub))
        ax.vlines(x, sub.beta_lo, sub.beta_hi, color="#9FB8C0", linewidth=0.45)
        ax.plot(x, sub.beta_mean, ".", color=PAL["settlement"], markersize=1.8)
    lim = [-0.1, 1.0]
    ax.plot(lim, lim, "--", color="#1F3A44", linewidth=0.8, zorder=5)
    ax.set_xlim(-0.12, 0.92)
    ax.set_xticks(betas)
    ax.set_xlabel("true habitat effect (logit)")
    ax.set_ylabel("posterior mean and 95% interval")
    cov = rec.groupby("beta_U_true").covered.mean()
    ax.set_title("the estimator recovers what generated the data",
                 fontsize=6.6, color="#1F3A44", loc="left", pad=3)
    caption(ax, "One bar per synthetic deposit at He's shape: 206 libraries,\n"
                "49 lineages, 18 hosts, full screening. Dashed line is equality.\n"
                "95% interval coverage "
                + ", ".join(f"{b:.2f}: {c:.0%}" for b, c in cov.items())
                + f", over {rec.replicate.nunique()} replicates.")

    # ---- (b) and (c) power by overlap -----------------------------------
    for k, (b, cell) in enumerate([(0.35, gs[0, 1]), (0.70, gs[1, 0])]):
        ax = fig.add_subplot(cell)
        ax.text(-0.20, 1.06, "bc"[k], transform=ax.transAxes, fontsize=9, fontweight="bold")
        sub = des[des.beta_U_true == b]
        for ov in sorted(sub.host_overlap_target.unique()):
            s = (sub[sub.host_overlap_target == ov]
                 .groupby("libraries_per_arm").excludes_zero.mean())
            ax.plot(s.index, s.values, "o-", color=OVERLAP_C.get(ov, "#777"),
                    markersize=2.6, linewidth=1.1,
                    label=f"overlap {ov:.0%}" + (" (He)" if ov == 0.29 else ""))
        ax.axhline(0.8, ls=":", color="#1F3A44", linewidth=0.8)
        ax.set_ylim(-0.03, 1.03)
        ax.set_xscale("log")
        ax.set_xticks(sorted(sub.libraries_per_arm.unique()))
        ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
        ax.get_xaxis().set_minor_formatter(plt.NullFormatter())
        ax.tick_params(axis="x", which="minor", length=2)
        ax.set_xlabel("libraries per arm")
        ax.set_ylabel("proportion excluding zero")
        delta = sub.delta_true.mean()
        ax.set_title(f"effect {b:.2f} on the logit (\u0394 \u2248 {delta:.3f} on probability)",
                     fontsize=6.6, color="#1F3A44", loc="left", pad=3)
        if k == 0:
            ax.legend(fontsize=5.2, frameon=False, loc="upper left")
        caption(ax, "Dotted line marks 80%. Host overlap is what gate G5 scores;\n"
                    "29% is He's realised value, which fails the 30% floor.\n"
                    "32 replicates per point.")

    # ---- (d) where the real deposits sit --------------------------------
    ax = fig.add_subplot(gs[1, 1])
    ax.text(-0.20, 1.06, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
    sub = des[des.beta_U_true == 0.35]
    piv = (sub.groupby(["host_overlap_target", "libraries_per_arm"])
              .excludes_zero.mean().unstack())
    im = ax.imshow(piv.values, aspect="auto", origin="lower", cmap="BuPu",
                   vmin=0, vmax=1)
    ax.set_xticks(range(len(piv.columns)), [str(c) for c in piv.columns])
    ax.set_yticks(range(len(piv.index)), [f"{i:.0%}" for i in piv.index])
    ax.set_xlabel("libraries per arm")
    ax.set_ylabel("host overlap")
    for (i, j), v in np.ndenumerate(piv.values):
        ax.text(j, i, f"{v:.0%}", ha="center", va="center", fontsize=5.0,
                color="white" if v > 0.55 else "#1F3A44")
    # The real deposits, placed by their own smaller arm and realised overlap.
    for label, n_arm, ov, dx, dy in [("He  83 libs, 29%", 83, 0.29, -42, -12),
                                      ("Xiang  7 libs, 96%", 7, 0.96, 6, 9)]:
        x = float(np.interp(np.log10(n_arm), np.log10(piv.columns.astype(float)),
                            np.arange(len(piv.columns))))
        y = float(np.interp(ov, piv.index.astype(float), np.arange(len(piv.index))))
        x = float(np.clip(x, -0.45, len(piv.columns) - 0.55))
        y = float(np.clip(y, -0.45, len(piv.index) - 0.55))
        ax.plot(x, y, "*", color="#C2555A", markersize=7, markeredgecolor="white",
                markeredgewidth=0.5, zorder=6)
        ax.annotate(label, (x, y), textcoords="offset points", xytext=(dx, dy),
                    fontsize=5.0, color="#C2555A", fontweight="bold")
    fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03).ax.tick_params(labelsize=5)
    ax.set_title("neither deposit reaches the region where it would work",
                 fontsize=6.6, color="#1F3A44", loc="left", pad=3)
    caption(ax, "Proportion excluding zero at an effect of 0.35 on the logit.\n"
                "Stars mark each real deposit's smaller arm and realised overlap,\n"
                "clipped to the grid edge where they fall outside it.")

    fig.text(0.5, 0.055,
             "SYNTHETIC DATA \u2014 generated by scripts/simulate_study.py from parameters in "
             "config/simulation.yaml.\nNo value on this page is an estimate of a real habitat effect.",
             ha="center", va="center", fontsize=5.6, color="#8A4B52", style="italic")

    path = OUT / "FigureS2_design.png"
    fig.savefig(path, dpi=STYLE.get("dpi", 400))
    fig.savefig(path.with_suffix(".pdf"))
    piv.to_parquet(OUT / "FigureS2_power_grid.parquet")
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
