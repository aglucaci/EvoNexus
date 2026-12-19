"""Figure generation.

Each figure declares its required artifacts. When one is missing, the figure
is still written — as a clearly labelled placeholder naming what is absent —
so a reader can never mistake a gap for a result. Synthetic runs are
watermarked across every panel.
"""

from __future__ import annotations

import textwrap
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec

from sieve.core.io import write_json, write_table
from sieve.qc.gates import binding_margin, format_margin
from sieve.reporting.artifacts import ArtifactStore

MM = 1 / 25.4


def _apply_style(style: dict[str, Any]) -> None:
    plt.rcParams.update(
        {
            "font.size": style.get("font_size_pt", 7),
            "font.family": "sans-serif",
            "font.sans-serif": style.get("font_family", ["DejaVu Sans"]),
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "savefig.bbox": "tight",
            "figure.dpi": 150,
        }
    )


def _new_figure(style: dict[str, Any]) -> plt.Figure:
    return plt.figure(
        figsize=(style.get("width_mm", 180) * MM, style.get("height_mm", 200) * MM)
    )


def _grid(fig: plt.Figure, hspace: float = 0.55, wspace: float = 0.40) -> GridSpec:
    """A 2x2 grid that leaves room for the takeaway band and panel captions.

    The gap between the rows is sized for a three-line caption and no more.
    An earlier version reserved enough for six, which left a band of empty
    paper across the middle of every figure and shrank the panels that carry
    the actual evidence.
    """
    return GridSpec(2, 2, figure=fig, hspace=hspace, wspace=wspace,
                    top=0.845, bottom=0.145, left=0.105, right=0.965)


def _takeaway(fig: plt.Figure, text: str) -> None:
    """The figure's single conclusion, in plain language, above the panels.

    A reader who takes nothing else from the figure should take this. It is
    deliberately a sentence rather than a label: the panels already carry the
    labels, and what was missing was what they add up to.
    """
    fig.text(0.5, 0.905, text, ha="center", va="center", fontsize=7.6,
             color="#1F3A44", wrap=True,
             bbox={"boxstyle": "round,pad=0.55", "facecolor": "#EEF3F5",
                   "edgecolor": "#BBD0D6", "linewidth": 0.7})


def _caption(ax: plt.Axes, text: str, lead: str | None = None,
             lead_color: str = "#3B6EA5") -> None:
    """What this panel means, under the panel, in words not jargon.

    Sits close under the axis so it reads as that panel's caption rather than
    as a stray paragraph. ``wrap`` is deliberately off: these strings carry
    their own line breaks, and matplotlib's wrapping ignores them and then
    overruns the panel below.

    ``lead`` is a short bold headline for the panel -- a count a reader should
    take away. It goes here rather than beside the title, where it printed on
    top of the title and neither string could be read.
    """
    y = -0.235
    if lead:
        ax.text(0.0, y, lead, transform=ax.transAxes, fontsize=6.2,
                fontweight="bold", color=lead_color, va="top", ha="left")
        y -= 0.062
    ax.text(0.0, y, text, transform=ax.transAxes, fontsize=5.4,
            color="#50646C", va="top", ha="left", linespacing=1.5)


def _panel_label(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.12, 1.08, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="top", ha="left")


def _watermark(fig: plt.Figure, text: str) -> None:
    fig.text(0.5, 0.5, text, fontsize=22, color="#D62828", alpha=0.16,
             ha="center", va="center", rotation=30, zorder=1000)


def _not_generated(fig: plt.Figure, title: str, missing: list[str],
                   would_show: str | None = None,
                   requires: list[str] | None = None) -> None:
    """A figure that could not be drawn, laid out as deliberately as one that could.

    An absent figure is a finding in this project, not an accident, so the page
    says what the figure would have answered, what was missing, and what would
    produce it. A bare "NOT GENERATED" tells a reader only that something broke.
    """
    fig.clf()
    ax = fig.add_subplot(111)
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.text(0.5, 0.965, title, ha="center", va="top", fontsize=10,
            fontweight="bold")
    if would_show:
        ax.text(0.5, 0.905, would_show, ha="center", va="top", fontsize=7.4,
                color="#1F3A44", wrap=True,
                bbox={"boxstyle": "round,pad=0.55", "facecolor": "#EEF3F5",
                      "edgecolor": "#BBD0D6", "linewidth": 0.7})

    box_top, box_bottom = 0.76, 0.26
    ax.add_patch(plt.Rectangle((0.10, box_bottom), 0.80, box_top - box_bottom,
                               transform=ax.transAxes, facecolor="#FBFBFA",
                               edgecolor="#C9C9C9", linewidth=0.8,
                               linestyle=(0, (4, 3)), zorder=0))
    ax.text(0.5, box_top - 0.05, "NOT GENERATED", ha="center", va="center",
            fontsize=13, color="#B4503C", fontweight="bold")
    ax.text(0.5, box_top - 0.10, "because the inputs it needs do not exist",
            ha="center", va="center", fontsize=7, color="#50646C", style="italic")

    # matplotlib's wrap=True wraps to the figure, not to this box, so long
    # entries ran out past the dashed border. Wrap them here instead.
    def bullets(y: float, items: list[str]) -> float:
        for item in items:
            wrapped = textwrap.wrap(item, width=86) or [item]
            ax.text(0.175, y, "\u2013", ha="left", va="top", fontsize=6.8,
                    color="#3A3A3A")
            ax.text(0.195, y, "\n".join(wrapped), ha="left", va="top",
                    fontsize=6.8, color="#3A3A3A", linespacing=1.45)
            y -= 0.030 + 0.027 * len(wrapped)
        return y

    y = box_top - 0.17
    ax.text(0.16, y, "Missing", ha="left", va="top", fontsize=7.2,
            fontweight="bold", color="#1F3A44")
    y = bullets(y - 0.042, missing)

    if requires:
        y -= 0.030
        ax.text(0.16, y, "What would produce it", ha="left", va="top",
                fontsize=7.2, fontweight="bold", color="#1F3A44")
        y = bullets(y - 0.042, requires)

    ax.text(0.5, 0.05,
            "No sample size, interval or conclusion is shown because none was computed.",
            ha="center", va="center", fontsize=7, style="italic", color="#555555")


def _save(fig: plt.Figure, out_dir: Path, name: str, style: dict[str, Any]) -> list[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    for fmt in style.get("formats", ["pdf"]):
        path = out_dir / f"{name}.{fmt}"
        fig.savefig(path, format=fmt, dpi=style.get("dpi", 400))
        written.append(str(path))
    plt.close(fig)
    return written


# ---------------------------------------------------------------------------
# Figure 1 — sampling structure
# ---------------------------------------------------------------------------
# Figure 1 — the result
# ---------------------------------------------------------------------------
#: How each deposit is named on a figure. A directory name is an identifier,
#: not a label: a reader should see whose data this is without a key.
DISPLAY_NAMES = {
    "he2022_game_animals": "He 2022 \u00b7 game animals",
    "wuhan_shenzhen_megacities": "Xiang 2026 \u00b7 Wuhan\u2013Shenzhen",
    "shandong_vector_surveillance": "Sun 2024 \u00b7 Shandong",
    "xin2025_guangdong": "Xin 2025 \u00b7 Guangdong",
}


#: What each gate actually checks. A reader cannot be expected to carry
#: "G5" in their head, and a figure that needs a key is a figure that failed.
GATE_NAMES = {
    "G1": "identifiers",
    "G2": "biological\nstructure",
    "G3": "detection\nvalidity",
    "G4": "exposure",
    "G5": "overlap",
    "G6": "sample\ndependence",
    "G7": "viral\nclassification",
}


#: The exclusion waterfall's stage names, shortened for an axis. The full
#: wording stays in the source table, which is what anyone checking reads.
STAGE_SHORT = {
    "Single documented host species": "Single host\nspecies",
    "Eligible viral lineages": "Eligible\nlineages",
    "Source records": "Source\nrecords",
    "Known habitat": "Known\nhabitat",
    "Assessable cells": "Assessable\ncells",
}


def _abbrev_species(name: str) -> str:
    """``Arctonyx collaris`` -> ``A. collaris``.

    Full binomials rotated on an x axis run down into the panel caption. The
    y axis of the same matrix carries them in full, so nothing is lost.
    """
    parts = str(name).split()
    if len(parts) >= 2 and parts[0][:1].isalpha():
        return f"{parts[0][0]}. {' '.join(parts[1:])}"
    return str(name)


def _pretty_variant(name: str) -> str:
    """A configuration key is not a label; a reader should not decode one."""
    return str(name).replace("_", " ")


def _dataset_label(store: ArtifactStore) -> str:
    meta = store.matrix_metadata() or {}
    name = meta.get("dataset") or (store.qc() or {}).get("dataset")
    key = str(name) if name else Path(store.root).name
    return DISPLAY_NAMES.get(key, key.replace("_", " "))



def _deposit_colour(palette: dict[str, Any], i: int) -> str:
    """The colour of the i-th deposit.

    Panels used ``settlement`` for the first deposit and ``wild`` for every
    other one, which made the second and third indistinguishable as soon as
    the figures stopped being a two-deposit comparison.
    """
    cycle = palette.get("deposits") or [palette.get("settlement", "#B4503C"),
                                        palette.get("wild", "#2F6B5E")]
    return str(cycle[i % len(cycle)])


def _as_stores(compare: Sequence[ArtifactStore] | ArtifactStore | None
               ) -> list[ArtifactStore]:
    """Accept one store, several, or none; callers used to pass a single one."""
    if compare is None:
        return []
    if isinstance(compare, ArtifactStore):
        return [compare]
    return [s for s in compare if s is not None]


def _all_stores(store: ArtifactStore,
                compare: Sequence[ArtifactStore] | ArtifactStore | None
                ) -> list[ArtifactStore]:
    """The primary deposit first, then the others, in the order given."""
    return [store, *_as_stores(compare)]


def _overall_contrast(store: ArtifactStore) -> dict[str, Any] | None:
    table = store.contrast()
    if table is None or not len(table):
        return None
    row = table[table["quantity"].astype(str).str.contains("standardized difference")]
    if not len(row):
        return None
    r = row.iloc[0]
    exposed, reference = store.contrast_levels()
    return {"dataset": _dataset_label(store), "exposed": exposed, "reference": reference,
            "mean": float(r["mean"]), "low": float(r["hdi_95_low"]),
            "high": float(r["hdi_95_high"]),
            "p_direction": float(r.get("p_direction_positive", float("nan")))}


def figure1(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    """The finding, stated before the evidence for it.

    Both deposits appear in every panel where both have a value: a one-column
    version of this figure would read as a one-deposit study rather than as
    the comparison this project is.
    """
    stores = _all_stores(store, compare)
    results = [r for r in (_overall_contrast(s) for s in stores) if r]
    if not results:
        fig = _new_figure(style)
        _not_generated(fig, "Figure 1: the result", ["habitat contrast"])
        return {"figure": "Figure1", "status": "not_generated",
                "missing": ["habitat contrast"],
                "files": _save(fig, out_dir, "Figure1", style), "source_tables": {}}

    palette = style.get("palette", {})
    fig = _new_figure(style)
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}

    # (a) the contrasts against zero -- the headline
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    frame = pd.DataFrame(results)
    y = np.arange(len(frame))
    # A shaded band at zero, so "the interval touches no difference" is
    # something a reader sees rather than something they measure by eye.
    span = max(abs(frame["high"].max()), abs(frame["low"].min())) or 1.0
    ax.axvspan(-span * 0.012, span * 0.012, color="#9AA7AD", alpha=0.25, zorder=0)
    ax.axvline(0.0, color="#5A6B72", linewidth=0.9, linestyle="--", zorder=1)
    for i, r in enumerate(results):
        crosses = r["low"] <= 0 <= r["high"]
        colour = (palette.get("settlement", "#B4503C") if crosses
                  else palette.get("wild", "#2F6B5E"))
        ax.plot([r["low"], r["high"]], [i, i], linewidth=2.6, color=colour,
                solid_capstyle="round", alpha=0.45, zorder=2)
        ax.plot([r["mean"]], [i], marker="o", markersize=5, color=colour, zorder=3)
        ax.annotate("includes zero" if crosses else "excludes zero",
                    (r["low"], i), fontsize=5, va="bottom", ha="left",
                    xytext=(0, 6), textcoords="offset points",
                    color=colour, annotation_clip=False)
    ax.set_yticks(y)
    ax.set_yticklabels(
        [f"{r['dataset']}\n{_pretty_variant(r['exposed'])} vs "
         f"{_pretty_variant(r['reference'])}" for r in results], fontsize=5.5)
    ax.invert_yaxis()
    ax.set_xlabel("Difference in detection probability")
    n_cross = sum(1 for r in results if r["low"] <= 0 <= r["high"])
    n_excl_a = len(results) - n_cross
    ax.set_title(
        "No contrast excludes zero" if not n_excl_a
        else f"{n_excl_a} of {len(results)} contrasts "
             f"{'excludes' if n_excl_a == 1 else 'exclude'} zero",
        fontsize=7)
    widest = max((r["high"] - r["low"]) for r in results)
    narrowest = min((r["high"] - r["low"]) for r in results)
    scale_note = ""
    if narrowest > 0 and widest / narrowest >= 10:
        scale_note = ("\nOne shared linear axis: the narrowest interval here is "
                      f"{widest / narrowest:.0f}x narrower than the\nwidest, so read "
                      "the printed number, not the width, for the smallest.")
    _caption(ax, "Each line is the range of habitat differences the data support.\n"
                 "A line touching the dashed zero mark means 'no difference' is\n"
                 "still among the values consistent with the data." + scale_note)
    for i, r in enumerate(results):
        ax.annotate(f"{r['mean']:.4f}", (r["mean"], i), fontsize=5.5, ha="center",
                    va="top", xytext=(0, -7), textcoords="offset points",
                    annotation_clip=False, fontweight="bold")
    ax.margins(y=0.35)
    sources["Figure1a_result"] = frame

    # (b) gate outcomes, with the margin by which each failure failed
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    rows, margins, all_margins, labels = [], [], [], []
    for s in stores:
        qc = s.qc() or {}
        gates = qc.get("gates") or []
        if not gates:
            continue
        labels.append(_dataset_label(s))
        rows.append({g["gate_id"]: g["status"] for g in gates})
        # The margin by which a failing gate missed. A traffic light says a
        # gate failed; the margin says whether it was a near miss or a
        # structural one, which is what decides whether more data would help.
        margins.append({g["gate_id"]: binding_margin(g.get("margins") or [])
                        for g in gates})
        all_margins.append({g["gate_id"]: (g.get("margins") or []) for g in gates})
    if rows:
        gate_ids = sorted({k for r in rows for k in r})
        codes = {"pass": 0, "warn": 1, "fail": 2}
        grid = np.array([[codes.get(r.get(g, "warn"), 1) for g in gate_ids] for r in rows])
        ax.imshow(grid, aspect="auto", cmap=ListedColormap(
            [palette.get("wild", "#2F6B5E"), "#C9A227", palette.get("settlement", "#B4503C")]),
            vmin=0, vmax=2)
        ax.set_xticks(range(len(gate_ids)))
        ax.set_xticklabels(
            [f"{g}\n{GATE_NAMES.get(g, '')}".rstrip() for g in gate_ids],
            fontsize=4.4, linespacing=1.25)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=5.5)
        margin_rows: list[dict[str, Any]] = []
        for i in range(grid.shape[0]):
            for j, gate_id in enumerate(gate_ids):
                status = "pass warn fail".split()[grid[i, j]]
                margin = margins[i].get(gate_id) if i < len(margins) else None
                if margin is None:
                    ax.text(j, i, status, ha="center", va="center",
                            fontsize=4.5, color="white")
                    continue
                # A passing gate's margin is uninformative clutter; only the
                # cells that stopped the analysis carry their number.
                ax.text(j, i, status, ha="center", va="bottom", fontsize=4.5,
                        color="white", fontweight="bold")
                ax.text(j, i, format_margin(margin, multiline=True),
                        ha="center", va="top", fontsize=4.0, color="white",
                        linespacing=1.25)
                # The cell has room for one number; the table keeps every
                # count a gate failed on, so nothing is lost by choosing.
                for m in all_margins[i].get(gate_id, []):
                    if m["passed"]:
                        continue
                    margin_rows.append({
                        "dataset": labels[i], "gate_id": gate_id, "status": status,
                        "criterion": m["label"], "value": m["value"],
                        "bound": m["bound"], "direction": m["direction"],
                        "shown_in_panel": m is margin})
        sources["Figure1b_gates"] = pd.DataFrame(rows, index=labels).reset_index()
        if margin_rows:
            sources["Figure1b_margins"] = pd.DataFrame(margin_rows)
    else:
        ax.axis("off")
    n_gated = len(rows)
    n_admissible = sum(1 for r in rows if "fail" not in r.values())
    if not n_admissible:
        count = "Neither" if n_gated == 2 else "No"
        verb = "deposit is" if n_gated == 2 else "deposit passes"
        title = f"Quality gates: {count} {verb} admissible" if n_gated == 2 \
            else f"Quality gates: {count} {verb}"
    else:
        title = (f"Quality gates: {n_admissible} of {n_gated} "
                 f"deposit{'s' if n_gated != 1 else ''} admissible")
    ax.set_title(title, fontsize=7)
    _caption(ax, "Seven checks run before any model is fitted. A failing cell carries\n"
                 "the value it reached and the bound it had to clear \u2014 where a gate\n"
                 "fails on several counts, the one it misses by most. A near miss can\n"
                 "then be told from a structural gap. One red cell stops the primary\n"
                 "model: panel a was produced only by overriding that stop.")

    # (c) which arms each deposit actually holds, against the target estimand
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    # A deposit with no library-level matrix (one published as habitat strata)
    # has nothing on a "libraries" axis. It used to get an empty dict here,
    # which drew no bars but still claimed a legend entry.
    arms: dict[str, dict[str, int]] = {}
    arm_colour: dict[str, str] = {}
    for i, s in enumerate(stores):
        meta = (s.matrix_metadata() or {}).get("summary") or {}
        by_habitat = {str(k): int(v) for k, v in
                      (meta.get("libraries_by_habitat") or {}).items()}
        if not by_habitat:
            continue
        label = _dataset_label(s)
        arms[label] = by_habitat
        arm_colour[label] = _deposit_colour(palette, i)
    absent_from_c = [_dataset_label(s) for s in stores
                     if _dataset_label(s) not in arms]
    levels = sorted({lv for d in arms.values() for lv in d})
    if levels:
        width = 0.8 / max(len(arms), 1)
        for i, (name, counts) in enumerate(arms.items()):
            ax.bar(np.arange(len(levels)) + i * width,
                   [counts.get(lv, 0) for lv in levels], width=width, label=name,
                   color=arm_colour[name])
        ax.set_xticks(np.arange(len(levels)) + width * (len(arms) - 1) / 2)
        ax.set_xticklabels(levels, fontsize=5.5, rotation=20, ha="right")
        ax.legend(frameon=False, fontsize=5)
        # Asserted in the text before; a deposit that did hold both poles
        # would have gone unnoticed.
        both = [n for n, c in arms.items()
                if c.get("settlement", 0) > 0 and c.get("wild", 0) > 0]
        note = ("Target estimand is settlement versus wild;\n"
                + ("no deposit holds both arms." if not both
                   else f"{len(both)} of {len(arms)} hold both arms."))
        ax.text(0.97, 0.97, note, transform=ax.transAxes, fontsize=5.5,
                color="#B4503C" if not both else "#2F6B5E",
                va="top", ha="right")
        sources["Figure1c_arms"] = pd.DataFrame(arms).fillna(0).reset_index()
    else:
        ax.axis("off")
    ax.set_ylabel("Libraries")
    ax.set_title("Which arms exist where", fontsize=7)
    arms_caption = ("The question asks about settlement against wild. Each deposit\n"
                    "holds one pole and something near the other, so each answers a\n"
                    "nearby question instead of the one posed.")
    if absent_from_c:
        arms_caption += ("\n" + ", ".join(absent_from_c)
                         + (" is" if len(absent_from_c) == 1 else " are")
                         + " not shown: published as strata, not libraries.")
    _caption(ax, arms_caption)

    # (d) how little survives
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    drew = False
    # Bars with the loss at each step called out: a line on a log axis made
    # the single large drop look like the gentle slope of the rest.
    width = 0.8 / max(len(stores), 1)
    stages: list[str] = []
    for i, s_ in enumerate(stores):
        w = s_.waterfall()
        if w is None or not len(w):
            continue
        stages = [str(x) for x in w["stage"]]
        cells = list(w["cells"])
        colour = _deposit_colour(palette, i)
        ax.bar(np.arange(len(cells)) + i * width, cells, width=width,
               label=_dataset_label(s_), color=colour)
        kept = cells[-1] / cells[0] if cells and cells[0] else float("nan")
        # Anchored above the bar in axes-fraction space rather than at the
        # bar's own height: on a log axis the shorter deposit's label landed
        # under the axis and was clipped.
        ax.annotate(f"{kept:.0%} kept", (len(cells) - 1 + i * width, cells[-1]),
                    fontsize=5.2, ha="center", va="bottom", fontweight="bold",
                    xytext=(0, 4), textcoords="offset points", color=colour,
                    annotation_clip=False)
        sources[f"Figure1d_exclusions_{i}"] = w
        drew = True
    if drew:
        ax.set_xticks(np.arange(len(stages)) + width * (len(stores) - 1) / 2)
        ax.set_xticklabels([STAGE_SHORT.get(s, s) for s in stages],
                           rotation=0, ha="center", fontsize=4.6,
                           linespacing=1.25)
        ax.set_yscale("log")
        # Minor decade labels (2x10^3, 6x10^3, ...) crowd a short axis for no
        # gain; the bars carry their own counts in the source table.
        ax.get_yaxis().set_minor_formatter(plt.NullFormatter())
        ax.legend(frameon=False, fontsize=5)
    else:
        ax.axis("off")
    ax.set_ylabel("Assessable cells (log scale)")
    ax.set_title("What survives to the model", fontsize=7)
    _caption(ax, "Records are dropped at each step, mostly for having no habitat\n"
                 "label. Nothing dropped here is counted as a negative: an untested\n"
                 "library is missing, not a zero.")

    # Every count in this band is computed. Each was once a hard-coded word --
    # "neither", "both" -- and each became false the moment a third deposit
    # joined the figure.
    n = len(results)
    crossing = sum(1 for r in results if r["low"] <= 0 <= r["high"])
    excluding = n - crossing
    dep = "deposit" if n == 1 else "deposits"

    first = (f"All {n} {dep} give a habitat difference whose 95% credible "
             "interval contains zero"
             if crossing == n else
             f"{crossing} of {n} {dep} give a habitat difference whose 95% "
             f"credible interval contains zero, and {excluding} "
             f"{'does' if excluding == 1 else 'do'} not")
    second = (f"{n_gated} of them face the quality gates that decide whether the "
              "comparison is admissible at all, and "
              + ("none passes" if not n_admissible
                 else f"{n_admissible} passes") + "."
              if n_gated else
              "None of them reaches the quality gates that decide admissibility.")
    both_arms = [r for r in results
                 if {r["exposed"], r["reference"]} == {"settlement", "wild"}]
    third = ("No deposit holds both arms of the settlement-versus-wild question."
             if not both_arms else
             f"{len(both_arms)} of {n} hold both arms of the "
             "settlement-versus-wild question.")

    fig.suptitle("Figure 1 \u00b7 The result", fontsize=9, y=0.975)
    _takeaway(fig, f"{first}. {second} {third}")
    gated_note = ("Every gated deposit is stopped by a critical quality gate; "
                  "the posteriors shown were fitted under \u2010\u2010despite-gates "
                  "and are not released estimates.")
    if n_gated < n:
        ungated = n - n_gated
        gated_note += (f" {ungated} deposit"
                       + ("" if ungated == 1 else "s")
                       + " published as strata "
                       + ("does" if ungated == 1 else "do")
                       + " not go through those gates.")
    fig.text(0.5, 0.012, gated_note, ha="center", fontsize=5.5,
             style="italic", color="#555555")
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))

    return {"figure": "Figure1", "status": "ok",
            "files": _save(fig, out_dir, "Figure1", style), "source_tables": sources,
            "n": {"datasets": len(results)}}


# ---------------------------------------------------------------------------
def figure2(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    sites = store.canonical("sites")
    libs = store.canonical("libraries")
    hosts = store.canonical("hosts")
    waterfall = store.waterfall()
    frame = store.analysis_frame()

    missing = [n for n, v in (("sites", sites), ("libraries", libs), ("hosts", hosts),
                              ("exclusion waterfall", waterfall)) if v is None or not len(v)]
    fig = _new_figure(style)
    if missing:
        _not_generated(fig, "Figure 2: Sampling structure", missing)
        return {"figure": "Figure2", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure2", style), "source_tables": {}}

    palette = style.get("palette", {})
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}

    # (a) geography
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    per_site = libs.groupby("site_id").size().rename("n_libraries").reset_index()
    geo = sites.merge(per_site, on="site_id", how="left").fillna({"n_libraries": 0})
    exposed, reference = store.contrast_levels()
    placed = geo.dropna(subset=["longitude", "latitude"])
    placed = placed[np.isfinite(placed["longitude"]) & np.isfinite(placed["latitude"])]
    if len(placed):
        for habitat, colour in ((exposed, palette.get("settlement", "#B4503C")),
                                (reference, palette.get("wild", "#2F6B5E")),
                                ("unknown", palette.get("light", "#C9C9C9"))):
            sub = placed[placed["habitat"] == habitat]
            if not len(sub):
                continue
            ax.scatter(sub["longitude"], sub["latitude"], s=6 + 2.2 * sub["n_libraries"],
                       c=colour, alpha=0.8, edgecolors="white", linewidths=0.4,
                       label=habitat)
        ax.set_xlabel("Longitude")
        ax.set_ylabel("Latitude")
        ax.set_title("Sampling sites (point area = libraries)", fontsize=7)
        ax.legend(frameon=False, fontsize=6, loc="best")
        _caption(ax, "Where the libraries came from. If one habitat sits entirely in one\n"
                     "place, habitat and place cannot be told apart.")
    else:
        # Blank axes with invented limits read as a plotting failure. Say what
        # is absent, and what follows from its absence.
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color("#C9C9C9")
            spine.set_linestyle((0, (3, 3)))
        ax.text(0.5, 0.60, "No coordinates published", ha="center", va="center",
                transform=ax.transAxes, fontsize=8, fontweight="bold",
                color=palette.get("settlement", "#B4503C"))
        ax.text(0.5, 0.42,
                f"{len(geo)} sites, none with usable\nlongitude and latitude",
                ha="center", va="center", transform=ax.transAxes, fontsize=6.4,
                color="#50646C")
        ax.set_title("Sampling sites", fontsize=7)
        _caption(ax, "Without coordinates, habitat and place cannot be told apart by\n"
                     "inspection, and gate G6's spatial check cannot run. The deposit's\n"
                     "sites are named but not located.")
    sources["Figure2d_sites"] = geo

    # (b) host x habitat overlap
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    merged = libs.merge(hosts[["host_id", "host_species_resolved"]], on="host_id", how="left")
    merged = merged.merge(sites[["site_id", "habitat"]], on="site_id", how="left")
    overlap = pd.crosstab(
        merged["host_species_resolved"].fillna("unknown"), merged["habitat"].fillna("unknown")
    )
    for col in (exposed, reference):
        if col not in overlap.columns:
            overlap[col] = 0
    overlap = overlap.sort_values([exposed, reference], ascending=False).head(14)
    display = overlap[[c for c in (exposed, reference, "unknown") if c in overlap.columns]]
    ax.imshow(display.to_numpy(), aspect="auto", cmap="Greys")
    ax.set_xticks(range(display.shape[1]))
    ax.set_xticklabels(display.columns, rotation=30, ha="right")
    ax.set_yticks(range(display.shape[0]))
    # Species present at both poles are the ones the contrast can actually use.
    # Marking them turns the caption's rule into something visible at a glance.
    shared = [bool(overlap.loc[sp, exposed] > 0 and overlap.loc[sp, reference] > 0)
              for sp in display.index]
    ax.set_yticklabels([f"  {sp}" for sp in display.index],
                       fontsize=5.5, style="italic")
    for label, ok in zip(ax.get_yticklabels(), shared):
        label.set_color(palette.get("accent", "#3B6EA5") if ok else "#8A8A8A")
    # The marker was a U+25CF in the label text. Helvetica.ttc is a font
    # collection whose italic face has no such glyph, so it printed as the
    # missing-glyph box. A plotted point needs no font at all.
    ax.plot([-0.62] * sum(shared),
            [i for i, ok in enumerate(shared) if ok],
            "o", markersize=2.2, color=palette.get("accent", "#3B6EA5"),
            clip_on=False, zorder=5)
    n_shared = sum(shared)
    for i in range(display.shape[0]):
        for j in range(display.shape[1]):
            v = int(display.iat[i, j])
            ax.text(j, i, str(v), ha="center", va="center", fontsize=5,
                    color="white" if v > display.to_numpy().max() * 0.55 else "black")
    ax.set_title("Libraries per host species and habitat", fontsize=7)
    # Four lines plus a lead ran past the gap the grid reserves and into the
    # title of the panel below. Three lines fit.
    _caption(ax, "The panel that decides whether this is a fair comparison. A dotted\n"
                 "species has libraries in both habitats and can be compared across\n"
                 "them; one in a single column gives only a between-species difference.",
             lead=f"{n_shared} of {len(shared)} species at both poles",
             lead_color=palette.get("accent", "#3B6EA5"))
    sources["Figure2b_overlap"] = overlap.reset_index()

    # (c) sequencing effort
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    depth = merged.copy()
    depth["log10_effective_depth"] = np.log10(
        pd.to_numeric(depth["effective_depth"], errors="coerce").clip(lower=1)
    )
    groups, labels, colours = [], [], []
    for habitat, colour in ((exposed, palette.get("settlement", "#B4503C")),
                            (reference, palette.get("wild", "#2F6B5E"))):
        values = depth.loc[depth["habitat"] == habitat, "log10_effective_depth"].dropna()
        if len(values):
            groups.append(values.to_numpy())
            labels.append(habitat)
            colours.append(colour)
    if groups:
        parts = ax.violinplot(groups, showextrema=False, widths=0.75)
        for body, colour in zip(parts["bodies"], colours):
            body.set_facecolor(colour)
            body.set_alpha(0.55)
        for i, values in enumerate(groups, start=1):
            ax.scatter(np.full(len(values), i) + np.random.default_rng(0).normal(0, 0.035, len(values)),
                       values, s=2, color="black", alpha=0.35, zorder=3)
        ax.set_xticks(range(1, len(labels) + 1))
        ax.set_xticklabels(labels)
    ax.set_ylabel("log₁₀ effective depth (reads)")
    ax.set_title("Sequencing effort by habitat", fontsize=7)
    _caption(ax, "Deeper sequencing finds more viruses regardless of habitat. If the arm with\nmore detections is also the shallower one, depth is working against the\nresult rather than producing it.")
    sources["Figure2c_depth"] = depth[["library_id", "habitat", "tissue_group",
                                       "effective_depth", "log10_effective_depth"]]

    # (d) exclusion waterfall
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    wf = waterfall.copy()
    ax.barh(range(len(wf)), wf["cells"], color=palette.get("neutral", "#4A4A4A"), alpha=0.85)
    ax.set_yticks(range(len(wf)))
    ax.set_yticklabels(wf["stage"], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("Library × lineage cells")
    for i, (cells, libs_n) in enumerate(zip(wf["cells"], wf["libraries"])):
        ax.text(cells, i, f" {int(cells):,} ({int(libs_n)} lib.)", va="center", fontsize=5.5)
    ax.set_title("From source records to modelled cells", fontsize=7)
    _caption(ax, "Every row the deposit published, and what remains after each requirement.\nDropped rows are treated as unknown, never as absences.")
    sources["Figure2a_exposure"] = wf

    n_cells = len(frame) if frame is not None else None
    fig.suptitle("Figure 2 \u00b7 Is the comparison admissible?", fontsize=9, y=0.975)
    _takeaway(fig, (
        "Whether a habitat contrast can be estimated is settled by the sampling "
        "design, before any model is fitted: enough libraries at both poles, and "
        "the same host species on both sides. Where those fail, no amount of "
        "modelling recovers the comparison."))
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))

    return {
        "figure": "Figure2",
        "status": "ok",
        "files": _save(fig, out_dir, "Figure2", style),
        "source_tables": sources,
        "n": {"libraries": len(libs), "sites": len(sites),
              "modelled_cells": n_cells},
    }


# ---------------------------------------------------------------------------
# Figure 2 — habitat inference
# ---------------------------------------------------------------------------
def figure3(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    contrast = store.contrast()
    draws = store.contrast_draws()
    by_family = store.contrast_by_family()
    raw = store.raw_rates()

    missing = [n for n, v in (("habitat contrast", contrast), ("contrast draws", draws),
                              ("raw detection rates", raw)) if v is None or not len(v)]
    fig = _new_figure(style)
    if missing:
        _not_generated(fig, "Figure 3: how the estimate is built", missing)
        return {"figure": "Figure3", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure3", style), "source_tables": {}}

    palette = style.get("palette", {})
    exposed, reference = store.contrast_levels()
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}
    ladder_lead: str | None = None

    # (a) raw rates
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    for i, (habitat, colour) in enumerate(
        ((exposed, palette.get("settlement", "#B4503C")),
         (reference, palette.get("wild", "#2F6B5E")))
    ):
        values = raw.loc[raw["habitat"] == habitat, "detection_rate"].dropna()
        if not len(values):
            continue
        rng = np.random.default_rng(1)
        ax.scatter(np.full(len(values), i) + rng.normal(0, 0.06, len(values)), values,
                   s=4, color=colour, alpha=0.6)
        ax.hlines(values.mean(), i - 0.25, i + 0.25, color="black", linewidth=1.2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([exposed, reference])
    ax.set_ylabel("Per-library detection rate")
    ax.set_title("Unadjusted detections", fontsize=7)
    _caption(ax, "What the raw data look like before any adjustment. Differences here mix the\nhabitat effect with whatever else differed between the two groups.")
    sources["Figure3a_raw"] = raw

    # (b) standardized predictions
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    for colour, column, label in (
        (palette.get("settlement", "#B4503C"), "p_settlement", exposed),
        (palette.get("wild", "#2F6B5E"), "p_wild", reference),
    ):
        if column in draws:
            ax.hist(draws[column], bins=40, color=colour, alpha=0.6, label=label, density=True)
    ax.set_xlabel("Standardized detection probability")
    ax.set_ylabel("Posterior density")
    ax.legend(frameon=False, fontsize=6)
    ax.set_title("Standardized to a common sampling design", fontsize=7)
    _caption(ax, "The same two groups asked again for one shared population at a new site and\na new batch. Overlap between the two curves is the uncertainty that panel c\nreports as an interval.")
    sources["Figure3b_standardized"] = draws

    # (c) contrast overall and by family
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    rows: list[dict[str, Any]] = []
    overall = contrast[contrast["quantity"].str.contains("standardized difference")]
    if len(overall):
        r = overall.iloc[0]
        rows.append({"label": "Overall", "mean": r["mean"],
                     "low": r["hdi_95_low"], "high": r["hdi_95_high"]})
    if by_family is not None and len(by_family):
        for _, r in by_family.sort_values("mean").iterrows():
            rows.append({"label": r.get("virus_family", r["quantity"]), "mean": r["mean"],
                         "low": r["hdi_95_low"], "high": r["hdi_95_high"]})
    forest = pd.DataFrame(rows)
    y = np.arange(len(forest))
    ax.errorbar(forest["mean"], y,
                xerr=[forest["mean"] - forest["low"], forest["high"] - forest["mean"]],
                fmt="o", markersize=3, linewidth=0.9, color=palette.get("neutral", "#4A4A4A"))
    ax.axvline(0.0, color="#999999", linewidth=0.7, linestyle="--")
    ax.set_yticks(y)
    ax.set_yticklabels(forest["label"], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel(f"{exposed.capitalize()} \u2212 {reference} (probability difference)")
    ax.set_title("Posterior contrast, 95% HDI", fontsize=7)
    ax.text(0.0, -0.30,
            "Family rows re-express one habitat coefficient at each family's "
            "baseline:\nthey are not independent tests, and share a p_direction.",
            transform=ax.transAxes, fontsize=5, color="#555555", va="top")
    sources["Figure3c_contrast"] = forest

    # (d) model ladder: does structure earn its place, and is it site or habitat?
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    comparison = store.model_comparison()
    if comparison is not None and len(comparison):
        order = comparison.sort_values("model")
        y = np.arange(len(order))
        ax.errorbar(order["elpd_loo"], y, xerr=order["se"], fmt="o", markersize=3,
                    linewidth=0.9, color=palette.get("neutral", "#4A4A4A"))
        ax.set_yticks(y)
        ax.set_yticklabels(order["model"], fontsize=6)
        ax.invert_yaxis()
        # The step from M2 to M3 is the habitat term; M1 to M2 is site alone.
        gains = {m: e for m, e in zip(order["model"], order["elpd_loo"])}
        if "M2" in gains and "M3" in gains:
            # Printed as the caption's lead, not as free text at -0.26, where
            # it landed on top of the caption's first line.
            ladder_lead = (
                # U+2192 is not in the figure font and printed as a missing
                # glyph box; "to" says the same thing in every font.
                f"site alone (M1 to M2): "
                f"{gains.get('M2', 0) - gains.get('M1', 0):+.1f} ELPD   ·   "
                f"habitat (M2 to M3): {gains['M3'] - gains['M2']:+.1f} ELPD")
        sources["Figure3d_ladder"] = comparison
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Model comparison not generated", ha="center", va="center",
                fontsize=7, color="#B4503C")
    ax.set_xlabel("ELPD (PSIS-LOO), higher is better")
    ax.set_title("Does the structure earn its place?", fontsize=7)
    _caption(ax, "Each rung adds structure to the model. A rung that moves the\n"
                 "score right predicts held-out data better. If site alone moved it\n"
                 "as far as habitat, the signal would be geography, not habitat.",
             lead=ladder_lead, lead_color="#50646C")

    _takeaway(fig, (
        "Raw detection rates are confounded by which species, tissues and sites "
        "were sampled. Standardization re-asks the question for one common "
        "population, and the model ladder shows whether habitat earns its place "
        "once geography is already accounted for."))
    fig.suptitle("Figure 3 \u00b7 How the estimate is built",
                 fontsize=9, y=0.98)
    # At y=0.022 this printed across the last line of panel c's caption.
    fig.text(0.5, 0.008,
             "Observational association standardized to a common sampling distribution; "
             "not a causal effect of urbanization.",
             ha="center", fontsize=5.5, style="italic", color="#555555")
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))

    return {"figure": "Figure3", "status": "ok",
            "files": _save(fig, out_dir, "Figure3", style), "source_tables": sources,
            "n": {"posterior_draws": len(draws)}}


# ---------------------------------------------------------------------------
# Figure 4 — what could explain it away
# ---------------------------------------------------------------------------
def figure4(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    """Each restriction removes one explanation; panel d names the ones that
    could not be run at all.

    A sensitivity figure that silently omits the analyses it could not perform
    overstates the ones it could, so `not estimable` rows get a panel rather
    than a footnote.
    """
    sensitivity = store.sensitivity()
    overall = _overall_contrast(store)
    if sensitivity is None or not len(sensitivity) or overall is None:
        missing = [n for n, v in (("sensitivity table", sensitivity),
                                  ("habitat contrast", overall))
                   if v is None or (hasattr(v, "__len__") and not len(v))]
        fig = _new_figure(style)
        _not_generated(fig, "Figure 4: what could explain it away", missing)
        return {"figure": "Figure4", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure4", style), "source_tables": {}}

    palette = style.get("palette", {})
    exposed, reference = store.contrast_levels()
    accent = palette.get("accent", "#3B6EA5")
    fig = _new_figure(style)
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {"Figure4a_sensitivity": sensitivity}

    ok_rows = sensitivity[sensitivity["status"] == "ok"].copy()
    absent = sensitivity[sensitivity["status"] != "ok"].copy()

    # Panel a used only the primary deposit, so a reader comparing robustness
    # across deposits had to hold three figures side by side. Every deposit
    # with a sensitivity table now appears, tagged with its own name.
    all_stores = _all_stores(store, compare)
    pooled: list[pd.DataFrame] = []
    for i, s in enumerate(all_stores):
        table = s.sensitivity()
        if table is None or not len(table):
            continue
        part = table[table["status"] == "ok"].copy()
        if not len(part):
            continue
        part["dataset"] = _dataset_label(s)
        part["colour"] = _deposit_colour(palette, i)
        pooled.append(part)
    pooled_rows = (pd.concat(pooled, ignore_index=True) if pooled
                   else ok_rows.assign(dataset=_dataset_label(store),
                                       colour=accent))

    def _against_baseline(ax, variant: str, title: str, table_key: str) -> None:
        """One restriction beside the unrestricted estimate."""
        row = ok_rows[ok_rows["variant"].astype(str) == variant]
        entries = [("unrestricted", overall["mean"], overall["low"], overall["high"])]
        if len(row):
            r = row.iloc[0]
            entries.append((variant, float(r["mean_difference"]),
                            float(r["hdi_low"]), float(r["hdi_high"])))
        y = np.arange(len(entries))
        means = [e[1] for e in entries]
        ax.errorbar(means, y,
                    xerr=[[m - e[2] for m, e in zip(means, entries)],
                          [e[3] - m for m, e in zip(means, entries)]],
                    fmt="o", markersize=3.5, linewidth=1.0, color=accent)
        ax.axvline(0.0, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_yticks(y)
        ax.set_yticklabels([_pretty_variant(e[0]) for e in entries], fontsize=6)
        # Two rows in a tall panel otherwise sit pinned to its top and bottom
        # edges, which reads as missing data. Pad the axis so they group.
        ax.set_ylim(len(entries) - 0.5 + 0.9, -0.5 - 0.9)
        ax.set_xlabel(f"{exposed.capitalize()} \u2212 {reference}")
        ax.set_title(title, fontsize=7)
        _caption(ax, "If the restricted estimate sits near the unrestricted one,\n"
                     "this explanation does not account for the result.")
        if len(entries) == 2:
            sources[table_key] = pd.DataFrame(
                entries, columns=["variant", "mean", "low", "high"])
        else:
            ax.text(0.02, 0.1, f"{variant} not estimable", transform=ax.transAxes,
                    fontsize=5.5, color="#B4503C")

    # (a) everything, against zero
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    if len(pooled_rows):
        y = np.arange(len(pooled_rows))
        for i, (_, r) in enumerate(pooled_rows.iterrows()):
            ax.errorbar([r["mean_difference"]], [i],
                        xerr=[[r["mean_difference"] - r["hdi_low"]],
                              [r["hdi_high"] - r["mean_difference"]]],
                        fmt="s", markersize=3, linewidth=0.9, color=r["colour"])
        ax.axvline(0.0, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_yticks(y)
        # The separator cannot sit inside the f-string on this Python.
        sep = " \u00b7 "
        ax.set_yticklabels(
            [str(d).split(sep)[0] + sep + _pretty_variant(v)
             for d, v in zip(pooled_rows["dataset"], pooled_rows["variant"])],
            fontsize=4.8)
        for label, colour in zip(ax.get_yticklabels(), pooled_rows["colour"]):
            label.set_color(colour)
        # A rule between deposits, so the groups read as groups.
        changes = [i for i in range(1, len(pooled_rows))
                   if pooled_rows["dataset"].iloc[i] != pooled_rows["dataset"].iloc[i - 1]]
        for i in changes:
            ax.axhline(i - 0.5, color="#DDDDDD", linewidth=0.6)
        ax.invert_yaxis()
        sources["Figure4a_sensitivity"] = pooled_rows.drop(columns=["colour"])
    else:
        ax.axis("off")
    ax.set_xlabel("Exposed \u2212 reference, in detection probability")
    n_dep_a = pooled_rows["dataset"].nunique() if len(pooled_rows) else 0
    ax.set_title(f"Every variant that could be fitted, {n_dep_a} deposits"
                 if n_dep_a > 1 else "Every variant that could be fitted",
                 fontsize=7)
    _caption(ax, "Each row changes one assumption: how sceptical the prior is, or\n"
                 "which rows the model may use. Rows that stay close to one another\n"
                 "mean the answer does not hinge on that assumption. Each deposit is\n"
                 "against its own poles, so compare within a colour, not across.")

    # (b) and (c): the two restrictions that matter most
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    _against_baseline(ax, "overlap_only",
                      "Is it a between-species comparison?", "Figure4b_overlap")

    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    _against_baseline(ax, "depth_matched",
                      "Is it sequencing effort?", "Figure4c_depth")

    # (d) what could not be run, and why
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("#C9C9C9")
        spine.set_linestyle((0, (3, 3)))
    if len(absent):
        lines = [f"{_pretty_variant(r['variant'])}: "
                 f"{r.get('reason') or 'not estimable'}"
                 for _, r in absent.iterrows()]
        sources["Figure4d_absent"] = absent
    else:
        lines = ["every declared restriction was estimable"]
    ax.text(0.5, 0.74, "Not estimable", fontsize=8.5, va="center", ha="center",
            weight="bold", color=palette.get("settlement", "#B4503C"),
            transform=ax.transAxes)
    y = 0.60
    for line in lines:
        wrapped = textwrap.wrap(line, width=44) or [line]
        ax.text(0.5, y, "\n".join(wrapped), fontsize=6.4, va="top", ha="center",
                color="#3A3A3A", transform=ax.transAxes, linespacing=1.5)
        y -= 0.07 * len(wrapped) + 0.04
    _caption(ax, "An omitted analysis is not a passed one. These are named so the\n"
                 "panels above are not read as covering them: a restriction that\n"
                 "leaves no data cannot rule anything in or out.")

    fig.suptitle("Figure 4 \u00b7 What could explain it away?", fontsize=9, y=0.975)
    _takeaway(fig, (
        "Each row re-fits the same contrast with one rival explanation removed. "
        "An estimate that moves little is not explained by the thing that was "
        "removed; an estimate that cannot be fitted at all is named in panel d "
        "rather than left out."))
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))

    return {"figure": "Figure4", "status": "ok",
            "files": _save(fig, out_dir, "Figure4", style), "source_tables": sources,
            "n": {"variants": len(sensitivity)}}


# ---------------------------------------------------------------------------
# Figure 3 — connectivity
# ---------------------------------------------------------------------------
def figure6(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    conn = store.connectivity()
    meta = store.connectivity_metadata()
    perm = store.connectivity_permutation()
    frame = store.analysis_frame()

    missing = [n for n, v in (("connectivity", conn), ("connectivity metadata", meta))
               if v is None or (hasattr(v, "__len__") and not len(v))]
    fig = _new_figure(style)
    if missing:
        _not_generated(fig, "Figure 6: Cross-host connectivity", missing)
        return {"figure": "Figure6", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure6", style), "source_tables": {}}

    palette = style.get("palette", {})
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}

    # (a) host-virus bipartite structure
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    if frame is not None and len(frame):
        counts = (
            frame[frame["y"] > 0]
            .groupby(["host_species", "virus_family"]).size()
            .rename("n").reset_index()
        )
        pivot = counts.pivot(index="host_species", columns="virus_family", values="n").fillna(0)
        im = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="Greys")
        ax.set_xticks(range(pivot.shape[1]))
        ax.set_xticklabels(pivot.columns, rotation=40, ha="right", fontsize=5)
        ax.set_yticks(range(pivot.shape[0]))
        ax.set_yticklabels(pivot.index, fontsize=5, style="italic")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label("detections", fontsize=5)
        sources["Figure6a_bipartite"] = pivot.reset_index()
    ax.set_title("Observed host × viral family detections", fontsize=7)
    _caption(ax, "Raw positive counts, before any adjustment. Dark cells are as much a\n"
                 "record of which species were sampled hardest as of which viruses\n"
                 "they carry; panel b is the version that holds sampling fixed.")

    # (b) connectivity matrix
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    habitat = "settlement" if "settlement" in (meta.get("matrices") or {}) else next(
        iter(meta.get("matrices") or {"none": None})
    )
    matrices = (meta.get("matrices") or {}).get(habitat)
    if matrices:
        hosts = matrices["hosts"]
        C = np.asarray(matrices["mean"], dtype=float)
        im = ax.imshow(C, cmap="magma")
        ax.set_xticks(range(len(hosts)))
        ax.set_xticklabels([_abbrev_species(h) for h in hosts], rotation=40,
                           ha="right", fontsize=4.8, style="italic")
        ax.set_yticks(range(len(hosts)))
        ax.set_yticklabels(hosts, fontsize=5, style="italic")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label(
            "expected shared lineages", fontsize=5
        )
        sources["Figure6b_matrix"] = pd.DataFrame(C, index=hosts, columns=hosts).reset_index()
    ax.set_title(f"Posterior C(i,j) — {habitat}", fontsize=7)
    _caption(ax, "Expected lineages two hypothetical libraries, one per species, would\n"
                 "both be positive for if sequenced identically. Not a transmission\n"
                 "rate: shared environment, diet or batch produce this too.")

    # (c) observed vs null
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    pairs = conn[~conn["self_pair"]] if "self_pair" in conn else conn
    if "mean_expected_shared_lineages_null" in pairs:
        ax.scatter(pairs["mean_expected_shared_lineages_null"],
                   pairs["mean_expected_shared_lineages"],
                   s=6, alpha=0.7, color=palette.get("accent", "#3B6EA5"))
        lim = [0, float(max(pairs["mean_expected_shared_lineages"].max(),
                            pairs["mean_expected_shared_lineages_null"].max())) * 1.05]
        ax.plot(lim, lim, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel("Marginal null (no host × family term)")
        ax.set_ylabel("Fitted model")
    sources["Figure6c_null"] = pairs
    if perm is not None and len(perm):
        sources["Figure6c_permutation_null"] = perm
    ax.set_title("Connectivity against its null", fontsize=7)
    _caption(ax, "Each point is a host pair. The dashed line is equality. Points above\n"
                 "it are pairs whose shared detections the host × family term raises\n"
                 "above what host and family alone would give.")

    # (d) connectivity vs phylogenetic distance
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    phylo = (meta.get("phylogeny_association") or {}).get(habitat, {})
    if phylo.get("status") == "ok":
        ax.text(0.5, 0.6,
                f"slope = {phylo['slope_mean']:.3g}\n"
                f"95% HDI [{phylo['slope_hdi_low']:.3g}, {phylo['slope_hdi_high']:.3g}]\n"
                f"{phylo['n_host_species']} species, {phylo['n_pairs']} pairs",
                ha="center", va="center", fontsize=7, transform=ax.transAxes)
        ax.axis("off")
        sources["Figure6d_phylo"] = pd.DataFrame([phylo])
    else:
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color("#C9C9C9")
            spine.set_linestyle((0, (3, 3)))
        ax.text(0.5, 0.60, "Not computed", ha="center", va="center",
                transform=ax.transAxes, fontsize=8, fontweight="bold",
                color=palette.get("settlement", "#B4503C"))
        ax.text(0.5, 0.44, str(phylo.get("reason", "no host phylogeny supplied")),
                ha="center", va="center", transform=ax.transAxes, fontsize=6.2,
                color="#50646C", wrap=True)
        _caption(ax, "Whether related hosts share more viruses needs a host tree, and\n"
                     "none was supplied. The association is left uncomputed rather\n"
                     "than approximated by taxonomy.")
    ax.set_title("Connectivity vs host relatedness", fontsize=7)

    fig.suptitle("Figure 6 · Posterior cross-host connectivity", fontsize=9, y=0.975)
    _takeaway(fig, (
        "Expected co-detection is what the fitted model implies two species would "
        "share if they were sequenced identically. It rises above its own null, "
        "but a null that removes the host × family term is not a null of no "
        "transmission, and nothing here measures transmission."))
    fig.text(0.5, 0.012,
             "Expected co-detection under a common sampling design; "
             "not inferred host-to-host transmission.",
             ha="center", fontsize=5.5, style="italic", color="#555555")
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))

    return {"figure": "Figure6", "status": "ok",
            "files": _save(fig, out_dir, "Figure6", style), "source_tables": sources,
            "n": {"host_pairs": len(conn)}}


# ---------------------------------------------------------------------------
# Figure 4 — evolution
# ---------------------------------------------------------------------------
def figure7(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    selection = store.selection_results()
    lineages = store.lineage_results()
    status = store.evolution_status()

    missing: list[str] = []
    if status is None or status.get("status") in {None, "not_run"}:
        missing.append("evolutionary analyses (not run)")
    if lineages is None or not len(lineages):
        missing.append("per-lineage phylogenetic results")

    fig = _new_figure(style)
    if missing:
        if status and status.get("missing_tools"):
            missing.append("external tools: " + ", ".join(status["missing_tools"]))
        _not_generated(
            fig, "Figure 7 · Viral evolutionary structure", missing,
            would_show=(
                "This figure would report which viral lineages show selection, and "
                "whether lineages detected across more host species carry different "
                "evolutionary signatures. It is absent for the same reason the rest "
                "of this paper reports nulls: the deposits do not carry what the "
                "question needs."),
            requires=[
                "viral sequences deposited alongside library-level habitat and host "
                "assignment, not in a separate archive on separate conventions",
                "at least 8 lineages clearing the eligibility gate, each detected in "
                "2 or more resolved host species (the A3 audit's Path A rule)",
                "MAFFT, IQ-TREE 2 and HyPhy available to the run",
            ])
        return {"figure": "Figure7", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure7", style), "source_tables": {}}

    palette = style.get("palette", {})
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {"Figure7a_tree": lineages}

    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    ax.axis("off")
    trees = lineages[lineages.get("tree_status") == "ok"] if "tree_status" in lineages else lineages
    ax.text(0.5, 0.5,
            f"{len(trees)} lineage phylogenies inferred\n"
            "Newick files are published alongside this figure",
            ha="center", va="center", fontsize=7)
    ax.set_title("Focal phylogenies", fontsize=7)

    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    col = "alignment_mean_pairwise_divergence"
    if col in lineages and lineages[col].notna().any():
        ax.bar(range(len(lineages)), lineages[col].fillna(0),
               color=palette.get("neutral", "#4A4A4A"))
        ax.set_xticks(range(len(lineages)))
        ax.set_xticklabels(lineages["lineage"], rotation=60, ha="right", fontsize=5)
        ax.set_ylabel("Mean pairwise divergence")
        sources["Figure7b_distance"] = lineages[["lineage", col]]
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Divergence not computed", ha="center", va="center",
                fontsize=7, color="#B4503C")
    ax.set_title("Sequence divergence", fontsize=7)

    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    if selection is not None and len(selection):
        ok = selection[selection["status"] == "ok"]
        if len(ok):
            ax.bar(range(len(ok)), ok["n_significant"].fillna(0),
                   color=palette.get("accent", "#3B6EA5"))
            ax.set_xticks(range(len(ok)))
            ax.set_xticklabels([f"{lin}\n{meth}" for lin, meth in zip(ok["lineage"], ok["method"])],
                               rotation=60, ha="right", fontsize=4.5)
            ax.set_ylabel("Significant sites")
        withheld = selection[selection["status"] != "ok"]
        if len(withheld):
            ax.text(0.02, -0.35,
                    f"{len(withheld)} analyses withheld (ineligible alignment or missing tool)",
                    transform=ax.transAxes, fontsize=5, color="#B4503C")
        sources["Figure7c_selection"] = selection
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Selection analyses withheld", ha="center", va="center",
                fontsize=7, color="#B4503C")
    ax.set_title("Selection analyses", fontsize=7)

    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    breadth = store.table("evolution", "evolution_host_breadth")
    if breadth is not None and len(breadth) and "host_breadth" in breadth:
        ax.scatter(breadth.get(col, pd.Series(np.nan, index=breadth.index)),
                   breadth["host_breadth"], s=10, color=palette.get("neutral", "#4A4A4A"))
        ax.set_xlabel("Mean pairwise divergence")
        ax.set_ylabel("Host species detected in")
        sources["Figure7d_breadth"] = breadth
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Host breadth integration not generated", ha="center",
                va="center", fontsize=7, color="#B4503C")
    ax.set_title("Host breadth vs divergence", fontsize=7)

    fig.suptitle("Figure 7 · Viral evolutionary structure across hosts", fontsize=9, y=0.98)
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))
    return {"figure": "Figure7", "status": "ok",
            "files": _save(fig, out_dir, "Figure7", style), "source_tables": sources,
            "n": {"lineages": len(lineages)}}


# ---------------------------------------------------------------------------
# Figure 5 — validation
# ---------------------------------------------------------------------------
def figure5(store: ArtifactStore, style: dict[str, Any], out_dir: Path,
            compare: Sequence[ArtifactStore] = ()) -> dict[str, Any]:
    comparison = store.model_comparison()
    folds = store.cv_folds()
    calibration = store.calibration("site_id")
    ppc = store.posterior_predictive()

    missing = [n for n, v in (("model comparison", comparison),
                              ("cross-validation folds", folds),
                              ("posterior predictive check", ppc))
               if v is None or (hasattr(v, "__len__") and not len(v))]
    fig = _new_figure(style)
    if missing:
        _not_generated(fig, "Figure 5: Validation", missing)
        return {"figure": "Figure5", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure5", style), "source_tables": {}}

    palette = style.get("palette", {})
    exposed, reference = store.contrast_levels()
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}

    # (a) convergence against the gates. The ladder moved to Figure 3d; what
    # belongs here is whether these posteriors may be read at all.
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    # Every deposit's models, not just the primary one's. Whether a posterior
    # may be read at all is a question about the study, and one deposit's
    # models passing says nothing about another's.
    rows = []
    for i, s in enumerate(_all_stores(store, compare)):
        s_comparison = s.model_comparison()
        names = (list(s_comparison["model"].astype(str))
                 if s_comparison is not None and len(s_comparison) else ["M3"])
        for model_name in names:
            conv = s.convergence(model_name)
            if not conv:
                continue
            m = conv.get("metrics", conv)
            ess = m.get("min_ess_bulk")
            if ess is None:
                continue
            rows.append({"dataset": _dataset_label(s), "model": model_name,
                         "passed": bool(conv.get("passes", conv.get("passed"))),
                         "max_rhat": float(m.get("max_rhat", float("nan"))),
                         "min_ess_bulk": float(ess),
                         "min_ess_tail": float(m.get("min_ess_tail", float("nan"))),
                         "deposit_colour": _deposit_colour(palette, i)})
    if rows:
        conv_frame = pd.DataFrame(rows)
        y = np.arange(len(conv_frame))
        colours = [palette.get("wild", "#2F6B5E") if ok
                   else palette.get("settlement", "#B4503C")
                   for ok in conv_frame["passed"]]
        ax.barh(y, conv_frame["min_ess_bulk"], color=colours, height=0.55)
        ax.axvline(400, color="#999999", linewidth=0.8, linestyle="--")
        ax.set_yticks(y)
        sep = " \u00b7 "
        ax.set_yticklabels(
            [str(d).split(sep)[0] + sep + str(m) + "  R\u0302 " + f"{r:.4f}"
             for d, m, r in zip(conv_frame["dataset"], conv_frame["model"],
                                conv_frame["max_rhat"])],
            fontsize=4.8)
        for label, colour in zip(ax.get_yticklabels(), conv_frame["deposit_colour"]):
            label.set_color(colour)
        changes = [i for i in range(1, len(conv_frame))
                   if conv_frame["dataset"].iloc[i] != conv_frame["dataset"].iloc[i - 1]]
        for i in changes:
            ax.axhline(i - 0.5, color="#DDDDDD", linewidth=0.6)
        ax.invert_yaxis()
        ax.set_xlabel("Minimum bulk ESS (dashed: floor of 400)")
        sources["Figure5a_convergence"] = conv_frame.drop(columns=["deposit_colour"])
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "No convergence reports", ha="center", va="center",
                fontsize=7, color="#B4503C")
    ax.set_title("Did the sampler converge?", fontsize=7)
    _caption(ax, "Bars are effective sample size; the dashed line is the floor.\n"
                 "Red marks a model that failed a convergence check, usually\n"
                 "R-hat, whose value is printed beside each model's name.")

    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    if calibration is not None and len(calibration):
        ax.plot([0, calibration["predicted_mean"].max()], [0, calibration["predicted_mean"].max()],
                color="#999999", linewidth=0.7, linestyle="--")
        ax.errorbar(calibration["predicted_mean"], calibration["observed_frequency"],
                    yerr=[calibration["observed_frequency"] - calibration["lower"],
                          calibration["upper"] - calibration["observed_frequency"]],
                    fmt="o", markersize=3, linewidth=0.8,
                    color=palette.get("accent", "#3B6EA5"))
        ax.set_xlabel("Predicted probability")
        ax.set_ylabel("Observed frequency")
        sources["Figure5b_calibration"] = calibration
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Calibration not generated", ha="center", va="center",
                fontsize=7, color="#B4503C")
    ax.set_title("Held-out calibration", fontsize=7)
    _caption(ax, "Points on the dashed line mean the stated probabilities are honest: among\ncells it called 5% likely, about 5% were detections. Computed on sites the\nmodel never saw.")

    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    rep = ppc.get("replicate_detection_rate") or []
    if rep:
        ax.hist(rep, bins=30, color=palette.get("light", "#C9C9C9"),
                edgecolor="white", linewidth=0.3)
        ax.axvline(ppc.get("observed_detection_rate", np.nan), color="#B4503C", linewidth=1.2)
        ax.set_xlabel("Replicate detection rate")
        ax.set_ylabel("Count")
        sources["Figure5c_ppc"] = pd.DataFrame({"replicate_detection_rate": rep})
    ax.set_title("Posterior predictive check", fontsize=7)
    _caption(ax, "Replicates simulated from the fitted model against the observed value in\nred. This only shows the model can reproduce data it was fitted to, which\nis the weakest of the checks here.")

    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    # The question this panel answers is whether the one interval in this
    # project that excluded zero was a fact about the data or about how long
    # the chains ran. Where that sweep exists it belongs here; the held-out
    # folds are a weaker check already covered by panels b and c.
    draw_sens = store.draw_sensitivity()
    if draw_sens is not None and len(draw_sens):
        d = draw_sens.sort_values(["draws_per_chain", "seed"])
        lengths = sorted(d["draws_per_chain"].unique())
        x = {n: i for i, n in enumerate(lengths)}
        jitter = np.linspace(-0.22, 0.22, max(d["seed"].nunique(), 1))
        seed_at = {s: j for s, j in zip(sorted(d["seed"].unique()), jitter)}
        excl = palette.get("settlement", "#B4503C")
        incl = palette.get("neutral", "#4A4A4A")

        # The posterior mean barely moves across the whole grid while the
        # interval bound does, so the mean gets a reference line: that contrast
        # is the panel's point.
        centre = float(d["mean_difference"].mean())
        span = float((d["mean_difference"] - centre).abs().max())
        accent = palette.get("accent", "#3B6EA5")
        ax.axhline(centre, color=accent, linewidth=0.7, alpha=0.35)
        ax.axhline(0.0, color="#999999", linewidth=0.9, linestyle="--")

        for _, r in d.iterrows():
            xi = x[r["draws_per_chain"]] + seed_at[r["seed"]]
            colour = excl if r["excludes_zero"] else incl
            ax.vlines(xi, r["hdi_95_low"], r["hdi_95_high"], color=colour,
                      linewidth=0.9, alpha=0.95 if r["excludes_zero"] else 0.5)
            # A hollow marker is a fit that failed the convergence gates, so a
            # reader can see that the shortest chains are not admissible at all.
            ax.plot(xi, r["mean_difference"], "o", markersize=2.6, color=colour,
                    markerfacecolor=colour if r["converged"] else "white",
                    markeredgewidth=0.6)

        ax.set_xticks(range(len(lengths)))
        ax.set_xticklabels([str(n) for n in lengths])
        ax.set_xlim(-0.5, len(lengths) - 0.5)
        ax.set_xlabel("Post-warmup draws per chain")
        ax.set_ylabel(f"{exposed.capitalize()} \u2212 {reference}")
        # Both reference lines were labelled inside the plot and both labels
        # landed on intervals; the mean now lives in the caption, and "no
        # effect" sits under the zero line at the right margin, which is clear.
        ax.annotate("no effect", xy=(len(lengths) - 0.52, 0.0), fontsize=4.8,
                    color="#8A8A8A", ha="right", va="top")

        n_excl = int(d["excludes_zero"].sum())
        n_conv = int(d["converged"].sum())
        ax.set_title("Does the result survive a longer chain?", fontsize=7)
        _caption(ax,
                 f"One interval per fit, {d['seed'].nunique()} sampler seeds at each "
                 f"chain length; {n_conv} of {len(d)} clear the\nconvergence gates "
                 f"(hollow markers do not). Every posterior mean is within\n"
                 f"{span:.3f} of {centre:+.3f}, so what a longer chain buys is a\n"
                 "resolved tail, not a different estimate.",
                 lead=f"{n_excl} of {len(d)} fits exclude zero",
                 lead_color=excl if n_excl else incl)
        sources["Figure5d_draw_sensitivity"] = d
    else:
        ax.scatter(folds["brier"], folds["mean_lpd"], s=12,
                   color=palette.get("neutral", "#4A4A4A"))
        for _, r in folds.iterrows():
            ax.annotate(str(r["fold"]), (r["brier"], r["mean_lpd"]), fontsize=5,
                        xytext=(2, 2), textcoords="offset points")
        ax.set_xlabel("Brier score (lower is better)")
        ax.set_ylabel("Mean log predictive density")
        ax.set_title("Held-out site folds", fontsize=7)
        _caption(ax, "Each point is one round with a group of sites withheld. The spread\n"
                     "across points is how much held-out performance depends on which\n"
                     "sites were withheld.")
        sources["Figure5d_heldout"] = folds

    fig.suptitle("Figure 5 \u00b7 Is the model itself trustworthy?", fontsize=9, y=0.975)
    _takeaway(fig, (
        "Two separate questions: did the sampler explore the posterior properly, "
        "and does the fitted model predict data it has not seen? A model can pass "
        "the second and still fail the first, and an estimate from a sampler that "
        "has not converged is not an estimate."))
    if store.is_synthetic():
        _watermark(fig, style.get("synthetic_watermark", "SYNTHETIC DATA"))
    return {"figure": "Figure5", "status": "ok",
            "files": _save(fig, out_dir, "Figure5", style), "source_tables": sources,
            "n": {"folds": len(folds)}}


FIGURE_BUILDERS: dict[str, Callable[..., dict[str, Any]]] = {
    "Figure1": figure1,   # the result
    "Figure2": figure2,   # is the comparison admissible
    "Figure3": figure3,   # how the estimate is built
    "Figure4": figure4,   # what could explain it away
    "Figure5": figure5,   # is the model trustworthy
    "Figure6": figure6,   # connectivity (demoted)
    "Figure7": figure7,   # evolution (expected placeholder)
}


def build_figures(store: ArtifactStore, config: dict[str, Any],
                  out_dir: str | Path,
                  compare: Sequence[ArtifactStore] | ArtifactStore | None = None,
                  ) -> dict[str, Any]:
    """Draw the figure set once, for every deposit given.

    ``compare`` was a single optional store, so each deposit got its own set
    showing itself and at most one other. The paper analyses three, which made
    every set partial and two of them near-duplicates of each other.
    """
    compare = _as_stores(compare)
    style = config.get("style", {}) or {}
    _apply_style(style)
    figures_dir = Path(out_dir) / "figures"
    tables_dir = Path(out_dir) / "tables"
    results: dict[str, Any] = {}

    for name in (config.get("figures") or {}):
        builder = FIGURE_BUILDERS.get(name)
        if builder is None:
            continue
        try:
            result = builder(store, style, figures_dir, compare)
        except Exception as exc:  # a broken panel must not lose the other figures
            fig = _new_figure(style)
            _not_generated(fig, f"{name}: generation failed",
                           [f"{type(exc).__name__}: {exc}"])
            result = {"figure": name, "status": "failed", "error": str(exc),
                      "files": _save(fig, figures_dir, name, style), "source_tables": {}}
        for table_name, df in (result.pop("source_tables", {}) or {}).items():
            if df is not None and len(df):
                write_table(df, tables_dir / table_name)
        results[name] = result

    write_json(results, Path(out_dir) / "figure_manifest.json")
    return results
