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
    "cambodia_rodent_interfaces": "Guillebaud 2026 \u00b7 Cambodia",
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

    # Every panel here was the primary deposit's alone, so Figure 2 reported
    # the sampling structure of one deposit while the study rests on three.
    # Assemble each deposit that has library-level structure once.
    def _structure(s: ArtifactStore, i: int) -> dict[str, Any] | None:
        s_sites, s_libs = s.canonical("sites"), s.canonical("libraries")
        s_hosts = s.canonical("hosts")
        if any(v is None or not len(v) for v in (s_sites, s_libs, s_hosts)):
            return None
        s_exposed, s_reference = s.contrast_levels()
        m = s_libs.merge(s_hosts[["host_id", "host_species_resolved"]],
                         on="host_id", how="left")
        m = m.merge(s_sites[["site_id", "habitat"]], on="site_id", how="left")
        return {"store": s, "label": _dataset_label(s),
                "colour": _deposit_colour(palette, i),
                "sites": s_sites, "libraries": s_libs, "merged": m,
                "exposed": s_exposed, "reference": s_reference,
                "waterfall": s.waterfall()}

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
    # Each deposit carries its own poles now; the figure no longer has one
    # pair of level names to speak for all of them.

    all_stores = _all_stores(store, compare)
    deposits = [d for d in (_structure(s, i) for i, s in enumerate(all_stores))
                if d is not None]
    absent = [_dataset_label(s) for s, d in
              zip(all_stores, (_structure(s, i) for i, s in enumerate(all_stores)))
              if d is None]

    def _absent_note() -> str:
        if not absent:
            return ""
        return ("\n" + ", ".join(absent) + (" is" if len(absent) == 1 else " are")
                + " absent here: published as strata, with no libraries.")

    # (a) geography, every deposit that published coordinates
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    geo_parts, unplaced = [], []
    for d in deposits:
        per_site = d["libraries"].groupby("site_id").size() \
                                 .rename("n_libraries").reset_index()
        g = d["sites"].merge(per_site, on="site_id", how="left") \
                      .fillna({"n_libraries": 0})
        g["dataset"] = d["label"]
        ok = g.dropna(subset=["longitude", "latitude"])
        ok = ok[np.isfinite(ok["longitude"]) & np.isfinite(ok["latitude"])]
        if len(ok):
            geo_parts.append((d, ok))
        else:
            unplaced.append((d["label"], len(g)))
        sources[f"Figure2a_sites_{d['label'].split(' ')[0]}"] = g
    geo = pd.concat([g for _, g in geo_parts]) if geo_parts else pd.DataFrame()
    if geo_parts:
        # The panel drew only the primary deposit, so with He primary it was
        # an empty box even though Xiang publishes 68 geocoded sites.
        for d, ok in geo_parts:
            ax.scatter(ok["longitude"], ok["latitude"],
                       s=6 + 2.2 * ok["n_libraries"], c=d["colour"], alpha=0.8,
                       edgecolors="white", linewidths=0.4, label=d["label"])
        ax.set_xlabel("Longitude")
        ax.set_ylabel("Latitude")
        ax.set_title("Sampling sites (point area = libraries)", fontsize=7)
        ax.legend(frameon=False, fontsize=5, loc="best")
        note = "Where the libraries came from. If one habitat sits entirely in\none place, habitat and place cannot be told apart."
        for label, n in unplaced:
            note += f"\n{label}: {n} sites, none with usable coordinates."
        _caption(ax, note + _absent_note())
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

    # (b) host overlap, as the quantity gate G5 actually tests
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    # This was one deposit's species-by-habitat matrix. A matrix cannot hold
    # three deposits at once -- the species sets differ -- so the panel now
    # shows what G5 measures: the share of each deposit's libraries that sit
    # in species present at BOTH poles. The per-species matrices are written
    # to the source tables, one per deposit, so no detail is lost.
    # Read G5's own stored metrics rather than recomputing the quantity. A
    # first version recomputed it here and got 48% for He, where the gate
    # records 29% and fails: the gate requires at least two libraries per
    # species per habitat and drops unknown and mixed species from the
    # denominator. A panel that illustrates a gate must not disagree with it.
    floor_pct, ov_rows = 30.0, []
    for d in deposits:
        s = d["store"]
        # The per-species counts the caption points at.
        tab = pd.crosstab(d["merged"]["host_species_resolved"].fillna("unknown"),
                          d["merged"]["habitat"].fillna("unknown"))
        sources["Figure2b_species_" + d["label"].split(" ")[0]] = tab.reset_index()
        g5 = next((g for g in ((s.qc() or {}).get("gates") or [])
                   if str(g.get("gate_id")) == "G5"), None)
        if not g5:
            continue
        m = g5.get("metrics") or {}
        frac = m.get("overlap_library_fraction")
        if frac is None:
            continue
        for margin in (g5.get("margins") or []):
            if margin.get("metric") == "overlap_library_fraction":
                floor_pct = float(margin["bound"]) * 100.0
        ov_rows.append({"dataset": d["label"], "colour": d["colour"],
                        "status": str(g5.get("status")),
                        "pct_in_both": 100.0 * float(frac),
                        "species_both_poles": int(m.get("n_overlapping_species", 0)),
                        "libraries_in_both":
                            int(m.get("n_libraries_in_overlapping_species", 0))})
    if ov_rows:
        ov = pd.DataFrame(ov_rows)
        y = np.arange(len(ov))
        ax.barh(y, ov["pct_in_both"], color=ov["colour"], height=0.5)
        ax.axvline(floor_pct, color="#999999", linewidth=0.9, linestyle="--")
        ax.annotate(f"G5 floor {floor_pct:.0f}%", xy=(floor_pct, -0.55),
                    fontsize=5, color="#50646C", ha="center", va="bottom",
                    annotation_clip=False)
        ax.set_yticks(y)
        ax.set_yticklabels(ov["dataset"], fontsize=5.5)
        for label, colour in zip(ax.get_yticklabels(), ov["colour"]):
            label.set_color(colour)
        for i, r in ov.iterrows():
            ax.annotate(f"{r['pct_in_both']:.0f}%  "
                        f"({r['libraries_in_both']} libs in "
                        f"{r['species_both_poles']} species)  {r['status']}",
                        xy=(r["pct_in_both"], i), fontsize=5, va="center",
                        ha="left", xytext=(3, 0), textcoords="offset points",
                        annotation_clip=False)
        ax.set_xlim(0, 100)
        ax.invert_yaxis()
        ax.set_xlabel("Libraries in species present at both poles (%)")
        sources["Figure2b_overlap_summary"] = ov.drop(columns=["colour"])
        passing = int((ov["status"] == "pass").sum())
        lead = f"{passing} of {len(ov)} clear the G5 floor"
    else:
        ax.axis("off")
        lead = None
    ax.set_title("Is this a within-species comparison?", fontsize=7)
    _caption(ax, "The quantity that decides whether the contrast is fair. A library in\n"
                 "a species found at only one pole can only give a between-species\n"
                 "difference. Per-species counts are in the source tables."
                 + _absent_note(),
             lead=lead, lead_color=palette.get("accent", "#3B6EA5"))

    # (c) sequencing effort, every deposit, both of its poles
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    # One deposit's two violins before. Depth is the confound this panel
    # exists to rule out, and it has to be ruled out for each deposit
    # separately: the arms differ in direction between them.
    groups, labels, colours, depth_rows = [], [], [], []
    rng = np.random.default_rng(0)
    for d in deposits:
        m = d["merged"].copy()
        m["log10_effective_depth"] = np.log10(
            pd.to_numeric(m["effective_depth"], errors="coerce").clip(lower=1))
        m["dataset"] = d["label"]
        depth_rows.append(m)
        short = d["label"].split(" ")[0]
        for habitat in (d["exposed"], d["reference"]):
            values = m.loc[m["habitat"] == habitat,
                           "log10_effective_depth"].dropna()
            if not len(values):
                continue
            groups.append(values.to_numpy())
            labels.append(f"{short}\n{_pretty_variant(habitat)}")
            colours.append(d["colour"])
    if groups:
        parts = ax.violinplot(groups, showextrema=False, widths=0.75)
        for body, colour in zip(parts["bodies"], colours):
            body.set_facecolor(colour)
            body.set_alpha(0.5)
        for i, values in enumerate(groups, start=1):
            ax.scatter(np.full(len(values), i) + rng.normal(0, 0.035, len(values)),
                       values, s=1.6, color="black", alpha=0.3, zorder=3)
        # A median tick, so the comparison the caption makes is readable.
        for i, values in enumerate(groups, start=1):
            ax.plot([i - 0.22, i + 0.22], [np.median(values)] * 2,
                    color="white", linewidth=1.4, zorder=4)
        ax.set_xticks(range(1, len(labels) + 1))
        ax.set_xticklabels(labels, fontsize=4.8)
        # A rule between deposits, matching panels 4a and 5a.
        for i in range(1, len(colours)):
            if colours[i] != colours[i - 1]:
                ax.axvline(i + 0.5, color="#DDDDDD", linewidth=0.6)
    else:
        ax.axis("off")
    ax.set_ylabel("log\u2081\u2080 effective depth (reads)")
    ax.set_title("Sequencing effort by habitat", fontsize=7)
    _caption(ax, "Deeper sequencing finds more viruses whatever the habitat, so this\n"
                 "has to be ruled out per deposit. Where the arm with more detections\n"
                 "is the shallower one, depth works against the result, not for it."
                 + _absent_note())
    if depth_rows:
        keep = ["dataset", "library_id", "habitat", "tissue_group",
                "effective_depth", "log10_effective_depth"]
        pooled_depth = pd.concat(depth_rows, ignore_index=True)
        sources["Figure2c_depth"] = pooled_depth[
            [c for c in keep if c in pooled_depth.columns]]

    # (d) exclusion waterfall, every deposit
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    wf_deposits = [d for d in deposits
                   if d["waterfall"] is not None and len(d["waterfall"])]
    if wf_deposits:
        height = 0.8 / len(wf_deposits)
        stage_names: list[str] = []
        for i, d in enumerate(wf_deposits):
            wf = d["waterfall"]
            stage_names = [str(x) for x in wf["stage"]]
            y = np.arange(len(wf)) + i * height
            ax.barh(y, wf["cells"], height=height, color=d["colour"],
                    alpha=0.9, label=d["label"])
            for yy, cells, libs_n in zip(y, wf["cells"], wf["libraries"]):
                ax.text(cells, yy, f" {int(cells):,} ({int(libs_n)})",
                        va="center", fontsize=4.4, color=d["colour"])
            sources["Figure2d_waterfall_" + d["label"].split(" ")[0]] = wf
        ax.set_yticks(np.arange(len(stage_names))
                      + height * (len(wf_deposits) - 1) / 2)
        ax.set_yticklabels([STAGE_SHORT.get(s, s) for s in stage_names], fontsize=5.2)
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.legend(frameon=False, fontsize=5, loc="lower right")
    else:
        ax.axis("off")
    ax.set_xlabel("Library \u00d7 lineage cells (log scale)")
    ax.set_title("From source records to modelled cells", fontsize=7)
    _caption(ax, "Every row each deposit published, and what remains after each\n"
                 "requirement; the bracketed number is libraries. Dropped rows are\n"
                 "treated as unknown, never as absences." + _absent_note())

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
    raw = store.raw_rates()
    # Each deposit's own families are read per store in panel c.

    missing = [n for n, v in (("habitat contrast", contrast), ("contrast draws", draws),
                              ("raw detection rates", raw)) if v is None or not len(v)]
    fig = _new_figure(style)
    if missing:
        _not_generated(fig, "Figure 3: how the estimate is built", missing)
        return {"figure": "Figure3", "status": "not_generated", "missing": missing,
                "files": _save(fig, out_dir, "Figure3", style), "source_tables": {}}

    palette = style.get("palette", {})
    # Panels read each deposit's own poles; there is no single pair now.
    gs = _grid(fig)
    sources: dict[str, pd.DataFrame] = {}
    ladder_lead: str | None = None
    all_stores = _all_stores(store, compare)

    # (a) raw rates, each deposit against its own poles
    ax = fig.add_subplot(gs[0, 0])
    _panel_label(ax, "a")
    rng = np.random.default_rng(1)
    pos, ticks, raw_parts, colour_at = 0, [], [], []
    for i, s in enumerate(all_stores):
        s_raw = s.raw_rates()
        if s_raw is None or not len(s_raw):
            continue
        s_exposed, s_reference = s.contrast_levels()
        colour = _deposit_colour(palette, i)
        short = _dataset_label(s).split(" ")[0]
        part = s_raw.copy()
        part["dataset"] = _dataset_label(s)
        raw_parts.append(part)
        for habitat in (s_exposed, s_reference):
            values = s_raw.loc[s_raw["habitat"] == habitat,
                               "detection_rate"].dropna()
            if not len(values):
                continue
            ax.scatter(np.full(len(values), pos) + rng.normal(0, 0.06, len(values)),
                       values, s=3.2, color=colour, alpha=0.55)
            ax.hlines(values.mean(), pos - 0.25, pos + 0.25, color="black",
                      linewidth=1.2)
            ticks.append((pos, f"{short}\n{_pretty_variant(habitat)}"))
            colour_at.append(colour)
            pos += 1
        pos += 0.4
    if ticks:
        ax.set_xticks([x for x, _ in ticks])
        ax.set_xticklabels([lab for _, lab in ticks], fontsize=4.8)
        for label, colour in zip(ax.get_xticklabels(), colour_at):
            label.set_color(colour)
    ax.set_ylabel("Per-library detection rate")
    ax.set_title("Unadjusted detections", fontsize=7)
    _caption(ax, "What the raw data look like before any adjustment, deposit by deposit.\n"
                 "Differences here mix the habitat effect with whatever else differed\n"
                 "between the groups, which is what panel b removes.")
    if raw_parts:
        sources["Figure3a_raw"] = pd.concat(raw_parts, ignore_index=True)

    # (b) standardized predictions
    ax = fig.add_subplot(gs[0, 1])
    _panel_label(ax, "b")
    # The two pole densities for one deposit before. Every deposit has a
    # posterior for the DIFFERENCE, including the one published as strata, so
    # the estimand itself is what this panel can hold for all of them.
    diff_parts = []
    for i, s in enumerate(all_stores):
        s_draws = s.contrast_draws()
        if s_draws is None or "difference" not in getattr(s_draws, "columns", []):
            continue
        colour = _deposit_colour(palette, i)
        values = pd.to_numeric(s_draws["difference"], errors="coerce").dropna()
        if not len(values):
            continue
        ax.hist(values, bins=60, color=colour, alpha=0.55, density=True,
                label=_dataset_label(s))
        diff_parts.append(pd.DataFrame({"dataset": _dataset_label(s),
                                        "difference": values}))
    ax.axvline(0.0, color="#5A6B72", linewidth=0.9, linestyle="--")
    ax.set_xlabel("Standardized difference (exposed \u2212 reference)")
    ax.set_ylabel("Posterior density")
    ax.legend(frameon=False, fontsize=4.8)
    ax.set_title("The estimand, standardized", fontsize=7)
    _caption(ax, "Each deposit's posterior for its own standardized habitat difference,\n"
                 "after g-computation to a common sampling population. Density left and\n"
                 "right of the dashed line is the evidence for a negative or positive\n"
                 "effect; mass on both sides is an interval that contains zero.")
    if diff_parts:
        sources["Figure3b_difference_draws"] = pd.concat(diff_parts, ignore_index=True)

    # (c) the contrast re-expressed per viral family, every deposit
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    # One deposit's families before. Grouped and ruled by deposit, as in 4a.
    rows: list[dict[str, Any]] = []
    for i, s in enumerate(all_stores):
        s_contrast, s_family = s.contrast(), s.contrast_by_family()
        colour = _deposit_colour(palette, i)
        short = _dataset_label(s).split(" ")[0]
        s_overall = (s_contrast[s_contrast["quantity"].astype(str)
                     .str.contains("standardized difference")]
                     if s_contrast is not None and len(s_contrast) else None)
        if s_overall is not None and len(s_overall):
            r = s_overall.iloc[0]
            rows.append({"dataset": _dataset_label(s), "colour": colour,
                         "label": f"{short} \u00b7 overall", "kind": "overall",
                         "mean": float(r["mean"]), "low": float(r["hdi_95_low"]),
                         "high": float(r["hdi_95_high"])})
        if s_family is not None and len(s_family):
            for _, r in s_family.sort_values("mean").iterrows():
                rows.append({"dataset": _dataset_label(s), "colour": colour,
                             "label": f"{short} \u00b7 "
                                      f"{r.get('virus_family', r['quantity'])}",
                             "kind": "family", "mean": float(r["mean"]),
                             "low": float(r["hdi_95_low"]),
                             "high": float(r["hdi_95_high"])})
    forest = pd.DataFrame(rows)
    if len(forest):
        y = np.arange(len(forest))
        for i, r in forest.iterrows():
            ax.errorbar([r["mean"]], [i],
                        xerr=[[r["mean"] - r["low"]], [r["high"] - r["mean"]]],
                        fmt="o" if r["kind"] == "overall" else "s",
                        markersize=3.4 if r["kind"] == "overall" else 2.2,
                        linewidth=0.8, color=r["colour"],
                        alpha=1.0 if r["kind"] == "overall" else 0.75)
        ax.axvline(0.0, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_yticks(y)
        ax.set_yticklabels(forest["label"], fontsize=4.2)
        for label, colour, kind in zip(ax.get_yticklabels(), forest["colour"],
                                       forest["kind"]):
            label.set_color(colour)
            if kind == "overall":
                label.set_fontweight("bold")
        for i in range(1, len(forest)):
            if forest["dataset"].iloc[i] != forest["dataset"].iloc[i - 1]:
                ax.axhline(i - 0.5, color="#DDDDDD", linewidth=0.6)
        ax.invert_yaxis()
        sources["Figure3c_contrast"] = forest.drop(columns=["colour"])
    else:
        ax.axis("off")
    ax.set_xlabel("Exposed \u2212 reference (probability difference)")
    ax.set_title("Posterior contrast, 95% HDI", fontsize=7)
    _caption(ax, "The overall contrast in bold, then the same habitat coefficient\n"
                 "re-expressed at each viral family's baseline. Family rows are not\n"
                 "independent tests and share a p_direction with their overall row;\n"
                 "each deposit is against its own poles.")

    # (d) model ladder: does structure earn its place, and is it site or habitat?
    ax = fig.add_subplot(gs[1, 1])
    _panel_label(ax, "d")
    # One deposit's ladder before. Each deposit fits its own ladder, and the
    # ELPD scales are not comparable across deposits -- different data, so a
    # shared axis would invite a comparison that means nothing. Each deposit
    # is therefore plotted against its OWN best rung, as a difference.
    ladder_rows, leads = [], []
    for i, s in enumerate(all_stores):
        comparison = s.model_comparison()
        if comparison is None or not len(comparison):
            continue
        order = comparison.sort_values("model").copy()
        best = float(order["elpd_loo"].max())
        order["delta_elpd"] = order["elpd_loo"] - best
        order["dataset"] = _dataset_label(s)
        order["colour"] = _deposit_colour(palette, i)
        ladder_rows.append(order)
        gains = dict(zip(order["model"], order["elpd_loo"]))
        if "M2" in gains and "M3" in gains:
            short = _dataset_label(s).split(" ")[0]
            leads.append(f"{short}: site alone (M1 to M2) "
                         f"{gains.get('M2', 0) - gains.get('M1', 0):+.1f}, "
                         f"habitat (M2 to M3) {gains['M3'] - gains['M2']:+.1f} ELPD")
    if ladder_rows:
        ladder = pd.concat(ladder_rows, ignore_index=True)
        y = np.arange(len(ladder))
        for i, r in ladder.iterrows():
            ax.errorbar([r["delta_elpd"]], [i], xerr=[[r["se"]], [r["se"]]],
                        fmt="o", markersize=3, linewidth=0.9, color=r["colour"])
        ax.axvline(0.0, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_yticks(y)
        ax.set_yticklabels([f"{d.split(' ')[0]} \u00b7 {m}"
                            for d, m in zip(ladder["dataset"], ladder["model"])],
                           fontsize=5)
        for label, colour in zip(ax.get_yticklabels(), ladder["colour"]):
            label.set_color(colour)
        for i in range(1, len(ladder)):
            if ladder["dataset"].iloc[i] != ladder["dataset"].iloc[i - 1]:
                ax.axhline(i - 0.5, color="#DDDDDD", linewidth=0.6)
        ax.invert_yaxis()
        sources["Figure3d_ladder"] = ladder.drop(columns=["colour"])
        ladder_lead = "   \u00b7   ".join(leads) if leads else None
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Model comparison not generated", ha="center",
                va="center", fontsize=7, color="#B4503C")
    ax.set_xlabel("ELPD minus that deposit's best rung (0 = best)")
    ax.set_title("Does the structure earn its place?", fontsize=7)
    # Four lines here ran into the figure footnote at the bottom edge.
    _caption(ax, "Each rung adds structure, scored against that deposit's own best\n"
                 "rung: ELPD scales differ, so compare rungs within a deposit and\n"
                 "never a value across them.",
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
    # Permutation nulls and analysis frames are read per deposit below.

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

    all_stores = _all_stores(store, compare)

    # A connectivity matrix is one deposit's species against itself, so no
    # single heatmap can hold three deposits. Panels a and b therefore take
    # one deposit each, and panel c -- which is a scatter, and can -- carries
    # every deposit at once. The observed bipartite counts that panel a used
    # to show are written to the source tables for every deposit instead.
    conn_deposits = []
    for i, s in enumerate(all_stores):
        s_meta = s.connectivity_metadata() or {}
        s_conn = s.connectivity()
        s_frame = s.analysis_frame()
        if s_frame is not None and len(s_frame):
            counts = (s_frame[s_frame["y"] > 0]
                      .groupby(["host_species", "virus_family"]).size()
                      .rename("n").reset_index())
            if len(counts):
                sources["Figure6_observed_" + _dataset_label(s).split(" ")[0]] = (
                    counts.pivot(index="host_species", columns="virus_family",
                                 values="n").fillna(0).reset_index())
        mats = s_meta.get("matrices") or {}
        if not mats or s_conn is None or not len(s_conn):
            continue
        habitat = "settlement" if "settlement" in mats else next(iter(mats))
        conn_deposits.append({"store": s, "label": _dataset_label(s),
                              "colour": _deposit_colour(palette, i),
                              "habitat": habitat, "matrix": mats[habitat],
                              "conn": s_conn, "meta": s_meta})

    # (a, b) the posterior matrix, one deposit to a panel
    for slot, cell in enumerate((gs[0, 0], gs[0, 1])):
        ax = fig.add_subplot(cell)
        _panel_label(ax, "ab"[slot])
        if slot >= len(conn_deposits):
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#C9C9C9")
                spine.set_linestyle((0, (3, 3)))
            ax.text(0.5, 0.58, "No second deposit with connectivity",
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=7.5, fontweight="bold",
                    color=palette.get("settlement", "#B4503C"))
            ax.text(0.5, 0.42,
                    "A matrix needs a library \u00d7 lineage model; a deposit\n"
                    "published as habitat strata cannot have one.",
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=6, color="#50646C")
            ax.set_title("Posterior C(i,j)", fontsize=7)
            _caption(ax, "Only deposits with a fitted library-level model appear here.")
            continue
        d = conn_deposits[slot]
        hosts = d["matrix"]["hosts"]
        C = np.asarray(d["matrix"]["mean"], dtype=float)
        im = ax.imshow(C, cmap="magma")
        ax.set_xticks(range(len(hosts)))
        ax.set_xticklabels([_abbrev_species(h) for h in hosts], rotation=40,
                           ha="right", fontsize=4.8, style="italic")
        ax.set_yticks(range(len(hosts)))
        ax.set_yticklabels([_abbrev_species(h) for h in hosts], fontsize=4.8,
                           style="italic")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label(
            "expected shared lineages", fontsize=5)
        ax.set_title(f"{d['label']} \u2014 {d['habitat']}", fontsize=6.5,
                     color=d["colour"])
        sources["Figure6_matrix_" + d["label"].split(" ")[0]] = pd.DataFrame(
            C, index=hosts, columns=hosts).reset_index()
        if slot == 0:
            _caption(ax, "Expected lineages two hypothetical libraries, one per species,\n"
                         "would both be positive for if sequenced identically. Not a\n"
                         "transmission rate: shared environment, diet or batch do this too.")
        else:
            _caption(ax, "The same quantity for the second deposit. The colour scales are\n"
                         "independent and the species differ, so read each matrix within\n"
                         "itself; the pair is not a like-for-like comparison.")

    # (c) observed against its null, every deposit at once
    ax = fig.add_subplot(gs[1, 0])
    _panel_label(ax, "c")
    null_parts, lim_max, lim_min, above = [], 0.0, float("inf"), []
    for d in conn_deposits:
        c_conn = d["conn"]
        pairs = c_conn[~c_conn["self_pair"]] if "self_pair" in c_conn else c_conn
        if "mean_expected_shared_lineages_null" not in pairs:
            continue
        ax.scatter(pairs["mean_expected_shared_lineages_null"],
                   pairs["mean_expected_shared_lineages"],
                   s=5, alpha=0.65, color=d["colour"], label=d["label"])
        fit = pairs["mean_expected_shared_lineages"]
        null = pairs["mean_expected_shared_lineages_null"]
        lim_max = max(lim_max, float(fit.max()), float(null.max()))
        lim_min = min(lim_min, float(fit[fit > 0].min()),
                      float(null[null > 0].min()))
        above.append((d["label"].split(" ")[0], int((fit > null).sum()), len(pairs),
                      float((fit / null).median())))
        part = pairs.copy()
        part["dataset"] = d["label"]
        null_parts.append(part)
        s_perm = d["store"].connectivity_permutation()
        if s_perm is not None and len(s_perm):
            sources["Figure6c_permutation_"
                    + d["label"].split(" ")[0]] = s_perm
    if lim_max > 0:
        # Linear axes put He's 306 pairs in a blob at the origin, where the
        # whole point of the panel -- how far above the diagonal they sit --
        # could not be read. The deposits differ by about fiftyfold in level
        # and all values are strictly positive, so log-log shows both.
        lim = [lim_min * 0.7, lim_max * 1.4]
        ax.plot(lim, lim, color="#999999", linewidth=0.7, linestyle="--")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal", adjustable="box")
        ax.legend(frameon=False, fontsize=4.8, loc="upper left")
    ax.set_xlabel("Marginal null (no host \u00d7 family term)")
    ax.set_ylabel("Fitted model")
    ax.set_title("Connectivity against its null", fontsize=7)
    lead = "   \u00b7   ".join(f"{n}: {k} of {m} above, median {r:.1f}\u00d7"
                            for n, k, m, r in above) if above else None
    # Three lines: a fourth runs into the figure footnote.
    _caption(ax, "Each point is a host pair, every deposit together, on log axes.\n"
                 "Distance above the dashed equality line is what the host \u00d7 family\n"
                 "term adds over host and family alone \u2014 not transmission.", lead=lead,
             lead_color=palette.get("accent", "#3B6EA5"))
    if null_parts:
        sources["Figure6c_null"] = pd.concat(null_parts, ignore_index=True)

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
