"""PNG plots of a cohort (spec 05): output distributions and a patients-by-outputs heatmap.

Design follows the dataviz method of this repository's tooling: a light surface, text in
text tokens (never the series colour), hairline recessive axes, one hue when there is one
series, the validated categorical order when groups are the subject (names and sizes are
printed on the axis, so colour is never the only identity channel), and a one-hue
sequential ramp for magnitude. Figures are built without pyplot, so plotting from worker
threads shares no global state.
"""
from __future__ import annotations

import io
import math
from dataclasses import dataclass

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from .results import CohortResults, Grouping

MAX_HEATMAP_PATIENTS = 200
MAX_PLOT_GROUPS = 8
BINS = 20
DPI = 150

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT_MUTED = "#666666"
GRID = "#e6e6e6"
AXIS = "#cfcfcf"
# Validated categorical order (light surface); groups take slots in this fixed order.
CATEGORICAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# One-hue sequential ramp, steps 100..700, light -> dark.
SEQUENTIAL = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
              "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
SEQUENTIAL_MAP = LinearSegmentedColormap.from_list("cohort_blue", SEQUENTIAL)
PROBABILITY_LABEL = "Probability the node is ON at the last time"


@dataclass(frozen=True)
class Plot:
    png: bytes
    outputs: list[str]
    patients: int
    groups: dict[str, int]  # group -> finished patients plotted; empty when ungrouped


def _style_axes(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=TEXT_MUTED, labelsize=8, length=3, width=0.8, color=AXIS)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _png(figure: Figure) -> bytes:
    FigureCanvasAgg(figure)
    with io.BytesIO() as buffer:
        figure.savefig(buffer, format="png", dpi=DPI, facecolor=SURFACE)
        return buffer.getvalue()


def _wt_label(ax, value: float, *, horizontal: bool) -> None:
    """The WT reference: a solid 2px line named where it sits (direct label, no legend)."""
    text = f"WT {value:.2f}"
    if horizontal:
        ax.axhline(value, color=TEXT, linewidth=1.6, zorder=4)
        ax.annotate(text, xy=(1.0, value), xycoords=("axes fraction", "data"), xytext=(4, 0),
                    textcoords="offset points", fontsize=8, color=TEXT, va="center", annotation_clip=False)
    else:
        ax.axvline(value, color=TEXT, linewidth=1.6, zorder=4)
        ax.annotate(text, xy=(value, 1.0), xycoords=("data", "axes fraction"), xytext=(3, -2),
                    textcoords="offset points", fontsize=8, color=TEXT, va="top",
                    ha="left" if value < 0.7 else "right")


def _panel_grid(count: int, width: float, height: float, *, columns: int = 2):
    columns = min(columns, count)
    rows = math.ceil(count / columns)
    figure = Figure(figsize=(width * columns, height * rows + 0.5), facecolor=SURFACE)
    axes = figure.subplots(rows, columns, squeeze=False)
    flat = list(axes.flat)
    for unused in flat[count:]:
        unused.set_visible(False)
    return figure, flat[:count]


def plot_distribution(results: CohortResults, grouping: Grouping | None = None, outputs: list[str] | None = None) -> Plot:
    """One panel per output: a histogram of the finished patients, or violins by group.

    The probability axis is fixed to 0-1 so panels and runs compare. WT is drawn as a reference line.
    """
    outputs = outputs or results.outputs
    ok = results.ok
    if ok.empty:
        raise ValueError("No patient has finished yet, so there is nothing to plot.")
    if grouping is not None:
        if len(grouping.groups) > MAX_PLOT_GROUPS:
            raise ValueError(
                f"At most {MAX_PLOT_GROUPS} groups can be plotted (found {len(grouping.groups)}); merge small "
                "categories into 'Other' in the clinical file."
            )
        if not grouping.groups:
            raise ValueError("No finished patient has a group, so there is nothing to plot.")
        figure, axes = _panel_grid(len(outputs), max(4.4, 0.95 * len(grouping.groups) + 1.8), 3.2)
    else:
        figure, axes = _panel_grid(len(outputs), 4.4, 2.9)
    for ax, output in zip(axes, outputs, strict=True):
        _style_axes(ax)
        ax.set_title(output, loc="left", fontsize=10, color=TEXT, fontweight="bold")
        wt = results.wt_value(output)
        if grouping is None:
            _histogram(ax, ok[output].to_numpy(dtype=float), wt)
        else:
            _violins(ax, results, output, grouping, wt)
    patients = int(len(ok))
    subtitle = f"{patients} patient(s) finished" + (f" of {len(results.frame)}" if patients < len(results.frame) else "")
    figure.suptitle(f"Cohort {results.run_id}: {subtitle}", x=0.01, ha="left", fontsize=9, color=TEXT_MUTED)
    figure.tight_layout(rect=(0, 0, 0.96, 0.97))
    sizes = {} if grouping is None else {g: len(p) for g, p in grouping.groups.items()}
    return Plot(_png(figure), list(outputs), patients if grouping is None else sum(sizes.values()), sizes)


def _histogram(ax, values: np.ndarray, wt: float | None) -> None:
    counts, edges = np.histogram(values, bins=BINS, range=(0.0, 1.0))
    ax.bar(edges[:-1], counts, width=np.diff(edges), align="edge", color=CATEGORICAL[0],
           edgecolor=SURFACE, linewidth=1.0, zorder=3)
    ax.set_xlim(0, 1)
    ax.set_xlabel(PROBABILITY_LABEL, fontsize=8, color=TEXT_MUTED)
    ax.set_ylabel("Patients", fontsize=8, color=TEXT_MUTED)
    ax.yaxis.get_major_locator().set_params(integer=True)
    if wt is not None:
        _wt_label(ax, wt, horizontal=False)


def _violins(ax, results: CohortResults, output: str, grouping: Grouping, wt: float | None) -> None:
    frame = results.frame
    names = list(grouping.groups)
    for position, name in enumerate(names):
        values = frame.loc[grouping.groups[name], output].to_numpy(dtype=float)
        colour = CATEGORICAL[position]
        if len(values) >= 2 and np.ptp(values) > 0:
            body = ax.violinplot([values], positions=[position], widths=0.8, showextrema=False, bw_method="scott")
            for patch in body["bodies"]:
                patch.set_facecolor(colour)
                patch.set_edgecolor(SURFACE)
                patch.set_linewidth(1.0)
                patch.set_alpha(0.55)
                patch.set_zorder(3)
        else:  # a violin needs spread: show the patients themselves
            spread = np.linspace(-0.12, 0.12, len(values)) if len(values) > 1 else np.zeros(1)
            ax.scatter(position + spread, values, s=26, color=colour, edgecolor=SURFACE, linewidth=1.5, zorder=5)
        ax.scatter([position], [float(np.median(values))], s=34, color=TEXT, edgecolor=SURFACE,
                   linewidth=1.5, zorder=6)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([f"{n}\nn={len(grouping.groups[n])}" for n in names], fontsize=8, color=TEXT)
    ax.set_ylim(0, 1)
    ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_ylabel(PROBABILITY_LABEL, fontsize=8, color=TEXT_MUTED)
    if wt is not None:
        _wt_label(ax, wt, horizontal=True)


def plot_heatmap(results: CohortResults, grouping: Grouping | None = None, patients: list[str] | None = None) -> Plot:
    """Patients x outputs: the probability each output is ON, WT first, at most 200 patients.

    With a grouping the rows are ordered by group (patients with no group last) and named in the margin.
    """
    ok = results.ok
    chosen = [p for p in ok.index if patients is None or p in set(patients)]
    if patients is not None:
        missing = [p for p in patients if p not in set(ok.index)]
        if missing:
            raise ValueError(f"No finished result for patient(s): {', '.join(missing[:10])}.")
    if not chosen:
        raise ValueError("No patient has finished yet, so there is nothing to plot.")
    if len(chosen) > MAX_HEATMAP_PATIENTS:
        raise ValueError(
            f"A heatmap shows at most {MAX_HEATMAP_PATIENTS} patients, this run has {len(chosen)} finished. "
            "Choose a subset with patients=[...]."
        )
    blocks: list[tuple[str | None, list[str]]]
    if grouping is not None:
        placed = {p for g in grouping.groups.values() for p in g}
        blocks = [(g, [p for p in members if p in set(chosen)]) for g, members in grouping.groups.items()]
        rest = [p for p in chosen if p not in placed]
        blocks = [(g, m) for g, m in blocks if m] + ([("(no group)", rest)] if rest else [])
    else:
        blocks = [(None, chosen)]
    outputs = results.outputs
    order = [p for _, members in blocks for p in members]
    matrix = [] if results.wt is None else [[results.wt["outputs"][o] for o in outputs]]
    wt_rows = len(matrix)
    matrix += [ok.loc[p, outputs].to_numpy(dtype=float).tolist() for p in order]
    data = np.asarray(matrix, dtype=float)

    rows = len(data)
    figure = Figure(figsize=(max(4.2, 0.9 * len(outputs) + 3.2), min(12.0, max(3.2, 0.24 * rows + 1.6))), facecolor=SURFACE)
    ax = figure.add_subplot(111)
    ax.set_facecolor(SURFACE)
    gap = 0.8 if rows <= 40 else 0.0
    mesh = ax.pcolormesh(np.arange(len(outputs) + 1), np.arange(rows + 1), data, cmap=SEQUENTIAL_MAP,
                         vmin=0.0, vmax=1.0, edgecolors=SURFACE, linewidth=gap)
    ax.set_ylim(rows, 0)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.set_xticks(np.arange(len(outputs)) + 0.5)
    ax.set_xticklabels(outputs, fontsize=8, color=TEXT, rotation=30 if len(outputs) > 4 else 0,
                       ha="right" if len(outputs) > 4 else "center")
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    labels = (["WT"] if wt_rows else []) + order
    if rows <= 40:  # name rows only where they stay legible; the table view carries the rest
        ax.set_yticks(np.arange(rows) + 0.5)
        ax.set_yticklabels(labels, fontsize=8, color=TEXT)
    else:
        ax.set_yticks([])
    if rows * len(outputs) <= 80:
        for r in range(rows):
            for c in range(len(outputs)):
                value = data[r, c]
                ax.text(c + 0.5, r + 0.5, f"{value:.2f}", ha="center", va="center", fontsize=7,
                        color="#ffffff" if value > 0.55 else TEXT)
    if wt_rows:
        ax.axhline(wt_rows, color=SURFACE, linewidth=3)
    if grouping is not None:
        start = wt_rows
        for name, members in blocks:
            ax.axhline(start, color=SURFACE, linewidth=3)
            ax.annotate(f"{name} (n={len(members)})", xy=(0, start + len(members) / 2), xycoords=("axes fraction", "data"),
                        xytext=(-6 if rows > 40 else -70, 0), textcoords="offset points", fontsize=8, color=TEXT,
                        ha="right", va="center", annotation_clip=False)
            start += len(members)
    colorbar = figure.colorbar(mesh, ax=ax, fraction=0.04, pad=0.03)
    colorbar.set_label(PROBABILITY_LABEL, fontsize=8, color=TEXT_MUTED)
    colorbar.ax.tick_params(labelsize=8, colors=TEXT_MUTED, length=2)
    colorbar.outline.set_visible(False)
    figure.suptitle(f"Cohort {results.run_id}: {len(order)} patient(s)" + (", WT on top" if wt_rows else ""),
                    x=0.01, ha="left", fontsize=9, color=TEXT_MUTED)
    figure.tight_layout(rect=(0, 0, 1, 0.97))
    sizes = {} if grouping is None else {g or "": len(m) for g, m in blocks}
    return Plot(_png(figure), list(outputs), len(order), sizes)
