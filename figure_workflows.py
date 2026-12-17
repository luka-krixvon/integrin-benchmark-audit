"""Reproducible diagrams for the manuscript's curation, scoring and windowing."""

from math import comb, factorial

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from blind_baseline_diagnostics import SUBTYPES
from window_threshold_scan import INTERVAL, WINDOW, filled, windows


WORKFLOW_FIGURE_HEIGHTS = {
    "fig_curation_workflow": 4.65,
    "fig_scoring_workflow": 4.40,
    "fig_window_workflow": 3.60,
}

INK, WHITE = "#1a1a1a", "#ffffff"
BLUE, PALE_BLUE = "#18365c", "#eaf0f7"
RED, PALE_RED = "#84263a", "#f8e9eb"
GREY, PALE_GREY = "#50545a", "#f1f1f1"


def _canvas(width, stem):
    height = WORKFLOW_FIGURE_HEIGHTS[stem]
    fig = plt.figure(figsize=(width, height), facecolor=WHITE)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(0, height))
    ax.set_axis_off()
    return fig, ax


def _text(ax, x, y, text, *, size=8.5, bold=False, color=INK, align="center"):
    ax.text(x, y, text, fontsize=size, fontweight="bold" if bold else "normal",
            color=color, ha=align, va="center", linespacing=1.25)


def _box(ax, x, y, width, height, *, edge=INK, face=WHITE, style="-"):
    ax.add_patch(FancyBboxPatch((x, y), width, height,
                                boxstyle="round,pad=0,rounding_size=0.055",
                                edgecolor=edge, facecolor=face, linewidth=0.85,
                                linestyle=style, zorder=1))


def _line(ax, *points, color=INK, style="-"):
    xs, ys = zip(*points)
    ax.plot(xs, ys, color=color, lw=0.8, ls=style, zorder=0)


def _arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=8,
                                 linewidth=0.85, shrinkA=0, shrinkB=2.5,
                                 color=INK, zorder=2))


def _curation(width, data, n_resolvable, n_directional, counts):
    fig, ax = _canvas(width, "fig_curation_workflow")
    n_ligands, n_subtypes = len(data), len(SUBTYPES)
    n_cells = sum(map(len, data.values()))
    n_pairs = sum(counts[key] for key in ("resolvable", "directional", "unresolvable"))

    for x, title, detail in ((0.18, "Kapp et al. | Table 1", "29 unfunctionalized ligands"),
                             (3.37, "Kapp et al. | Table 2", "5 functionalized ligands")):
        _box(ax, x, 3.99, 2.95, 0.50, edge=BLUE, face=PALE_BLUE)
        _text(ax, x + 1.475, 4.32, title, size=9.1, bold=True, color=BLUE)
        _text(ax, x + 1.475, 4.13, detail, size=8.2)
    _line(ax, (1.655, 3.99), (1.655, 3.83), (4.845, 3.83), (4.845, 3.99))
    _arrow(ax, (3.25, 3.83), (3.25, 3.64))

    _box(ax, 1.13, 3.04, 4.24, 0.60)
    _text(ax, 3.25, 3.45, f"{n_ligands} ligands × {n_subtypes} subtypes", size=12, bold=True)
    _text(ax, 3.25, 3.18, f"All {n_cells} IC₅₀ matrix cells verified against the source", size=8.7)
    _arrow(ax, (3.25, 3.04), (3.25, 2.84))

    _text(ax, 3.25, 2.68,
          f"Form {comb(n_subtypes, 2)} subtype pairs per ligand ({n_pairs} total)",
          size=10, bold=True)
    _text(ax, 3.25, 2.46, "Count entries reported as > 10 000 nM in each pair", size=8.5)
    left, middle, right = 1.12, 3.25, 5.38
    _line(ax, (left, 2.23), (right, 2.23))
    _line(ax, (middle, 2.34), (middle, 2.23))
    classes = (
        (left, "0 censored", "Resolvable", "Both IC₅₀ values observed", BLUE, PALE_BLUE, "-"),
        (middle, "1 censored", "Directional", "Uncensored IC₅₀ is lower\n(ratio bounded below)",
         INK, WHITE, "-"),
        (right, "2 censored", "Unresolvable", "Direction unknown", RED, PALE_RED, "--"),
    )
    for x, label, category, detail, color, fill, style in classes:
        _arrow(ax, (x, 2.23), (x, 2.05))
        _box(ax, x - 0.94, 1.08, 1.88, 0.97, edge=color, face=fill, style=style)
        _text(ax, x, 1.87, label, size=8.4, color=color)
        _text(ax, x, 1.60, f"{category} · {counts[category.lower()]}",
              size=9.4, bold=True, color=color)
        _text(ax, x, 1.30, detail, size=7.5)

    _arrow(ax, (left, 1.08), (left, 0.66))
    _arrow(ax, (middle + 0.16, 1.08), (middle + 0.16, 0.66))
    _arrow(ax, (right, 1.08), (right, 0.66))
    _line(ax, (left, 0.92), (middle - 0.16, 0.92))
    _arrow(ax, (middle - 0.16, 0.92), (middle - 0.16, 0.66))
    destinations = (
        (left, "Main analysis", f"{n_resolvable} resolvable", BLUE, PALE_BLUE, "-"),
        (middle, "Separate analysis", f"{n_resolvable} + {n_directional} = "
         f"{n_resolvable + n_directional} pairs", INK, WHITE, "-"),
        (right, "Excluded", "From both scoring sets", RED, PALE_RED, "--"),
    )
    for x, title, detail, color, fill, style in destinations:
        _box(ax, x - 0.94, 0.13, 1.88, 0.53, edge=color, face=fill, style=style)
        _text(ax, x, 0.49, title, size=9, bold=True, color=color)
        _text(ax, x, 0.28, detail, size=8.1)
    return fig


def _scoring(width):
    fig, ax = _canvas(width, "fig_scoring_workflow")
    n_subtypes = len(SUBTYPES)
    n_orders = factorial(n_subtypes)
    inputs = (
        (0.18, "Ligand-only predictor", "Reads the ligand", "Same score for all six subtypes",
         r"$s_A=s_B=s_C=s_D=s_E=s_F$", BLUE, PALE_BLUE, "-"),
        (3.37, "Ligand-blind predictor", "Reads subtype identity", "Fixed subtype scores across ligands",
         f"{n_subtypes}! = {n_orders} strict subtype rankings", RED, PALE_RED, "--"),
    )
    for x, title, first, second, representation, color, fill, style in inputs:
        _box(ax, x, 3.17, 2.95, 0.95, edge=color, face=fill, style=style)
        _text(ax, x + 1.475, 3.93, title, size=10.2, bold=True, color=color)
        _text(ax, x + 1.475, 3.65, f"{first}\n{second}", size=8.1)
        _text(ax, x + 1.475, 3.34, representation, size=9.3, bold=True, color=color)
        _arrow(ax, (x + 1.475, 3.17), (x + 1.475, 2.91))

    _text(ax, 3.25, 4.27, "Assign six subtype scores for one ligand", size=10, bold=True)
    _box(ax, 0.18, 1.16, 6.14, 1.75, edge=GREY)
    _text(ax, 3.25, 2.70, "Compare two subtypes within the same ligand", size=10, bold=True)
    _text(ax, 3.25, 2.48, "Match the predicted ranking to the reference IC₅₀ direction in the chosen scoring set",
          size=8.5)

    outcomes = ((1.255, "Agree", "1"), (3.25, "Predicted tie", "½"), (5.245, "Disagree", "0"))
    for x, title, credit in outcomes:
        _box(ax, x - 0.86, 1.73, 1.72, 0.53, edge=GREY, face=PALE_GREY)
        _text(ax, x, 2.10, title, size=8.5)
        _text(ax, x, 1.89, credit, size=11, bold=True)
    _text(ax, 3.25, 1.53, "C-index = total credit ÷ number of eligible comparisons", size=9.4, bold=True)
    _text(ax, 3.25, 1.31, "Include predicted ties in the denominator", size=8.1)

    outputs = (
        (0.18, "All predictions tie", "C-index = 0.500 exactly", BLUE, PALE_BLUE, "-"),
        (3.37, "One C-index per strict ranking", f"Fixed-ranking ceiling = best of {n_orders}", RED, PALE_RED, "--"),
    )
    for x, detail, result, color, fill, style in outputs:
        _arrow(ax, (x + 1.475, 1.16), (x + 1.475, 0.88))
        _box(ax, x, 0.26, 2.95, 0.62, edge=color, face=fill, style=style)
        _text(ax, x + 1.475, 0.68, detail, size=8.4)
        _text(ax, x + 1.475, 0.45, result, size=9.1, bold=True, color=color)
    _text(ax, 3.25, 0.12, "A ranking that allows ties has the mean C-index of its strict refinements.", size=7.8)
    return fig


def _windowing(width):
    fig, ax = _canvas(width, "fig_window_workflow")
    seq_len = WINDOW + 1
    tiled = windows(seq_len)
    i, j_shared, j_split = INTERVAL - 1, WINDOW - 1, WINDOW
    assert filled(i, j_shared, seq_len) and not filled(i, j_split, seq_len)

    _text(ax, 0.18, 3.39, f"PSICHIC · {seq_len}-residue sequence", size=10, bold=True, align="left")
    _text(ax, 0.18, 3.17, f"Window width {WINDOW} · stride {INTERVAL}", size=7.8, align="left")
    _text(ax, 6.32, 3.39, "Zero-based indices · schematic spacing", size=7.8, align="right")

    # Expand the last residue enough to show its different window membership.
    boundaries = {0: 1.62, INTERVAL: 3.54, WINDOW: 5.70, seq_len: 6.32}
    anchors = ((i, 3.30, "o"), (j_shared, 5.45, "s"), (j_split, 6.005, "D"))
    sequence_y = 2.64
    _box(ax, 1.62, sequence_y, 4.70, 0.28, edge=GREY, face=PALE_GREY)
    _text(ax, 0.18, 2.78, "Full sequence", size=8.6, bold=True, align="left")
    for x in (boundaries[INTERVAL], boundaries[WINDOW]):
        ax.vlines(x, sequence_y, sequence_y + 0.28, colors=GREY, lw=0.8, zorder=2)
    for label, x in ((f"0–{i - 1}", 2.32), (f"{INTERVAL}–{j_shared - 1}", 4.41)):
        _text(ax, x, 2.78, label, size=8.0)
    for index, x, marker in anchors:
        _text(ax, x, 3.07, str(index), size=8.3, bold=True)
        ax.plot(x, 2.78, marker=marker, ms=5, mfc=WHITE, mec=INK, mew=0.9, zorder=3)

    for row, ((start, stop), y, color, fill, style) in enumerate(zip(
            tiled, (2.12, 1.60), (BLUE, RED), (PALE_BLUE, PALE_RED), ("-", "--"))):
        _text(ax, 0.18, y + 0.23, f"Window {row}", size=8.6, bold=True, color=color, align="left")
        _text(ax, 0.18, y + 0.06, f"[{start}, {stop})", size=8.2, align="left")
        _box(ax, boundaries[start], y, boundaries[stop] - boundaries[start], 0.28,
             edge=color, face=fill, style=style)
        for index, x, marker in anchors:
            if start <= index < stop:
                ax.plot(x, y + 0.14, marker=marker, ms=5, mfc=WHITE, mec=INK, mew=0.9, zorder=3)

    _text(ax, 3.25, 1.29, "Does one window contain both indices?", size=10, bold=True)
    cases = (
        (0.18, f"({i}, {j_shared}) · Shared window", "Contact-map cell is written", ("o", "s"),
         BLUE, PALE_BLUE, "-"),
        (3.37, f"({i}, {j_split}) · No shared window", "Contact-map cell is never written", ("o", "D"),
         RED, PALE_RED, "--"),
    )
    for x, title, detail, markers, color, fill, style in cases:
        _box(ax, x, 0.45, 2.95, 0.65, edge=color, face=fill, style=style)
        for offset, marker in zip((0.16, 0.29), markers):
            ax.plot(x + offset, 0.90, marker=marker, ms=4.5,
                    mfc=WHITE, mec=INK, mew=0.9, zorder=3)
        _text(ax, x + 1.68, 0.90, title, size=8.4, bold=True, color=color)
        _text(ax, x + 1.475, 0.65, detail, size=8.5)
    _text(ax, 3.25, 0.20, "Both residues are featurized in either case", size=8.5)
    return fig


def make_workflow_figures(save, *, width_in, data, n_resolvable, n_directional, counts, wcag):
    """Render the three diagrams with the submission pipeline's dimensions and exports."""
    text_pairs = [(INK, bg) for bg in (WHITE, PALE_BLUE, PALE_RED, PALE_GREY)]
    text_pairs += [(BLUE, WHITE), (BLUE, PALE_BLUE), (RED, WHITE), (RED, PALE_RED)]
    shape_pairs = [(edge, bg) for edge, face in ((BLUE, PALE_BLUE), (RED, PALE_RED),
                   (GREY, PALE_GREY), (INK, WHITE)) for bg in (WHITE, face)]
    for kind, pairs, threshold in (("text", text_pairs, 4.5), ("shape", shape_pairs, 3.0)):
        lowest = min(wcag(fg, bg) for fg, bg in pairs)
        if lowest < threshold:
            raise SystemExit(f"Workflow {kind} contrast {lowest:.2f}:1 below {threshold}:1")
        print(f"    workflow {kind} contrast ≥{lowest:.2f}:1")

    save(_curation(width_in, data, n_resolvable, n_directional, counts),
         "fig_curation_workflow", eps=True)
    save(_scoring(width_in), "fig_scoring_workflow", eps=True)
    save(_windowing(width_in), "fig_window_workflow", eps=True)
