#!/usr/bin/env python3
"""Draw the integrin benchmark overview and the worked IC50 scoring example.

Write vector PDFs and color PNGs beside this script. Keep the manuscript
captions outside the artwork and use fixed canvases sized for ACS columns.
"""

import csv
import json
from decimal import Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

from blind_baseline_diagnostics import build_pairs, ceiling, load, score
from window_threshold_scan import BETA_MIDAS_1B, INTERVAL, WINDOW, max_visible_alpha, windows


HERE = Path(__file__).resolve().parent
MATRIX = HERE / "kapp2017_IC50_matrix.csv"
SUBTYPES = ("avb3", "avb5")
SUBTYPE_LABELS = ("αvβ3", "αvβ5")
EXAMPLE_LIGAND = "Cilengitide"
OVERVIEW_SIZE = (6.50, 4.60)
SCORING_SIZE = (6.50, 2.18)
PNG_DPI = 300

WHITE, INK, LABEL = "#ffffff", "#1a1a1a", "#666666"
NEUTRAL, MUTED, PALE_GREY = "#4d4d4d", "#8a8a8a", "#f2f2f2"
BLUE, PALE_BLUE = "#18365c", "#d8e4f1"

STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
    "savefig.bbox": None,
}


def _contrast(foreground, background):
    def luminance(color):
        srgb = [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        linear = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4
                  for v in srgb]
        return sum(channel * weight for channel, weight in zip(linear, (0.2126, 0.7152, 0.0722)))

    light, dark = sorted((luminance(foreground), luminance(background)), reverse=True)
    return (light + 0.05) / (dark + 0.05)


def _check_colors():
    text_pairs = ((INK, WHITE), (LABEL, WHITE), (INK, PALE_GREY),
                  (BLUE, WHITE), (BLUE, PALE_BLUE))
    graphic_pairs = ((NEUTRAL, WHITE), (MUTED, WHITE),
                     (NEUTRAL, PALE_GREY), (BLUE, WHITE), (BLUE, PALE_GREY),
                     (BLUE, PALE_BLUE))
    for minimum, pairs in ((4.5, text_pairs), (3.0, graphic_pairs)):
        for foreground, background in pairs:
            if _contrast(foreground, background) < minimum:
                raise ValueError(f"Contrast below {minimum}:1: {foreground} on {background}")


def _canvas(size):
    width, height = size
    fig = plt.figure(figsize=size, facecolor=WHITE)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(0, height))
    ax.set_axis_off()
    return fig, ax


def _text(ax, x, y, label, *, size=8.2, bold=False, color=INK, align="center"):
    ax.text(x, y, label, fontsize=size, fontweight="bold" if bold else "normal",
            color=color, ha=align, va="center", zorder=5)


def _box(ax, x, y, width, height, *, edge=NEUTRAL, fill=WHITE):
    ax.add_patch(FancyBboxPatch((x, y), width, height,
                                boxstyle="round,pad=0,rounding_size=0.045",
                                edgecolor=edge, facecolor=fill, linewidth=0.8, zorder=1))


def _line(ax, *points, color=NEUTRAL):
    xs, ys = zip(*points)
    ax.plot(xs, ys, color=color, linewidth=0.75, zorder=3)


def _arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=8,
                                 linewidth=0.8, shrinkA=0, shrinkB=1,
                                 color=NEUTRAL, zorder=3))


def figure_overview():
    pairs, _, _ = build_pairs(load())
    best, rankings, scores = ceiling(pairs)
    ligand_only = sum(0.5 for _ in pairs) / len(pairs)  # Every prediction ties.
    subset = [pair for pair in pairs if pair[1:3] == SUBTYPES]
    first, second = SUBTYPE_LABELS
    agreeing = score(rankings[0], subset)
    subset_score = agreeing / len(subset)
    if any(pair[3] != SUBTYPES[0] for pair in subset) or agreeing != len(subset):
        raise ValueError("The overview requires all subset comparisons to favor αvβ3.")

    cutoffs = [max_visible_alpha(position) for position in BETA_MIDAS_1B.values()]
    complex_data = json.loads((HERE / "fig4_psichic_meta.json").read_text(encoding="utf-8"))
    landmarks = [complex_data[f"anchor_{chain}"]["concat1"] for chain in ("a", "b")]
    contacts = complex_data["contacts1_a"] + complex_data["contacts1_b"]
    interface_span = max(contacts) - min(contacts) + 1
    shared_window = next(((start, end) for start, end in windows(complex_data["total"])
                          if all(start < position <= end for position in landmarks)), None)
    if shared_window is None or shared_window[1] - shared_window[0] != WINDOW or interface_span <= WINDOW:
        raise ValueError("The overview requires a shared landmark window and a wider interface.")

    fig, ax = _canvas(OVERVIEW_SIZE)
    left, center, right = 1.66, 3.25, 4.84
    note_size = 7.4
    _text(ax, center, 4.34, "Evaluating integrin subtype selectivity", size=11, bold=True)
    questions = (
        (left, "Benchmark check", "What can the score distinguish?",
         "Kapp panel · Two measured IC₅₀ values per pair"),
        (right, "Receptor input check", "Which binding-site positions share a window?",
         "PSICHIC · Concatenated α and β chains"),
    )
    for x, heading, question, context in questions:
        _text(ax, x, 4.02, heading, size=9.6, bold=True)
        _text(ax, x, 3.81, question)
        _box(ax, x - 1.48, 3.39, 2.96, 0.26, fill=PALE_GREY)
        _text(ax, x, 3.52, context, size=note_size)
        _arrow(ax, (x, 3.39), (x, 3.22))

    _text(ax, left, 3.08, "Concordance index", bold=True)
    x_start, x_end, axis_y = 0.49, 2.83, 2.67
    _line(ax, (x_start, axis_y), (x_end, axis_y))
    points = (
        (ligand_only, "o", NEUTRAL, WHITE, "Ligand only", "Every pair ties", 0.29, "left"),
        (best, "o", BLUE, BLUE, f"Best of {len(scores)}", "fixed rankings", None, "center"),
        (subset_score, "s", NEUTRAL, WHITE, f"{first}/{second}", "subset", 3.03, "right"),
    )
    for value, marker, edge, fill, label, detail, label_x, align in points:
        x = x_start + (x_end - x_start) * (value - 0.5) / 0.5
        ax.plot(x, axis_y, marker=marker, markersize=5, markerfacecolor=fill,
                markeredgecolor=edge, markeredgewidth=0.9, zorder=4)
        _text(ax, x, 2.86, f"{value:.3f}", size=9.6, bold=True, color=edge)
        label_x = x if label_x is None else label_x
        _text(ax, label_x, 2.47, label, size=note_size, bold=True, color=edge, align=align)
        _text(ax, label_x, 2.31, detail, size=note_size, color=LABEL, align=align)

    _text(ax, left, 2.03, f"{agreeing}/{len(subset)} comparisons favor {first}")
    marks = [x_start + (x_end - x_start) * (index + 0.5) / len(subset)
             for index in range(len(subset))]
    ax.plot(marks, [1.87] * len(subset), linestyle="none", marker="<", markersize=4,
            markeredgewidth=0, color=BLUE)

    _text(ax, right, 3.08, "α-chain limit for a shared landmark window", bold=True)
    _text(ax, right, 2.88, f"{WINDOW} − pᵦ  ·  {min(cutoffs)}–{max(cutoffs)} residues",
          size=9.6, bold=True, color=BLUE)
    _text(ax, right, 2.71, "Range uses mature β positions", size=note_size, color=LABEL)
    _text(ax, right, 2.55, f"α landmark within the first {INTERVAL} residues",
          size=note_size, color=LABEL)

    _text(ax, right, 2.34, f"{complex_data['pdb']} · Released PSICHIC input", bold=True)
    bar_start, bar_width, bar_height = 3.61, 2.48, 0.06
    scale = bar_width / interface_span
    for y, count, label, units, edge, fill in (
        (2.06, WINDOW, "Window with both landmarks", "residues", NEUTRAL, PALE_GREY),
        (1.78, interface_span, "Full ligand interface span", "positions", BLUE, PALE_BLUE),
    ):
        _text(ax, bar_start, y + 0.125, label, size=note_size, align="left")
        _text(ax, bar_start + bar_width, y + 0.125, f"{count} {units}", size=note_size,
              bold=True, color=edge, align="right")
        ax.add_patch(Rectangle((bar_start, y - bar_height / 2), count * scale, bar_height,
                               facecolor=fill, edgecolor=edge, linewidth=0.8, zorder=2))
    window_start, _ = shared_window
    landmark_keys = (("o", "α-chain landmark"), ("s", "β-chain landmark"))
    for position, (marker, _) in zip(landmarks, landmark_keys):
        x = bar_start + (position - window_start - 0.5) * scale
        ax.plot(x, 2.06, marker=marker, markersize=4, markerfacecolor=BLUE,
                markeredgecolor=WHITE, markeredgewidth=0.55, zorder=4)
    for x, (marker, label) in zip((3.65, 4.86), landmark_keys):
        ax.plot(x, 1.67, marker=marker, markersize=4, markerfacecolor=BLUE,
                markeredgecolor=WHITE, markeredgewidth=0.55, zorder=4)
        _text(ax, x + 0.10, 1.67, label, size=note_size, align="left")

    for x in (left, right):
        _box(ax, x - 1.48, 1.01, 2.96, 0.56, fill=PALE_GREY)
    _text(ax, left, 1.43, f"Scores above {best:.3f} rule out", bold=True)
    _text(ax, left, 1.27, "fixed rankings on the full set.")
    _text(ax, left, 1.11, f"No score rules them out on {first}/{second}.", size=note_size)
    _text(ax, right, 1.43, "Construct length determines coverage.", bold=True)
    _text(ax, right, 1.27, "Uncovered pairs have no computed")
    _text(ax, right, 1.11, "contact probability and trigger no warning.", size=note_size)

    _text(ax, left, 0.87, "Sections 2–5", size=note_size, color=LABEL)
    _text(ax, right, 0.87, "Section 6 · DeepPurpose input limits in Section 6.1",
          size=note_size, color=LABEL)
    _line(ax, (left, 0.75), (left, 0.66), (right, 0.66), (right, 0.75))
    _arrow(ax, (center, 0.66), (center, 0.51))
    _box(ax, 0.69, 0.12, 5.12, 0.39, fill=PALE_GREY)
    _text(ax, center, 0.406, "Benchmark setup (Section 7)", size=9, bold=True)
    _text(ax, center, 0.221, "Choose a subtype pair · Check assay conditions · Record receptor input coverage")
    return fig


def _read_scoring_example():
    measured = {}
    with MATRIX.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(line for line in stream if not line.startswith("#"))
        for row in rows:
            if row["integrin"] in SUBTYPES and row["censored"] == "0":
                ligand_values = measured.setdefault(row["ligand"], {})
                ligand_values[row["integrin"]] = Decimal(row["ic50_nM"])

    first, second = SUBTYPES
    values = tuple(measured[EXAMPLE_LIGAND][subtype] for subtype in SUBTYPES)
    paired = [(row[first], row[second]) for row in measured.values() if len(row) == 2]
    if not paired or not values[0] < values[1] or any(a >= b for a, b in paired):
        raise ValueError("The figure requires all measured αvβ3/αvβ5 pairs to favor αvβ3.")
    return values, len(paired)


def figure_ic50_scoring(values, comparison_count):
    fig, ax = _canvas(SCORING_SIZE)
    width = SCORING_SIZE[0]
    center = width / 2
    measured_center, prediction_center = 1.63, 4.86
    title_size, label_size, note_size = 10, 8.2, 7.4
    first, second = SUBTYPE_LABELS
    low, high = map(float, values)
    ratio = values[1] / values[0]
    _text(ax, measured_center, 2.00, EXAMPLE_LIGAND, size=title_size, bold=True)
    _text(ax, prediction_center, 2.00, "Prediction credit", size=title_size, bold=True)

    measured = ax.inset_axes((0.25, 1.20, 2.76, 0.62), transform=ax.transData)
    measured.set_xscale("log")
    padding = max(1.5, float(ratio) ** 0.16)
    measured.set_xlim(low / padding, high * padding)
    measured.set_ylim(0, 0.62)
    measured.set_yticks([])
    measured.spines[["top", "left", "right"]].set_visible(False)
    measured.spines["bottom"].set_color(NEUTRAL)
    measured.xaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
    measured.xaxis.set_major_formatter("{x:g}")
    measured.minorticks_off()
    measured.tick_params(axis="x", length=3, pad=3, color=NEUTRAL,
                         labelcolor=LABEL, labelsize=note_size)

    measured.add_patch(FancyArrowPatch((high, 0.46), (low, 0.46), arrowstyle="-|>",
                                       mutation_scale=9, linewidth=0.9, shrinkA=0,
                                       shrinkB=0, color=BLUE))
    _text(measured, (low * high) ** 0.5, 0.575, f"≈{ratio:.0f}×",
          size=label_size, bold=True, color=BLUE)
    for subtype, value, color, fill in zip(SUBTYPE_LABELS, values, (BLUE, NEUTRAL), (BLUE, WHITE)):
        x = float(value)
        _text(measured, x, 0.285, subtype, size=label_size, bold=True, color=color)
        _text(measured, x, 0.145, f"{value:f} nM", size=label_size, color=color)
        measured.plot(x, 0, marker="o", markersize=5, markerfacecolor=fill,
                      markeredgecolor=color, markeredgewidth=0.9, clip_on=False, zorder=4)

    _text(ax, measured_center, 0.92, "Measured IC₅₀ (log scale)", size=label_size)
    _text(ax, measured_center, 0.76, "Lower IC₅₀ ranks first", size=note_size, color=LABEL)
    _arrow(ax, (3.13, 1.51), (3.43, 1.51))

    predictions = ((3.88, f"{first} first", -1, "1", BLUE),
                   (prediction_center, "Ligand only", 0, "½", NEUTRAL),
                   (5.84, f"{second} first", 1, "0", NEUTRAL))
    symbol_y = 1.51
    for x, rule, direction, credit, color in predictions:
        _text(ax, x, 1.75, rule, size=label_size, color=color)
        if direction:
            ax.add_patch(FancyArrowPatch((x - direction * 0.18, symbol_y),
                                         (x + direction * 0.18, symbol_y), arrowstyle="-|>",
                                         mutation_scale=9, linewidth=0.9, shrinkA=0,
                                         shrinkB=0, color=color))
        else:
            for y in (symbol_y + 0.025, symbol_y - 0.025):
                _line(ax, (x - 0.065, y), (x + 0.065, y), color=color)
        _text(ax, x, 1.27, credit, size=label_size, bold=True, color=color)

    _line(ax, (0.24, 0.62), (width - 0.24, 0.62), color=MUTED)
    summary_y = 0.40
    _text(ax, 0.25, summary_y, f"{comparison_count}/{comparison_count} comparisons favor {first}",
          size=label_size, align="left")
    marks = [2.41 + 1.73 * (index + 0.5) / comparison_count
             for index in range(comparison_count)]
    ax.plot(marks, [summary_y] * comparison_count, linestyle="none", marker="<", markersize=3.6,
            markeredgewidth=0, color=BLUE)
    # The CSV reader verifies that this fixed order agrees with every paired measurement.
    ceiling = Decimal(comparison_count) / comparison_count
    _text(ax, width - 0.25, summary_y, f"Fixed-ranking ceiling {ceiling:.3f}", size=label_size,
          bold=True, color=BLUE, align="right")
    _text(ax, center, 0.14, "IC₅₀ values use subtype-specific assay references.",
          size=note_size, color=LABEL)
    return fig


def _save(fig, stem):
    width_pt, height_pt = fig.get_size_inches() * 72
    if not (0 < width_pt <= 240 or 300 <= width_pt <= 504) or not 0 < height_pt < 660:
        raise ValueError(f"{stem}: canvas {width_pt:g} × {height_pt:g} pt exceeds ACS limits")
    for extension in ("pdf", "png"):
        path = HERE / f"{stem}.{extension}"
        fig.savefig(path, dpi=PNG_DPI)
        print(f"  wrote {path}")
    plt.close(fig)


def main():
    _check_colors()
    values, comparison_count = _read_scoring_example()
    with plt.rc_context(STYLE):
        _save(figure_overview(), "fig_overview")
        _save(figure_ic50_scoring(values, comparison_count), "fig_ic50_scoring")


if __name__ == "__main__":
    main()
