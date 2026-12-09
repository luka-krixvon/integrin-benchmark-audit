#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure S1: the permutation null distributions behind Section 4.

Section 4 argues that the one-sided p-value is not a stable summary of the
near-duplicate effect on this matrix, and that the spread of the null is. That
argument is about the SHAPE of the null - how much of its mass sits at exactly
zero, and how far its 5th percentile reaches - and the five summary statistics in
si_cluster_permutation.csv convey that only indirectly. This figure draws the
distributions themselves.

Data source: si_cluster_permutation_nulls.csv, written by leave_one_cluster_out.py
as a lossless value-and-count histogram. Nothing is recomputed here, and nothing is
typed in: if a number in the figure disagrees with the manuscript, the CSV is the
arbiter. The script re-derives the one-sided p, the 5th percentile and the mass at
zero from the histogram and prints them, so a reader can check the figure against
si_cluster_permutation.csv line by line without running the permutation test.

This is a Supporting Information figure. It is deliberately NOT numbered into the
main sequence: the four main figures carry their number in their filenames, in the
stamped manifests and in the repository history, and renumbering them to insert a
methodological figure would break those references for no gain in the argument.

Output: PDF (vector, for submission) + PNG (300 dpi, preview)
Usage:  /opt/homebrew/bin/python3.11 make_figure_s1.py
"""

import csv
import io
import os
import sys
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# Colours, the ACS size gate and the WCAG helper all live in make_figures.py so
# that the two scripts cannot drift apart on house style.
from make_figures import (  # noqa: E402
    INK, ACCENT, MUTED, LABEL, wcag, _assert_acs_size,
)

SRC = os.path.join(HERE, "si_cluster_permutation_nulls.csv")
STEM = "figS1_permutation_nulls"

SETS = ["resolvable only", "resolvable + directional"]
SET_TITLE = {
    "resolvable only": "(a)  resolvable pairs  (n = 161)",
    "resolvable + directional": "(b)  resolvable + directional  (n = 414)",
}

# Area of a marker is proportional to the number of draws it stands for, which is
# the honest mapping for a count: a value drawn 2000 times should look 2000 times
# the one drawn once. The floor keeps a single draw visible at all, and in doing so
# caps the realised ratio at 110/2 = 55. The largest marker on this figure is the
# 2000-draw spike of the two Tanimoto >= 0.9 rows, where the whole null sits at
# zero -- not the 1673 of the resolvable >= 0.7 row, which is only that row's
# maximum. The caption states the realised ratio, so the two must agree.
AREA_PER_DRAW = 0.055
AREA_MIN = 2.0


def read_histograms():
    """{scoring_set: OrderedDict[threshold -> (observed_delta, [(value, count)])]}"""
    out = {s: OrderedDict() for s in SETS}
    with io.open(SRC, encoding="utf-8") as fh:
        rows = list(csv.DictReader(l for l in fh if not l.startswith(("#", '"#'))))
    for r in rows:
        s, thr = r["scoring_set"], float(r["tanimoto_threshold"])
        if s not in out:
            raise SystemExit("unexpected scoring set in %s: %r" % (SRC, s))
        d_obs = float(r["observed_delta"])
        if thr not in out[s]:
            out[s][thr] = (d_obs, [])
        prev, hist = out[s][thr]
        if abs(prev - d_obs) > 1e-12:
            raise SystemExit("observed_delta disagrees within %s / %.1f" % (s, thr))
        hist.append((float(r["null_delta"]), int(r["n_draws"])))
    for s in SETS:
        if not out[s]:
            raise SystemExit("no rows for scoring set %r in %s" % (s, SRC))
        for thr, (_d, hist) in out[s].items():
            hist.sort()
            n = sum(c for _v, c in hist)
            if n != 2000:
                raise SystemExit("%s / %.1f has %d draws, expected 2000" % (s, thr, n))
    return out


def stats(d_obs, hist):
    """Re-derive what si_cluster_permutation.csv reports, from the histogram alone."""
    n = sum(c for _v, c in hist)
    flat = [v for v, c in hist for _ in range(c)]
    return {
        "n": n,
        "p": (1 + sum(c for v, c in hist if v <= d_obs + 1e-12)) / float(1 + n),
        "q05": flat[int(0.05 * n)],
        "frac_zero": sum(c for v, c in hist if abs(v) < 1e-12) / float(n),
    }


def build(data):
    fig, axes = plt.subplots(1, 2, figsize=(6.73, 3.25), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.112, right=0.988, top=0.868, bottom=0.235, wspace=0.075)

    thresholds = list(data[SETS[0]].keys())
    ypos = {t: len(thresholds) - 1 - i for i, t in enumerate(thresholds)}

    printed = []
    for ax, s in zip(axes, SETS):
        ax.set_title(SET_TITLE[s], loc="left", pad=5)
        for thr, (d_obs, hist) in data[s].items():
            y = ypos[thr]
            st = stats(d_obs, hist)
            printed.append((s, thr, d_obs, st))

            ax.axhline(y, color=MUTED, lw=0.4, alpha=0.45, zorder=0)

            xs = [v for v, _c in hist]
            sizes = [max(AREA_MIN, AREA_PER_DRAW * c) for _v, c in hist]
            ax.scatter(xs, [y] * len(xs), s=sizes, facecolor=INK, edgecolor="none",
                       alpha=0.55, zorder=3, clip_on=False)

            # 5th percentile of this null -- a spread summary, NOT the detection
            # floor: so many draws tie at this value that an observed shift landing on
            # it gives p = 0.0910 at >= 0.7, not 0.05.  Section 4 reports the floor
            # separately as the least extreme null value with one-sided p <= 0.05.
            ax.plot([st["q05"]] * 2, [y - 0.28, y + 0.28], color=LABEL, lw=0.9,
                    zorder=4, solid_capstyle="butt")

            # the observed shift
            ax.plot([d_obs], [y + 0.40], marker="v", ms=3.6, color=ACCENT,
                    markeredgewidth=0, zorder=5, clip_on=False)
            ax.plot([d_obs] * 2, [y - 0.30, y + 0.34], color=ACCENT, lw=0.7,
                    ls=(0, (2.4, 1.6)), zorder=4)

            # how much of the null sits exactly at zero
            ax.annotate("%.0f%% at 0" % (100 * st["frac_zero"]),
                        xy=(0.0, y), xytext=(4.5, 6.0), textcoords="offset points",
                        ha="left", va="center", fontsize=5.8, color=LABEL, zorder=6)

        ax.set_yticks([ypos[t] for t in thresholds])
        ax.set_yticklabels([u"≥ %.1f" % t for t in thresholds])
        ax.set_ylim(-0.62, len(thresholds) - 1 + 0.72)
        ax.set_xlabel(u"Δ C-index  (leave-one-cluster-out − leave-one-out)")
        ax.axvline(0.0, color=MUTED, lw=0.6, ls=":", zorder=1)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("Tanimoto threshold for clustering", labelpad=3)
    axes[1].tick_params(axis="y", length=0)

    axes[0].set_xlim(-0.0345, 0.0165)
    axes[0].set_xticks([-0.03, -0.02, -0.01, 0.0, 0.01])

    handles = [
        Line2D([], [], marker="o", ls="none", color=INK, alpha=0.55, ms=2.4,
               markeredgewidth=0, label="null draws (area ∝ count above a 2 pt² floor)"),
        Line2D([], [], marker="v", ls="none", color=ACCENT, ms=3.6,
               markeredgewidth=0, label="observed shift"),
        Line2D([], [], color=LABEL, lw=0.9, label="5th percentile of the null"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.54, -0.004), handletextpad=0.5, columnspacing=1.9)
    return fig, printed


def main():
    if not os.path.exists(SRC):
        raise SystemExit("missing %s - run leave_one_cluster_out.py first"
                         % os.path.basename(SRC))

    # House style is only enforceable if the colours actually clear the bar.
    for name, hexv, floor in (("ACCENT", ACCENT, 3.0), ("MUTED", MUTED, 3.0),
                              ("LABEL", LABEL, 4.5), ("INK", INK, 4.5)):
        r = wcag(hexv)
        if r < floor:
            raise SystemExit("%s contrast %.2f below %.1f" % (name, r, floor))

    data = read_histograms()
    fig, printed = build(data)

    _assert_acs_size(fig, STEM)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        path = os.path.join(HERE, "%s.%s" % (STEM, ext))
        fig.savefig(path, **kw)
        print("  wrote %s" % path)
    plt.close(fig)

    print("\n  Re-derived from the histogram, for checking against "
          "si_cluster_permutation.csv:")
    print("  %-26s %-5s %-10s %-9s %-10s %s"
          % ("scoring set", "thr", "observed", "p", "5th pct", "mass at 0"))
    for s, thr, d_obs, st in printed:
        print("  %-26s %-5.1f %+-10.4f %-9.4f %+-10.4f %.1f%%"
              % (s, thr, d_obs, st["p"], st["q05"], 100 * st["frac_zero"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
