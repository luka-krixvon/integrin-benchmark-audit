#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Draw main Figures 3–9 and the supporting visualizations using the frozen
analysis inputs. Figure 6 and the curation and scoring workflows are drawn
by figure_workflows.py. Captions are maintained with the manuscript.

Usage: python3.11 make_figures.py
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from blind_baseline_diagnostics import (  # noqa: E402
    load, build_pairs, ceiling, build_table, PRETTY,
)
from figure_workflows import WORKFLOW_FIGURE_HEIGHTS, make_workflow_figures  # noqa: E402

# Letter 投稿稿單欄正文的可用寬度為 6.5 in。
SUBMISSION_FIGURE_WIDTH = 6.5
FIGURE_HEIGHTS = {
    "fig1_blind_ceiling_distribution": 4.6,
    "fig2_subset_selection_two_axes": 3.5,
    "fig_coverage_mask": 3.8,
    "fig_construct_cutoffs": 3.2,
    "fig_offset_limit": 5.0,
    "table03_ic50_censoring": 2.8,
    "table07_loco_thresholds": 4.65,
    "table19_subset_eligibility": 3.3,
    **WORKFLOW_FIGURE_HEIGHTS,
}
FULL_WIDTH_FIGURES = {*FIGURE_HEIGHTS, "fig4_interface_vs_sequence"}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    # ⚠️ 不可用 savefig.bbox="tight"。它讓輸出尺寸取決於內容的 bounding box，
    #    結果**無法預測**：原本 figsize=6.73in 的視窗圖因為一段 fig.text 落在
    #    figure 外，tight 把畫布往外撐到 9.00 in = 647.8 pt，
    #    超過 ACS 雙欄上限 504 pt 28.5%，而且縮回合法寬度會把 5.6 pt 的字
    #    壓成 4.38 pt（低於 4.5 pt 下限）—— 任何合法欄寬下都違規。
    #    關掉 tight 之後，輸出尺寸恆等於 figsize，可被 _assert_acs_size() 驗證。
    "savefig.bbox": None,
    "savefig.pad_inches": 0.02,
    # ⚠️ 也不要用 tight_layout 或 constrained_layout：它們會覆寫手調的比例與間距。
    #    各圖使用 subplots_adjust() 指定邊距，排版與尺寸都可預測。
})

INK = "#1a1a1a"
ACCENT = "#b2182b"     # 上限
NEUTRAL = "#4d4d4d"    # 0.500 基準線
# ⚠️ 每個顏色後面的數字是對白底的 WCAG 對比度。ACS Author Guidelines (Appendix 2, Color)
#    逐字要求 "minimum contrast requirements of 4.5:1 for text and 3:1 for nontext elements"。
#    改任何顏色前先用 wcag() 算過。
BAR = "#56728B"        # Figure 3 histogram bars; checked against white below.
MUTED = "#8a8a8a"      # 3.54:1 —— 引線、輔助虛線等非文字元素
LABEL = "#666666"      # 5.74:1 —— 圖內小字（文字須 ≥4.5）
TRI = "#8a8a8a"        # 3.54:1 —— 圖 3 的三角形 marker
PALE_GREY = "#f2f2f2"
MASK_EDGE = "#45627f"

# Figures 7–9 share INK and NEUTRAL for text, plus these tones and one accent.
WINDOW_REFERENCE = "#737373"
WINDOW_SHADE = "#ebebeb"
WINDOW_BAR = "#e1e1e1"
WINDOW_CUTOFF_BAND = "#d0d0d0"
WINDOW_EXCEPTION = "#984840"
WINDOW_FIGURE_STYLE = {
    "font.size": 8.5,
    "text.color": INK,
    "axes.labelsize": 9,
    "axes.labelcolor": INK,
    "axes.labelpad": 5,
    "axes.titlesize": 10,
    "axes.titleweight": "semibold",
    "axes.titlepad": 8,
    "axes.edgecolor": WINDOW_REFERENCE,
    "axes.linewidth": 0.55,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "xtick.labelcolor": INK,
    "ytick.labelcolor": INK,
    "xtick.color": WINDOW_REFERENCE,
    "ytick.color": WINDOW_REFERENCE,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "hatch.linewidth": 0.45,
}

# ACS Appendix 2 — Size：單欄 ≤240 pt (3.33 in)；雙欄 300–504 pt (4.167–7 in)；
# 最大深度 660 pt (9.167 in)，含 caption。280 pt 這種落在 240 與 300 之間的寬度
# **兩種版式都不合法** —— 子集圖原本正是 280.6 pt。
COL1_MAX_PT = 240.0
COL2_MIN_PT, COL2_MAX_PT = 300.0, 504.0
DEPTH_MAX_PT = 660.0


def wcag(fg, bg="#ffffff", alpha=1.0):
    """WCAG 2.x 對比度。alpha<1 時先換算成疊在 bg 上的等效實色再算。

    門檻：文字 4.5:1、非文字（線/marker/資料色塊）3:1。
    ⚠️ 但**不要機械套用** —— 3:1 只適用於「單獨承擔資訊」的元素。
    純裝飾（分隔線、陰影）、以及已有高對比邊框或邊界線標界的填色，
    傳達資訊的是邊框不是填色，不適用。判斷準則：
    「拿掉這個顏色，這項資訊還讀得出來嗎？」讀得出來 → 不適用。
    """
    def _rgb(h):
        h = h.lstrip("#")
        return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))

    def _lum(rgb):
        def ch(c):
            c /= 255.0
            return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
        r, g, b = (ch(v) for v in rgb)
        return 0.2126 * r + 0.7152 * g + 0.0722 * b

    f, b = _rgb(fg), _rgb(bg)
    if alpha < 1.0:
        f = tuple(alpha * f[i] + (1 - alpha) * b[i] for i in range(3))
    lf, lb = _lum(f), _lum(b)
    hi, lo = max(lf, lb), min(lf, lb)
    return (hi + 0.05) / (lo + 0.05)


def _assert_acs_size(fig, stem):
    """驗證稿件畫布的預期尺寸及 ACS 的寬、深限制。"""
    w_in, h_in = fig.get_size_inches()
    if stem in FULL_WIDTH_FIGURES and abs(w_in - SUBMISSION_FIGURE_WIDTH) > 1e-6:
        raise SystemExit(
            "%s: 投稿稿件圖寬應為 %.2f in，實際 %.3f in"
            % (stem, SUBMISSION_FIGURE_WIDTH, w_in))
    expected_height = FIGURE_HEIGHTS.get(stem)
    if expected_height is not None and abs(h_in - expected_height) > 1e-6:
        raise SystemExit(
            "%s: 投稿稿件圖高應為 %.2f in，實際 %.3f in"
            % (stem, expected_height, h_in))
    w_pt, h_pt = w_in * 72.0, h_in * 72.0
    ok_w = (w_pt <= COL1_MAX_PT) or (COL2_MIN_PT <= w_pt <= COL2_MAX_PT)
    fmt = ("single-column" if w_pt <= COL1_MAX_PT
           else "double-column" if ok_w else "ILLEGAL")
    if not ok_w:
        raise SystemExit(
            "%s: 寬 %.1f pt 不合法 —— 單欄須 ≤%.0f，雙欄須 %.0f–%.0f。"
            % (stem, w_pt, COL1_MAX_PT, COL2_MIN_PT, COL2_MAX_PT))
    if h_pt > DEPTH_MAX_PT:
        raise SystemExit("%s: 深 %.1f pt 超過上限 %.0f pt" % (stem, h_pt, DEPTH_MAX_PT))
    print("    size %.1f x %.1f pt  (%s) ✓" % (w_pt, h_pt, fmt))


def save(fig, stem, *, eps=False):
    _assert_acs_size(fig, stem)
    formats = [("pdf", {}), ("png", {"dpi": 300})]
    if eps:
        formats.append(("eps", {}))
    for ext, kw in formats:
        path = os.path.join(HERE, "%s.%s" % (stem, ext))
        fig.savefig(path, **kw)
        print("  wrote %s" % path)
    plt.close(fig)


def figure1(res, both):
    stem = "fig1_blind_ceiling_distribution"
    fig, axes = plt.subplots(
        2, 1, figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.105, right=0.98, top=0.93, bottom=0.12,
                        hspace=0.40)
    panels = [
        ("a", "Resolvable set", res, 161),
        ("b", "Resolvable + directional", both, 414),
    ]
    scores = [ceiling(pairs) for _, _, pairs, _ in panels]
    counts = [
        ax.hist(allc, bins=26, color=BAR, edgecolor="white", linewidth=0.5)[0]
        for ax, (_, _, allc) in zip(axes, scores)
    ]
    # 兩個面板各自標示 y 軸；一致的刻度保留分布高度的可比性。
    top = max(map(max, counts)) * 1.42
    for ax, (tag, title, _, n), (c, _, _) in zip(axes, panels, scores):
        ax.set_ylim(0, top)

        for x, height, color, width, style in [
            (0.5, 0.76, NEUTRAL, 0.9, "--"),
            (c, 0.81, ACCENT, 1.35, "-"),
            (1.0 - c, 0.65, NEUTRAL, 0.9, ":"),
        ]:
            ax.axvline(x, color=color, lw=width, ls=style, zorder=3, ymax=height,
                       path_effects=[pe.withStroke(linewidth=width + 1.3,
                                                   foreground="white")])

        ax.text(0.5, top * 0.97, "0.500 · ligand-only identity\nand distribution median",
                ha="center", va="top", fontsize=7.5, color=NEUTRAL)
        ax.text(c - 0.010, top * 0.79, "%.3f\nFixed-ranking ceiling" % c,
                ha="right", va="top", fontsize=8.0, color=ACCENT, fontweight="bold")
        ax.text(1.0 - c + 0.010, top * 0.63, "%.3f\nMirror minimum" % (1.0 - c),
                ha="left", va="top", fontsize=7.5, color=NEUTRAL)

        ax.set_xlim(0.14, 0.90)
        ax.set_ylabel("Number of rankings")
        ax.set_title("(%s) %s  (n = %d comparisons)" % (tag, title, n), loc="left",
                     fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=2.5)
    axes[-1].set_xlabel("C-index over all 6! = 720 fixed subtype rankings")

    save(fig, stem)


def figure2(rows, n_min=10):
    stem = "fig2_subset_selection_two_axes"
    fig, ax = plt.subplots(
        figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.95, bottom=0.13)

    # 2026-12-04：補入「三項同・內標準參考值差」。先前 ASSAY 只記塗覆蛋白
    # 與濃度，avb6/avb8 被標成「完全相同」；SI 宣告的內標準參考值其實是
    # 33 nM 對 100 nM。dict 的順序即 startswith 的比對順序,不可任意調動。
    # 2026-12-09: these keys MUST match what blind_baseline_diagnostics.assay_delta()
    # actually returns. They were Chinese while assay_delta had been switched to
    # English, so startswith() never matched and all fifteen pairs fell through to
    # the default category -- including the avb6/avb8 control, which the figure then
    # labelled "different coating protein" while Section 5 called it the one pair
    # that matches on three of the four conditions. key_of() now raises instead of
    # defaulting, so the same drift cannot be silent a second time.
    style = {
        "identical":
            ("o", NEUTRAL, "All four conditions identical"),
        "same protein, concentration and standard":
            ("D", INK, "Same coating protein, concentration and standard;\n"
                       "3× reference value difference"),
        "same coating protein and concentration":
            ("v", NEUTRAL, "Same protein and coating;\ndifferent internal standard"),
        "same coating protein; concentration differs":
            ("s", ACCENT, "Same coating protein; 5× concentration difference"),
        "same coating protein; concentration not recorded":
            ("P", "#555555", "Same coating protein;\nconcentration not recorded"),
        "coating protein differs":
            ("^", TRI, "Different coating protein"),
    }

    def key_of(d):
        for k in style:
            if d.startswith(k):
                return k
        raise AssertionError(
            "assay_delta() returned %r, which matches no marker category. "
            "The style dict above and blind_baseline_diagnostics.assay_delta() "
            "have drifted apart; fix them together rather than adding a default." % (d,))

    # 先找出完全重疊的座標 —— 三個 αIIbβ3 對都落在 (0.500, 2)
    from collections import Counter
    coords = Counter()
    for r in rows:
        if r["n_resolvable"]:
            coords[(round(r["mixing_index_R"], 6), r["n_resolvable"])] += 1
    overlapped = {k: v for k, v in coords.items() if v > 1}

    seen, drawn = set(), set()
    for r in rows:
        if not r["n_resolvable"]:
            continue
        xy = (round(r["mixing_index_R"], 6), r["n_resolvable"])
        if xy in overlapped and xy in drawn:
            seen.add(key_of(r["assay_delta"]))
            continue            # 重疊點只畫一次，另以標籤說明數量
        drawn.add(xy)
        k = key_of(r["assay_delta"])
        mk, col, _lab = style[k]
        ax.scatter(xy[0], xy[1], marker=mk, s=44, facecolor=col,
                   edgecolor="white", linewidth=0.6, zorder=4)
        seen.add(k)

    for (x, y), nrep in overlapped.items():
        right = x < 0.25
        ax.annotate("%d coincident pairs" % nrep, xy=(x, y),
                    xytext=(12 if right else -12, 16), textcoords="offset points",
                    fontsize=7.5, ha="left" if right else "right", va="bottom",
                    color="#555555", linespacing=1.2,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED))  # 2.85→3.54

    # 失敗區 1（下方）：樣本數不足，高混合度只是雜訊
    ax.axhline(n_min, color=INK, lw=0.9, ls="--", zorder=2)
    ax.axhspan(0, n_min, color=PALE_GREY, zorder=1)
    ax.text(0.052, n_min + 0.5, r"$n_{\mathrm{min}}$ = %d" % n_min, fontsize=9.0,
            ha="left", va="bottom", color=INK)
    ax.text(0.052, n_min - 0.8, "Below comparison-count floor",
            fontsize=7.5, ha="left", va="top", color="#555555")

    # 失敗區 2（左側）：混合度 = 0，即 blind C = 1.000，無論 n 多大都零鑑別力
    ax.axvline(0.0, color="#b2182b", lw=0.9, ls="--", zorder=2)
    ax.text(0.010, 28.2, "Mixing = 0\nFixed ranking suffices",
            fontsize=8.0, ha="left", va="top", color=ACCENT, linespacing=1.2)

    ann = {
        "αvβ5 / αvβ6": (-12, 13, "primary", "right"),
        "αvβ6 / αvβ8": (12, 10, "control", "left"),
        "αvβ3 / αvβ5": (11, -14, "degenerate: C = 1.000", "left"),
    }
    for r in rows:
        if r["pair"] in ann and r["n_resolvable"]:
            dx, dy, lab, ha = ann[r["pair"]]
            ax.annotate("%s\n(%s)" % (r["pair"], lab),
                        xy=(r["mixing_index_R"], r["n_resolvable"]),
                        xytext=(dx, dy), textcoords="offset points",
                        fontsize=8.0, linespacing=1.2, color=INK, ha=ha,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color="#888888"))

    ax.set_xlabel("Mixing index  (1 $-$ fixed-ranking ceiling)")
    ax.set_ylabel("Resolvable comparisons  (n)")
    ax.set_xlim(-0.03, 0.60)
    ax.set_ylim(0, 29)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.5)

    # 2026-12-09: iterate over `style` itself, never over a second hand-written
    # list of keys. The earlier version listed the four Chinese keys here as well,
    # so when `style` was switched to English the legend silently became empty --
    # the same drift as key_of(), one layer down, and invisible because an empty
    # legend renders as no legend at all rather than as an error.
    handles = [Line2D([], [], marker=mk, color="none",
                      markerfacecolor=col, markeredgecolor="white",
                      markersize=5.5, label=lab)
               for k, (mk, col, lab) in style.items() if k in seen]
    assert handles, "Figure 3 legend is empty: `seen` and `style` have drifted apart"
    ax.legend(handles=handles, title="Assay differences", title_fontsize=8.0,
              loc="upper right", frameon=False, bbox_to_anchor=(1.0, 1.02),
              handletextpad=0.5, borderpad=0.2, labelspacing=0.5)
    save(fig, stem)


@plt.rc_context(WINDOW_FIGURE_STYLE)
def window_threshold_figures():
    """Draw the pair coverage mask, construct cutoffs, and window offset limit."""
    import numpy as np
    from window_threshold_scan import (
        windows, interface_indices, visible, max_visible_alpha,
        TEMPLATES, WINDOW, INTERVAL,
        ALPHA_ARG_CONTACT_1B, BETA_MIDAS_1B,
    )

    stem = "fig_coverage_mask"
    fig, ax = plt.subplots(figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.115, right=0.965, top=0.89, bottom=0.155)
    a_len, b_len = 605, 481
    L = a_len + b_len
    wins = windows(L)
    # For i ≤ j the latest window starting at or before i has the farthest end.
    # Trace that staircase along (j, i), then reflect it to get the exact mask.
    lower_outline = [(0, 0)]
    band_ends = [start for start, _ in wins[1:]] + [L]
    for (start, end), next_start in zip(wins, band_ends):
        lower_outline.extend([(end, start), (end, next_start)])
    upper_outline = [(i, j) for j, i in reversed(lower_outline[1:-1])]
    ax.add_patch(Polygon(lower_outline + upper_outline, closed=True,
                         facecolor=WINDOW_SHADE, edgecolor="none", zorder=2))
    ax.set(xlim=(0, L), ylim=(0, L))
    ax.axhline(a_len, color=WINDOW_REFERENCE, lw=0.6, ls="--", zorder=3)
    ax.axvline(a_len, color=WINDOW_REFERENCE, lw=0.6, ls="--", zorder=3)
    ax.text(a_len + 24, 888, r"$\alpha$/$\beta$ join",
            color=NEUTRAL, va="center", zorder=4)
    ax.text(405, 375, "in some window",
            ha="center", va="center", zorder=4)
    ax.text(175, 900, "never filled",
            ha="center", va="center", zorder=4)

    i_rgd, j_rgd = interface_indices(a_len)
    rgd_cell = (j_rgd + 0.5, i_rgd + 0.5)
    ax.scatter(*rgd_cell, marker="x", s=29, color=WINDOW_EXCEPTION,
               linewidth=1.05, zorder=5)
    ax.annotate("RGD anchor pair\n(%d, %d)\nnever filled" % (i_rgd, j_rgd),
                xy=rgd_cell, xytext=(807, 217), textcoords="data",
                color=WINDOW_EXCEPTION, linespacing=1.2, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.55, color=WINDOW_EXCEPTION,
                                shrinkB=4), zorder=6)
    ax.set_xticks([0, 350, 700, 1050])
    ax.set_yticks([0, 350, 700, 1050])
    ax.set_xlabel("Residue index  v")
    ax.set_ylabel("Residue index  u")
    ax.set_title("Pair coverage in αvβ6 (1086 residues)", loc="left")
    save(fig, stem)

    stem = "fig_construct_cutoffs"
    fig, ax = plt.subplots(figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.115, right=0.965, top=0.87, bottom=0.18)
    order = sorted(TEMPLATES, key=lambda t: t[2])
    ys = np.arange(len(order))
    thrs = [max_visible_alpha(BETA_MIDAS_1B[t[5]]) for t in order]
    # 臨界值隨 β 鏈而異 —— 畫成帶狀,再逐列標各自的刻度
    ax.axvspan(min(thrs), max(thrs), facecolor=WINDOW_CUTOFF_BAND,
               edgecolor=WINDOW_REFERENCE, linewidth=0.45, zorder=2)
    for y, (name, _pdb, a, b, akey, bkey) in zip(ys, order):
        pa, pb = ALPHA_ARG_CONTACT_1B[akey], BETA_MIDAS_1B[bkey]
        thr = max_visible_alpha(pb)
        vis = visible(a, b, pa, pb)
        ax.barh(y, a, height=0.27, facecolor=WINDOW_BAR,
                edgecolor=WINDOW_REFERENCE, linewidth=0.5,
                hatch=None if vis else "//", zorder=3)
        # 該列自己的臨界刻度
        ax.plot([thr, thr], [y - 0.34, y + 0.34], color=INK, lw=0.9,
                solid_capstyle="butt", zorder=6,
                path_effects=[pe.withStroke(linewidth=2.1, foreground="white")])
        delta = a - thr
        ax.text(1120, y, "%+d" % delta, va="center", ha="right",
                color=INK if vis else WINDOW_EXCEPTION, zorder=5)
    ax.set_yticks(ys)
    ax.set_yticklabels(["minimal" if t[0] == "最小構築" else t[0] for t in order])
    ax.set_xlim(0, 1180)
    ax.set_ylim(-0.78, len(order) + 0.30)
    ax.text(24, -0.53,
            r"Black ticks: $700-p_\beta$ (%d–%d aa)" % (min(thrs), max(thrs)),
            ha="left", va="center")
    ax.text(1120, len(order) + 0.07, "Length − cutoff", ha="right", va="top")
    ax.text(max(thrs) + 36, -0.53, "Above cutoff → pair unfilled",
            color=WINDOW_EXCEPTION, ha="left", va="center")
    ax.set_xlabel("$\\alpha$-chain construct length (aa)")
    ax.set_title("Construct-specific cutoffs", loc="left")
    ax.spines["left"].set_visible(False)
    ax.tick_params(left=False)
    save(fig, stem)

    stem = "fig_offset_limit"
    fig, ax = plt.subplots(figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.115, right=0.965, top=0.925, bottom=0.12)
    xs = np.arange(0, INTERVAL)
    safe = WINDOW - xs - 1
    ax.plot(xs, safe, color=INK, lw=0.95, zorder=4)
    ax.fill_between(xs, 0, safe, facecolor=WINDOW_SHADE, edgecolor="none", zorder=1)
    ax.axhline(INTERVAL, color=WINDOW_REFERENCE, lw=0.75, ls=":", zorder=3)
    ax.axhline(WINDOW, color=WINDOW_REFERENCE, lw=0.65, ls="--", zorder=3)

    i0 = ALPHA_ARG_CONTACT_1B["av"] - 1        # 0-based 索引
    i_mod = i0 % INTERVAL
    safe_here = WINDOW - i_mod - 1
    ax.axvline(i_mod, color=WINDOW_REFERENCE, lw=0.55, ls="-", zorder=3)
    ax.scatter([i_mod], [safe_here], marker="o", s=11, facecolor="white",
               edgecolor=INK, linewidth=0.7, zorder=6)

    ax.set_ylim(0, 900)
    ax.set_yticks([0, 200, 400, 600, 800])
    ax.text(344, WINDOW + 17, "window width 700",
            color=NEUTRAL, ha="right", va="bottom")
    ax.text(10, INTERVAL - 17, "guarantee = 350",
            color=NEUTRAL, ha="left", va="top")
    ax.text(25, 535, "Pairs can share a window",
            color=NEUTRAL, ha="left", va="top")
    ax.annotate("u = %d $\\Rightarrow$ safe\nonly to %d" % (i0, safe_here),
                xy=(i_mod, safe_here), xytext=(177, 647),
                ha="right", va="center", linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.55, color=WINDOW_REFERENCE,
                                shrinkB=3), zorder=7)

    # Every template used to be scattered at i_mod, the alpha-v landmark index,
    # although the loop already had its own pa in hand.  alpha-5/beta-1 has
    # pa = 227, so its phase is 226 and its safe distance 473, not 217 and 482 --
    # and this plot exists precisely to show that the safe distance depends on
    # where in the sequence the contact sits.  Plot each at its own index.
    for name, _pdb, a, b, akey, bkey in TEMPLATES:
        pa, pb = ALPHA_ARG_CONTACT_1B[akey], BETA_MIDAS_1B[bkey]
        d = a - pa + pb
        vis = visible(a, b, pa, pb)
        i_mod_t = (pa - 1) % INTERVAL
        ax.scatter([i_mod_t], [d], marker="o" if vis else "X", s=18 if vis else 15,
                   facecolor=NEUTRAL if vis else WINDOW_EXCEPTION, edgecolor="white",
                   linewidth=0.4, zorder=6)
    ax.annotate("506, 492\nboth $<$ 700, both fail", xy=(i_mod, 499),
                xytext=(245, 550), color=WINDOW_EXCEPTION,
                ha="left", va="center", linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.55, color=WINDOW_EXCEPTION,
                                shrinkB=3), zorder=7)
    ax.annotate("858 ($\\alpha$v$\\beta$3)\nexceeds even\nthe window width",
                xy=(i_mod, 858), xytext=(245, 828), color=WINDOW_EXCEPTION,
                ha="left", va="center", linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.55, color=WINDOW_EXCEPTION,
                                shrinkB=3), zorder=7)
    ax.annotate("355, 339\nboth pass", xy=(i_mod, 347),
                xytext=(245, 263), color=NEUTRAL, ha="left", va="center",
                linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.55, color=WINDOW_REFERENCE,
                                shrinkB=3), zorder=7)

    ax.set_xlim(0, 349)
    ax.set_xlabel("u mod %d" % INTERVAL)
    ax.set_ylabel("Separation  v $-$ u (residues)")
    ax.set_title("Window alignment sets the limit", loc="left")

    save(fig, stem)


def _audit_colors():
    """輸出前自檢：每個顏色對白底的 WCAG 對比度。

    只列**單獨承擔資訊**的元素；純裝飾與有高對比邊框的填色不列（見 wcag() 說明）。
    """
    checks = [
        ("圖1 直方圖長條 BAR", BAR, "#ffffff", 1.0, 3.0),
        ("圖2 LOCO 深色資料標籤", INK, "#ffffff", 1.0, 4.5),
        ("圖S2 未設限筆數長條", MASK_EDGE, "#ffffff", 1.0, 3.0),
        ("圖3 第三系列 marker TRI", TRI, PALE_GREY, 1.0, 3.0),
        ("圖2–4 引線・輔助虛線 MUTED", MUTED, "#ffffff", 1.0, 3.0),
        ("圖4 Nominal cutoff LABEL", LABEL, "#ffffff", 1.0, 4.5),
        ("圖7–9 深色文字 on 陰影", INK, WINDOW_SHADE, 1.0, 4.5),
        ("圖7–9 中性文字 on 陰影", NEUTRAL, WINDOW_SHADE, 1.0, 4.5),
        ("圖7–9 例外文字 on 陰影", WINDOW_EXCEPTION, WINDOW_SHADE, 1.0, 4.5),
        ("圖7、9 參考線 on 陰影", WINDOW_REFERENCE, WINDOW_SHADE, 1.0, 3.0),
        ("圖8 長條輪廓 on 區間帶", WINDOW_REFERENCE, WINDOW_CUTOFF_BAND, 1.0, 3.0),
        ("圖8 黑色刻度 on 區間帶", INK, WINDOW_CUTOFF_BAND, 1.0, 3.0),
        ("共用 ACCENT 文字", ACCENT, "#ffffff", 1.0, 4.5),
        ("共用 NEUTRAL 文字", NEUTRAL, "#ffffff", 1.0, 4.5),
    ]
    print("\n色彩自檢（ACS Appendix 2: 文字 4.5:1 / 非文字 3:1）:")
    bad = 0
    for name, fg, bg, a, thr in checks:
        r = wcag(fg, bg, a)
        ok = r >= thr
        bad += (not ok)
        print("  %-30s %5.2f / %.1f  %s" % (name, r, thr, "✓" if ok else "✗ 不合格"))
    if bad:
        raise SystemExit("色彩自檢有 %d 項不合格，先修再出圖。" % bad)


def table3_figure(data):
    """§2.5: retain the matrix totals, censoring definition, and six counts."""
    subtype_labels = list(PRETTY.values())
    uncensored = [
        sum(not cells[subtype][1] for cells in data.values()) for subtype in PRETTY
    ]
    total = sum(len(cells) for cells in data.values())
    censored = total - sum(uncensored)
    stem = "table03_ic50_censoring"
    fig, ax = plt.subplots(figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.12, right=0.965, top=0.73, bottom=0.18)
    fig.text(0.12, 0.94, "IC50 matrix size and censoring", fontsize=11,
             fontweight="bold", color=INK, va="top")
    fig.text(0.12, 0.84,
             f"{total} cells ({len(data)} ligands × {len(PRETTY)} subtypes)\n"
             f"Right-censored (> 10 000 nM)   {censored} / {total} = "
             f"{100 * censored / total:.1f} %",
             fontsize=8.5, color=INK, va="top", linespacing=1.25)
    positions = range(len(uncensored))
    ax.barh(positions, uncensored, color=MASK_EDGE, edgecolor=INK,
            linewidth=0.6, height=0.62)
    for y, value in enumerate(uncensored):
        ax.text(value + 0.55, y, str(value), va="center", color=INK)
    ax.set_yticks(list(positions), subtype_labels)
    ax.invert_yaxis()
    ax.set_xlim(0, len(data))
    ax.set_xlabel("Uncensored cells per subtype")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    save(fig, stem, eps=True)


def table7_figure(n_resolvable, n_both):
    """§4: read the frozen permutation summary, including its displayed precision."""
    import csv

    with open(os.path.join(HERE, "si_cluster_permutation.csv"),
              newline="", encoding="utf-8") as handle:
        records = list(csv.DictReader(
            line for line in handle if not line.startswith(("#", '"#'))))
    series = [
        ("resolvable only", f"Resolvable (n = {n_resolvable})", INK, "o", "-"),
        ("resolvable + directional", f"Resolvable + directional (n = {n_both})",
         ACCENT, "s", "--"),
    ]
    stem = "table07_loco_thresholds"
    fig, (shift_ax, p_ax) = plt.subplots(
        2, 1, sharex=True, figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]))
    fig.subplots_adjust(left=0.13, right=0.98, top=0.80, bottom=0.16, hspace=0.40)
    shift_ax.set_title("(a) Observed shift", loc="left", fontweight="bold")
    p_ax.set_title("(b) Permutation test", loc="left", fontweight="bold")

    for key, label, color, marker, linestyle in series:
        group = sorted((r for r in records if r["scoring_set"] == key),
                       key=lambda r: float(r["tanimoto_threshold"]))
        ticks = [(r["tanimoto_threshold"], r["n_clusters"]) for r in group]
        if key == series[0][0]:
            reference_ticks = ticks
        elif ticks != reference_ticks:
            raise ValueError("LOCO scoring sets have different thresholds or fold counts")
        xs = [float(threshold) for threshold, _ in ticks]
        for ax, field in ((shift_ax, "delta_vs_leave_one_ligand"),
                          (p_ax, "p_one_sided")):
            values = [r[field] for r in group]
            ys = [float(value) for value in values]
            regular_series = marker == "o"
            ax.plot(xs, ys, color=color, marker=marker, linestyle=linestyle,
                    lw=1.05, ms=3.6 if regular_series else 6.5,
                    markerfacecolor="white", label=label, zorder=4 if regular_series else 3)
            for x, y, value, row in zip(xs, ys, values, group):
                text = "±0.0000" if ax is shift_ax and y == 0 else value.replace("-", "−")
                emphasized = (ax is p_ax and not regular_series
                              and float(row["p_one_sided"]) < 0.05)
                ax.annotate(text, (x, y), xytext=(0, 6 if regular_series else -6),
                            textcoords="offset points", ha="center",
                            va="bottom" if regular_series else "top", fontsize=7.2,
                            fontweight="bold" if emphasized else "normal", color=color)
    handles, labels = shift_ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.13, 0.96),
               ncol=2, borderaxespad=0, frameon=False, fontsize=8)
    shift_ax.axhline(0, color=MUTED, linestyle=":", lw=0.8)
    shift_ax.set_ylim(-0.025, 0.004)
    shift_ax.set_ylabel("C-index Δ from LOO")
    p_ax.set_yscale("log")
    p_ax.set_ylim(0.0045, 1.8)
    p_ax.set_yticks([0.01, 0.05, 0.1, 0.5, 1], ["0.01", "0.05", "0.1", "0.5", "1"])
    p_ax.axhline(0.05, color=MUTED, linestyle=":", lw=0.8)
    p_ax.annotate("Nominal cutoff", xy=(0.96, 0.05),
                  xycoords=p_ax.get_yaxis_transform(), xytext=(0, -5),
                  textcoords="offset points", ha="right", va="top",
                  fontsize=7.5, color=LABEL)
    p_ax.minorticks_off()
    p_ax.set_ylabel("One-sided p (log scale)")
    p_ax.set_xticks(xs, [f"≥{threshold}\n{folds} folds"
                         for threshold, folds in reference_ticks])
    p_ax.set_xlim(0.46, 0.94)
    p_ax.set_xlabel("Tanimoto threshold and held-out folds", labelpad=5)
    for ax in (shift_ax, p_ax):
        ax.spines[["top", "right"]].set_visible(False)
    save(fig, stem, eps=True)


def table19_figure(rows):
    """§7.1: show pair counts and eligibility at every floor in the table."""
    sizes = {row["pair"]: row["n_resolvable"] for row in rows}
    main_n = sizes[f'{PRETTY["avb5"]} / {PRETTY["avb6"]}']
    control_n = sizes[f'{PRETTY["avb6"]} / {PRETTY["avb8"]}']
    floors = range(5, 16)
    counts = [sum(size >= floor for size in sizes.values()) for floor in floors]
    stem = "table19_subset_eligibility"
    fig, (counts_ax, eligibility_ax) = plt.subplots(
        2, 1, sharex=True, figsize=(SUBMISSION_FIGURE_WIDTH, FIGURE_HEIGHTS[stem]),
        gridspec_kw={"height_ratios": [1.4, 1]})
    fig.subplots_adjust(left=0.19, right=0.963, top=0.85, bottom=0.19, hspace=0.25)
    fig.text(0.19, 0.95, "Sensitivity of subset eligibility to the sample-size floor",
             fontsize=11, fontweight="bold", color=INK, va="top")
    counts_ax.step(floors, counts, where="mid", color=INK, lw=1.1)
    counts_ax.scatter(floors, counts, color=INK, s=15, zorder=3)
    counts_ax.set_ylim(5.55, 9.45)
    counts_ax.set_yticks(sorted(set(counts)))
    counts_ax.set_ylabel("Pairs passing")
    counts_ax.tick_params(axis="x", bottom=False)

    for y, limit in [(1, main_n), (0, control_n)]:
        included = [floor for floor in floors if floor <= limit]
        excluded = [floor for floor in floors if floor > limit]
        eligibility_ax.plot(included, [y] * len(included), "-o", ms=4,
                            color=INK, lw=1)
        eligibility_ax.text(5, y + 0.14, "Eligible", color=INK,
                            va="bottom", fontsize=7.5)
        if excluded:
            eligibility_ax.plot(excluded, [y] * len(excluded), "--x", ms=4.8,
                                color=ACCENT, lw=1)
            eligibility_ax.text(excluded[0], y + 0.14, "Excluded", color=ACCENT,
                                va="bottom", fontsize=7.5)
    eligibility_ax.set_yticks([1, 0], [f"Main (n = {main_n})", f"Control (n = {control_n})"])
    eligibility_ax.set_ylim(-0.35, 1.55)
    eligibility_ax.set_xticks(list(floors))
    eligibility_ax.set_xlim(4.65, 15.35)
    eligibility_ax.set_xlabel("Minimum number of resolvable pairs")
    eligibility_ax.spines["left"].set_visible(False)
    eligibility_ax.tick_params(axis="y", length=0)
    for ax in (counts_ax, eligibility_ax):
        ax.spines[["top", "right"]].set_visible(False)
    save(fig, stem, eps=True)


def main():
    _audit_colors()
    data = load()
    res, dr, counts = build_pairs(data)
    both = res + dr
    print("Figure 3:")
    figure1(res, both)
    print("Figure 4:")
    table7_figure(len(res), len(both))
    print("Figure 5:")
    rows = build_table(res, dr)
    figure2(rows)
    print("Figures 7–9:")
    window_threshold_figures()
    print("Supporting Information table visualizations:")
    table3_figure(data)
    table19_figure(rows)
    print("Figure 6 and supporting workflow figures:")
    make_workflow_figures(
        save, width_in=SUBMISSION_FIGURE_WIDTH, data=data,
        n_resolvable=len(res), n_directional=len(dr), counts=counts, wcag=wcag,
    )
    usable = [r for r in rows if r["n_resolvable"] >= 10]
    usable.sort(key=lambda r: -r["mixing_index_R"])
    print("\nn >= 10 的可用亞型對（依混合度遞減）:")
    for r in usable:
        print("  %-14s n=%2d  mixing=%.3f  %s"
              % (r["pair"], r["n_resolvable"], r["mixing_index_R"], r["assay_delta"]))


if __name__ == "__main__":
    main()
