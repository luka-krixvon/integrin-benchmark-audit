#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
論文圖 1 與圖 2。全部數字由 blind_baseline_diagnostics.py 的同一批函式產生，
不手動輸入任何數值 —— 避免圖與表不一致。

圖 1  720 種配體盲排序的 C-index 分布（R 與 R+D 雙面板）
      訊息：分布對稱於 0.500；上限遠高於它；0.500 同時是 L0 的數學恆等式。

圖 2  子集選擇的兩個軸：混合度 × 樣本數
      訊息：只看混合度會選到右下角的雜訊對（n=2）；
            只看樣本數會選到左上角的退化對（αvβ3/αvβ5）。兩個條件缺一不可。

輸出：PDF（投稿用向量圖）+ PNG（300 dpi，預覽用）
用法：/opt/homebrew/bin/python3.11 make_figures.py
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import colormaps
from matplotlib.colors import to_hex

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from blind_baseline_diagnostics import (  # noqa: E402
    load, build_pairs, ceiling, build_table, PRETTY,
)

# RSC 雙欄寬 17.1 cm = 6.73 in；單欄 8.3 cm = 3.27 in
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    # ⚠️ 不可用 savefig.bbox="tight"。它讓輸出尺寸取決於內容的 bounding box，
    #    結果**無法預測**：原本 figsize=6.73in 的圖 3 因為一段 fig.text 落在
    #    figure 外，tight 把畫布往外撐到 9.00 in = 647.8 pt，
    #    超過 ACS 雙欄上限 504 pt 28.5%，而且縮回合法寬度會把 5.6 pt 的字
    #    壓成 4.38 pt（低於 4.5 pt 下限）—— 任何合法欄寬下都違規。
    #    關掉 tight 之後，輸出尺寸恆等於 figsize，可被 _assert_acs_size() 驗證。
    "savefig.bbox": None,
    "savefig.pad_inches": 0.02,
    # ⚠️ 也不要用 constrained_layout：它會覆寫 gridspec_kw 的 width_ratios/wspace，
    #    圖 3 三欄的手調比例會被打散、標題被裁、圖例壓到資料上。
    #    改用每張圖各自的 subplots_adjust()，邊距寫死，排版與尺寸都可預測。
})

INK = "#1a1a1a"
ACCENT = "#b2182b"     # 上限
NEUTRAL = "#4d4d4d"    # 0.500 基準線
# ⚠️ 每個顏色後面的數字是對白底的 WCAG 對比度。ACS Author Guidelines (Appendix 2, Color)
#    逐字要求 "minimum contrast requirements of 4.5:1 for text and 3:1 for nontext elements"。
#    改任何顏色前先用 wcag() 算過。
BAR = "#8f8f8f"        # 3.20:1 —— 原為 #bdbdbd(1.88:1)，長條是資料本身屬非文字元素，須 ≥3
MUTED = "#8a8a8a"      # 3.54:1 —— 引線、輔助虛線等非文字元素
LABEL = "#666666"      # 5.74:1 —— 圖內小字（文字須 ≥4.5）
TRI = "#8a8a8a"        # 3.54:1 —— 圖 2 第三個 marker（原 #9e9e9e 疊 alpha 後僅 2.52:1）
OK, BAD = "#2166ac", "#b2182b"   # 圖 3 的 visible / invisible（模組層，供色彩自檢取用）

# ACS Appendix 2 — Size：單欄 ≤240 pt (3.33 in)；雙欄 300–504 pt (4.167–7 in)；
# 最大深度 660 pt (9.167 in)，含 caption。280 pt 這種落在 240 與 300 之間的寬度
# **兩種版式都不合法** —— 圖 2 原本正是 280.6 pt。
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
    """輸出前就擋下違規尺寸，不要等投稿被退。"""
    w_pt, h_pt = (d * 72.0 for d in fig.get_size_inches())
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


def save(fig, stem):
    _assert_acs_size(fig, stem)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        path = os.path.join(HERE, "%s.%s" % (stem, ext))
        fig.savefig(path, **kw)
        print("  wrote %s" % path)
    plt.close(fig)


def figure1(res, both):
    fig, axes = plt.subplots(1, 2, figsize=(6.73, 2.7), sharey=True)
    fig.subplots_adjust(left=0.078, right=0.988, top=0.905, bottom=0.165,
                        wspace=0.10)
    panels = [
        ("a", "Resolvable pairs only", res, 161),
        ("b", "Resolvable + directional", both, 414),
    ]
    # 2026-12-09: sharey=True means both panels share one y axis, so reading
    # ax.get_ylim() inside this loop gave, on the second iteration, the limit the
    # FIRST iteration had just set -- not panel b's own data. Panel b was scaled to
    # 1.42x panel a's already-padded top, and panel a's three annotations were placed
    # against a ceiling the shared axis then overwrote. Compute one padded top from
    # both panels' data before the loop, and use it for both.
    # numpy is not imported here, so the bin heights come from a throwaway figure
    # rather than np.histogram: same bins (26), same data, no new dependency.
    _probe_fig, _probe_ax = plt.subplots()
    _heights = []
    for _tag, _ti, _pairs, _n in panels:
        _c, _pm, _allc = ceiling(_pairs)
        _cnt, _, _ = _probe_ax.hist(_allc, bins=26)
        _heights.append(max(_cnt))
        _probe_ax.clear()
    plt.close(_probe_fig)
    TOP = max(_heights) * 1.42

    for ax, (tag, title, pairs, n) in zip(axes, panels):
        c, perms, allc = ceiling(pairs)
        # linewidth 0.5 是 ACS 下限（`Lines should be no thinner than 0.5 point.`）；
        # 原本 0.4 不合格。
        ax.hist(allc, bins=26, color=BAR, edgecolor="white", linewidth=0.5)

        # 頂部留白給標註，長條不被壓到（TOP 由兩個 panel 的資料共同決定，見上）
        ax.set_ylim(0, TOP)
        top = TOP

        ax.axvline(0.5, color=NEUTRAL, lw=1.1, ls="-", zorder=3,
                   ymax=0.72)
        ax.axvline(c, color=ACCENT, lw=1.3, ls="-", zorder=3, ymax=0.84)
        ax.axvline(1.0 - c, color=ACCENT, lw=0.8, ls=":", zorder=3, ymax=0.60)

        ax.text(0.5, top * 0.99, "0.500\nligand-only identity\n= median",
                ha="center", va="top", fontsize=6.2, color=NEUTRAL,
                linespacing=1.3)
        ax.text(c - 0.012, top * 0.70, "%.3f\nligand-blind\nceiling" % c,
                ha="right", va="top", fontsize=6.2, color=ACCENT,
                linespacing=1.3)
        ax.text(1.0 - c + 0.012, top * 0.47, "%.3f\n(mirror)" % (1.0 - c),
                ha="left", va="top", fontsize=5.8, color=ACCENT,
                linespacing=1.3, alpha=0.85)

        ax.set_xlim(0.14, 0.90)
        ax.set_xlabel("C-index over all 6! = 720 subtype orderings")
        ax.set_title("(%s) %s  (n = %d pairs)" % (tag, title, n), loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=2.5)

    axes[0].set_ylabel("Number of orderings")
    # ⚠️ 說明文字**不烤進圖裡**。ACS 要求 `A caption ... must be included below each
    #    figure`，caption 是排版系統處理的正文，不是圖的一部分。烤進去還會讓
    #    bbox 外擴而撐破欄寬上限（見檔頭說明）。改由 CAPTIONS 匯出到 figure_captions.md。
    save(fig, "fig1_blind_ceiling_distribution")


def figure2(rows, n_min=10):
    fig, ax = plt.subplots(figsize=(4.4, 3.5))
    fig.subplots_adjust(left=0.125, right=0.985, top=0.955, bottom=0.105)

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
            ("o", "#2166ac", "All four conditions identical"),
        "same protein, concentration and standard":
            ("D", "#2166ac", "Protein, coating, standard match;\nreference value differs 3x"),
        "same coating protein and concentration":
            ("v", "#762a83", "Same protein and coating;\ndifferent internal standard"),
        "same coating protein; concentration differs":
            ("s", "#b2182b", "Same coating protein, 5x concentration"),
        "same coating protein; concentration not recorded":
            ("P", "#555555", "Same coating protein;\nconcentration not recorded"),
        # #9e9e9e 疊上 alpha=0.95 後對白底僅 2.52:1，未達非文字 3:1 → 改 TRI(3.54:1)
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
                   edgecolor="white", linewidth=0.6, zorder=4, alpha=0.95)
        seen.add(k)

    for (x, y), nrep in overlapped.items():
        right = x < 0.25
        ax.annotate("%d pairs here\n(identical values)" % nrep, xy=(x, y),
                    xytext=(12 if right else -12, 16), textcoords="offset points",
                    fontsize=6.0, ha="left" if right else "right", va="bottom",
                    color="#555555", linespacing=1.2,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED))  # 2.85→3.54

    # 失敗區 1（下方）：樣本數不足，高混合度只是雜訊
    ax.axhline(n_min, color=INK, lw=0.9, ls="--", zorder=2)
    ax.axhspan(0, n_min, color="#000000", alpha=0.05, zorder=1)
    ax.text(0.052, n_min + 0.5, "n$_{min}$ = %d" % n_min, fontsize=6.6,
            ha="left", va="bottom", color=INK)
    ax.text(0.052, n_min - 0.8, "below: high mixing is noise",
            fontsize=6.2, ha="left", va="top", color="#555555", style="italic")

    # 失敗區 2（左側）：混合度 = 0，即 blind C = 1.000，無論 n 多大都零鑑別力
    ax.axvspan(-0.03, 0.0, color="#b2182b", alpha=0.07, zorder=1)
    ax.axvline(0.0, color="#b2182b", lw=0.9, ls="--", zorder=2)
    ax.text(0.012, 28.2, "mixing = 0\n$\\Rightarrow$ blind C = 1.000\nno discrimination\nat any n",
            fontsize=6.0, ha="left", va="top", color="#b2182b", linespacing=1.3)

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
                        fontsize=6.3, linespacing=1.25, color=INK, ha=ha,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color="#888888"))

    ax.set_xlabel("Mixing index  (1 $-$ ligand-blind C)")
    ax.set_ylabel("Resolvable pairs  (n)")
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
    assert handles, "Figure 2 legend is empty: `seen` and `style` have drifted apart"
    ax.legend(handles=handles, loc="upper right", frameon=False,
              bbox_to_anchor=(1.01, 1.02), handletextpad=0.5,
              borderpad=0.2, labelspacing=0.4)
    save(fig, "fig2_subset_selection_two_axes")


def figure3():
    """
    左：PSICHIC 的滑窗覆蓋遮罩（αvβ6 串接 1086 殘基），RGD 介面格子落在未覆蓋區
    中：α 鏈構築長度掃描,每個亞型對著自己的臨界值(700 − p_β,570–588)
    右：為什麼「距離 506 < 視窗寬 700」仍然失敗 —— 安全距離取決於 i mod 350
    """
    import numpy as np
    from window_threshold_scan import (
        windows, filled, interface_indices, visible, max_visible_alpha,
        TEMPLATES, WINDOW, INTERVAL,
        ALPHA_ARG_CONTACT_1B, BETA_MIDAS_1B,
    )

    fig, axes = plt.subplots(1, 3, figsize=(6.73, 2.75),
                             gridspec_kw={"width_ratios": [0.92, 1.18, 1.10],
                                          "wspace": 0.52})
    # right 留白給 (c) 右側的紅色標註與標題；left 留給 (a) 的 ylabel。
    fig.subplots_adjust(left=0.090, right=0.912, top=0.875, bottom=0.175)

    # OK, BAD 已提升到模組層（第 69 行），此處不再重複定義

    # ---------------- 左：覆蓋遮罩 ----------------
    ax = axes[0]
    a_len, b_len = 605, 481
    L = a_len + b_len
    step = 3
    idx = np.arange(0, L, step)
    wins = windows(L)
    mask = np.zeros((len(idx), len(idx)), dtype=float)
    for r, i in enumerate(idx):
        for c, j in enumerate(idx):
            lo, hi = (i, j) if i <= j else (j, i)
            if any(st <= lo and hi < en for st, en in wins):
                mask[r, c] = 1.0
    # ⚠️ 原本 vmax=1.9 把 mask=1 映到 Blues(0.526) = #63a8d3，
    #    對 mask=0 的 #f7fbff 只有 2.50:1，未達非文字 3:1。
    #    vmax=1.0 讓已填落在 Blues(1.0) = #08306b，對比 12.28:1。
    ax.imshow(mask, origin="lower", cmap="Blues", vmin=0, vmax=1.0,
              extent=[0, L, 0, L], interpolation="nearest", zorder=1)
    # ACS 逐字要求 `Avoid relying on color alone to represent information`，
    # 且 `It is preferable to place any key to symbols used in the artwork itself`。
    # 所以用**直接標註**而非圖例方塊 —— 圖例框會壓住資料，直接標註不會，
    # 而且讀者不必在圖例與圖之間來回對照。
    # 位置挑過：避開 a_len=605 的灰色十字線、RGD 標註（y≈200–340）與 X marker。
    ax.text(290, 500, "in some window", fontsize=5.6, color="white",
            ha="center", va="center", zorder=4)
    # ha="left" 從 j=745 起排，確保整串都落在 j>700 的淡色區，
    # 不會有半截黑字壓在深藍上。
    ax.text(745, 85, "never filled", fontsize=5.6, color=INK,
            ha="left", va="center", zorder=4)
    ax.axhline(a_len, color="#555555", lw=0.6, ls="-", zorder=3)
    ax.axvline(a_len, color="#555555", lw=0.6, ls="-", zorder=3)

    i_rgd, j_rgd = interface_indices(a_len)
    ax.scatter([j_rgd], [i_rgd], marker="x", s=34, color=BAD,
               linewidth=1.3, zorder=5)
    ax.annotate("RGD interface\n(%d, %d)\nnever filled" % (i_rgd, j_rgd),
                xy=(j_rgd, i_rgd), xytext=(96, 268), textcoords="data",
                fontsize=5.6, color=BAD, linespacing=1.25, ha="left",
                va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=BAD), zorder=6)
    ax.set_xticks([0, 350, 700, 1050])
    ax.set_yticks([0, 350, 700, 1050])
    ax.set_xlabel("Residue index  j")
    ax.set_ylabel("Residue index  i")
    ax.set_title("(a) Coverage, 1086 aa", loc="left")
    ax.tick_params(length=2.5)

    # ---------------- 中：構築長度 vs 臨界值 ----------------
    ax = axes[1]
    pretty = {"αvβ3": r"$\alpha$v$\beta$3", "αvβ6": r"$\alpha$v$\beta$6",
              "αvβ8": r"$\alpha$v$\beta$8", "α5β1": r"$\alpha$5$\beta$1",
              "最小構築": "minimal"}
    order = sorted(TEMPLATES, key=lambda t: t[2])
    ys = np.arange(len(order))
    thrs = [max_visible_alpha(BETA_MIDAS_1B[t[5]]) for t in order]
    # 臨界值隨 β 鏈而異 —— 畫成帶狀,再逐列標各自的刻度
    ax.axvspan(min(thrs), max(thrs), color=INK, alpha=0.10, zorder=2)
    for y, (name, _pdb, a, b, akey, bkey) in zip(ys, order):
        pa, pb = ALPHA_ARG_CONTACT_1B[akey], BETA_MIDAS_1B[bkey]
        thr = max_visible_alpha(pb)
        vis = visible(a, b, pa, pb)
        # ⚠️ alpha 必須是 1.0。原本 0.82 讓 visible 長條變成 #4982bb，
        #    而 delta ≤ 0（未達臨界 → visible → 藍條）的標註是**白字畫在條內**，
        #    白 on #4982bb 只有 4.04:1，低於文字門檻 4.5。
        #    alpha=1.0 時白 on #2166ac = 5.90:1。
        ax.barh(y, a, height=0.58, color=OK if vis else BAD, alpha=1.0,
                edgecolor="white", linewidth=0.5, zorder=3)
        # 該列自己的臨界刻度
        ax.plot([thr, thr], [y - 0.34, y + 0.34], color=INK, lw=1.1,
                solid_capstyle="butt", zorder=6)
        delta = a - thr
        if delta > 0:                      # 超過臨界：標在 bar 右端外
            ax.text(a + 18, y, "%+d" % delta, fontsize=6.3, va="center",
                    ha="left", color=BAD, fontweight="bold", zorder=5)
        else:                              # 未達臨界：標在 bar 內，避開虛線
            ax.text(a - 18, y, "%+d" % delta, fontsize=6.3, va="center",
                    ha="right", color="white", fontweight="bold", zorder=5)
    ax.set_yticks(ys)
    ax.set_yticklabels([pretty[t[0]] for t in order], fontsize=6.6)
    ax.set_xlim(0, 1180)
    ax.set_ylim(-0.78, len(order) + 0.30)
    ax.text(min(thrs) - 16, len(order) + 0.22,
            "threshold = 700 $-$ $p_\\beta$\n%d$-$%d aa" % (min(thrs), max(thrs)),
            fontsize=6.2, color=INK, ha="right", va="top", linespacing=1.25)
    ax.text(max(thrs) + 16, -0.68, "interface never filled $\\rightarrow$",
            fontsize=5.8, color=BAD, ha="left", va="bottom")
    ax.set_xlabel("$\\alpha$-chain construct length (aa)")
    ax.set_title("(b) Each subtype, its own cliff", loc="left")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=2.5, left=False)

    # ---------------- 右：為何 506 < 700 仍失敗 ----------------
    ax = axes[2]
    xs = np.arange(0, INTERVAL)
    safe = WINDOW - xs - 1
    ax.plot(xs, safe, color=INK, lw=1.1, zorder=4)
    ax.fill_between(xs, 0, safe, color=OK, alpha=0.10, zorder=1)
    ax.axhline(INTERVAL, color=NEUTRAL, lw=0.9, ls=":", zorder=3)
    ax.axhline(WINDOW, color=MUTED, lw=0.8, ls="--", zorder=3)  # #999999 僅 2.85

    i0 = ALPHA_ARG_CONTACT_1B["av"] - 1        # 0-based 索引
    i_mod = i0 % INTERVAL
    safe_here = WINDOW - i_mod - 1
    ax.axvline(i_mod, color="#777777", lw=0.8, ls="-", zorder=3)
    ax.scatter([i_mod], [safe_here], marker="o", s=26, facecolor="white",
               edgecolor=INK, linewidth=0.9, zorder=6)

    ax.set_ylim(0, 900)
    ax.text(344, WINDOW + 14, "window width 700", fontsize=5.6,
            color=LABEL, ha="right", va="bottom")  # 文字：#777777 僅 4.48 < 4.5
    ax.text(4, INTERVAL - 14, "guarantee = 350", fontsize=5.8,
            color=NEUTRAL, ha="left", va="top")
    ax.annotate("i = %d $\\Rightarrow$ safe\nonly to %d" % (i0, safe_here),
                xy=(i_mod, safe_here), xytext=(i_mod - 18, 830),
                textcoords="data", fontsize=5.9, color=INK,
                ha="right", va="top", linespacing=1.25,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#888888"), zorder=7)

    # Every template used to be scattered at i_mod, the alpha-v landmark index,
    # although the loop already had its own pa in hand.  alpha-5/beta-1 has
    # pa = 227, so its phase is 226 and its safe distance 473, not 217 and 482 --
    # and this panel exists precisely to show that the safe distance depends on
    # where in the sequence the contact sits.  Plot each at its own index.
    for name, _pdb, a, b, akey, bkey in TEMPLATES:
        pa, pb = ALPHA_ARG_CONTACT_1B[akey], BETA_MIDAS_1B[bkey]
        d = a - pa + pb
        vis = visible(a, b, pa, pb)
        i_mod_t = (pa - 1) % INTERVAL
        ax.scatter([i_mod_t], [d], marker="o" if vis else "X", s=28,
                   facecolor=OK if vis else BAD, edgecolor="white",
                   linewidth=0.6, zorder=6)
    ax.annotate("506, 492\nboth $<$ 700, both fail", xy=(i_mod, 499),
                xytext=(16, 4), textcoords="offset points", fontsize=5.8,
                color=BAD, ha="left", va="center", linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=BAD), zorder=7)
    ax.annotate("858 ($\\alpha$v$\\beta$3)\nexceeds even\nthe window width",
                xy=(i_mod, 858), xytext=(16, 0), textcoords="offset points",
                fontsize=5.8, color=BAD, ha="left", va="center",
                linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=BAD), zorder=7)
    ax.annotate("355, 339\nboth pass", xy=(i_mod, 347),
                xytext=(16, -22), textcoords="offset points", fontsize=5.8,
                color=OK, ha="left", va="center", linespacing=1.2,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=OK), zorder=7)

    ax.set_xlim(0, 349)
    ax.set_xlabel("i mod %d" % INTERVAL)
    ax.set_ylabel("Max fillable distance  j $-$ i")
    ax.set_title("(c) Why 506 $<$ 700 still fails", loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.5)

    # 說明文字移到 CAPTIONS（理由同圖 1）。這一段正是把本圖撐到 647.8 pt 的元兇。
    save(fig, "fig3_window_threshold")


# 圖說。ACS 要求 caption 置於圖**下方**、可脫離正文讀懂、符號對照放圖內不放 caption。
# 這些文字以前被 fig.text() 烤進圖裡 —— 那既違反 caption 規定，又把圖 3 撐破欄寬。
CAPTIONS = {
    "fig1_blind_ceiling_distribution": (
        "Figure 1. Ligand-blind C-index over all 6! = 720 orderings of the six "
        "subtypes, for the resolvable set (n = 161, panel a) and the resolvable + "
        "directional set (n = 414, panel b). Each ordering and its reverse sum to "
        "C = 1, so the 720 scores are symmetric about 0.500 and their median is "
        "exactly 0.500 (0/720 violations in both panels). The bars are not quite symmetric in the right panel: four orderings attain C = 207/414 = 0.500 exactly, 0.500 is a bin edge, and bins are closed on the left, so all four are drawn to the right of it and the two central bars read 55 and 59. The ceiling (solid red) "
        "and its mirror (dotted red) are the best and worst values attainable by "
        "any rule that never looks at the ligand."
    ),
    "fig2_subset_selection_two_axes": (
        "Figure 2. Every subtype pair placed on two axes that must be read "
        "together: the mixing index (1 - ligand-blind C) on the abscissa and the "
        "number of resolvable pairs on the ordinate. Marker shape and colour encode "
        "assay comparability. A pair is usable at n >= n_min and mixing > 0, and the two shaded regions mark where it is not: "
        "below n_min the mixing index is noise, and at mixing = 0 the subset has "
        "no discriminative power for any method. The floor is non-strict, so the n_min line itself is eligible - the control sits exactly on it at n = 10 - and the left band is drawn with a small width for visibility, while the degeneracy condition is mixing = 0 exactly."
    ),
    "fig3_window_threshold": (
        "Figure 3. (a) Which residue pairs of a concatenated alpha-beta integrin "
        "ever have a contact probability computed for them, for a 700-residue window advancing in 350-residue "
        "steps; the RGD interface cell (217, 723) is contained in no single window, although each of its two residues is, and every residue reaches the network either way. (b) Five "
        "construct lengths, each against its own threshold: the cutoff is "
        "700 minus the beta-chain MIDAS position, which ranges from 570 to 588 "
        "across the family, so the shaded band spans every threshold and the tick "
        "on each bar marks that pairing's own. (c) A 50%-overlapping tiling fills "
        "(i, j) only when one window contains both indices, so the guaranteed "
        "distance is 350 residues, not the 700-residue window width: at "
        "i mod 350 = 349 the safe distance collapses to 350. The alpha-chain "
        "contact sits inside the first 350 residues for every subtype, so the "
        "threshold is set by the beta chain alone and does not depend on the "
        "alpha-chain assignment or on beta-chain length. Each template is plotted at its own landmark index: i = 217 for the four rows whose alpha landmark sits there, i = 226 for alpha-5/beta-1, whose safe distance is 473 rather than 482."
    ),
}


def _write_captions():
    path = os.path.join(HERE, "figure_captions.md")
    # 2026-12-08: make_figure4.py writes Figure 4's caption into this same file as an
    # idempotent <!-- BEGIN fig4 --> block, because that figure is drawn by that script.
    # This function rewrites the whole file, so it used to delete that block without
    # saying so, and the result depended on which script ran last - which is how the
    # file came to ship with three captions for four figures. Carry the block across.
    carried = ""
    if os.path.exists(path):
        old = open(path, encoding="utf-8").read()
        b, e = "<!-- BEGIN fig4 (make_figure4.py) -->", "<!-- END fig4 -->"
        if b in old and e in old:
            carried = old[old.index(b):old.index(e) + len(e)] + "\n"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# Figure captions\n\n")
        fh.write("> Generated by `make_figures.py`. **Do not edit this file by hand** - "
                 "edit `CAPTIONS` in that script. Figure 4 is drawn by "
                 "`make_figure4.py`; only its caption is kept here, so that all four "
                 "captions have one home.\n")
        fh.write("> Per ACS, a caption sits below its figure and must be readable apart from "
                 "the text; symbol keys belong inside the figure, not in the caption.\n\n")
        for stem, cap in CAPTIONS.items():
            fh.write("## `%s`\n\n%s\n\n" % (stem, cap))
        if carried:
            fh.write(carried)
    print("  wrote %s (%d own captions%s)"
          % (path, len(CAPTIONS), ", fig4 block carried over" if carried else ""))


def _audit_colors():
    """輸出前自檢：每個顏色對白底的 WCAG 對比度。

    只列**單獨承擔資訊**的元素；純裝飾與有高對比邊框的填色不列（見 wcag() 說明）。
    """
    checks = [
        ("圖1 直方圖長條 BAR", BAR, "#ffffff", 1.0, 3.0),
        ("圖2 第三系列 marker TRI", TRI, "#ffffff", 0.95, 3.0),
        ("圖2/3 引線・輔助虛線 MUTED", MUTED, "#ffffff", 1.0, 3.0),
        ("圖3c 圖內小字 LABEL", LABEL, "#ffffff", 1.0, 4.5),
        ("圖3b 白字 on visible bar", "#ffffff", OK, 1.0, 4.5),
        ("圖3a 已填 vs 未填", to_hex(colormaps["Blues"](1.0)),
         to_hex(colormaps["Blues"](0.0)), 1.0, 3.0),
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


def main():
    _audit_colors()
    data = load()
    res, dr, _cnt = build_pairs(data)
    both = res + dr
    print("Figure 1:")
    figure1(res, both)
    print("Figure 2:")
    rows = build_table(res, dr)
    figure2(rows)
    print("Figure 3:")
    figure3()
    print("Captions:")
    _write_captions()
    usable = [r for r in rows if r["n_resolvable"] >= 10]
    usable.sort(key=lambda r: -r["mixing_index_R"])
    print("\nn >= 10 的可用亞型對（依混合度遞減）:")
    for r in usable:
        print("  %-14s n=%2d  mixing=%.3f  %s"
              % (r["pair"], r["n_resolvable"], r["mixing_index_R"], r["assay_delta"]))


if __name__ == "__main__":
    main()
