#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Draw Figure 8, the 4UM9 structure and its sequence-window coverage.

Panel (a) uses the PyMOL render and distances from the deposited coordinates.
Panel (b) uses the resolved sequences from the PSICHIC training split.
Captions are maintained with the manuscript.

⚠️ 沿用 make_figures.py 的版式鐵則：不可用 savefig.bbox="tight"、不可用
   constrained_layout；輸出尺寸必須恆等於 figsize 以便 _assert_acs_size() 驗證。

用法：/opt/homebrew/bin/python3.11 make_figure4.py
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import matplotlib.image as mpimg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_figures import (  # noqa: E402
    INK, LABEL, MUTED, BAD, SUBMISSION_FIGURE_WIDTH, save, wcag,
)
from window_threshold_scan import WINDOW, max_visible_alpha  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8,
    "axes.linewidth": 0.7,
    "savefig.bbox": None,
    "savefig.pad_inches": 0.02,
})

PANEL_PNG = os.path.join(HERE, "fig4a_struct.png")
PANEL_JSON = os.path.join(HERE, "fig4a_anchors.json")

# 與 panel (a) 的 PyMOL 配色對應（深色版，供 panel (b) 的點與段落使用）
AV_DARK, B6_DARK = "#18365C", "#8F3D00"
AV_PALE, B6_PALE = "#D8E4F1", "#F4E4D4"
WINDOW_FILL = "#E7EFF6"
WINDOW_EDGE = "#45627F"

FIG_W = SUBMISSION_FIGURE_WIDTH  # Letter 投稿稿件的文字區寬度
CONTACT_TICK = "#3c3c3c"  # INK 以 85% 不透明度疊在白底的等效實色


def load_distances():
    """四個標註距離，由 copy_distances.py 從座標算出。

    不手抄 —— 4UM9 有兩份複合體，兩份數字不同，先前版本因此混用過。
    """
    f = os.path.join(HERE, "fig4_distances.json")
    if not os.path.exists(f):
        sys.exit("缺 fig4_distances.json；請先跑 python3.11 copy_distances.py")
    d = json.load(open(f))
    return d["used"], d["copies"][d["used"]]


def load_panel():
    if not (os.path.exists(PANEL_PNG) and os.path.exists(PANEL_JSON)):
        sys.exit("缺 fig4a_struct.png / fig4a_anchors.json；"
                 "請先跑 python3 render_structure_panel.py")
    return mpimg.imread(PANEL_PNG), json.load(open(PANEL_JSON))


def chain_lengths():
    """4UM9 在 PSICHIC 釋出 split 裡的實際樣子（座標殘基，非 RCSB entity 全長）。

    由 fig4_meta.py 產生，其接觸清單轉引自 interface_span_scan.json，
    位置一律 1-based。稿件 §6.4 用 entity 全長、§6.5 用這一份，兩者結論相反。
    """
    f = os.path.join(HERE, "fig4_psichic_meta.json")
    if not os.path.exists(f):
        sys.exit("缺 fig4_psichic_meta.json；請先跑 "
                 "python3.11 fig4_meta.py --data <PSICHIC split 目錄>")
    return json.load(open(f))


def _check_colors():
    """Check text and marks on their immediate backgrounds."""
    text_pairs = [
        (AV_DARK, AV_PALE), (B6_DARK, B6_PALE), (INK, WINDOW_FILL),
        (AV_DARK, "#ffffff"), (B6_DARK, "#ffffff"), (BAD, "#ffffff"),
        (INK, "#ffffff"), (LABEL, "#ffffff"), ("#8E1246", "#ffffff"),
        ("#14521A", "#ffffff"),
    ]
    mark_pairs = [
        (AV_DARK, AV_PALE), (B6_DARK, B6_PALE), (CONTACT_TICK, "#ffffff"),
        (WINDOW_EDGE, WINDOW_FILL), (WINDOW_EDGE, "#ffffff"),
        (BAD, "#ffffff"), (MUTED, "#ffffff"),
    ]
    for pairs, minimum, kind in ((text_pairs, 4.5, "text"), (mark_pairs, 3, "marks")):
        ratios = [(wcag(fg, bg), fg, bg) for fg, bg in pairs]
        ratio, fg, bg = min(ratios)
        if ratio < minimum:
            raise SystemExit(f"Figure 8 {kind}: {fg} on {bg} = {ratio:.2f}:1 < {minimum}:1")
        print(f"    colour contrast: {kind} minimum {ratio:.2f}:1 ✓")


def _check_dpi(png_path, width_in, min_dpi=300):
    """寫檔後核對實際像素密度，不相信 savefig 的 dpi 參數。"""
    from PIL import Image
    w_px = Image.open(png_path).size[0]
    actual = w_px / width_in
    if actual < min_dpi - 0.5:
        raise SystemExit(f"{os.path.basename(png_path)}: 實際 {actual:.1f} dpi < {min_dpi}")
    print(f"    raster check: {w_px} px / {width_in} in = {actual:.1f} dpi ✓")


def main():
    img, anc = load_panel()
    copy_lbl, D = load_distances()
    if anc.get("copy") and anc["copy"] != copy_lbl:
        sys.exit(f"panel (a) 渲染的是 {anc['copy']}，距離取自 {copy_lbl} —— 副本不一致")
    meta = chain_lengths()
    av_len, b6_len, total = meta["a_len"], meta["b_len"], meta["total"]
    i_av = meta["anchor_a"]["concat1"]      # 串接後 1-based
    i_b6 = meta["anchor_b"]["concat1"]
    gap = i_b6 - i_av
    wins = meta["windows_0based"]
    span = meta["span1"]
    ticks = sorted(meta["contacts1_a"] + meta["contacts1_b"])
    assert meta["window_width"] == WINDOW and not meta["span_fits_any_window"]

    ih, iw = img.shape[0], img.shape[1]
    native_dpi = iw / FIG_W
    if native_dpi < 300:
        sys.exit(f"Figure 8(a) has only {native_dpi:.1f} native dpi")
    print(f"    panel (a) native raster: {iw} px / {FIG_W} in = {native_dpi:.1f} dpi ✓")
    pa_h = FIG_W * ih / iw           # panel (a) 等比高度
    pb_h = 2.24                      # panel (b) 含窗帶、刻度與說明所需的總高
    fig_h = pa_h + pb_h

    fig = plt.figure(figsize=(FIG_W, fig_h))
    axa = fig.add_axes([0, pb_h / fig_h, 1, pa_h / fig_h])
    axa.imshow(img, interpolation="antialiased")
    axa.set_xlim(0, iw); axa.set_ylim(ih, 0); axa.axis("off")

    A = anc["anchors"]
    xav, yav = A["av_anchor"]; xb6, yb6 = A["b6_anchor"]

    label_box = dict(boxstyle="square,pad=0.15", fc="white", ec="none")

    def tag(x, y, label, dx, dy, color, weight="normal"):
        axa.annotate(
            label, xy=(x, y), xytext=(x + dx, y + dy), ha="center", va="center",
            fontsize=8.0, color=color, fontweight=weight, zorder=6, bbox=label_box,
            arrowprops=dict(arrowstyle="-", lw=0.7, color=MUTED, shrinkA=2, shrinkB=5))

    # Place the two chain labels outside the ligand cluster in either camera orientation.
    side = -1 if xav < xb6 else 1
    tag(xav, yav, "αv Asp218", side * 0.13 * iw, -0.10 * ih, AV_DARK, "bold")
    tag(xb6, yb6, "β6 Asp123", -side * 0.15 * iw, -0.07 * ih, B6_DARK, "bold")
    tag(*A["mg"], "MIDAS Mg(II)", -side * 0.10 * iw, 0.24 * ih, "#8E1246")
    tag(*A["rgd"], "RGD of proTGF-β3", side * 0.10 * iw, -0.15 * ih, "#14521A")
    axa.text((xav + xb6) / 2, max(yav, yb6) + 0.055 * ih,
             f"Cα–Cα  {D['anchor_ca_to_anchor_ca']} Å", ha="center", va="top",
             fontsize=8.0, color=INK, fontweight="bold", zorder=6, bbox=label_box)
    axa.text(0.012 * iw, 0.04 * ih, "a", fontsize=10, fontweight="bold",
             color=INK, ha="left", va="top", bbox=label_box)
    axa.text(0.988 * iw, 0.04 * ih, f"4UM9 ({copy_lbl})  ·  αvβ6  ·  2.50 Å",
             fontsize=7.5, color=LABEL, ha="right", va="top", bbox=label_box)

    # Every lane uses the same one-based residue axis. The edges of a residue
    # interval lie half a position beyond its first and last included residue.
    axb = fig.add_axes([0.06, 0.02 * pb_h / fig_h, 0.91, 0.90 * pb_h / fig_h])
    axb.set_xlim(-8, total + 10)
    axb.set_ylim(-0.34, 1.06)
    axb.axis("off")
    axb.text(-0.045, 1.02, "b", transform=axb.transAxes, fontsize=10,
             fontweight="bold", color=INK, ha="left", va="top")

    span_mid = (span["lo"] + span["hi"]) / 2
    axb.text(span_mid, 1.00, f"Interface contacts span {span['width']} residues",
             ha="center", va="center", fontsize=9.2, color=BAD, fontweight="bold")
    axb.annotate("", xy=(span["lo"], 0.81), xytext=(span["hi"], 0.81),
                 arrowprops=dict(arrowstyle="<->", lw=1.0, color=BAD, shrinkA=0, shrinkB=0))
    for x in (span["lo"], span["hi"]):
        axb.plot([x, x], [0.76, 0.81], lw=0.8, color=BAD)
        axb.text(x, 0.84, str(x), ha="center", va="bottom", fontsize=8.0, color=BAD)

    bar_y, bar_h = 0.33, 0.17
    for start, width, fill, edge, label in [
            (0.5, av_len, AV_PALE, AV_DARK, f"αv  ({av_len} aa)"),
            (av_len + 0.5, b6_len, B6_PALE, B6_DARK, f"β6  ({b6_len} aa)")]:
        axb.add_patch(Rectangle((start, bar_y), width, bar_h,
                                lw=0.8, facecolor=fill, edgecolor=edge))
        axb.text(start + width * (0.60 if start < 1 else 0.50), bar_y + bar_h / 2, label,
                 ha="center", va="center", fontsize=8.5, color=edge, fontweight="bold")

    for x, marker, color, label in [
            (i_av, "o", AV_DARK, f"αv Asp218  ·  {i_av}"),
            (i_b6, "s", B6_DARK, f"β6 Asp123  ·  {i_b6}")]:
        axb.plot([x, x], [0.43, 0.61], lw=0.8, color=color, zorder=3)
        axb.plot(x, bar_y + bar_h / 2, marker=marker, ms=6.0, color=color,
                 mec="white", mew=0.7, zorder=4)
        axb.text(x, 0.64, label, ha="center", va="bottom",
                 fontsize=8.5, color=color, fontweight="bold")

    axb.vlines(ticks, 0.255, 0.304, lw=0.8, color=CONTACT_TICK)
    for x, align in ((1, "left"), (av_len, "center"), (total, "right")):
        axb.text(x, 0.223, str(x), ha=align, va="top", fontsize=8.0, color=LABEL)

    for k, (lo0, hi0) in enumerate(wins):
        y = -0.015 - 0.17 * k
        width = hi0 - lo0
        axb.add_patch(Rectangle((lo0 + 0.5, y), width, 0.12,
                                lw=0.9, facecolor=WINDOW_FILL if k == 0 else "white",
                                edgecolor=WINDOW_EDGE, linestyle="-" if k == 0 else "--"))
        suffix = "" if width == WINDOW else f"  ({width} aa, truncated)"
        axb.text((lo0 + hi0 + 1) / 2, y + 0.06,
                 f"Window {k}  ·  {lo0 + 1}–{hi0}{suffix}",
                 ha="center", va="center", fontsize=8.0, color=INK)

    axb.text(total / 2, -0.276,
             f"{WINDOW}-residue window cannot hold the {span['width']}-residue interface",
             ha="center", va="center", fontsize=8.4, color=BAD, fontweight="bold")

    _check_colors()
    save(fig, "fig4_interface_vs_sequence")
    _check_dpi(os.path.join(HERE, "fig4_interface_vs_sequence.png"), FIG_W)
    print(f"αv {av_len} aa + β6 {b6_len} aa = {total} aa（PSICHIC split 的座標殘基）")
    print(f"接觸 {len(ticks)} 個，跨度 {span['lo']}–{span['hi']} = {span['width']} aa")
    print(f"窗 {wins}；窗長 {WINDOW} < 跨度 {span['width']} → 無窗可涵蓋全介面")
    print(f"代表錨點 {i_av} / {i_b6}（相距 {gap}），同屬窗 "
          f"{meta['anchors_share_window']}")


if __name__ == "__main__":
    main()
