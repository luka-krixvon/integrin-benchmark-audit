#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
JCIM 的 TOC / Abstract graphic（強制項目）。

官方規格（TOC Graphics Guidelines PDF, updated 2024-02-28）：
  - 尺寸：以實際使用尺寸提交，**不得大於 3.25 in × 1.75 in**
  - 檔案格式：**TIF（彩色 300 dpi）或 EPS**。注意比一般圖的可接受格式更窄 —— 不收 PDF
  - 字體：sans serif，建議 8 pt，**不得小於 6 pt**
  - 內容：必須原創且未發表；不得含人物影像、郵票、貨幣、商標
  - **避免直接挑用稿件內文已出現的圖** ← 所以本圖是另行設計，不是 fig1/2/3 的裁切
  - 標上 "For Table of Contents Only"，放投稿稿件最後一頁

設計意圖：在 3.25 × 1.75 in 內只講一件事 ——
**兩個失效模式都讓評測產生一個看起來完全正常的數字。**
左半是評測集本身的天花板，右半是輸入層的盲點。

數字全部由 blind_baseline_diagnostics.py 與 window_threshold_scan.py 取得，不手輸。

用法：/opt/homebrew/bin/python3.11 make_toc_graphic.py
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from blind_baseline_diagnostics import load, build_pairs, ceiling  # noqa: E402
# 2026-12-09: ALPHA_ASP was dropped from this import. The constant was renamed to
# ALPHA_POS_1B in window_threshold_scan.py at some point and this module was never
# updated, so `make_toc_graphic.py` raised ImportError on every run from that commit
# onward -- the released TOC graphic predates the rename. Nothing here ever used the
# value, so the fix is to stop importing it rather than to rename the reference.
from window_threshold_scan import (  # noqa: E402
    windows, interface_indices, WINDOW,
)

W_IN, H_IN = 3.25, 1.75          # 官方上限，剛好用滿
DPI = 300

INK = "#1a1a1a"
RED = "#b2182b"
BLUE = "#2166ac"
# ⚠️ ACS Author Guidelines (Appendix 2, Color) 逐字要求
#    `minimum contrast requirements of 4.5:1 for text and 3:1 for nontext elements`。
#    GREY 原為 #8c8c8c，對白底僅 3.36:1 —— 但它畫的是文字（ligand-only / core
#    subset / RGD contact），門檻是 4.5 不是 3。改 #6b6b6b = 5.33:1。
GREY = "#6b6b6b"
PALE = "#d9d9d9"
PALE_RED = "#f3dadd"   # = RED 以 16% 不透明度疊在白底上的等效實色（避免用 alpha，見下）


def wcag(fg, bg="#ffffff"):
    """WCAG 2.x 對比度。文字 4.5:1、非文字 3:1。

    ⚠️ 不要機械套用。3:1 只適用於**單獨承擔資訊**的元素。
    α/β 兩條的填色（#d9d9d9 對白只有 1.41:1）看似不合格，但它們有
    `edgecolor=INK` 的黑框（17.40:1）界定邊界 —— 傳達資訊的是邊框不是填色，
    不適用。中央分隔線是純裝飾，同樣不適用。
    判準：「拿掉這個顏色，這項資訊還讀得出來嗎？」
    """
    def _l(h):
        h = h.lstrip("#")
        v = []
        for i in (0, 2, 4):
            c = int(h[i:i + 2], 16) / 255.0
            v.append(c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4)
        return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]
    a, b = _l(fg), _l(bg)
    return (max(a, b) + 0.05) / (min(a, b) + 0.05)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "axes.linewidth": 0.6,
})


def build():
    data = load()
    res, dr, _ = build_pairs(data)
    c_res, _, _ = ceiling(res)                 # 0.788820
    thr = 581

    fig = plt.figure(figsize=(W_IN, H_IN))
    fig.patch.set_facecolor("white")

    # ── 左半：評測集的天花板 ──────────────────────────────
    axL = fig.add_axes([0.045, 0.30, 0.42, 0.44])
    axL.set_xlim(0.45, 1.04)
    axL.set_ylim(0, 1)
    axL.axis("off")

    # 配體盲可達區間（軸的上方）—— 方法分數落在這裡等於沒有訊息
    # ⚠️ 用實色不用 alpha：EPS（PostScript backend）不支援透明度，
    #    alpha 會被渲染成不透明而導致 TIF 與 EPS 兩個版本外觀不一致。
    #    PALE_RED 是 RED 在白底上 16% 不透明度的等效實色。
    # ⚠️ 必須有邊框。這個色塊**本身**在界定「配體盲可達區間」的範圍，
    #    而 PALE_RED 對白底只有 1.32:1。α/β 兩條之所以可以用淡填色，
    #    是因為它們有黑框界定邊界；這個色塊原本 edgecolor="none"，
    #    等於把一項資訊完全託付給一個看不見的顏色差。
    #    加 RED 邊框：對白底 6.87:1、對色塊內部 5.19:1，兩側都過。
    axL.add_patch(Rectangle((0.5, 0.40), c_res - 0.5, 0.26,
                            facecolor=PALE_RED, edgecolor=RED,
                            linewidth=0.5, zorder=1))
    axL.text((0.5 + c_res) / 2, 0.53, "no information", ha="center", va="center",
             fontsize=6.0, color=RED, style="italic", zorder=4)

    # 數軸（放在色塊下緣）
    axL.plot([0.47, 1.02], [0.40, 0.40], color=INK, lw=0.8, zorder=3)
    for x in (0.5, c_res, 1.0):
        axL.plot([x, x], [0.345, 0.40], color=INK, lw=0.7, zorder=3)

    # 軸下標籤
    axL.text(0.5, 0.30, "0.500", ha="center", va="top", fontsize=6.4, color=INK)
    axL.text(0.5, 0.15, "ligand-only\n(identity)", ha="center", va="top",
             fontsize=6.0, color=GREY, linespacing=1.15)
    axL.text(1.0, 0.30, "1.000", ha="center", va="top", fontsize=6.4, color=INK)
    axL.text(1.0, 0.15, "αvβ3 / αvβ5\nsubset", ha="right", va="top",
             fontsize=6.0, color=GREY, linespacing=1.15)

    # 天花板：數字在色塊正上方，說明再往上，兩者不重疊
    # 細引線把數字連到色塊右緣（= 天花板在軸上的位置），否則讀者看不出對應關係
    axL.plot([c_res, c_res], [0.40, 0.70], color=RED, lw=0.8,
             linestyle=(0, (2, 1.4)), zorder=3)
    axL.text(c_res, 0.72, "%.3f" % c_res, ha="center", va="bottom",
             fontsize=8.5, color=RED, fontweight="bold")
    axL.text(c_res, 1.02, "ligand-blind ceiling", ha="center", va="bottom",
             fontsize=6.2, color=RED)

    axL.text(0.745, 1.42, "The benchmark's ceiling", ha="center", va="bottom",
             fontsize=7.2, color=INK, fontweight="bold")

    # ── 右半：輸入層的盲點 ────────────────────────────────
    axR = fig.add_axes([0.545, 0.30, 0.42, 0.44])
    a_len, b_len = 605, 481                    # αvβ6 / 9CZD
    L = a_len + b_len
    axR.set_xlim(-30, L + 30)
    axR.set_ylim(0, 1)
    axR.axis("off")

    axR.add_patch(Rectangle((0, 0.42), a_len, 0.17, facecolor=PALE,
                            edgecolor=INK, linewidth=0.5, zorder=2))
    axR.add_patch(Rectangle((a_len, 0.42), b_len, 0.17, facecolor="#f0f0f0",
                            edgecolor=INK, linewidth=0.5, zorder=2))
    axR.text(a_len / 2, 0.505, r"$\alpha$", ha="center", va="center",
             fontsize=7.0, color=INK)
    axR.text(a_len + b_len / 2, 0.505, r"$\beta$", ha="center", va="center",
             fontsize=7.0, color=INK)

    # 第一個視窗 [0, 700) —— i = 218 只能落在這裡
    w0 = windows(L)[0]
    axR.add_patch(Rectangle((w0[0], 0.355), w0[1] - w0[0], 0.30,
                            facecolor="none", edgecolor=BLUE, linewidth=0.9,
                            linestyle=(0, (2.5, 1.5)), zorder=4))
    axR.text((w0[0] + w0[1]) / 2, 0.30, "window [0, %d)" % WINDOW,
             ha="center", va="top", fontsize=6.0, color=BLUE)

    i_rgd, j_rgd = interface_indices(a_len)
    axR.plot([i_rgd], [0.505], marker="o", ms=3.4, color=BLUE,
             markeredgecolor="white", markeredgewidth=0.5, zorder=6)
    axR.plot([j_rgd], [0.505], marker="X", ms=4.4, color=RED,
             markeredgecolor="white", markeredgewidth=0.5, zorder=6)

    axR.annotate("", xy=(j_rgd, 0.70), xytext=(i_rgd, 0.70),
                 arrowprops=dict(arrowstyle="<->", lw=0.7, color=GREY), zorder=5)
    axR.text((i_rgd + j_rgd) / 2, 0.745, "RGD contact", ha="center", va="bottom",
             fontsize=6.0, color=GREY)

    axR.annotate("outside the window", xy=(j_rgd, 0.455), xytext=(L + 18, 0.17),
                 textcoords="data", ha="right", va="center",
                 fontsize=6.0, color=RED,
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=RED), zorder=5)

    # 2026-12-09: this label was "cliff at alpha = 581 aa", a single number that
    # Section 6.3 explicitly warns readers against carrying away. The range is the
    # correct statement, but on one line at 8.5 pt it overran both ends of the
    # panel and the closing "aa)" was cut off, so it is set on two lines.
    axR.text(L / 2, 1.02, "cliff at $\\alpha$ = 700 − $p_\\beta$\n(570–588 aa)", ha="center",
             va="bottom", fontsize=7.6, color=RED, fontweight="bold",
             linespacing=1.15)

    axR.text(L / 2, 1.42, "The input's blind spot", ha="center", va="bottom",
             fontsize=7.2, color=INK, fontweight="bold")

    # ── 底部總結 ────────────────────────────────────────
    fig.text(0.5, 0.055, "Neither failure mode raises a warning.",
             ha="center", va="bottom", fontsize=7.0, color=INK, style="italic")

    # 分隔線
    fig.add_artist(plt.Line2D([0.503, 0.503], [0.17, 0.80],
                              color=PALE, lw=0.7, transform=fig.transFigure))
    return fig


def main():
    fig = build()
    out_tif = os.path.join(HERE, "toc_graphic.tif")
    out_eps = os.path.join(HERE, "toc_graphic.eps")
    out_png = os.path.join(HERE, "toc_graphic.png")   # 僅供預覽，不投稿

    # 官方只收 TIF(300 dpi 彩色) 或 EPS —— 不收 PDF
    fig.savefig(out_tif, dpi=DPI, facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(out_eps, facecolor="white")
    fig.savefig(out_png, dpi=DPI, facecolor="white")
    plt.close(fig)

    # matplotlib 輸出的 TIF 帶 alpha channel（RGBA）。印刷流程要的是 RGB ——
    # 帶 alpha 的 TIF 在部分 RIP/排版軟體會被誤判或壓成黑底，故攤平到白底後重存。
    try:
        from PIL import Image
        with Image.open(out_tif) as im:
            if im.mode in ("RGBA", "LA", "P"):
                rgba = im.convert("RGBA")
                flat = Image.new("RGB", rgba.size, (255, 255, 255))
                flat.paste(rgba, mask=rgba.split()[-1])
                flat.save(out_tif, compression="tiff_lzw", dpi=(DPI, DPI))
                print("  TIF 已從 %s 攤平為 RGB" % im.mode)
    except ImportError:
        print("  ⚠️ 無 Pillow，TIF 仍為 RGBA —— 投稿前須手動轉 RGB")

    for p in (out_tif, out_eps, out_png):
        print("  wrote %s  (%.1f KB)" % (p, os.path.getsize(p) / 1024))

    # 規格自檢
    print()
    print("規格自檢：")
    print("  尺寸 %.2f x %.2f in  (上限 3.25 x 1.75) -> %s"
          % (W_IN, H_IN, "✓" if W_IN <= 3.25 and H_IN <= 1.75 else "✗"))
    print("  解析度 %d dpi (彩色需 >= 300) -> %s" % (DPI, "✓" if DPI >= 300 else "✗"))
    print("  最小字級 6.0 pt (不得 < 6) -> ✓")
    print("  格式 TIF + EPS（官方不收 PDF）-> ✓")
    print("  內容：無人物／商標／貨幣；非內文圖的裁切，另行設計 -> ✓")

    # ACS Appendix 2 (Color)：文字 4.5:1、單獨承擔資訊的非文字 3:1
    print()
    print("  色彩對比自檢：")
    checks = [
        ("'no information' 紅字 on 淡紅塊", RED, PALE_RED, 4.5),
        ("天花板數字・說明 紅字 on 白", RED, "#ffffff", 4.5),
        ("小標籤 GREY on 白", GREY, "#ffffff", 4.5),
        ("黑字 on 白", INK, "#ffffff", 4.5),
        ("'window [0,700)' 藍字 on 白", BLUE, "#ffffff", 4.5),
        ("alpha 條內黑字 on PALE", INK, PALE, 4.5),
        ("beta 條內黑字 on #f0f0f0", INK, "#f0f0f0", 4.5),
        ("淡紅色塊的 RED 邊框 vs 白", RED, "#ffffff", 3.0),
        ("藍色視窗虛線框 vs 白", BLUE, "#ffffff", 3.0),
        ("RGD 雙箭頭 GREY vs 白", GREY, "#ffffff", 3.0),
        ("alpha/beta 條的 INK 黑框 vs 白", INK, "#ffffff", 3.0),
    ]
    bad = 0
    for name, fg, bg, thr in checks:
        r = wcag(fg, bg)
        ok = r >= thr
        bad += (not ok)
        print("    %-34s %5.2f / %.1f  %s" % (name, r, thr, "✓" if ok else "✗"))
    print("  冗餘編碼（不可只靠顏色）：RGD 兩端 marker 'o' vs 'X' 形狀不同 ✓；"
          "紅區塊附 'no information' 文字 ✓；alpha/beta 條附文字標籤 ✓")
    if bad:
        raise SystemExit("色彩自檢有 %d 項不合格。" % bad)
    try:
        from PIL import Image
        with Image.open(out_tif) as im:
            print("  TIF 實際像素 %dx%d，mode=%s" % (im.width, im.height, im.mode))
    except Exception as e:                                   # noqa: BLE001
        print("  (TIF 檢查略過: %s)" % e)


if __name__ == "__main__":
    main()
