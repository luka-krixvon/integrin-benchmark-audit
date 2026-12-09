#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 4：結構上相鄰、串接後被切窗分開。

(a) 由 render_structure_panel.py 以 PyMOL 渲染（4UM9）。
(b) 同一個晶體構築串接成單一序列後的兩個錨點位置與 700 殘基窗邊界。

所有數字皆由 4UM9 的 RCSB entity 序列與座標一手導出，不手輸：
  - αv 片段 604 aa、β6 片段 483 aa  ← RCSB polymer_entity 的 entity_poly 長度
  - 4UM9 的 auth 編號 == entity 序列 1-based 位置（兩條鏈皆以序列指紋核實）
  - 所有標註距離由 copy_distances.py 從座標算出並寫入 fig4_distances.json，不手抄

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
from matplotlib.patches import FancyBboxPatch
import matplotlib.patheffects as pe
import matplotlib.image as mpimg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_figures import (  # noqa: E402
    INK, LABEL, MUTED, BAD, save, wcag,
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
AV_PALE, B6_PALE = "#C3D2E6", "#F2D9BC"

FIG_W = 6.73          # ACS 雙欄 484.6 pt，落在 300–504 pt 內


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
                 "請先跑 ~/.venvs/pymol/bin/python render_structure_panel.py")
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


CAPTION = (
    "Figure 4. The ligand interface of a deposited integrin complex is wider than "
    "the featurization window itself. "
    "(a) The alpha-v beta-6 headpiece bound to the RGD motif of proTGF-beta3 "
    "(PDB 4UM9, 2.50 A, copy {copy}); the ligand is the synthetic peptide "
    "Ac-HGRGDLGRLKK-NH2, mapped by the entry to UniProt P10600 residues 259-269. "
    "The ligand bridges both chains: its Arg forms a salt bridge with alpha-v Asp218 "
    "({salt} A) and its Asp completes the coordination sphere of the beta-6 MIDAS Mg(II) "
    "({midas} A), with only {ligca} A between the two ligand Ca atoms. "
    "The two chain-side anchors (spheres) are {anchorca} A apart, Ca to Ca (black dashes). "
    "Residues in this panel carry the deposited author numbering of 4UM9, which for the beta-6 "
    "chain runs four ahead of mature numbering: the MIDAS aspartate usually cited as Asp119 is "
    "Asp123 in the coordinates. "
    "That aspartate is the first residue of the beta-chain DxSxS motif; its nearest carboxylate "
    "oxygen sits {aspmetal} A from the metal, outside inner-sphere range, so it does not "
    "coordinate the metal directly but through a bridging water, whereas Ser125 and Glu223 "
    "coordinate it directly - "
    "Ser127, the motif's second serine, does not, at {ser127} A - so taking that aspartate as the "
    "beta-side anchor is the choice most favourable to the model. "
    "All distances were computed from the deposited coordinates of this copy. In the other copy "
    "(A/B/E) the salt bridge, the metal-ligand contact and the two Ca-Ca distances "
    "differ by at most 0.14 A, but the two beta-chain distances that are not direct coordination differ "
    "more - the directly coordinating Ser125 and Glu223 differ by 0.003 and 0.058 A, inside "
    "the same bound: the MIDAS aspartate sits 4.16 A "
    "from the metal there rather than {aspmetal} A, and Ser127 3.58 A rather than {ser127} A. "
    "The qualitative picture - bridging water at the aspartate, direct coordination by "
    "Ser125 and Glu223 - holds in both. "
    "(b) The same complex as it appears in the released PSICHIC PDBBind-2020 training "
    "split, where each chain is its sequence of resolved residues "
    "(alpha-v {av} aa + beta-6 {b6} aa = {tot} aa, not the longer RCSB entity sequences "
    "used in the table of Section 6.4). Ticks mark the {nc} receptor residues within 4.5 A "
    "of the ligand; "
    "they span positions {lo}-{hi}, a width of {span} residues. The protein language model "
    "is run over {win}-residue windows advancing in {step}-residue steps, giving this "
    "construct the two windows shown. {span} > {win}, so no window at any phase contains "
    "the whole interface, and the contact-map cell of any residue pair that shares no "
    "window is never written. The two anchors of panel (a) (circles) both fall in "
    "window 0, the beta-6 one at 0-based index 699, which the panel labels 700 in the "
    "1-based numbering of its axis - the last position that window contains, with "
    "nothing to spare - which is why the number of affected "
    "instances depends on whether one takes two landmark residues, each chain's nearest "
    "contact, or the whole interface (Section 6.5)."
)


def write_caption(**kw):
    """以標記區塊冪等寫入 figure_captions.md（該檔主體由 make_figures.py 產生）。"""
    path = os.path.join(HERE, "figure_captions.md")
    begin = "<!-- BEGIN fig4 (make_figure4.py) -->"
    end = "<!-- END fig4 -->"
    block = (f"{begin}\n\n## `fig4_interface_vs_sequence`\n\n"
             f"{CAPTION.format(**kw)}\n\n{end}\n")
    text = open(path, encoding="utf-8").read() if os.path.exists(path) else ""
    if begin in text and end in text:
        text = text[:text.index(begin)] + block + text[text.index(end) + len(end) + 1:]
    else:
        text = text.rstrip() + "\n\n" + block
    open(path, "w", encoding="utf-8").write(text)
    print("    caption -> figure_captions.md")


def _check_colors():
    """ACS Appendix 2 要求文字 ≥4.5:1。panel (a) 的字另有白色描邊，底色等效為白。

    AV_PALE / B6_PALE 是填色但有同色系深色邊框與段落文字標示，
    拿掉填色資訊仍讀得出來 —— 依 wcag() 的判準不適用 3:1 門檻。
    """
    text_colors = {
        "AV_DARK": AV_DARK, "B6_DARK": B6_DARK, "BAD": BAD,
        "INK": INK, "LABEL": LABEL, "Mg label": "#8E1246", "RGD label": "#14521A",
    }
    bad = []
    for name, c in text_colors.items():
        r = wcag(c)
        if r < 4.5:
            bad.append(f"{name} {c} = {r:.2f}:1")
    if bad:
        raise SystemExit("文字對比不足 4.5:1 —— " + "; ".join(bad))
    print("    colour contrast: %d text colours all ≥4.5:1 ✓" % len(text_colors))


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
    pa_h = FIG_W * ih / iw           # panel (a) 等比高度
    pb_h = 1.82                      # panel (b) 含窗帶、刻度與說明所需的總高
    fig_h = pa_h + pb_h

    fig = plt.figure(figsize=(FIG_W, fig_h))
    axa = fig.add_axes([0, pb_h / fig_h, 1, pa_h / fig_h])
    axa.imshow(img, interpolation="antialiased")
    axa.set_xlim(0, iw); axa.set_ylim(ih, 0); axa.axis("off")

    A = anc["anchors"]
    xav, yav = A["av_anchor"]; xb6, yb6 = A["b6_anchor"]

    HALO = [pe.withStroke(linewidth=2.2, foreground="white")]

    def tag(x, y, s, dx, dy, color=INK, size=6.6, weight="normal"):
        axa.annotate(s, xy=(x, y), xytext=(x + dx, y + dy), ha="center", va="center",
                     fontsize=size, color=color, fontweight=weight, zorder=6,
                     path_effects=HALO,
                     arrowprops=dict(arrowstyle="-", lw=0.6, color=MUTED,
                                     shrinkA=0, shrinkB=5))

    # 兩個錨點誰在左由渲染決定（換副本會對調），標籤一律往外側推，不硬編碼方位
    s_av = -1 if xav < xb6 else 1
    tag(xav, yav, "αv Asp218", s_av * 0.105 * iw, -0.17 * ih, AV_DARK, 7.0, "bold")
    tag(xb6, yb6, "β6 Asp123", -s_av * 0.105 * iw, -0.16 * ih, B6_DARK, 7.0, "bold")
    # 金屬標籤推向 β 側的下方，與下面的 Cα–Cα 數字分開
    tag(*A["mg"], "MIDAS Mg²⁺", -s_av * 0.055 * iw, 0.195 * ih, "#8E1246", 6.4)
    # 配體標籤推向遠離兩顆錨點球的那一側的上方，否則會落在 β 側錨點上
    tag(*A["rgd"], "RGD of proTGF-β3", s_av * 0.115 * iw, -0.125 * ih, "#14521A", 6.4)
    # Cα–Cα 數字放虛線下方：兩錨點之間的上方被配體肽佔住
    axa.text(xav + 0.32 * (xb6 - xav), max(yav, yb6) + 0.055 * ih,
             f"{D['anchor_ca_to_anchor_ca']} Å",
             ha="center", va="top", fontsize=7.6, color=INK, fontweight="bold",
             zorder=6, path_effects=HALO)
    axa.text(0.012 * iw, 0.05 * ih, "a", fontsize=10, fontweight="bold",
             color=INK, ha="left", va="top")
    axa.text(0.988 * iw, 0.05 * ih, f"4UM9 ({copy_lbl})  ·  αvβ6  ·  2.50 Å",
             fontsize=6.0, color=LABEL, ha="right", va="top", path_effects=HALO)

    # ---- panel (b)：PSICHIC 釋出 split 裡的同一複合體 ----
    # 版面由上而下：跨度箭頭 / 序列條 / 接觸刻度帶 / 位置刻度 / 視窗帶 / 兩行結論。
    # 每一層各佔一條 y，彼此不重疊 —— 先前版本把結論兩行放同一 y 而互相覆蓋。
    axb = fig.add_axes([0.055, 0.075 * pb_h / fig_h, 0.895, 0.70 * pb_h / fig_h])
    axb.set_xlim(-12, total + 12)
    axb.set_ylim(-0.88, 0.80)
    axb.axis("off")

    bar_y, bar_h = 0.0, 0.22
    for x0, w, fc, ec, lab, lc in [
            (1, av_len, AV_PALE, AV_DARK, f"αv  ({av_len} aa)", AV_DARK),
            (1 + av_len, b6_len, B6_PALE, B6_DARK, f"β6  ({b6_len} aa)", B6_DARK)]:
        axb.add_patch(FancyBboxPatch((x0, bar_y), w, bar_h, boxstyle="square,pad=0",
                                     lw=0.7, facecolor=fc, edgecolor=ec, zorder=2))
        axb.text(x0 + w / 2, bar_y + bar_h / 2, lab, ha="center", va="center",
                 fontsize=6.8, color=lc, zorder=4)

    # 兩個代表錨點畫在序列條上；23 個接觸殘基畫在條下方獨立刻度帶，避免壓住鏈標籤
    for x, c in [(i_av, AV_DARK), (i_b6, B6_DARK)]:
        axb.plot([x], [bar_y + bar_h / 2], "o", ms=5.6, color=c,
                 mec="white", mew=1.0, zorder=7)
    ty0, ty1 = bar_y - 0.075, bar_y - 0.020
    for t in ticks:
        axb.plot([t, t], [ty0, ty1], lw=0.75, color=INK, alpha=0.85, zorder=5)

    # 介面跨度：不依賴任何錨點選擇的純幾何事實
    sy = bar_y + bar_h + 0.26
    axb.annotate("", xy=(span["lo"], sy), xytext=(span["hi"], sy),
                 arrowprops=dict(arrowstyle="<->", lw=1.0, color=BAD,
                                 shrinkA=0, shrinkB=0))
    for x in (span["lo"], span["hi"]):
        axb.plot([x, x], [bar_y + bar_h + 0.03, sy], lw=0.6, color=BAD, zorder=4)
        axb.text(x, sy + 0.03, str(x), ha="center", va="bottom",
                 fontsize=6.4, color=BAD)
    axb.text((span["lo"] + span["hi"]) / 2, sy + 0.125,
             f"ligand interface spans {span['width']} residues", ha="center",
             va="bottom", fontsize=7.4, color=BAD, fontweight="bold")

    for xt, lab, ha in [(1, "1", "left"), (av_len, str(av_len), "center"),
                        (total, str(total), "right")]:
        axb.text(xt, ty0 - 0.015, lab, ha=ha, va="top", fontsize=6.2, color=LABEL)

    # 視窗帶
    for k, (lo0, hi0) in enumerate(wins):
        wy = bar_y - 0.275 - 0.185 * k
        axb.add_patch(FancyBboxPatch((lo0 + 1, wy), hi0 - lo0, 0.105,
                                     boxstyle="square,pad=0", lw=0.6,
                                     facecolor="#E9EDF2", edgecolor=MUTED, zorder=2))
        axb.text((lo0 + hi0) / 2 + 0.5, wy + 0.0525,
                 f"window {k}:  {lo0 + 1}–{hi0}"
                 + ("" if hi0 - lo0 == WINDOW else f"   ({hi0 - lo0} aa, truncated)"),
                 ha="center", va="center", fontsize=6.2, color=LABEL, zorder=4)

    base = bar_y - 0.275 - 0.185 * (len(wins) - 1)
    axb.text(total / 2, base - 0.055,
             f"window width {WINDOW} aa  <  interface span {span['width']} aa"
             "   →   no window holds the interface",
             ha="center", va="top", fontsize=7.0, color=BAD, fontweight="bold")
    axb.text(total / 2, base - 0.175,
             f"the two anchors of (a), at {i_av} and {i_b6}, do share window 0 — "
             "with nothing to spare",
             ha="center", va="top", fontsize=6.3, color=LABEL)

    axb.text(-0.055 * total, sy + 0.13, "b", fontsize=10, fontweight="bold",
             color=INK, ha="left", va="bottom")

    _check_colors()
    save(fig, "fig4_interface_vs_sequence")
    _check_dpi(os.path.join(HERE, "fig4_interface_vs_sequence.png"), FIG_W)
    write_caption(av=av_len, b6=b6_len, tot=total, nc=len(ticks),
                  lo=span["lo"], hi=span["hi"], span=span["width"],
                  win=WINDOW, step=WINDOW // 2, copy=copy_lbl,
                  salt=D["salt_bridge_av_asp_to_lig_arg"],
                  midas=D["midas_metal_to_lig_asp"],
                  ligca=D["lig_arg_ca_to_lig_asp_ca"],
                  anchorca=D["anchor_ca_to_anchor_ca"],
                  aspmetal=D["midas_asp_to_metal"],
                  ser127=D["ser_motif_to_metal"]["127"])

    print(f"αv {av_len} aa + β6 {b6_len} aa = {total} aa（PSICHIC split 的座標殘基）")
    print(f"接觸 {len(ticks)} 個，跨度 {span['lo']}–{span['hi']} = {span['width']} aa")
    print(f"窗 {wins}；窗長 {WINDOW} < 跨度 {span['width']} → 無窗可涵蓋全介面")
    print(f"代表錨點 {i_av} / {i_b6}（相距 {gap}），同屬窗 "
          f"{meta['anchors_share_window']}")


if __name__ == "__main__":
    main()
