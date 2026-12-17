#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 8 panel (a)：4UM9 的 αvβ6 配體界面。

用 open-source PyMOL 渲染，並在**同一個 view** 下額外渲染單一物件遮罩，
藉此取得各標記在畫面上的像素座標 —— 不自行做投影計算，避免矩陣慣例出錯。

輸出：
  fig4a_struct.png   已裁去白邊的結構圖
  fig4a_anchors.json 裁切後座標系中各標記的 (x, y) 與圖寬高

需要：python3（pymol-open-source + pillow）
用法：python3 render_structure_panel.py
"""
import json
import os
import sys

# 2026-12-09: every path below was relative to the current working directory, so
# running this from anywhere but its own directory read and wrote the wrong files.
HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.environ.get("FIG4_PDB", os.path.join(HERE, "4UM9.pdb"))
# Rendered wide enough that what SURVIVES the whitespace crop still prints at
# 300 dpi.  At 2400 the crop kept 1545 px, and panel (a) spans the full 6.5 in
# measure, so it reached the page at 238 dpi -- under the ACS floor for colour
# art, and visibly soft.  The crop keeps about 64 % of the width, so 3100 gives
# roughly 1990 px, just over the 1950 needed.
W, H = 3100, 1680
TARGET_RATIO = 2.40          # panel (a) 最終寬高比
OUT_PNG = os.path.join(HERE, "fig4a_struct.png")
OUT_JSON = os.path.join(HERE, "fig4a_anchors.json")

# 4UM9 的 auth 編號 == entity 序列的 1-based 位置（兩條鏈皆經序列指紋核實）
AV_ANCHOR_AUTH = 218         # αv Asp218，與配體 Arg 形成鹽橋
B6_ANCHOR_AUTH = 123         # β6 DXSXS 的 Asp（成熟編號 119）
RGD_RANGE = "241-243"        # 配體肽的 RGD
LAP_REST = "244-249"

# 4UM9 的不對稱單元有兩份複合體。釋出資料 id_4um9 的 Target_Chain 是 C/D，配體為 F，
# 所以這裡渲染 C/D/F —— 先前版本渲染 A/B/E，與 panel (b) 混用了不同副本，
# 兩份的標註距離相差 0.04–0.14 Å。四個距離由 copy_distances.py 另行算入 fig4_distances.json。
AV_CH, B6_CH, LIG_CH = "C", "D", "F"

SETUP = f"""
load {PDB}, m
hide everything
remove not (chain {AV_CH}+{B6_CH}+{LIG_CH})
remove solvent
remove resn NAG+MAN+BMA+SO4+ACE+NH2
create av,  m and chain {AV_CH} and polymer
create b6,  m and chain {B6_CH} and polymer
create rgd, m and chain {LIG_CH} and resi {RGD_RANGE}
create lap, m and chain {LIG_CH} and resi {LAP_REST}
create mgi, m and chain {B6_CH} and resn MG
delete m

bg_color white
set ray_opaque_background, 1
set ray_trace_mode, 1
set ray_trace_gain, 0.06
set ray_trace_color, grey40
set antialias, 2
set ambient, 0.32
set direct, 0.40
set reflect, 0.16
set specular, 0.08
set depth_cue, 0
set ray_shadow, 0
set cartoon_fancy_helices, 1
set cartoon_transparency, 0

show cartoon, av or b6
color 0xD8E4F1, av
color 0xF4E4D4, b6

show sticks, rgd
color 0x1B5E20, rgd
set stick_radius, 0.28, rgd
show sticks, lap
color 0xB4D0B6, lap
set stick_radius, 0.12, lap
show spheres, mgi
color 0xC2185B, mgi
set sphere_scale, 0.40, mgi

select avD, av and resi {AV_ANCHOR_AUTH}
select b6D, b6 and resi {B6_ANCHOR_AUTH}
show sticks, (avD or b6D) and sidechain
set stick_radius, 0.30, avD or b6D
color 0x18365C, avD
color 0x8F3D00, b6D
show spheres, (avD or b6D) and name CA
set sphere_scale, 0.95, (avD or b6D) and name CA

distance dCA, avD and name CA, b6D and name CA
color 0x222222, dCA
set dash_width, 5.0
set dash_gap, 0.50
set dash_length, 0.85
set dash_radius, 0.13
hide labels, dCA

distance dSalt, avD and name OD2, rgd and resi 241 and name NE
distance dMidas, rgd and resi 243 and name OD1, mgi
color 0x383838, dSalt
color 0x383838, dMidas
set dash_width, 3.0, dSalt
set dash_width, 3.0, dMidas
set dash_radius, 0.095, dSalt
set dash_radius, 0.095, dMidas
hide labels, dSalt
hide labels, dMidas
"""


def main():
    if not os.path.exists(PDB):
        sys.exit(
            "4UM9.pdb not found at %s.\n"
            "This repository does not ship PDB coordinate files; fetch it with\n"
            "  curl -o %s https://files.rcsb.org/download/4UM9.pdb\n"
            "and re-run." % (PDB, PDB))
    import pymol
    pymol.finish_launching(["pymol", "-qck"])
    from pymol import cmd
    from PIL import Image, ImageChops

    for line in SETUP.strip().splitlines():
        if line.strip():
            cmd.do(line)

    cmd.viewport(W, H)
    cmd.orient("(avD or b6D or rgd) expand 4")
    cmd.turn("y", 180)
    cmd.zoom("(avD or b6D or rgd or mgi) expand 20", 1)
    view = cmd.get_view()
    cmd.png(os.path.join(HERE, "_full.png"), width=W, height=H, dpi=300, ray=1)

    # 同一 view 下逐一渲染遮罩，取像素質心作為畫面座標
    cmd.set("ray_trace_mode", 0)
    cmd.set("antialias", 0)
    marks = {}
    for name, sel, rep in [("av_anchor", "avD and name CA", "spheres"),
                           ("b6_anchor", "b6D and name CA", "spheres"),
                           ("mg", "mgi", "spheres"),
                           ("rgd", "rgd", "sticks")]:
        cmd.hide("everything")
        cmd.show(rep, sel)
        cmd.color("black", sel)
        cmd.set_view(view)
        cmd.png(os.path.join(HERE, f"_mask_{name}.png"), width=W, height=H, dpi=300, ray=1)
        marks[name] = os.path.join(HERE, f"_mask_{name}.png")

    full = Image.open(os.path.join(HERE, "_full.png")).convert("RGB")
    bg = Image.new("RGB", full.size, (255, 255, 255))
    bbox = ImageChops.difference(full, bg).convert("L").point(lambda p: 255 if p > 8 else 0).getbbox()
    x0, y0, x1, y1 = bbox

    anchors = {}
    for name, path in marks.items():
        im = Image.open(path).convert("L").resize(full.size)
        px = im.load()
        xs, ys = [], []
        for y in range(0, full.size[1], 2):
            for x in range(0, full.size[0], 2):
                if px[x, y] < 120:
                    xs.append(x)
                    ys.append(y)
        if xs:
            anchors[name] = [sum(xs) / len(xs), sum(ys) / len(ys)]

    # 以兩個錨點的中線為準裁成目標寬高比，確保錨點不被切掉
    cw = x1 - x0
    want_h = int(round(cw / TARGET_RATIO))
    ay = (anchors["av_anchor"][1] + anchors["b6_anchor"][1]) / 2
    ty = int(round(ay - want_h / 2))
    ty = max(0, min(ty, full.size[1] - want_h))
    if want_h > full.size[1]:
        ty, want_h = 0, full.size[1]
    crop = (x0, ty, x1, ty + want_h)
    out = full.crop(crop)
    out.save(OUT_PNG, dpi=(300, 300))

    shifted = {k: [round(v[0] - crop[0], 1), round(v[1] - crop[1], 1)] for k, v in anchors.items()}
    json.dump({"anchors": shifted, "width": out.size[0], "height": out.size[1],
               "source": "4UM9", "copy": f"{AV_CH}/{B6_CH}/{LIG_CH}", "av_anchor_auth": AV_ANCHOR_AUTH,
               "b6_anchor_auth": B6_ANCHOR_AUTH},
              open(OUT_JSON, "w"), indent=2)

    for f in [os.path.join(HERE, "_full.png")] + list(marks.values()):
        os.remove(f)
    print(f"{OUT_PNG}  {out.size}  ratio={out.size[0]/out.size[1]:.2f}")
    for k, v in shifted.items():
        print(f"  {k:10s} -> ({v[0]:.0f}, {v[1]:.0f})")


if __name__ == "__main__":
    main()
