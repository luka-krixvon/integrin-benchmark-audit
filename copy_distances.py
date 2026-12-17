#!/usr/bin/env python3
"""4UM9 兩個晶體副本的四個標註距離，寫成 fig4_distances.json。

為什麼需要這支：4UM9 的不對稱單元有兩份複合體（A/B/E 與 C/D/F），兩份的距離
四個標註距離相差 0.04–0.14 Å；但 MIDAS Asp123–金屬為 4.16 對 3.55 Å、Ser127–金屬為 3.58 對 3.38 Å，差得更多。Figure 4 的 panel (a) 渲染一份、panel (b) 用的釋出資料是另一份，
先前版本因此在同一張圖裡混用了兩份的數字。現在兩份都算、都落盤，圖與圖說都只讀
`used` 指定的那一份。

PSICHIC 釋出的 id_4um9 用的是 C/D，配體為 F，所以 used = "C/D/F"。
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(HERE, "pdb_cache", "4UM9.pdb")
COPIES = {"A/B/E": ("A", "B", "E", ("B", 502)),
          "C/D/F": ("C", "D", "F", ("D", 2001))}
USED = "C/D/F"                 # 與釋出資料 id_4um9 的 Target_Chain 一致
AV_ANCHOR, B6_ANCHOR = 218, 123          # author numbering
LIG_ARG, LIG_ASP = 241, 243


def parse(path):
    # 2026-12-09: a clone of this repository carries no PDB files, so this used to
    # raise a bare FileNotFoundError naming an absolute path that means nothing to
    # the reader. render_structure_panel.py already failed properly; these two did not.
    if not os.path.exists(path):
        sys.exit(
            "4UM9.pdb not found at %s.\n"
            "This repository does not ship PDB coordinate files; fetch it with\n"
            "  curl --create-dirs -o %s https://files.rcsb.org/download/4UM9.pdb\n"
            "and re-run." % (path, path))
    res = {}
    for L in open(path):
        if L.startswith(("ATOM", "HETATM")) and L[26] == " ":
            key = (L[21], int(L[22:26]))
            res.setdefault(key, {"name": L[17:20].strip(), "atoms": {}})
            res[key]["atoms"][L[12:16].strip()] = (
                float(L[30:38]), float(L[38:46]), float(L[46:54]))
    return res


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def main():
    R = parse(PDB)

    def mind(k1, n1, k2, n2):
        A = [v for n, v in R[k1]["atoms"].items() if n1 is None or n in n1]
        B = [v for n, v in R[k2]["atoms"].items() if n2 is None or n in n2]
        return round(min(dist(a, b) for a in A for b in B), 2)

    out = {"pdb": "4UM9", "used": USED,
           "note": "author numbering; distances in Angstrom from deposited coordinates",
           "copies": {}}
    for lbl, (av, b6, lig, mg) in COPIES.items():
        # β 側 MIDAS 第一配位殼（蛋白質部分），用來核實「哪些殘基直接配位」
        mxyz = list(R[mg]["atoms"].values())[0]
        shell = sorted(
            (round(min(dist(a, mxyz) for a in v["atoms"].values()), 2), v["name"], k[0], k[1])
            for k, v in R.items()
            if k != mg and v["name"] not in ("HOH",)
            and min(dist(a, mxyz) for a in v["atoms"].values()) <= 2.6)
        out["copies"][lbl] = {
            "chains": {"alpha": av, "beta": b6, "ligand": lig, "midas": list(mg)},
            "salt_bridge_av_asp_to_lig_arg":
                mind((av, AV_ANCHOR), {"OD1", "OD2"}, (lig, LIG_ARG), {"NE", "NH1", "NH2"}),
            "midas_metal_to_lig_asp":
                mind(mg, None, (lig, LIG_ASP), {"OD1", "OD2"}),
            "lig_arg_ca_to_lig_asp_ca":
                round(dist(R[(lig, LIG_ARG)]["atoms"]["CA"],
                           R[(lig, LIG_ASP)]["atoms"]["CA"]), 2),
            "anchor_ca_to_anchor_ca":
                round(dist(R[(av, AV_ANCHOR)]["atoms"]["CA"],
                           R[(b6, B6_ANCHOR)]["atoms"]["CA"]), 2),
            "midas_asp_to_metal":
                mind((b6, B6_ANCHOR), {"OD1", "OD2"}, mg, None),
            "midas_first_shell_protein":
                [{"d": d, "res": nm, "chain": c, "auth": a} for d, nm, c, a in shell],
            # DXSXS 的兩個絲胺酸：auth 125 (mature 121) 與 auth 127 (mature 123)
            "ser_motif_to_metal": {str(a): mind((b6, a), None, mg, None) for a in (125, 127)},
        }

    u = out["copies"][USED]
    assert u["ser_motif_to_metal"]["125"] < 2.6 <= u["ser_motif_to_metal"]["127"], \
        "DXSXS 第一個 Ser 應直接配位、第二個不應"
    assert u["midas_asp_to_metal"] > 2.6, "DXSXS 的 Asp 不應直接配位金屬"
    json.dump(out, open(os.path.join(HERE, "fig4_distances.json"), "w"),
              indent=1, ensure_ascii=False)

    for lbl, c in out["copies"].items():
        mark = "  ← used" if lbl == USED else ""
        print(f"{lbl}{mark}")
        print(f"   αv Asp{AV_ANCHOR}–lig Arg{LIG_ARG} salt bridge : "
              f"{c['salt_bridge_av_asp_to_lig_arg']} Å")
        print(f"   MIDAS metal–lig Asp{LIG_ASP}              : "
              f"{c['midas_metal_to_lig_asp']} Å")
        print(f"   lig Arg CA–lig Asp CA                 : {c['lig_arg_ca_to_lig_asp_ca']} Å")
        print(f"   anchor CA–anchor CA                   : {c['anchor_ca_to_anchor_ca']} Å")
        print(f"   DXSXS Asp{B6_ANCHOR}–metal               : {c['midas_asp_to_metal']} Å")
        print(f"   Ser125/Ser127–metal                   : {c['ser_motif_to_metal']}")
        print(f"   first shell (protein, ≤2.6 Å)         : "
              + ", ".join(f"{x['res']}{x['chain']}{x['auth']} {x['d']}" for x in
                          c["midas_first_shell_protein"]))


if __name__ == "__main__":
    main()
