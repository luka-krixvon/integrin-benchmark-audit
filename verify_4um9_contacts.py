#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
4UM9 接觸殘基與編號系統的一手核實。

這支腳本存在的理由：稿件通篇用「αv Asp218」與「β 鏈 MIDAS Asp」當兩個鏈側
錨點，而這兩個編號各自可能落在三套系統裡（UniProt 前驅體 / 成熟 / PDB auth）。
任何一處弄混都會讓閾值整段錯掉。這裡不引用文獻編號，直接從座標與序列重算。

四件事：
  1. 哪個 αv 殘基與配體 Arg 形成鹽橋          → 掃座標，不預設
  2. 哪些 β6 殘基直接配位 MIDAS 金屬          → 掃座標，不預設
  3. 4UM9 的 auth 編號屬於哪一套系統          → 序列指紋在 UniProt 上定位
  4. 串接後兩個錨點的位置與窗歸屬             → 由 1-3 推出

輸出 verify_4um9_contacts.json 供 make_figure4.py 與稿件核對。

用法：/opt/homebrew/bin/python3.11 verify_4um9_contacts.py
需要 4UM9.pdb（https://files.rcsb.org/download/4UM9.pdb）與網路（UniProt / RCSB）。
"""
import json
import os
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(HERE, "4UM9.pdb")

THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
# 用 C/D/F，與釋出資料 id_4um9 的 Target_Chain（C/D，配體 F）及 Figure 4 panel (a) 一致。
# 先前用 A/B/E，與圖的另一半混用了不同晶體副本；四個標註距離相差最多 0.14 Å，但兩個非直接配位的 β 鏈距離（MIDAS Asp123、Ser127 到金屬）分別差 0.61 和 0.20 Å。
AV_CHAIN, B6_CHAIN, LIG_CHAIN = "C", "D", "F"
AV_AC, B6_AC = "P06756", "P18564"
WINDOW, STEP = 700, 350


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def read_pdb(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[26] == " ":
            atoms.append({
                "name": line[12:16].strip(), "res": line[17:20].strip(),
                "ch": line[21], "ri": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
            })
    return atoms


def fetch_json(url):
    with urllib.request.urlopen(url) as r:
        return json.load(r)


def main():
    if not os.path.exists(PDB):
        sys.exit(
            "4UM9.pdb not found at %s.\n"
            "This repository does not ship PDB coordinate files; fetch it with\n"
            "  curl -o %s https://files.rcsb.org/download/4UM9.pdb\n"
            "and re-run." % (PDB, PDB))
    atoms = read_pdb(PDB)
    out = {}

    # --- 1. αv 側：掃所有酸性殘基，找與配體 Arg 的最短鹽橋 ---
    arg_n = [a for a in atoms if a["ch"] == LIG_CHAIN and a["res"] == "ARG"
             and a["name"] in ("NE", "NH1", "NH2")]
    acid_o = [a for a in atoms if a["ch"] == AV_CHAIN and a["res"] in ("ASP", "GLU")
              and a["name"] in ("OD1", "OD2", "OE1", "OE2")]
    pairs = sorted((dist(s["xyz"], n["xyz"]), s["res"], s["ri"], n["ri"])
                   for s in acid_o for n in arg_n)
    best = pairs[0]
    assert best[0] < 3.5, f"未找到鹽橋，最短 {best[0]:.2f} Å"
    assert all(p[2] == best[2] for p in pairs if p[0] < 4.0), "鹽橋不只一個 αv 殘基"
    out["av_salt_bridge"] = {"av_auth": best[2], "av_res": best[1],
                             "lig_arg_auth": best[3], "distance_A": round(best[0], 2)}

    # --- 2. β 側：掃 MIDAS 金屬的第一配位殼層 ---
    mg = [a for a in atoms if a["ch"] == B6_CHAIN and a["res"] == "MG"]
    assert len(mg) == 1, f"β 鏈 MG 不唯一：{len(mg)}"
    mg = mg[0]
    shell = sorted((round(dist(a["xyz"], mg["xyz"]), 2), a["ch"], a["res"], a["ri"], a["name"])
                   for a in atoms if a is not mg and dist(a["xyz"], mg["xyz"]) < 3.0)
    direct = [s for s in shell if s[1] == B6_CHAIN and s[2] not in ("HOH",)
              and s[4] in ("OG", "OE1", "OE2", "OD1", "OD2")]
    out["midas_first_shell"] = [{"d_A": s[0], "chain": s[1], "res": s[2],
                                 "auth": s[3], "atom": s[4]} for s in shell]
    out["midas_direct_protein"] = [{"res": s[2], "auth": s[3], "d_A": s[0]} for s in direct]

    # --- 3. auth 編號屬於哪一套系統 ---
    def chain_seq(ch):
        s = {}
        for a in atoms:
            if a["ch"] == ch and a["res"] in THREE2ONE:
                s[a["ri"]] = THREE2ONE[a["res"]]
        return s

    numbering = {}
    for ch, ac, probe, label in [(AV_CHAIN, AV_AC, out["av_salt_bridge"]["av_auth"], "av"),
                                 (B6_CHAIN, B6_AC, None, "b6")]:
        up = fetch_json(f"https://rest.uniprot.org/uniprotkb/{ac}.json")
        seq = up["sequence"]["value"]
        sig = next(f["location"]["end"]["value"] for f in up["features"]
                   if f["type"] == "Signal")
        s = chain_seq(ch)
        if probe is None:  # β 鏈：DxSxS 的 D，由直接配位的 Ser 往前定位
            sers = sorted(d["auth"] for d in out["midas_direct_protein"] if d["res"] == "SER")
            assert len(sers) >= 1, "找不到直接配位的 Ser"
            probe = sers[0] - 2          # DxSxS：第一個 S 的前兩位是 D
            assert s.get(probe) == "D", f"{label}: auth {probe} 不是 Asp（={s.get(probe)}）"
            assert s.get(sers[0]) == "S" and s.get(sers[0] + 2) == "S", "DxSxS 不成立"
        win = [i for i in range(probe - 7, probe + 8) if i in s]
        frag = "".join(s[i] for i in win)
        pos = seq.find(frag)
        assert pos >= 0 and seq.find(frag, pos + 1) < 0, f"{label}: 指紋不唯一"
        precursor = pos + 1 + (probe - win[0])
        numbering[label] = {
            "auth": probe, "fingerprint": frag, "uniprot": ac,
            "signal_end": sig, "precursor": precursor, "mature": precursor - sig,
            "auth_equals": ("mature" if precursor - sig == probe
                            else "precursor" if precursor == probe else "neither"),
        }
    out["numbering"] = numbering

    # --- 4. 串接位置與窗歸屬（auth == entity 序列位置，於此驗證）---
    ent = {}
    for eid, lab in [("1", "av"), ("2", "b6")]:
        d = fetch_json(f"https://data.rcsb.org/rest/v1/core/polymer_entity/4UM9/{eid}")
        es = d["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")
        probe = numbering[lab]["auth"]
        assert es[probe - 1] == "D", f"{lab}: entity 第 {probe} 位不是 Asp"
        ent[lab] = {"entity_len": len(es), "anchor_pos": probe}
    av_len, b6_len = ent["av"]["entity_len"], ent["b6"]["entity_len"]
    p_av, p_b6 = ent["av"]["anchor_pos"], ent["b6"]["anchor_pos"]
    i_av, i_b6 = p_av, av_len + p_b6

    def windows_containing(i_1based):
        i0 = i_1based - 1
        return [k for k in range(0, (av_len + b6_len) // STEP + 1)
                if STEP * k <= i0 < STEP * k + WINDOW]

    w_av, w_b6 = windows_containing(i_av), windows_containing(i_b6)
    ca = {}
    for lab, ch in [("av", AV_CHAIN), ("b6", B6_CHAIN)]:
        r = numbering[lab]["auth"]
        ca[lab] = next(a["xyz"] for a in atoms
                       if a["ch"] == ch and a["ri"] == r and a["name"] == "CA")
    out["concatenated"] = {
        "av_entity_len": av_len, "b6_entity_len": b6_len, "total": av_len + b6_len,
        "anchor_pos_1based": [i_av, i_b6], "gap": i_b6 - i_av,
        "ca_ca_A": round(dist(ca["av"], ca["b6"]), 2),
        "windows_av": w_av, "windows_b6": w_b6,
        "shared_window": sorted(set(w_av) & set(w_b6)),
        "threshold": WINDOW - p_b6, "av_len_exceeds_threshold": av_len > WINDOW - p_b6,
    }
    assert not out["concatenated"]["shared_window"], "兩錨點竟落在同一個窗"

    json.dump(out, open(os.path.join(HERE, "verify_4um9_contacts.json"), "w"),
              indent=2, ensure_ascii=False)

    sb = out["av_salt_bridge"]
    print(f"1. αv 鹽橋      : {sb['av_res']}{sb['av_auth']} — 配體 Arg{sb['lig_arg_auth']}  "
          f"{sb['distance_A']} Å")
    print(f"2. MIDAS 直接配位: " + ", ".join(
        f"{d['res']}{d['auth']} ({d['d_A']} Å)" for d in out["midas_direct_protein"]))
    for lab in ("av", "b6"):
        n = numbering[lab]
        print(f"3. {lab:3s} auth {n['auth']:4d} → 前驅體 {n['precursor']}, 成熟 {n['mature']}"
              f"   (auth == {n['auth_equals']})")
    c = out["concatenated"]
    print(f"4. 串接 {c['av_entity_len']}+{c['b6_entity_len']}={c['total']} aa；"
          f"錨點 {c['anchor_pos_1based']}，相距 {c['gap']} 位，Cα–Cα {c['ca_ca_A']} Å")
    print(f"   窗歸屬 αv={c['windows_av']}  β6={c['windows_b6']}  "
          f"共同窗={c['shared_window'] or '無'}")
    print(f"   閾值 {WINDOW}−{p_b6}={c['threshold']}；αv 片段 {c['av_entity_len']} "
          f"{'>' if c['av_len_exceeds_threshold'] else '≤'} 閾值")


if __name__ == "__main__":
    main()
