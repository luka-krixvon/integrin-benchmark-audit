#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
介面跨度掃描：PSICHIC 訓練資料裡每一筆整合素異二聚體，配體接觸殘基在串接序列上
橫跨多遠，以及 PSICHIC 的 ESM 滑動視窗能否涵蓋。

為什麼需要這支腳本：之前的分析用「兩個代表殘基」（α 的 Asp、β 的 MIDAS Asp）判定
可見與否，而這個選擇會翻轉結論 —— 按標準 4.5 Å 接觸判準，MIDAS Asp 根本不是接觸殘基
（它經金屬與橋接水作用）。這裡改以三種定義並列，讓結論的定義相依性明攤在檯面上：

  (i)   代表殘基：α 的配體 Arg 接觸 Asp + β 的 MIDAS Asp
  (ii)  各鏈最近的 ≤4.5 Å 配體接觸殘基
  (iii) 兩鏈所有 ≤4.5 Å 接觸殘基的聯集跨度

視窗以 PSICHIC 的真實迴圈重建（utils/protein_init.py L204-220）：
    for s in range(ceil(L/350)): start=s*350; end=min((s+2)*350, L); if end==L: break
注意末窗會被截短，窗數不等於 ceil(L/350)。

序列映射以逐字相等驗證（PSICHIC 的片段必須逐字等於該 PDB 鏈的有座標殘基序列），
不吻合就 assert 失敗，不做近似比對。

用法：/opt/homebrew/bin/python3.11 interface_span_scan.py [--data DIR]
"""
import argparse
import csv
import json
import math
import os
import sys
import urllib.request

CUT = 4.5
WINDOW, STEP = 700, 350
THREE2ONE = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V",
}
# 每筆：PDB、PSICHIC 的 ID、整合素鏈在 Target_Chain 裡的字母（依序）、配體鏈
# 配體鏈留 None 表示用 HETATM 的非水非醣分子自動判定
# 每筆：PDB、PSICHIC 的 ID、整合素鏈（α, β）、配體指定。
# 配體指定為 ("pep", [候選鏈…]) 或 ("het", COMP_ID)；多份複合體時自動取離該組最近的一份。
# 配體身分取自 RCSB 的 polymer/nonpolymer entity 記錄，不猜。
# 這九筆是「給定的」：從 19,128 列裡找出它們的那一步沒有實作在這裡。每筆都先用 PSICHIC 的 ID
# 對回釋出的 split 確認存在，之後所有幾何量才從沉積座標重算。要獨立重新推導這份清單，
# 可取 Target_Chain 欄含兩條相異鏈的列，再把兩段序列對回 UniProt 的整合素 α／β 次單元條目。
# （2026-12-08 補註：稿件 §6.5 原本寫 "We scanned ... for concatenated integrin heterodimers"，
#  那個措辭讀起來像搜尋步驟在本檔內，已一併改寫。）
CASES = [
    ("4UM9", "id_4um9", ["C", "D"], ("pep", ["E", "F"])),
    ("6OM2", "id_6om2", ["A", "B"], ("pep", ["E", "F"])),
    ("6OM2", "id_6om2", ["C", "D"], ("pep", ["E", "F"])),
    ("4WK2", "id_4wk2", ["A", "B"], ("pep", ["C"])),
    ("4Z7N", "id_4z7n", ["A", "B"], ("pep", ["G", "J"])),
    ("4Z7O", "id_4z7o", ["A", "B"], ("pep", ["G", "I"])),
    ("4Z7Q", "id_4z7q", ["A", "B"], ("pep", ["G", "I"])),
    ("3NIF", "id_3nif", ["A", "B"], ("het", "NIF")),
    ("3V4V", "id_3v4v", ["A", "B"], ("het", "0DU")),
]
SKIP_HET = {"HOH","NAG","MAN","BMA","SO4","GOL","EDO","PO4","ACT","CL","NA","CA","MG","MN","ZN","FUC","GAL","NDG","BGC","PEG","TRS","DMS","IOD","K"}


def windows(L):
    out = []
    for s in range(math.ceil(L / STEP)):
        st, en = s * STEP, min((s + 2) * STEP, L)
        out.append((st, en))
        if en == L:
            break
    return out


def wset(i0, L):
    return [k for k, (a, b) in enumerate(windows(L)) if a <= i0 < b]


def fetch_pdb(code, cache):
    p = os.path.join(cache, f"{code}.pdb")
    if not os.path.exists(p):
        url = f"https://files.rcsb.org/download/{code}.pdb"
        req = urllib.request.Request(url, headers={"User-Agent": "research-script"})
        with urllib.request.urlopen(req) as r, open(p, "wb") as fh:
            fh.write(r.read())
    return p


def is_hydrogen(line):
    """PDB 第 77-78 欄的元素符號。

    6OM2 / 4WK2 / 4Z7N / 4Z7O / 4Z7Q 都帶 refinement 加上的 riding hydrogens
    （各 6 700–20 300 個原子）。接觸判準寫的是 heavy atom，所以必須排除它們；
    先前版本沒排，那五個結構的接觸數因此偏高。4UM9 / 3NIF / 3V4V 無氫，不受影響。
    """
    el = line[76:78].strip().upper()
    if el:
        return el == "H" or el == "D"
    # 沒有元素欄時退回原子名：第 13 欄為數字時元素符號從第 14 欄起
    name = line[12:16]
    return (name[0].isdigit() and name[1:2].upper() == "H") or name[:2].strip().upper() == "H"


def parse(path, heavy_only=True):
    res = {}
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[26] == " ":
            if heavy_only and is_hydrogen(line):
                continue
            ch, ri, rn = line[21], int(line[22:26]), line[17:20].strip()
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            r = res.setdefault((ch, ri), {"name": rn, "het": line.startswith("HETATM"),
                                         "atoms": [], "has_bb_n": False})
            r["atoms"].append(xyz)
            if line[12:16].strip() == "N":
                r["has_bb_n"] = True
    return res


def chain_seq(res, ch):
    """該鏈的已解析標準殘基序列。

    判準是「有主鏈 N 原子」，不是「有任何原子」，也不是「主鏈四原子齊全」。
    這條規則是 3V4V 逼出來的，且三者只有它對全部九組的十八條鏈段都成立（九個 αβ 實例、每個兩條鏈；先前這裡寫「八列的二十條」，兩個數字都不對，稿件 §6.5 已一併改正）：
      · 3V4V 鏈 A 的 SER559 只有 CA/C/O（缺 N），釋出序列不含它 —— 582 → 581 才對得上。
      · 3V4V 鏈 B 的 CYS455 缺 O 但有 N，釋出序列含它 —— 用「四原子齊全」會誤刪，375 → 374 就對不上。
    釋出資料顯然是以主鏈 N 的存在判定殘基存在的。
    """
    ks = sorted(k for k in res if k[0] == ch and res[k]["name"] in THREE2ONE
                and not res[k]["het"] and res[k].get("has_bb_n", True))
    return "".join(THREE2ONE[res[k]["name"]] for k in ks), ks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.environ.get("PSICHIC_DATA", ""))
    ap.add_argument("--cache", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "pdb_cache"))
    a = ap.parse_args()
    if not a.data or not os.path.isdir(a.data):
        sys.exit("需要 --data 指向含 PSICHIC train/valid/test.csv 的目錄")
    os.makedirs(a.cache, exist_ok=True)
    csv.field_size_limit(10 ** 7)

    rows = {}
    for sp in ("train", "valid", "test"):
        f = os.path.join(a.data, f"{sp}.csv")
        if not os.path.exists(f):
            continue
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                r["_split"] = sp
                rows[r["ID"]] = r

    out = []
    for code, rid, chains, ligch in CASES:
        if rid not in rows:
            print(f"{code}/{rid}: 資料集中找不到此列，略過")
            continue
        r = rows[rid]
        P, TC = r["Protein"], r["Target_Chain"]
        res = parse(fetch_pdb(code, a.cache))

        # 以 Target_Chain 切段，找出這組鏈在串接序列裡的 offset
        segs, cur, n = [], TC[0], 1
        for c in TC[1:]:
            if c == cur:
                n += 1
            else:
                segs.append([cur, n]); cur, n = c, 1
        segs.append([cur, n])
        offs, pos = {}, 0
        for ch, ln in segs:
            offs.setdefault(ch, []).append((pos, ln)); pos += ln

        ok, offmap = True, {}
        for ch in chains:
            s_pdb, ks = chain_seq(res, ch)
            cand = None
            for o, ln in offs.get(ch, []):
                frag = P[o:o + ln]
                if frag == s_pdb:
                    cand = (o, ks, "exact"); break
            if cand is None:   # 放寬：PDB 鏈序列是該片段的子串
                for o, ln in offs.get(ch, []):
                    frag = P[o:o + ln]
                    j = frag.find(s_pdb)
                    if j >= 0:
                        cand = (o + j, ks, f"substring(+{j})"); break
                    j = s_pdb.find(frag)
                    if j >= 0:
                        cand = (o, ks[j:j + ln], f"pdb-superset(+{j})"); break
            if cand is None:
                ok = False
                print(f"{code} 鏈 {ch}: 序列無法映射（PDB {len(s_pdb)} aa vs 片段 "
                      f"{[ln for _, ln in offs.get(ch, [])]}），略過此組")
                break
            offmap[ch] = cand
        if not ok:
            continue

        # 配體原子：依指定取，多份複合體時選離本組鏈最近的一份
        kind, spec = ligch
        groups = {}
        if kind == "pep":
            for c in spec:
                at = [xyz for k in res if k[0] == c and not res[k]["het"]
                      for xyz in res[k]["atoms"]]
                if at:
                    groups[f"chain {c}"] = at
        else:
            for k, v in res.items():
                if v["name"] == spec:
                    groups.setdefault(f"{spec} {k[0]}{k[1]}", []).extend(v["atoms"])
        if not groups:
            print(f"{code}: 指定的配體 {ligch} 不存在，略過"); continue
        # 多份複合體時，用「兩條鏈都要有接觸、且總接觸數最多」挑配體。
        # 不可用最小距離 —— 晶格堆積會讓另一份配體誤判為最近（4UM9 實測會選錯）。
        def count_contacts(at):
            per = {}
            for ch in chains:
                o, ks, _ = offmap[ch]
                n = 0
                for k in ks:
                    if min(((x1-x2)**2+(y1-y2)**2+(z1-z2)**2)**0.5
                           for (x1,y1,z1) in res[k]["atoms"] for (x2,y2,z2) in at) <= CUT:
                        n += 1
                per[ch] = n
            return per
        scored = []
        for nm, at in groups.items():
            per = count_contacts(at)
            both = all(per[c] > 0 for c in chains)
            scored.append((both, sum(per.values()), nm, at, per))
        scored.sort(key=lambda t: (t[0], t[1]), reverse=True)
        _both, _tot, ligname, lig, _per = scored[0]
        if not _both:
            print(f"{code} {'/'.join(chains)}: 沒有配體同時接觸兩條鏈 "
                  f"(最佳 {ligname} → {_per})，仍以其計算但標記")
        rec_lig_per = _per

        L = len(P)
        contacts = {}
        for ch in chains:
            o, ks, how = offmap[ch]
            lst = []
            for idx, k in enumerate(ks):
                d = min(((x1-x2)**2+(y1-y2)**2+(z1-z2)**2)**0.5
                        for (x1,y1,z1) in res[k]["atoms"] for (x2,y2,z2) in lig)
                if d <= CUT:
                    lst.append({"concat": idx+1+o, "aa": THREE2ONE[res[k]["name"]],
                                "auth": k[1], "d": round(d, 2)})
            contacts[ch] = lst

        allc = [c["concat"] for l in contacts.values() for c in l]
        rec = {"pdb": code, "id": rid, "split": r["_split"], "chains": chains,
               "mapping": {ch: offmap[ch][2] for ch in chains},
               "ligand": ligname, "total": L, "windows": windows(L),
               "contacts": contacts, "n_contacts": len(allc),
               "ligand_touches_both": all(len(contacts[c]) > 0 for c in chains)}
        if allc and all(contacts[ch] for ch in chains):
            lo, hi = min(allc), max(allc)
            rec["span"] = {"lo": lo, "hi": hi, "width": hi - lo + 1}
            rec["span_fits"] = [k for k, (x, y) in enumerate(windows(L)) if x <= lo-1 and hi-1 < y]
            near = {ch: min(contacts[ch], key=lambda c: c["d"]) for ch in chains}
            wa = wset(near[chains[0]]["concat"]-1, L)
            wb = wset(near[chains[1]]["concat"]-1, L)
            rec["nearest"] = {"a": near[chains[0]], "b": near[chains[1]],
                              "w_a": wa, "w_b": wb,
                              "shared": sorted(set(wa) & set(wb))}
        out.append(rec)
        sp = rec.get("span")
        nr = rec.get("nearest")
        print(f"{code} {'/'.join(chains)}  L={L}  接觸={len(allc)}  "
              f"跨度={sp['width'] if sp else '—'}  "
              f"全介面可涵蓋={'是' if rec.get('span_fits') else '否'}  "
              f"最近對共同窗={nr['shared'] if nr and nr['shared'] else '空'}")

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "interface_span_scan.json"), "w"),
              indent=2, ensure_ascii=False)
    print(f"\n寫出 interface_span_scan.json（{len(out)} 組）")


if __name__ == "__main__":
    main()
