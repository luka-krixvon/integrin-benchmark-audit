#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""配體的重複與近重複檢查（2026-12-03 稽核補上）。

**為什麼非做不可**：§5.5 引用 Kim 2026 的「近重複化合物把 AUC 灌水 0.21」
當成對我方有利的獨立佐證，但我方自己的 LOO = 0.7702 是留一**配體**，
而 34 個配體裡有大量同一 RGD 環肽系列的類似物。
**拿來指控別人的機制，不能不檢查自己的。** 審稿人（尤其 handling editor
若把稿送給 Kim 那組）會當場反問。

輸出三件事：
  1. 兩兩 Tanimoto（Morgan r=2, 2048 bits）的分布與最大值
  2. Murcko scaffold 分群
  3. 13/34 無機讀結構者的系列歸屬（依名稱規則，規則明寫在下方）

用法：~/.venvs/integrin/bin/python near_duplicate_check.py
"""

import csv
import os
import re
import sys
from collections import defaultdict

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Cluster import Butina
from rdkit import DataStructs

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
# 名稱→系列的歸類規則。寫死在程式裡，不靠人工判斷，稿件要逐條列出。
SERIES_RULES = [
    (r"Peg-MPA|conjugat", "peptide-linker conjugate"),
    (r"isoDGR", "isoDGR mimetic"),
    (r"cRGD|cyclo.*RGD|RGDf|^c\(", "cyclic RGD pentapeptide"),
    (r"echistatin|kistrin|barbourin|disintegrin", "snake-venom disintegrin"),
    (r"fibronectin|vitronectin|fibrinogen|osteopontin|LAP|latency",
     "native protein / fragment"),
    (r"NC100717|maraciclatide", "RGD imaging tracer"),
    (r"GRGDS|RGDS|GRGD|linear.*RGD|^[A-Z]{5,}$", "linear peptide"),
    # 純代號（sn243, 44b, Mol11, JSM6427…）無法從名稱判斷系列。
    # ⚠️ 不要硬塞 —— 誠實標為需查原始文獻，稿件照這個標。
    (r"^(sn|Mol|JSM)?\d|^\d+[a-z]$", "code name — series unresolved from name"),
]


def series_of(name):
    for pat, label in SERIES_RULES:
        if re.search(pat, name, re.I):
            return label
    return "unclassified"


def main():
    path = os.path.join(HERE, "ligands.csv")
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    with_smi = [r for r in rows if (r["smiles"] or "").strip()]
    without = [r for r in rows if not (r["smiles"] or "").strip()]
    print("配體總數 %d：有機讀結構 %d、無 %d" % (len(rows), len(with_smi), len(without)))

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    mols, names, fps = [], [], []
    for r in with_smi:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            print("  ⚠️ SMILES 無法解析：%s" % r["ligand"])
            continue
        mols.append(m)
        names.append(r["ligand"])
        fps.append(gen.GetFingerprint(m))

    # ---- 1. 兩兩 Tanimoto ----
    pairs = []
    for i in range(len(fps)):
        for j in range(i + 1, len(fps)):
            pairs.append((DataStructs.TanimotoSimilarity(fps[i], fps[j]),
                          names[i], names[j]))
    pairs.sort(reverse=True)
    print("\n兩兩 Tanimoto（Morgan r=2, 2048 bits），共 %d 對" % len(pairs))
    if pairs:
        vals = [p[0] for p in pairs]
        print("  最大 %.3f / 中位 %.3f / 最小 %.3f"
              % (max(vals), sorted(vals)[len(vals) // 2], min(vals)))
        for thr in (0.95, 0.85, 0.70, 0.50):
            print("    ≥ %.2f 的對數：%d" % (thr, sum(v >= thr for v in vals)))
        print("  最相似的五對：")
        for t, a, b in pairs[:5]:
            print("    %.3f  %s  /  %s" % (t, a, b))

    # ---- 2. Murcko scaffold ----
    groups = defaultdict(list)
    for m, n in zip(mols, names):
        try:
            s = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
        except Exception:                                    # noqa: BLE001
            s = ""
        groups[s or "(no ring system)"].append(n)
    print("\nMurcko scaffold 分群：%d 群 / %d 個可解析配體" % (len(groups), len(mols)))
    for s, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if len(members) > 1:
            print("  %2d 個：%s" % (len(members), ", ".join(members)))
            print("        scaffold = %s" % (s[:90] + ("…" if len(s) > 90 else "")))
    singles = [m[0] for m in groups.values() if len(m) == 1]
    print("  單獨成群：%d 個" % len(singles))
    if len(groups) == 1:
        print("  ⚠️ **Murcko scaffold 在本資料集零鑑別力** —— 21 個全部落在同一「群」，"
              "因為它們都沒有環系統（線性與環狀胜肽）。")
        print("     所以 leave-one-scaffold-out 等於 leave-all-out，不可行；"
              "必須改用相似度聚類（下方）。")

    # ---- 2b. Butina 相似度聚類（Murcko 失效時的替代）----
    print("\nButina 聚類（Tanimoto 距離）—— leave-one-cluster-out 的分群依據：")
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1 - s for s in sims)
    chosen = None
    for cut in (0.6, 0.5, 0.4, 0.3, 0.2):
        cl = Butina.ClusterData(dists, len(fps), cut, isDistData=True)
        sizes = sorted((len(c) for c in cl), reverse=True)
        print("  相似度 ≥ %.1f 同群 -> %2d 群，最大群 %2d，單例 %2d"
              % (1 - cut, len(cl), sizes[0], sum(s == 1 for s in sizes)))
        if abs(cut - 0.3) < 1e-9:
            chosen = cl
    if chosen:
        print("  以 0.7 為界的多成員群（**留一配體時這些互為洩漏來源**）：")
        for c in sorted(chosen, key=len, reverse=True):
            if len(c) > 1:
                print("    %d 個: %s" % (len(c), ", ".join(names[i] for i in c)))

    # ---- 3. 無結構者的系列歸屬 ----
    print("\n13 個無機讀結構者的系列歸屬（依上方 SERIES_RULES）：")
    by_series = defaultdict(list)
    for r in without:
        by_series[series_of(r["ligand"])].append(r["ligand"])
    for s, members in sorted(by_series.items(), key=lambda kv: -len(kv[1])):
        print("  %-28s %d：%s" % (s, len(members), ", ".join(members)))

    # ---- 4. 完全重複檢查 ----
    keys = defaultdict(list)
    for r in rows:
        k = (r["inchikey"] or "").strip()
        if k:
            keys[k.split("-")[0]].append(r["ligand"])
    dup = {k: v for k, v in keys.items() if len(v) > 1}
    print("\nInChIKey 骨架段完全重複：%s"
          % ("無" if not dup else "; ".join("%s -> %s" % (k, v) for k, v in dup.items())))


if __name__ == "__main__":
    sys.exit(main())
