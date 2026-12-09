# -*- coding: utf-8 -*-
"""Leave-one-scaffold-out（LOSO）+ 置換檢定（2026-12-04 稽核後補）。

**為什麼非做不可**：稿件 §2.4 原本寫著

    "All 21 structures fall into a single scaffold class, because none contains
     a ring system in the Bemis–Murcko sense — they are linear and cyclic peptides.
     Leave-one-scaffold-out therefore degenerates to leave-all-out and cannot be run."

**這段是錯的,而且錯在工具而不是資料。** near_duplicate_check.py 第 96–100 行
把 MurckoScaffold 的例外吞掉（`except Exception: s = ""`）,使 21 個配體全部
落進 "(no ring system)" 這一群,程式便印出上面那段解釋。

一手查證（本檔 diagnose() 可重現）：RDKit 2026.09.3 的 `Chem.MurckoDecompose`
在本環境對**任何**輸入都拋 `RuntimeError: bad any cast` —— 連環己基苯乙酸這種
簡單雙環分子也一樣。所以那不是胜肽的性質,是這個 build 的故障。

真實情況：21 個可解析配體中 **17 個含環**,Murcko framework 分 **11 群**,
加上 13 個無機讀結構者各自單群 = **24 折**,比 Butina ≥0.7 的 25 折更嚴。
LOSO 不但跑得動,還是本專案目前最嚴的 holdout。

用法：~/.venvs/integrin/bin/python leave_one_scaffold_out.py
"""
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from rdkit import Chem, RDLogger                                   # noqa: E402
from rdkit.Chem import rdMolDescriptors                            # noqa: E402
RDLogger.DisableLog('rdApp.*')

import blind_baseline_diagnostics as B                             # noqa: E402
import leave_one_cluster_out as L                                  # noqa: E402


# ───────────────────── Murcko framework：自行實作 ─────────────────────

def murcko_framework(mol):
    """Bemis–Murcko framework：迭代剝除末端非環原子,留下環系統與其 linker。

    不用 rdkit.Chem.Scaffolds.MurckoScaffold,原因見檔頭（該 API 在本環境
    對任何輸入皆拋例外）。本實作為簡化版：不保留 exocyclic 雙鍵原子。
    對「分群」這個用途足夠,因為它只影響 side chain 的保留與否,
    不影響兩個分子是否共用同一環骨架。
    """
    m = Chem.RWMol(mol)
    while True:
        drop = [a.GetIdx() for a in m.GetAtoms()
                if a.GetDegree() <= 1 and not a.IsInRing()]
        if not drop:
            break
        for i in sorted(drop, reverse=True):
            m.RemoveAtom(i)
    if m.GetNumAtoms() == 0:
        return ""
    try:
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m)
    except Exception:
        return Chem.MolToSmiles(m, canonical=False)


def diagnose():
    """確認 RDKit 的 MurckoScaffold 在本環境確實故障 —— 每次執行都重驗。"""
    from rdkit.Chem.Scaffolds import MurckoScaffold
    probe = Chem.MolFromSmiles("C1CCCCC1c1ccccc1CC(=O)O")   # 兩個環,非胜肽
    try:
        MurckoScaffold.GetScaffoldForMol(probe)
        return None                                          # API 正常
    except Exception as e:
        return "%s: %s" % (type(e).__name__, e)


def scaffold_assign():
    """回傳 ({ligand: group_id}, diag)，格式與 L.cluster_ligands 相容。"""
    rows = list(csv.DictReader(open(os.path.join(HERE, "ligands.csv"),
                                    encoding="utf-8")))
    struct, no_struct, nring = [], [], {}
    groups = defaultdict(list)
    for r in rows:
        lig, smi = r["ligand"], (r.get("smiles") or "").strip()
        if not smi:
            no_struct.append(lig)
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            no_struct.append(lig)
            continue
        struct.append(lig)
        nring[lig] = rdMolDescriptors.CalcNumRings(mol)
        groups[murcko_framework(mol) or "(acyclic)"].append(lig)

    ordered = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    assign, cid = {}, 0
    for _fw, members in ordered:
        for lig in members:
            assign[lig] = cid
        cid += 1
    n_scaf = cid
    for lig in sorted(no_struct):
        assign[lig] = cid
        cid += 1

    diag = {
        "n_struct": len(struct), "n_no_struct": len(no_struct),
        "n_clusters_struct": n_scaf, "n_clusters_total": cid,
        "struct_names": struct, "no_struct": sorted(no_struct),
        "sizes_struct": sorted((len(v) for v in groups.values()), reverse=True),
        "multi": [v for _k, v in ordered if len(v) > 1],
        "frameworks": ordered,
        "n_with_ring": sum(1 for v in nring.values() if v > 0),
        "n_acyclic": sum(1 for v in nring.values() if v == 0),
    }
    return assign, diag


def main():
    print("=" * 78)
    print("Leave-one-scaffold-out（LOSO）+ 置換檢定（2026-12-04）")
    print("=" * 78)

    err = diagnose()
    print("\n【RDKit MurckoScaffold 狀態自檢】對照分子 = 環己基苯乙酸（兩個環,非胜肽）")
    if err is None:
        print("  ⚠️ API 正常運作 —— 檔頭的故障敘述已不成立,請重新檢視 §2.4 的措辭。")
    else:
        print("  確認故障：%s" % err)
        print("  → 連簡單雙環分子都失敗,故這不是胜肽的性質,是本 build 的問題。")

    assign, diag = scaffold_assign()
    print("\n【Murcko framework 分群】自行實作")
    print("  可解析配體 %d —— 含環 %d / 無環 %d"
          % (diag["n_struct"], diag["n_with_ring"], diag["n_acyclic"]))
    if diag["n_with_ring"] == 0:
        raise SystemExit("  全部無環 —— 與一手觀測矛盾,停止。")
    print("  scaffold 群 %d；無機讀結構 %d → 各自單群；合計 %d 折"
          % (diag["n_clusters_struct"], diag["n_no_struct"],
             diag["n_clusters_total"]))
    print("  （對照：留一配體 34 折、Butina ≥0.7 為 25 折）")
    print("  多成員 scaffold 群：")
    for fw, members in diag["frameworks"]:
        if len(members) > 1:
            print("    %d 個: %s" % (len(members), ", ".join(members)))
            print("         framework = %s" % (fw[:70] + ("…" if len(fw) > 70 else "")))

    data = B.load()
    resolvable, directional, _ = B.build_pairs(data)
    ligands = sorted(data)
    both = resolvable + directional

    print("\n【實作一致性】loco() vs loco_fast()，必須逐位相同")
    for label, P in (("嚴格可定向", resolvable), ("含設限可定向", both)):
        c1, n1, _s = L.loco(P, assign)
        c2, n2 = L.loco_fast(P, assign)
        if abs(c1 - c2) > 1e-12 or n1 != n2:
            raise SystemExit("  *** %s 不一致：%.6f vs %.6f" % (label, c1, c2))
    print("  2 項全部一致")

    print("\n" + "─" * 78)
    for label, P in (("嚴格可定向", resolvable), ("含設限可定向", both)):
        c_ceil, _perms, _ = B.ceiling(P)
        c_loo, _n_loo, _s = B.loo(P, ligands)
        c_loso, n_loso, st = L.loco(P, assign)
        r = L.permutation_test(P, diag, c_loso, c_loo)

        print("\n【%s】n = %d" % (label, len(P)))
        print("  天花板（全資料最佳固定排序）  C = %.4f" % c_ceil)
        print("  留一配體 LOO                  C = %.4f" % c_loo)
        print("  留一 scaffold LOSO            C = %.4f   （%d 折,計分折 %d,空折 %d,留出 n=%d）"
              % (c_loso, diag["n_clusters_total"], st["n_folds_scored"],
                 st["n_folds_empty"], n_loso))
        print("  Δ = LOSO − LOO                  %+.4f" % r["d_obs"])
        print("  單尾 p                          %.4f" % r["p_one_sided"])
        print("  null：中位 %+.4f  5%% 分位 %+.4f  Δ=0 佔比 %.1f%%"
              % (r["null_med"], r["null_q05"], 100 * r["null_frac_zero"]))
        if r["null_frac_zero"] > 0.5:
            print("  ⚠️ null 有 %.1f%% 的質量恰在 0,p 值因離散結塊而不可直接解讀。"
                  % (100 * r["null_frac_zero"]))
            fl = L._reject_floor(sorted(r["nulls"]), len(r["nulls"]))
            print("     應報最小可拒絕位移：%s（第 5 百分位 %+.4f 不是拒絕界）。"
                  % (("%+.4f" % fl) if fl is not None else "無", r["null_q05"]))
        if L._reject_floor(sorted(r["nulls"]), len(r["nulls"])) is None:
            print("  ⚠️ null 沒有任何值能達到 p ≤ 0.05 —— 檢定力已耗盡,此列不可引用為證據。")

    print("\n" + "=" * 78)
    print("""判讀

LOSO 是本專案最嚴的 holdout：同一 Murcko 骨架的配體一律一起留出,
因此留一配體時互為洩漏來源的 GRGDSP 系列（5 個）與 Cilengitide 家族（4 個）
都不再能互相提示。

與 LOCO 一致的措辭紀律：
  - Δ = 0 不是「沒有效應」的證據,要看 null 有多少質量也落在 0。
  - p 值在離散結塊時不可直接解讀,改報最小可拒絕位移（非第 5 百分位）。
  - 一律寫 "no detectable effect"，不可寫 "no effect"。""")


if __name__ == "__main__":
    main()
