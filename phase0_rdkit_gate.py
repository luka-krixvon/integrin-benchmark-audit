#!/usr/bin/env python3
"""
Phase 0 閘門 0.1 + 0.3：RDKit 清點與對帳

0.1  Boltz-2 原子數上限清點（決定 Boltz-2 子計畫存廢）
0.3  分子式回算對帳 + CIP 立體中心回算

Boltz-2 官方 prediction.md 的原文限制是
    "at most 128 atoms counting heavy atoms AND hydrogens kept by RDKit RemoveHs"

關鍵：對一個從 SMILES 直接建出的分子（隱式氫）跑 RemoveHs，
什麼都不會發生，得到的就是重原子數。要模擬 Boltz-2 的實際行為，
必須先 AddHs 把氫顯式化，再 RemoveHs，看它留下哪些。

RemoveHs 預設保留的氫包括：同位素標記氫、定義手性所必需的氫、
連在非碳原子上且會影響價態判讀的氫等。對多手性中心、多可離子化
基團的 RGD 環肽與螯合劑綴合物，這個差額不是零。

本腳本同時報告三個數字，讓差額無所遁形：
    heavy      = GetNumHeavyAtoms()
    naive      = RemoveHs(MolFromSmiles(smi)).GetNumAtoms()      ← 原計畫寫的做法
    boltz_like = RemoveHs(AddHs(MolFromSmiles(smi))).GetNumAtoms() ← 真正該看的

用法
----
    ~/.venvs/integrin/bin/python phase0_rdkit_gate.py
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).parent
LIGANDS = HERE / "ligands.csv"
MATRIX = HERE / "kapp2017_IC50_matrix.csv"

BOLTZ_HARD_LIMIT = 128
BOLTZ_TRUSTED = 56  # 官方標稱可信區的實務上界（見執行計畫 §4.3）


def load_ligands():
    with open(LIGANDS, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_matrix():
    with open(MATRIX, encoding="utf-8") as fh:
        rows = [ln for ln in fh if not ln.startswith("#")]
    out = []
    for r in csv.DictReader(rows):
        out.append(
            {
                "ligand": r["ligand"],
                "integrin": r["integrin"],
                "ic50": float(r["ic50_nM"]),
                "censored": r["censored"] == "1",
            }
        )
    return out


def core_set(matrix):
    """核心集：avb3 與 avb5 皆非設限的配體，附選擇性倍數。"""
    by_lig = defaultdict(dict)
    for r in matrix:
        by_lig[r["ligand"]][r["integrin"]] = r
    out = {}
    for lig, m in by_lig.items():
        a, b = m.get("avb3"), m.get("avb5")
        if a and b and not a["censored"] and not b["censored"]:
            hi, lo = max(a["ic50"], b["ic50"]), min(a["ic50"], b["ic50"])
            out[lig] = hi / lo if lo > 0 else float("inf")
    return out


def atom_counts(smi):
    """回傳 (heavy, naive_removeHs, boltz_like, mol)，失敗則 mol 為 None。"""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None, None, None
    heavy = m.GetNumHeavyAtoms()
    naive = Chem.RemoveHs(m).GetNumAtoms()
    boltz_like = Chem.RemoveHs(Chem.AddHs(m)).GetNumAtoms()
    return heavy, naive, boltz_like, m


def stereo_recount(m):
    """回算 CIP 立體中心：(已指定, 總數)。"""
    try:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        centers = Chem.FindMolChiralCenters(
            m, includeUnassigned=True, useLegacyImplementation=False
        )
        assigned = sum(1 for _, c in centers if c != "?")
        return assigned, len(centers)
    except Exception:
        return None, None


def band(n):
    if n is None:
        return "無結構"
    if n <= BOLTZ_TRUSTED:
        return "可信區"
    if n <= BOLTZ_HARD_LIMIT:
        return "降級層"
    return "出局"


def main():
    ligands = load_ligands()
    matrix = load_matrix()
    core = core_set(matrix)

    print("=" * 78)
    print("Phase 0 閘門 0.1 — Boltz-2 原子數清點")
    print("=" * 78)
    print(f"Boltz-2 硬上限 {BOLTZ_HARD_LIMIT} atoms（heavy + RemoveHs 保留的 H）")
    print(f"可信區上界 {BOLTZ_TRUSTED}（執行計畫 §4.3）\n")

    rows = []
    mismatches = []
    unparseable = []

    for lig in ligands:
        name = lig["ligand"]
        smi = (lig.get("smiles") or "").strip()
        if not smi:
            rows.append(
                {
                    "ligand": name,
                    "heavy": None,
                    "naive": None,
                    "boltz": None,
                    "delta": None,
                    "csv_heavy": lig.get("heavy_atoms") or "",
                    "note": "無 SMILES（manual_required）",
                }
            )
            continue

        heavy, naive, boltz, m = atom_counts(smi)
        if m is None:
            unparseable.append(name)
            rows.append(
                {
                    "ligand": name,
                    "heavy": None,
                    "naive": None,
                    "boltz": None,
                    "delta": None,
                    "csv_heavy": lig.get("heavy_atoms") or "",
                    "note": "SMILES 無法解析",
                }
            )
            continue

        # 0.3 分子式對帳
        calc_formula = rdMolDescriptors.CalcMolFormula(m)
        csv_formula = (lig.get("formula") or "").strip()
        formula_ok = ""
        if csv_formula:
            # CalcMolFormula 會在尾端附電荷，如 "C6H5NO2+" 或 "...-2"。
            # 只能剝掉「+/- 後接選擇性數字」的這個後綴，不能用 rstrip 剝數字，
            # 否則會把分子式自己的下標一起吃掉（C12H22N6O6 → C12H22N6O）。
            cf = re.sub(r"[+-]\d*$", "", calc_formula)
            if cf != csv_formula:
                formula_ok = f"分子式不符 CSV={csv_formula} RDKit={calc_formula}"
                mismatches.append((name, csv_formula, calc_formula))

        csv_heavy = (lig.get("heavy_atoms") or "").strip()
        heavy_ok = ""
        if csv_heavy:
            try:
                if int(float(csv_heavy)) != heavy:
                    heavy_ok = f"重原子數不符 CSV={csv_heavy} RDKit={heavy}"
                    mismatches.append((name, f"heavy {csv_heavy}", f"heavy {heavy}"))
            except ValueError:
                pass

        assigned, total = stereo_recount(m)
        csv_stereo = (lig.get("stereo_defined") or "").strip()
        stereo_note = ""
        if assigned is not None and csv_stereo and "/" in csv_stereo:
            try:
                ca, ct = (int(x) for x in csv_stereo.split("/"))
                if (ca, ct) != (assigned, total):
                    stereo_note = f"立體中心不符 CSV={csv_stereo} RDKit={assigned}/{total}"
            except ValueError:
                pass

        note = "；".join(x for x in (formula_ok, heavy_ok, stereo_note) if x)
        rows.append(
            {
                "ligand": name,
                "heavy": heavy,
                "naive": naive,
                "boltz": boltz,
                "delta": boltz - heavy,
                "csv_heavy": csv_heavy,
                "note": note,
            }
        )

    # ---- 主表 ----
    print(f"{'配體':<26}{'heavy':>7}{'naive':>7}{'boltz':>7}{'差額':>6}  {'分段':<8}{'核心集':>8}")
    print("-" * 78)
    for r in sorted(rows, key=lambda x: (x["boltz"] is None, x["boltz"] or 0)):
        sel = core.get(r["ligand"])
        sel_s = f"{sel:.1f}x" if sel else "—"
        if r["boltz"] is None:
            print(f"{r['ligand']:<26}{'—':>7}{'—':>7}{'—':>7}{'—':>6}  {'無結構':<8}{sel_s:>8}")
        else:
            print(
                f"{r['ligand']:<26}{r['heavy']:>7}{r['naive']:>7}{r['boltz']:>7}"
                f"{r['delta']:>+6}  {band(r['boltz']):<8}{sel_s:>8}"
            )

    # ---- 差額分析：這是本次清點的關鍵 ----
    withs = [r for r in rows if r["boltz"] is not None]
    print("\n" + "=" * 78)
    print("【關鍵】naive 做法與真實 Boltz-2 行為的差額")
    print("=" * 78)
    naive_eq_heavy = all(r["naive"] == r["heavy"] for r in withs)
    print(f"naive(RemoveHs 直接套 SMILES) 是否恆等於 heavy：{'是' if naive_eq_heavy else '否'}")
    if naive_eq_heavy:
        print("  → 證實原計畫寫的 `Chem.RemoveHs(m).GetNumAtoms()` 量不到任何額外的氫，")
        print("    它跟 GetNumHeavyAtoms() 給出完全相同的數字，閘門等於沒設。")
    deltas = [r["delta"] for r in withs]
    print(f"\nboltz_like 與 heavy 的差額：最小 {min(deltas):+d}、最大 {max(deltas):+d}、"
          f"平均 {sum(deltas)/len(deltas):+.1f}")

    crossed = [r for r in withs if r["heavy"] <= BOLTZ_HARD_LIMIT < r["boltz"]]
    if crossed:
        print(f"\n⚠ 用 heavy 判定「過關」但用真實規則判定「出局」的配體（{len(crossed)} 個）：")
        for r in crossed:
            sel = core.get(r["ligand"])
            print(f"    {r['ligand']:<24} heavy {r['heavy']} → boltz {r['boltz']}"
                  f"{'  【核心集 ' + f'{sel:.1f}x' + '】' if sel else ''}")
    else:
        print("\n沒有配體因為這個差額而從過關變成出局。")

    # ---- 分段統計 ----
    print("\n" + "=" * 78)
    print("分段統計（以真實規則 boltz_like 為準）")
    print("=" * 78)
    bands = defaultdict(list)
    for r in rows:
        bands[band(r["boltz"])].append(r["ligand"])
    for b in ("可信區", "降級層", "出局", "無結構"):
        names = bands.get(b, [])
        print(f"  {b:<8}{len(names):>3} 個")
        if names:
            print(f"           {', '.join(sorted(names))}")

    # ---- 核心集的 Boltz-2 可評測子集（閘門判定）----
    print("\n" + "=" * 78)
    print("【閘門判定】核心集（avb3 vs avb5 皆非設限）的 Boltz-2 可評測子集")
    print("=" * 78)
    by_name = {r["ligand"]: r for r in rows}
    core_rows = []
    for lig, sel in sorted(core.items(), key=lambda kv: -kv[1]):
        r = by_name.get(lig)
        core_rows.append((lig, sel, r["boltz"] if r else None))

    print(f"核心集總數：{len(core)} 個配體\n")
    print(f"{'配體':<26}{'選擇性':>10}{'boltz':>8}  分段")
    print("-" * 60)
    for lig, sel, b in core_rows:
        print(f"{lig:<26}{sel:>9.1f}x{(b if b is not None else '—'):>8}  {band(b)}")

    n_trusted = sum(1 for _, _, b in core_rows if b is not None and b <= BOLTZ_TRUSTED)
    n_degraded = sum(1 for _, _, b in core_rows if b is not None and BOLTZ_TRUSTED < b <= BOLTZ_HARD_LIMIT)
    n_out = sum(1 for _, _, b in core_rows if b is not None and b > BOLTZ_HARD_LIMIT)
    n_nostruct = sum(1 for _, _, b in core_rows if b is None)

    print(f"\n  可信區 ≤{BOLTZ_TRUSTED}      {n_trusted:>3} 個")
    print(f"  降級層 {BOLTZ_TRUSTED+1}–{BOLTZ_HARD_LIMIT}   {n_degraded:>3} 個")
    print(f"  出局 >{BOLTZ_HARD_LIMIT}       {n_out:>3} 個")
    print(f"  無結構（待手工建構） {n_nostruct:>3} 個")

    print("\n  判定：")
    usable_now = n_trusted
    usable_max = n_trusted + n_degraded + n_nostruct
    print(f"    現在立刻可跑：{usable_now} 個核心配對")
    print(f"    若手工配體全部解決且降級層可用：最多 {usable_max} 個")
    if usable_now < 10:
        print(f"    ⚠ {usable_now} 個落在個位數邊緣，per-subtype 檢定力堪慮")
    else:
        print(f"    {usable_now} 個達兩位數，核心比較仍有統計空間")

    # ---- 0.3 對帳結果 ----
    print("\n" + "=" * 78)
    print("Phase 0 閘門 0.3 — 分子式 / 重原子 / 立體中心對帳")
    print("=" * 78)
    bad = [r for r in rows if r["note"] and "manual_required" not in r["note"]]
    if not bad:
        print("  全部通過，CSV 與 RDKit 回算一致。")
    else:
        for r in bad:
            print(f"  ⚠ {r['ligand']}")
            print(f"      {r['note']}")
    if unparseable:
        print(f"\n  ⚠ SMILES 無法解析：{', '.join(unparseable)}")

    print()


if __name__ == "__main__":
    main()
