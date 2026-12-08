#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
配體盲基線的完整診斷 —— 論文 Result 1 與 Result 2 的全部數字。

v2（2026-12-03 晚間）：修正 Codex 獨立複算抓到的三個錯誤，見檔尾「修訂紀錄」。

產出
----
  (1) in-sample 配體盲天花板（窮舉 6! = 720 種排序）
  (2) LOO（留一配體）配體盲基線
  (3) 15 個亞型對的完整診斷表（論文 Table 1），R 與 R+D 兩套

方法類的範圍 —— 這段必須寫進論文 Methods，否則措辭會被審稿人抓
------------------------------------------------------------------
本文窮舉的是「**每個亞型一個固定分數**」的預測器類別。這類預測器只能誘導六個亞型
上的一個排序，故 6! = 720 種嚴格排序窮盡之。證明：任一弱序，把同分群內的亞型均勻
隨機打散後，群內每對有一半機率猜對、群間方向不變，故弱序的 C 等於其全部嚴格細化的
平均；平均不大於最大值，因此至少有一個嚴格細化達到或超過它。

**兩個適用邊界（Codex 2026-12-03 指出，本腳本已驗證）**：

  (i) 上述證明要求預測並列給半分。若改成把並列排除於分母，弱序可以超過所有嚴格序
      （只需回答部分配對）。本文一律把並列計入分母。

 (ii) 更廣義的「配體盲」可以對每個亞型對各自決定方向，而不必源於單一全域排序。
      那類規則不被 720 種涵蓋 —— 逐對多數方向可以形成循環（例：三個配體分別呈現
      A>B>C、B>C>A、C>A>B，逐對多數可答對 6/9，任何嚴格排序最多 5/9）。
      **本腳本第 (3) 項會檢查本矩陣的逐對多數方向是否可由單一嚴格排序同時滿足。**
      若可以（本資料的情形），則放寬到逐對決策也不會提高上限，結論不受影響。

框架 A（同配體跨亞型）的配對三態
  resolvable   兩格皆非設限
  directional  恰一格設限（設限者較弱，方向已知、幅度僅有下界）
  unresolvable 兩格皆設限 → 排除

三態按**設限狀態**定義，與 IC50 是否真並列無關。真並列另外排除於方向計分的分母。

用法：python3 blind_baseline_diagnostics.py
"""

import csv
import io
import itertools
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")

SUBTYPES = ["avb3", "avb5", "avb6", "avb8", "a5b1", "aIIbb3"]
PRETTY = {
    "avb3": "αvβ3", "avb5": "αvβ5", "avb6": "αvβ6",
    "avb8": "αvβ8", "a5b1": "α5β1", "aIIbb3": "αIIbβ3",
}

# Kapp 2017 SI 第 363–404 行的 assay 條件（2026-12-03 自 SI 抄錄）
ASSAY = {
    # std / std_ref 於 2026-12-04 補入。原本只記塗覆蛋白與濃度，
    # 於是 avb6/avb8 被判為「完全相同」—— 但 SI 第 334-336 行宣告的
    # 內標準參考值是 33 nM 對 100 nM，兩者並不相同。SI 同段明寫
    # "All determined IC50 were referenced to the activity of the internal
    # standard"，故參考值屬於會影響數值尺度的 assay 條件，必須納入比較。
    "avb3":   {"coat": "vitronectin", "coat_ug_ml": 1.0,
               "std": "cilengitide", "std_ref_nM": 0.54},
    "avb5":   {"coat": "vitronectin", "coat_ug_ml": 5.0,
               "std": "cilengitide", "std_ref_nM": 8.0},
    "avb6":   {"coat": "LAP",         "coat_ug_ml": 0.4,
               "std": "RTDLDSLRT",   "std_ref_nM": 33.0},
    "avb8":   {"coat": "LAP",         "coat_ug_ml": 0.4,
               "std": "RTDLDSLRT",   "std_ref_nM": 100.0},
    "a5b1":   {"coat": "fibronectin", "coat_ug_ml": None,
               "std": "cilengitide", "std_ref_nM": 15.4},
    "aIIbb3": {"coat": "fibrinogen",  "coat_ug_ml": None,
               "std": "tirofiban",   "std_ref_nM": 1.2},
}


def assay_delta(a, b):
    ca, cb = ASSAY[a], ASSAY[b]
    if ca["coat"] != cb["coat"]:
        return "coating protein differs"
    ua, ub = ca["coat_ug_ml"], cb["coat_ug_ml"]
    if ua is None or ub is None:
        return "same coating protein; concentration not recorded"
    if ua != ub:
        return "same coating protein; concentration differs %.3gx" % (max(ua, ub) / min(ua, ub))
    # 塗覆蛋白與濃度皆同 —— 還要比第三、第四項（內標準化合物與其參考值）
    if ca["std"] != cb["std"]:
        return "same coating protein and concentration; different internal standard"
    ra, rb = ca["std_ref_nM"], cb["std_ref_nM"]
    if ra != rb:
        return "same protein, concentration and standard; standard reference value differs %.3gx" % (max(ra, rb) / min(ra, rb))
    return "identical"


def load():
    data = defaultdict(dict)
    with io.open(SRC, encoding="utf-8") as fh:
        rows = [r for r in fh if not r.startswith("#")]
    for rec in csv.DictReader(rows):
        st = rec["integrin"].strip()
        if st not in ASSAY:
            raise SystemExit("未知亞型: %r" % st)
        data[rec["ligand"].strip()][st] = (float(rec["ic50_nM"]), int(rec["censored"]))
    return dict(data)


def build_pairs(data):
    """
    回傳 (resolvable, directional, counts)。
    counts 按設限狀態定義三態，與真並列無關 —— 真並列另計。
    resolvable / directional 清單只含可定方向者（真並列已排除）。
    """
    resolvable, directional = [], []
    n_res_cells, n_dir_cells, n_unres = 0, 0, 0
    n_true_tie = 0
    max_uncensored = 0.0

    for lig, row in data.items():
        for a, b in itertools.combinations(SUBTYPES, 2):
            if a not in row or b not in row:
                continue
            (va, ca), (vb, cb) = row[a], row[b]
            if not ca:
                max_uncensored = max(max_uncensored, va)
            if not cb:
                max_uncensored = max(max_uncensored, vb)

            if ca and cb:
                n_unres += 1
            elif ca or cb:
                n_dir_cells += 1
                directional.append((lig, a, b, b if ca else a))
            else:
                n_res_cells += 1
                if va == vb:
                    n_true_tie += 1          # 計入三態，但排除於方向計分
                else:
                    resolvable.append((lig, a, b, a if va < vb else b))

    counts = {
        "resolvable": n_res_cells, "directional": n_dir_cells,
        "unresolvable": n_unres, "true_tie": n_true_tie,
        "max_uncensored": max_uncensored,
    }
    return resolvable, directional, counts


def score(perm, pairs):
    rank = {s: i for i, s in enumerate(perm)}
    return sum(1 for _l, a, b, w in pairs if (a if rank[a] < rank[b] else b) == w)


def ceiling(pairs):
    """回傳 (最佳 C, 全部並列最佳排序, 全部 720 個 C 值)。"""
    if not pairs:
        return float("nan"), [], []
    best, winners, all_c = -1, [], []
    for perm in itertools.permutations(SUBTYPES):
        h = score(perm, pairs)
        all_c.append(h / len(pairs))
        if h > best:
            best, winners = h, [perm]
        elif h == best:
            winners.append(perm)
    return best / len(pairs), winners, all_c


def loo(pairs, all_ligands):
    """
    留一配體。回傳 (C, 留出配對總數, 折統計)。
    遍歷全部配體（含在該集合中沒有任何可計分配對者），誠實記錄空折數。
    並列最佳排序取平均，避免用留出結果挑選造成的樂觀偏誤。
    """
    by_lig = defaultdict(list)
    for p in pairs:
        by_lig[p[0]].append(p)

    total, hit_sum = 0, 0.0
    n_empty, tie_counts = 0, []
    for held in sorted(all_ligands):
        test = by_lig.get(held, [])
        if not test:
            n_empty += 1
            continue
        train = [p for p in pairs if p[0] != held]
        if not train:
            n_empty += 1
            continue
        _c, best_perms, _ = ceiling(train)
        tie_counts.append(len(best_perms))
        hit_sum += sum(score(pm, test) for pm in best_perms) / float(len(best_perms))
        total += len(test)
    stats = {
        "n_folds_scored": len(tie_counts), "n_folds_empty": n_empty,
        "tie_hist": {k: tie_counts.count(k) for k in sorted(set(tie_counts))},
    }
    return (hit_sum / total if total else float("nan")), total, stats


def pair_stats(pairs):
    """{(a,b): (n, p_first_stronger)}"""
    buckets = defaultdict(list)
    for _l, a, b, w in pairs:
        buckets[(a, b)].append(w)
    out = {}
    for (a, b), ws in buckets.items():
        n = len(ws)
        out[(a, b)] = (n, sum(1 for w in ws if w == a) / float(n))
    return out


def majority_consistent(pairs):
    """
    檢查「逐對多數方向」是否可由單一嚴格排序同時滿足。
    若可以，放寬到逐對決策的方法類也不會超過 720 種的上限。
    """
    ps = pair_stats(pairs)
    need = {}
    for (a, b), (_n, p) in ps.items():
        if p > 0.5:
            need[(a, b)] = a
        elif p < 0.5:
            need[(a, b)] = b
        # p == 0.5 無多數方向，任何排序都不違反
    for perm in itertools.permutations(SUBTYPES):
        rank = {s: i for i, s in enumerate(perm)}
        if all((a if rank[a] < rank[b] else b) == w for (a, b), w in need.items()):
            return True, perm, len(need)
    return False, None, len(need)


def build_table(res, dr):
    ps_r = pair_stats(res)
    ps_rd = pair_stats(res + dr)
    n_dir = defaultdict(int)
    for _l, a, b, _w in dr:
        n_dir[(a, b)] += 1

    rows = []
    for a, b in itertools.combinations(SUBTYPES, 2):
        nr, pr = ps_r.get((a, b), (0, float("nan")))
        nrd, prd = ps_rd.get((a, b), (0, float("nan")))
        if nr:
            c_r = max(pr, 1.0 - pr)
            if pr > 0.5:
                direction = PRETTY[a]
            elif pr < 0.5:
                direction = PRETTY[b]
            else:
                direction = "no majority direction"      # ← v2 修正
        else:
            c_r, direction = float("nan"), "—"
        rows.append({
            "pair": "%s / %s" % (PRETTY[a], PRETTY[b]),
            "n_resolvable": nr,
            "n_directional": n_dir[(a, b)],
            "p_R": pr, "blind_c_R": c_r,
            "mixing_index_R": (1.0 - c_r) if nr else float("nan"),
            "n_R_plus_D": nrd,
            "blind_c_R_plus_D": (max(prd, 1.0 - prd) if nrd else float("nan")),
            "majority_direction_R": direction,
            "assay_delta": assay_delta(a, b),
        })
    rows.sort(key=lambda r: (r["n_resolvable"] == 0,
                             r["blind_c_R"] if r["n_resolvable"] else 9))
    return rows


def main():
    data = load()
    ligands = sorted(data)
    n_cells = sum(len(v) for v in data.values())
    n_cens = sum(1 for v in data.values() for _s, (_x, c) in v.items() if c)

    res, dr, cnt = build_pairs(data)
    both = res + dr
    total_pairs = cnt["resolvable"] + cnt["directional"] + cnt["unresolvable"]

    print("=" * 76)
    print("資料")
    print("=" * 76)
    print("配體數 %d   格數 %d   右設限 %d (%.2f%%)"
          % (len(data), n_cells, n_cens, 100.0 * n_cens / n_cells))
    print("配對三態（按設限狀態定義）  resolvable %d / directional %d / unresolvable %d"
          % (cnt["resolvable"], cnt["directional"], cnt["unresolvable"]))
    print("  合計 %d   應等於 %d × C(6,2) = %d   %s"
          % (total_pairs, len(data), len(data) * 15,
             "✓" if total_pairs == len(data) * 15 else "✗ 不符"))
    print("真並列（兩格皆非設限且 IC50 完全相同）: %d 組 —— 排除於方向計分的分母"
          % cnt["true_tie"])
    print("非設限值的最大者: %.6g nM   (設限門檻 10000 nM，故 directional 方向判定成立: %s)"
          % (cnt["max_uncensored"], "✓" if cnt["max_uncensored"] < 10000 else "✗"))
    print("可計分配對  R = %d   R+D = %d" % (len(res), len(both)))

    print()
    print("=" * 76)
    print("Result 1a  配體盲天花板（in-sample，窮舉 6! = 720）")
    print("=" * 76)
    cache = {}
    for label, pairs in (("R (resolvable)", res), ("R+D", both)):
        c, perms, allc = ceiling(pairs)
        cache[label] = (c, perms, allc)
        med = statistics.median(allc)          # ← v2 修正：偶數筆取中間兩值平均
        print("%-16s n=%4d   上限 C = %.6f   中位 %.6f   最差 %.6f   並列最佳 %d 種"
              % (label, len(pairs), c, med, min(allc), len(perms)))
        for k, pm in enumerate(perms, 1):
            print("%-16s   最佳排序 %d: %s" % ("", k, " > ".join(PRETTY[s] for s in pm)))

    print()
    print("反序對稱性檢查（決定中位數為何恆為 0.500）")
    for label, pairs in (("R (resolvable)", res), ("R+D", both)):
        _c, _p, allc = cache[label]
        perms = list(itertools.permutations(SUBTYPES))
        idx = {pm: i for i, pm in enumerate(perms)}
        bad = sum(1 for pm in perms
                  if abs(allc[idx[pm]] + allc[idx[tuple(reversed(pm))]] - 1.0) > 1e-12)
        print("  %-16s 每個排序與其反序的 C 相加為 1：違反 %d / 720   %s"
              % (label, bad, "✓" if bad == 0 else "✗"))
    print("  => 720 個值成對互補，故標準中位數恆為 0.500000。這是對稱性的必然，不需計算。")

    print()
    print("=" * 76)
    print("Result 1b  LOO（留一配體）")
    print("=" * 76)
    for label, pairs in (("R (resolvable)", res), ("R+D", both)):
        c, n, st = loo(pairs, ligands)
        print("%-16s 留出配對 n=%4d   LOO C = %.6f" % (label, n, c))
        print("%-16s   折數：計分 %d、無可計分配對 %d（共 %d 個配體）"
              % ("", st["n_folds_scored"], st["n_folds_empty"], len(ligands)))
        print("%-16s   各折訓練最佳排序並列數分布: %s" % ("", st["tie_hist"]))

    print()
    print("=" * 76)
    print("方法類範圍檢查：逐對多數方向是否可由單一嚴格排序滿足")
    print("=" * 76)
    for label, pairs in (("R (resolvable)", res), ("R+D", both)):
        okk, pm, nconstr = majority_consistent(pairs)
        print("%-16s %d 個有多數方向的對   可由單一排序同時滿足: %s"
              % (label, nconstr, "✓ 是" if okk else "✗ 否（逐對規則可勝過全域排序）"))
        if okk:
            print("%-16s   %s" % ("", " > ".join(PRETTY[s] for s in pm)))
    print("  => 為真時，放寬到「逐對各自決定方向」的配體盲類別也不會提高上限。")

    print()
    print("=" * 76)
    print("Result 2  15 個亞型對完整診斷表（論文 Table 1）")
    print("=" * 76)
    rows = build_table(res, dr)
    print("%-14s %5s %5s %8s %8s %8s %6s %9s  %-12s %s"
          % ("亞型對", "n_R", "n_D", "p_R", "盲C_R", "混合度", "n_R+D", "盲C_R+D",
             "多數方向", "assay 條件差異"))
    print("-" * 112)
    for r in rows:
        if r["n_resolvable"]:
            print("%-12s %5d %5d %8.3f %8.3f %8.3f %6d %9.3f  %-11s %s"
                  % (r["pair"], r["n_resolvable"], r["n_directional"], r["p_R"],
                     r["blind_c_R"], r["mixing_index_R"], r["n_R_plus_D"],
                     r["blind_c_R_plus_D"], r["majority_direction_R"], r["assay_delta"]))
        else:
            print("%-12s %5d %5d %8s %8s %8s %6d %9.3f  %-11s %s"
                  % (r["pair"], r["n_resolvable"], r["n_directional"], "—", "—", "—",
                     r["n_R_plus_D"], r["blind_c_R_plus_D"], "—", r["assay_delta"]))

    dst = os.path.join(HERE, "table1_pairwise_diagnostics.csv")
    with io.open(dst, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("\n主表已寫出: %s" % dst)

    print()
    print("=" * 76)
    print("報告時的強制附帶條件（寫進論文，不可省）")
    print("=" * 76)
    print("1. 上限值必須帶上計分集合：R 的 0.7888 與 R+D 的 0.8019 分母不同，")
    print("   後者有 253 組是靠一側跨過設限門檻定方向。**R+D 較高不代表預測能力較好。**")
    print("2. 逐對 C 必須附分母。αvβ3/αIIbβ3 的 R 結果是 2/2，單寫 C=1.00 會讓讀者高估證據。")
    print("3. 不可報信賴區間：配對共用配體與量測格，161 或 414 組不是獨立試驗。")
    print("4. L0（ligand-only）在框架 A 的 C-index 恆等於 0.500 —— 恆等式，不是估計值。")
    print("5. 逐對 C 是以同一批資料選多數方向再計分，屬樣本內診斷，不是留出表現。")


# ===========================================================================
# 修訂紀錄
# ---------------------------------------------------------------------------
# v2  2026-12-03 晚間。Codex (gpt-6.2-sol) 獨立複算抓到三個錯誤，全部已修：
#   (1) 中位數錯。v1 取 allc_sorted[360]（1-indexed 第 361 個）得 0.5031；
#       720 筆偶數應取第 360、361 個的平均 = 0.500000。改用 statistics.median。
#       並加入反序對稱性檢查，說明 0.500 是必然而非巧合。
#   (2) 最佳排序只印第 1 種。R 有 4 種並列，現在全部列出。
#   (3) 逐對「較強者」欄錯標 3 列。αvβ5/αvβ6/αvβ8 對 αIIbβ3 的 p 都是 1/2，
#       v1 用 p >= 0.5 把第一個亞型標成較強者。現在標「無多數方向」。
# 另外依 Codex 建議補強：
#   - 三態計數改按設限狀態定義，真並列另計（本資料 0 組，但定義要對）
#   - LOO 遍歷全部 34 個配體並誠實報告空折數（v1 只遍歷有配對的）
#   - 新增 R+D 的逐對 C
#   - 新增「逐對多數方向是否可由單一嚴格排序滿足」的方法類範圍檢查
#   - 驗證所有非設限值 < 10000，確認 directional 方向判定成立
# ===========================================================================

if __name__ == "__main__":
    main()
