#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Leave-one-cluster-out（LOCO）配體盲基線 + 分群置換檢定（2026-12-04）。

**為什麼非做不可**：§5.5 引用 Kim 2026 的「近重複化合物把 AUC 灌水」當成
對我方有利的獨立佐證。但我方自己報的 LOO = 0.7702 是留一**配體**，而
near_duplicate_check.py 已證實 34 個配體裡存在 Tanimoto ≥ 0.7 的近鄰
（最大 0.882，≥0.70 有 17/210 對）。
**拿來指控別人的機制，不能不檢查自己的。**

────────────────────────────────────────────────────────────────────────
⚠️ 單報一個 LOCO 數字是不夠的，而且會誤導。
────────────────────────────────────────────────────────────────────────
實測：把 Tanimoto ≥ 0.7 的近重複群整群留出，C 完全沒動（Δ = 0.0000）。
但把**同樣大小分布的群隨機指派**（打散化學身分）後，Δ 同樣有相當比例
落在 0.0000。也就是說「Δ = 0」本身不是「我方沒有近重複污染」的證據 ——
它可能只是這個估計量在本資料集上的常態。

因此本腳本報的是**置換檢定**：觀測到的 Δ 對照隨機分群產生的 null 分布。
這同時回答了審稿人必問的「0.7 這個門檻是不是挑出來的」—— 每個門檻都對照
它自己的 null，不挑。

分群依據（寫死，稿件照這個敘述）：
  * 21 個有機讀結構者：Butina 聚類（Morgan r=2 / 2048 bits 的 Tanimoto 距離）
  * 13 個無機讀結構者：**各自單獨成群**

⚠️ 第二條讓觀測值傾向成為 resolvable 集上的上界：群合併得越少，留出時訓練集
保留的近鄰越多，LOCO 越接近 LOO。2026-12-09 窮舉驗證：把 13 個無結構配體中的
任一個併入任一有結構群（156 種併法），resolvable 集的 LOCO **沒有一種會上升**。
但這 156 種只涵蓋**單步**併法 —— 一個配體併入一個既有群。多個配體同時併入、
或無結構配體彼此併成新群，都不在窮舉範圍內，所以這是「所有單步併法下無一上升」，
**不是**已證成的上界。寫進稿件時必須照這個限定寫。
resolvable+directional 集則有 16 種單步併法會讓分數上升，
最大的一種是把 (Ga)NOPO-c(RGDfK) 併入 cluster 1，0.788647 → 0.794686。
因此這個單調性只能宣稱於 resolvable 集，不可寫成無條件的「只會更低」。
限定後的這一句必須原樣寫進 Limitations，不可省略。

計分有兩套獨立實作：loco()（直接遍歷，與 blind_baseline_diagnostics.loo()
同構）與 loco_fast()（720×30 查表向量化）。main() 每次都強制比對，不一致
就中止 —— 稿件裡的每個數字都有雙實作背書。

用法：~/.venvs/integrin/bin/python leave_one_cluster_out.py
（純本機 CPU，約 20 秒；不需要 GPU。）
"""

import csv
import itertools
import os
import random
import sys
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.ML.Cluster import Butina

import blind_baseline_diagnostics as B

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN_CUT = 0.3                              # 距離 0.3 = 相似度 0.7
SCAN_CUTS = (0.5, 0.4, 0.3, 0.2, 0.1)       # 相似度 0.5 / 0.6 / 0.7 / 0.8 / 0.9
N_PERM = 2000
SEED = 20261204                             # 固定，稿件寫明

# ── 向量化計分的預算表：pair 的命中只取決於 (a, b, winner)，與配體無關 ──
PERMS = list(itertools.permutations(B.SUBTYPES))
TYPES = [(a, b, w) for a, b in itertools.combinations(B.SUBTYPES, 2) for w in (a, b)]
TIDX = {t: i for i, t in enumerate(TYPES)}
TABLE = np.zeros((len(PERMS), len(TYPES)), dtype=np.int32)
for _pi, _perm in enumerate(PERMS):
    _rank = {s: i for i, s in enumerate(_perm)}
    for _ti, (_a, _b, _w) in enumerate(TYPES):
        TABLE[_pi, _ti] = 1 if (_a if _rank[_a] < _rank[_b] else _b) == _w else 0


def read_ligands():
    """回傳 (有結構者名單, 無結構者名單, 指紋)。"""
    rows = list(csv.DictReader(open(os.path.join(HERE, "ligands.csv"), encoding="utf-8")))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    names, fps, no_struct = [], [], []
    for r in rows:
        smi = (r["smiles"] or "").strip()
        m = Chem.MolFromSmiles(smi) if smi else None
        if m is None:
            no_struct.append(r["ligand"].strip())
        else:
            names.append(r["ligand"].strip())
            fps.append(gen.GetFingerprint(m))
    return names, no_struct, fps


def cluster_ligands(cut, cache={}):
    """回傳 ({ligand: cluster_id}, 診斷)。"""
    if cut in cache:
        return cache[cut]
    names, no_struct, fps = read_ligands()
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1.0 - s for s in sims)
    clusters = Butina.ClusterData(dists, len(fps), cut, isDistData=True)

    assign, cid = {}, 0
    for c in clusters:
        for i in c:
            assign[names[i]] = cid
        cid += 1
    for lig in no_struct:                   # 無結構者各自單群（上界，見檔頭）
        assign[lig] = cid
        cid += 1

    diag = {
        "n_struct": len(names), "n_no_struct": len(no_struct),
        "n_clusters_struct": len(clusters), "n_clusters_total": cid,
        "struct_names": names, "no_struct": sorted(no_struct),
        "sizes_struct": sorted((len(c) for c in clusters), reverse=True),
        "multi": sorted(([names[i] for i in c] for c in clusters if len(c) > 1),
                        key=len, reverse=True),
    }
    cache[cut] = (assign, diag)
    return assign, diag


# ────────────────────────── 計分：兩套獨立實作 ──────────────────────────

def loco(pairs, assign):
    """參考實作：直接遍歷。回傳 (C, 留出配對總數, 折統計)。

    與 B.loo() 對稱：遍歷全部群（含無任何可計分配對者），誠實記錄空折；
    並列最佳排序取平均，不用留出結果挑排序。
    """
    by_cluster = defaultdict(list)
    for p in pairs:
        by_cluster[assign[p[0]]].append(p)

    total, hit_sum = 0, 0.0
    n_empty, tie_counts, per_fold = 0, [], []
    for cid in sorted(set(assign.values())):
        test = by_cluster.get(cid, [])
        if not test:
            n_empty += 1
            continue
        train = [p for p in pairs if assign[p[0]] != cid]
        if not train:
            n_empty += 1
            continue
        _c, best_perms, _ = B.ceiling(train)
        tie_counts.append(len(best_perms))
        hits = sum(B.score(pm, test) for pm in best_perms) / float(len(best_perms))
        hit_sum += hits
        total += len(test)
        per_fold.append((cid, len(test), hits / len(test), len(best_perms)))
    stats = {
        "n_folds_scored": len(tie_counts), "n_folds_empty": n_empty,
        "tie_hist": {k: tie_counts.count(k) for k in sorted(set(tie_counts))},
        "per_fold": per_fold,
    }
    return (hit_sum / total if total else float("nan")), total, stats


def _counts(pairs):
    c = np.zeros(len(TYPES), dtype=np.int64)
    for _l, a, b, w in pairs:
        c[TIDX[(a, b, w)]] += 1
    return c


def loco_fast(pairs, assign, _total=None, _fold=None):
    """向量化實作，語意與 loco() 相同。置換檢定用，約 1.8 ms/次。"""
    total_c = _counts(pairs) if _total is None else _total
    if _fold is None:
        by = defaultdict(list)
        for p in pairs:
            by[assign[p[0]]].append(p)
        _fold = {k: _counts(v) for k, v in by.items()}
    hit_sum, total = 0.0, 0
    for cid in sorted(_fold):
        fc = _fold[cid]
        tc = total_c - fc
        if tc.sum() == 0:
            continue
        th = TABLE @ tc
        sel = TABLE[th == th.max()]                 # 並列最佳排序
        hit_sum += float((sel @ fc).mean())         # 取平均，不挑排序
        total += int(fc.sum())
    return (hit_sum / total if total else float("nan")), total


def _fold_counts(pairs, assign):
    by = defaultdict(list)
    for p in pairs:
        by[assign[p[0]]].append(p)
    return {k: _counts(v) for k, v in by.items()}


# ────────────────────────────── 置換檢定 ──────────────────────────────

def _reject_floor(sorted_nulls, n_perm):
    """Least extreme realised null value with (1 + #{d <= v}) / (1 + n_perm) <= 0.05."""
    best = None
    for v in sorted(set(sorted_nulls), reverse=True):
        n_le = sum(1 for d in sorted_nulls if d <= v + 1e-12)
        if (1 + n_le) / float(1 + n_perm) <= 0.05:
            best = v
            break
    return best


def permutation_test(pairs, diag, c_obs, c_loo, n_perm=N_PERM, seed=SEED,
                     scramble_all=False):
    """隨機分群的 null 分布。

    虛無假設：群的**化學身分**與 C 的變化無關 —— 只有群的大小結構有關。
    因此 null 保持該門檻的群大小分布，只重新指派成員。

    scramble_all=False（主報，嚴）：只打散 21 個有結構者，13 個無結構者
      恆為單群 —— 與觀測值的建構方式完全對等。
    scramble_all=True（敏感度，寬）：34 個全部打散。

    單尾：我們擔心的是「結構分群會讓 C 掉得比隨機更多」（近重複在洩漏），
    所以 p = (1 + #{Δ_null ≤ Δ_obs}) / (1 + n_perm)。
    """
    pool = (diag["struct_names"] if not scramble_all
            else diag["struct_names"] + diag["no_struct"])
    fixed = [] if scramble_all else diag["no_struct"]
    sizes = diag["sizes_struct"]
    if sum(sizes) != len(pool):                     # 寬版要補齊單群
        sizes = sizes + [1] * (len(pool) - sum(sizes))

    total_c = _counts(pairs)
    rng = random.Random(seed)
    d_obs = c_obs - c_loo
    nulls = []
    for _ in range(n_perm):
        shuffled = pool[:]
        rng.shuffle(shuffled)
        assign, i, cid = {}, 0, 0
        for s in sizes:
            for lig in shuffled[i:i + s]:
                assign[lig] = cid
            i += s
            cid += 1
        for lig in fixed:
            assign[lig] = cid
            cid += 1
        c, _n = loco_fast(pairs, assign, _total=total_c,
                          _fold=_fold_counts(pairs, assign))
        nulls.append(c - c_loo)
    nulls.sort()
    n_le = sum(1 for d in nulls if d <= d_obs + 1e-12)
    return {
        "nulls": nulls,              # 2026-12-08: 逐筆保留，供 SI 直方圖與作圖使用
        "d_obs": d_obs, "p_one_sided": (1 + n_le) / float(1 + n_perm),
        "null_min": nulls[0], "null_max": nulls[-1],
        "null_med": nulls[len(nulls) // 2],
        "null_q05": nulls[int(0.05 * len(nulls))],
        # The 5th percentile is NOT the smallest effect this test could reject: so many
        # draws tie at it that an observed shift landing there can still give p > 0.05.
        # The rejectable floor is the least extreme realised null value whose one-sided
        # p is at most 0.05, or None when no value reaches it.
        "null_reject_floor": _reject_floor(nulls, n_perm),
        "null_frac_zero": sum(1 for d in nulls if abs(d) < 1e-12) / float(len(nulls)),
        "pct_of_obs": 100.0 * n_le / len(nulls),
    }


# ──────────────────────────────── 主程序 ────────────────────────────────

def main():
    data = B.load()
    resolvable, directional, _counts_d = B.build_pairs(data)
    ligands = sorted(data)
    both = resolvable + directional
    SETS = (("嚴格可定向", resolvable), ("含設限可定向", both))
    SET_EN = {"嚴格可定向": "resolvable only",
              "含設限可定向": "resolvable + directional"}
    si_rows = []   # 2026-12-08: an English, structured copy of the scan for the SI
    null_draws = []  # 2026-12-08: (set, threshold, n_clusters, d_obs, permutation_test result)

    print("=" * 78)
    print("Leave-one-cluster-out 配體盲基線 + 分群置換檢定（2026-12-04）")
    print("=" * 78)
    print("配體 %d；可定向配對：嚴格 %d、含設限 %d；置換 %d 次，seed=%d"
          % (len(ligands), len(resolvable), len(both), N_PERM, SEED))

    # ---- 0. 兩套實作一致性（每次都跑，不一致就中止）----
    print("\n【實作一致性】loco() vs loco_fast()，必須逐位相同")
    bad = []
    for label, P in SETS:
        for cut in SCAN_CUTS:
            a, _d = cluster_ligands(cut)
            c1, n1, _s = loco(P, a)
            c2, n2 = loco_fast(P, a)
            if abs(c1 - c2) > 1e-12 or n1 != n2:
                bad.append((label, cut, c1, c2))
        a1 = {l: i for i, l in enumerate(ligands)}      # LOO = 每配體一群
        c1, n1, _s = B.loo(P, ligands)
        c2, n2 = loco_fast(P, a1)
        if abs(c1 - c2) > 1e-12 or n1 != n2:
            bad.append((label, "LOO", c1, c2))
    if bad:
        for b in bad:
            print("  *** 不一致：%s" % (b,))
        raise SystemExit("兩套實作給出不同結果 —— 在修好之前，任何數字都不可引用。")
    print("  %d 項全部一致（含『把 LOO 當成每配體一群』的交叉驗證）"
          % (len(SETS) * (len(SCAN_CUTS) + 1)))

    _assign, diag = cluster_ligands(MAIN_CUT)
    print("\n【分群】Butina，Tanimoto ≥ %.1f 同群" % (1 - MAIN_CUT))
    print("  有機讀結構 %d → %d 群；無機讀結構 %d → 各自單群；合計 %d 群"
          " （對照：留一配體 = %d 折）"
          % (diag["n_struct"], diag["n_clusters_struct"], diag["n_no_struct"],
             diag["n_clusters_total"], len(ligands)))
    print("  多成員群（留一配體時這些互為洩漏來源）：")
    for g in diag["multi"]:
        print("    %d 個: %s" % (len(g), ", ".join(g)))

    # ---- 1. 主結果 + 門檻掃描 + 每個門檻各自的置換檢定 ----
    for label, P in SETS:
        c_ceil, perms, _ = B.ceiling(P)
        c_loo, n_loo, s_loo = B.loo(P, ligands)
        print("\n" + "─" * 78)
        print("【%s配對】n = %d" % (label, len(P)))
        print("  天花板（全資料最佳固定排序）C = %.4f，並列最佳 %d 種"
              % (c_ceil, len(perms)))
        print("  留一配體 LOO  C = %.4f  留出 n = %d  計分折 %d / 空折 %d"
              % (c_loo, n_loo, s_loo["n_folds_scored"], s_loo["n_folds_empty"]))
        print("\n  %-9s %-6s %-9s %-10s %-8s %-9s %-9s %s"
              % ("Tanimoto", "群數", "LOCO C", "Δ vs LOO", "p(單尾)",
                 "null中位", "null 5%", "null Δ=0 佔比"))
        clumped = []
        for cut in SCAN_CUTS:
            a, d = cluster_ligands(cut)
            c, n, s = loco(P, a)
            pt = permutation_test(P, d, c, c_loo)
            if pt["null_frac_zero"] > 0.5:
                clumped.append((1 - cut, pt))
            print("  ≥ %-7.1f %-6d %-9.4f %-+10.4f %-8.4f %-+9.4f %-+9.4f %.2f%%"
                  % (1 - cut, d["n_clusters_total"], c, c - c_loo,
                     pt["p_one_sided"], pt["null_med"], pt["null_q05"],
                     100 * pt["null_frac_zero"]))
            si_rows.append([
                SET_EN[label], "%.1f" % (1 - cut), d["n_clusters_total"],
                "%.4f" % c, "%+.4f" % (c - c_loo), "%.4f" % pt["p_one_sided"],
                "%+.4f" % pt["null_med"], "%+.4f" % pt["null_q05"],
                ("%+.4f" % pt["null_reject_floor"]) if pt["null_reject_floor"] is not None else "",
                "%.2f" % (100 * pt["null_frac_zero"]),
                "yes" if pt["null_frac_zero"] > 0.5 else "no",
            ])
            null_draws.append((SET_EN[label], 1 - cut, d["n_clusters_total"],
                               c - c_loo, pt))
        if clumped:
            print("\n  ⚠️ 門檻 %s 的 null 有過半落在 Δ=0（離散結塊），**p 值不可直接解讀**："
                  % "/".join("≥%.1f" % t for t, _ in clumped))
            print("     單尾 p 接近 1 只表示「null 大多也是 0」，不是「顯著地沒有效應」；")
            print("     接受虛無假設是謬誤。改報最小可拒絕位移（非第 5 百分位）：")
            for t, pt in clumped:
                fl = pt["null_reject_floor"]
                if fl is None:
                    print("       ≥%.1f：null 沒有任何值能達到 p ≤ 0.05 → **檢定力耗盡**，"
                          "此門檻拒絕不了任何觀測值，不可引用" % t)
                else:
                    print("       ≥%.1f：null 5%% 分位 = %+.4f（p 在此不一定 ≤ 0.05），"
                          "最小可拒絕位移 = %+.4f"
                          % (t, pt["null_q05"], fl))
            print("     稿件措辭用 no **detectable** effect，不可寫成 no effect。")
        # 主門檻的寬版 null 當敏感度
        a, d = cluster_ligands(MAIN_CUT)
        c, _n, _s = loco(P, a)
        wide = permutation_test(P, d, c, c_loo, scramble_all=True)
        print("  主門檻 ≥0.7 的寬版 null（34 個全打散）：p = %.4f，"
              "null 範圍 [%+.4f, %+.4f]"
              % (wide["p_one_sided"], wide["null_min"], wide["null_max"]))

    # ---- 2. 主門檻逐折 ----
    assign, _d = cluster_ligands(MAIN_CUT)
    _c, _n, s = loco(resolvable, assign)
    print("\n" + "─" * 78)
    print("【逐折】嚴格配對・Tanimoto ≥0.7（cid, 留出配對數, 折內命中率, 並列排序數）")
    for cid, n, acc, ties in s["per_fold"]:
        members = sorted(k for k, v in assign.items() if v == cid)
        tag = "%d 個: %s%s" % (len(members), ", ".join(members[:3]),
                               "…" if len(members) > 3 else "")
        print("  cid %-3d n=%-3d acc=%.3f ties=%-3d  %s" % (cid, n, acc, ties, tag))

    print("\n" + "=" * 78)
    print("⚠️ 寫進稿件時必須同時寫的兩句：")
    print("  1. 13 個無機讀結構的配體各自單群，因此 LOCO 傾向偏高（近似上界）；")
    print("     窮舉 156 種**單步**併法：resolvable 集無一種上升 —— 但單步窮舉不含")
    print("     多配體同時併入或無結構者互相併群，所以這不是已證成的上界；")
    print("     但 resolvable+directional 有 16 種上升（最大 0.788647 → 0.794686），")
    print("     所以不可寫成無條件的「真實的 LOCO 只會更低」。")
    print("  2. Δ = 0 不等於『沒有近重複污染』。要看的是 Δ 相對 null 的位置，")
    print("     而 null 本身就有相當比例落在 0。單報 Δ 會誤導。")
    print("=" * 78)

    _write_si_csv(si_rows, len(ligands), len(resolvable), len(both))
    _write_null_draws(null_draws, len(ligands))


def _write_si_csv(rows, n_lig, n_res, n_both):
    """English, structured copy of the threshold scan, for the Supporting Information.

    The console report above stays in Traditional Chinese for the author's own use;
    a reviewer cannot read it, so the same numbers are written here in English. The
    values are not recomputed - they are the ones printed above."""
    out = os.path.join(HERE, "si_cluster_permutation.csv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# Leave-one-cluster-out ligand-blind baseline, cluster permutation test"])
        w.writerow(["# ligands=%d; resolvable pairs=%d; resolvable+directional=%d; "
                    "permutations=%d; seed=%d" % (n_lig, n_res, n_both, N_PERM, SEED)])
        w.writerow(["# null_frac_zero above 50% means the null itself is clumped at delta=0,"])
        w.writerow(["# so the one-sided p is not directly interpretable. null_5th_percentile is a"])
        w.writerow(["# summary of the null's spread and is NOT a rejection threshold: enough draws"])
        w.writerow(["# tie at it that an observed shift landing there can still give p > 0.05."])
        w.writerow(["# smallest_rejectable_shift is the least extreme realised null value whose"])
        w.writerow(["# one-sided p is at most 0.05 -- empty where no value reaches it."])
        w.writerow(["scoring_set", "tanimoto_threshold", "n_clusters", "loco_c",
                    "delta_vs_leave_one_ligand", "p_one_sided", "null_median",
                    "null_5th_percentile", "smallest_rejectable_shift",
                    "null_frac_zero_pct", "null_clumped_at_zero"])
        w.writerows(rows)
    print("\n  wrote %s (%d rows)" % (os.path.basename(out), len(rows)))


def _write_null_draws(draws, n_lig):
    """Every permutation draw behind the table above, as a value-and-count histogram.

    2026-12-08. Section 4 of the manuscript argues that the one-sided p is not a stable
    summary of this effect and that the null's own spread is. That argument rests on the
    SHAPE of the null - how much of its mass sits at exactly zero, and how far the 5th
    percentile reaches - which the five summary statistics of si_cluster_permutation.csv
    convey only indirectly. This file carries the whole distribution so a reader can
    redraw it, recompute the p-value, or check the shape claim without rerunning anything.

    The null delta is discrete: the leave-one-cluster-out C-index averages hits over the
    orderings tied for optimal on each training fold, and only a modest number of distinct
    totals arise, so the draws collapse to a few dozen values. A histogram is therefore
    lossless, and it also makes the clumping visible directly.

    Draws are grouped at the same six decimal places this file prints, and the observed
    delta is rounded to match. That is deliberate on both counts. The fold totals are summed
    in whichever order the permutation produced, so two draws that are the same number
    mathematically can differ in the last bit or two of the double - around 1e-16. Grouping
    on the raw float splits such a value into two rows that print identically, which reads
    as an error in the file. Rounding only the draws and not the threshold they are compared
    against would move a draw across it and change the p-value. Rounding both, at the
    precision the file carries, means a reader recomputing the one-sided p from these two
    columns gets exactly the value in si_cluster_permutation.csv. The nearest genuinely
    distinct values in these distributions are about 1e-3 apart, three orders of magnitude
    above the rounding, so nothing real is merged.

    The function asserts losslessness against the statistics the permutation test reported,
    and refuses to write otherwise."""
    from collections import Counter
    PLACES = 6
    out = os.path.join(HERE, "si_cluster_permutation_nulls.csv")
    rows, checked = [], 0
    for set_en, thr, n_clusters, d_obs, pt in draws:
        nulls = pt["nulls"]
        d_obs = round(d_obs, PLACES)
        hist = sorted(Counter(round(v, PLACES) for v in nulls).items())
        if len(hist) > 1:
            gaps = [b - a for (a, _), (b, _) in zip(hist, hist[1:])]
            assert min(gaps) > 100 * 10 ** -PLACES, (
                "two null values are %.3g apart, close enough that rounding to %d places "
                "may have merged distinct outcomes" % (min(gaps), PLACES))

        # losslessness: rebuild every reported statistic from the histogram alone
        flat = []
        for v, k in hist:
            flat.extend([v] * k)
        assert len(flat) == len(nulls), "histogram lost draws"
        assert all(abs(a - b) < 10 ** -PLACES for a, b in zip(flat, nulls)), \
            "histogram reordered draws"
        n_le = sum(k for v, k in hist if v <= d_obs + 1e-12)
        p_re = (1 + n_le) / float(1 + len(nulls))
        assert abs(p_re - pt["p_one_sided"]) < 1e-12, "p-value not recoverable"
        fz_re = sum(k for v, k in hist if abs(v) < 1e-12) / float(len(nulls))
        assert abs(fz_re - pt["null_frac_zero"]) < 1e-12, "zero mass not recoverable"
        assert abs(flat[int(0.05 * len(flat))] - pt["null_q05"]) < 10 ** -PLACES, \
            "q05 not recoverable"
        checked += 1

        for v, k in hist:
            rows.append([set_en, "%.1f" % thr, n_clusters,
                         "%+.*f" % (PLACES, d_obs), "%+.*f" % (PLACES, v), k])

    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# Permutation null distributions behind si_cluster_permutation.csv"])
        w.writerow(["# ligands=%d; permutations=%d per row of that file; seed=%d"
                    % (n_lig, N_PERM, SEED)])
        w.writerow(["# One line per distinct null value. n_draws sums to %d within each"
                    % N_PERM])
        w.writerow(["# (scoring_set, tanimoto_threshold) group. The null is discrete, so"])
        w.writerow(["# this histogram is lossless: p_one_sided, the 5th percentile and the"])
        w.writerow(["# mass at zero are all recoverable from it, and the writer asserts so."])
        w.writerow(["# observed_delta repeats the leave-one-cluster-out delta being tested,"])
        w.writerow(["# so the one-sided p is sum(n_draws where null_delta <= observed_delta)"])
        w.writerow(["# plus one, over %d." % (N_PERM + 1)])
        w.writerow(["scoring_set", "tanimoto_threshold", "n_clusters",
                    "observed_delta", "null_delta", "n_draws"])
        w.writerows(rows)
    print("  wrote %s (%d distinct values over %d distributions, all lossless)"
          % (os.path.basename(out), len(rows), checked))


if __name__ == "__main__":
    sys.exit(main())
