#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Result 3 的全部數字，本機實測一次 —— 不用解析式推導當證據。

直接重現 PSICHIC utils/protein_init.py 的控制流與索引邏輯：
    第 177 行  if len(seq) <= 700:        → 單次全長，整個方陣可填
    第 204 行  interval = 350             → 否則 50% 重疊滑窗
    第 236 行  只填 [start:end, start:end] 的對角方塊

驗證五件事：
  (A) 50% 重疊 tiling 實際保證的最大距離（宣稱 350，不是 700）
  (B) 可見的最大 α 構築長度 = 700 − p_β，以及它與 β 鏈長度無關
  (C) 五個模板的介面可見性
  (D) ⚠️ 邊界：β 極短時「總長 ≤ 700 不分窗」會讓超長 α 仍可見 —— 找出該退化區
  (E) DeepPurpose 的 1000 殘基截斷何時先咬掉介面

用法：/opt/homebrew/bin/python3.11 window_threshold_scan.py
"""

WINDOW = 700      # PSICHIC 第 177 行的門檻，同時是視窗寬
INTERVAL = 350    # 第 204 行
MAX_SEQ_DP = 1000  # DeepPurpose MAX_SEQ_PROTEIN

# ---------------------------------------------------------------------------
# 殘基編號約定 —— 兩個慣例在這裡交會，寫錯就差一位。
#
#   * 下面的數字是 **1-based 成熟蛋白編號**（signal peptide 已切除）。
#     已用 RCSB `rcsb_polymer_entity_align` 核實：1L5G / 9CZD / 6OM2 / 4WK0
#     四個模板的 `ref_beg_seq_id` 都正好等於該鏈 signal peptide 長度 + 1，
#     因此「構築序列內的位置」恰好等於成熟蛋白編號。
#   * 本檔其餘部分一律用 **0-based 索引**（重現 PSICHIC 的 Python 切片）。
#     轉換只在 interface_indices() 裡做一次，別處不得再減一。
#
# β 鏈的 MIDAS Asp 位置**不是常數**。整合素文獻習慣以 β3 的編號稱之為
# "Asp119"，但那是命名慣例，不是每條 β 鏈的實際位置：
#
#     β3 119 | β5 122 | β6 119 | β8 112 | β1 130      （成熟編號，UniProt）
#
# 把 119 套用到所有 β 鏈會讓 αvβ8 與 α5β1 的臨界值各錯 7 與 11 個殘基。
# ---------------------------------------------------------------------------
ALPHA_POS_1B = 218        # αv，與 RGD 的 Arg 形成鹽橋的 Asp（成熟編號）
BETA_POS_1B = 119         # β3 的 MIDAS Asp，僅作為預設值

# 成熟編號，UniProt: P05106 P18084 P18564 P26012 P05556
BETA_MIDAS_1B = {"b1": 130, "b3": 119, "b5": 122, "b6": 119, "b8": 112}

# α 鏈中與 RGD 的 Arg 作用的 Asp。α5 用的是自己的編號,不是 αv 的。
ALPHA_ARG_CONTACT_1B = {"av": 218, "a5": 227}


def windows(seq_len):
    """重現 protein_init.py 的視窗切分。回傳 [(start, end), ...]。"""
    if seq_len <= WINDOW:
        return [(0, seq_len)]            # 第 177 行分支：單次全長
    out, s = [], 0
    while s < seq_len:
        out.append((s, min(s + WINDOW, seq_len)))
        if s + WINDOW >= seq_len:
            break
        s += INTERVAL
    return out


def filled(i, j, seq_len):
    """格子 (i, j) 是否被任一視窗的對角方塊覆蓋（第 236 行）。"""
    lo, hi = (i, j) if i <= j else (j, i)
    return any(st <= lo and hi < en for st, en in windows(seq_len))


def closed_form(i, j):
    """
    填值條件的封閉形式（Codex 2026-12-03 獨立複核提出，較本檔原式更對稱）：

        |i − j| + (min(i, j) mod 350) ≤ 699

    與原式 `j − i < 700 − (i mod 350)` 在 i ≤ j 時代數等價，但本式自帶
    i > j 的對稱處理，適合直接寫進稿件。

    ⚠️ 本式不含 seq_len —— 它只在格子位於矩陣內（i, j < seq_len）時適用。
    越界格子由 filled() 回傳 False，但那是「不存在」不是「未填」。
    """
    return abs(i - j) + (min(i, j) % INTERVAL) <= WINDOW - 1


def interface_indices(alpha_len, alpha_pos=ALPHA_POS_1B, beta_pos=BETA_POS_1B):
    """串接 α+β 後，RGD 介面兩端的 **0-based** 索引。

    alpha_pos / beta_pos 是 1-based 成熟編號；這裡是全檔唯一做減一的地方。
    """
    return alpha_pos - 1, alpha_len + beta_pos - 1


def visible(alpha_len, beta_len, alpha_pos=ALPHA_POS_1B, beta_pos=BETA_POS_1B):
    i, j = interface_indices(alpha_len, alpha_pos, beta_pos)
    return filled(i, j, alpha_len + beta_len)


def max_visible_alpha(beta_pos):
    """可見的最大 α 鏈構築長度 = WINDOW - beta_pos。

    推導：α 鏈的接觸殘基 0-based 索引 alpha_pos-1 < INTERVAL，故 ⌊i/350⌋ = 0，
    唯一可用的窗是第 0 個 [0, 700)。要求 j = alpha_len + beta_pos - 1 <= 699，
    即 alpha_len <= 700 - beta_pos。**與 alpha_pos 無關**（只要它小於 350），
    也與 β 鏈長度無關。
    """
    return WINDOW - beta_pos


# ---------------------------------------------------------------- (A)
def check_guarantee():
    print("=" * 72)
    print("(A) 50%% 重疊 tiling 實際保證的最大距離")
    print("=" * 72)
    # 對一條夠長的序列，逐一掃 i，找最大的 j-i 使 (i,j) 仍被覆蓋
    L = 5000
    worst, worst_i, by_mod = None, None, {}
    for i in range(0, 2000):
        gap = 0
        while filled(i, i + gap + 1, L):
            gap += 1
        by_mod.setdefault(i % INTERVAL, gap)
        if worst is None or gap < worst:
            worst, worst_i = gap, i
    mods = sorted(by_mod)
    print("  掃 i = 0..1999，實測最大安全距離 j-i：")
    for m in (0, 174, 349):
        print("    i mod %-3d = %-3d  →  %d" % (INTERVAL, m, by_mod[m]))
    print("  公式 j-i < %d - (i mod %d) 預測：" % (WINDOW, INTERVAL))
    for m in (0, 174, 349):
        print("    i mod %-3d = %-3d  →  %d" % (INTERVAL, m, WINDOW - m - 1))
    ok = all(by_mod[m] == WINDOW - m - 1 for m in mods)
    print("  公式與實測逐一吻合：%s" % ("✓ 是" if ok else "✗ 否"))
    print("  >>> 與 i 位置無關的保證值 = %d（最差發生在 i mod %d = %d）"
          % (worst, INTERVAL, worst_i % INTERVAL))
    print("  >>> 平均安全距離 = %.1f" % (sum(by_mod.values()) / len(by_mod)))
    assert worst == 350, worst

    # 封閉形式等價性：逐格比對，涵蓋分窗與不分窗兩個分支
    bad, cells = [], 0
    # 2026-12-09: 855 and 897 added. The manuscript says this scan "includes the
    # four concatenations of 6.4", and it did not: the alpha-5/beta-1 / 4WK0
    # concatenation is 897 residues and the minimal construct 855, neither of which
    # was in the list. The claim held for three of the four.
    for N in (1, 349, 350, 351, 699, 700, 701, 855, 897, 1019, 1050, 1051,
              1086, 1401, 1649):
        for i in range(N):
            for j in range(i, N):
                cells += 1
                if filled(i, j, N) != closed_form(i, j):
                    bad.append((N, i, j))
    print("  封閉形式 |i−j| + (min(i,j) mod %d) ≤ %d：逐格比對 %s 格，不一致 %d ✓"
          % (INTERVAL, WINDOW - 1, format(cells, ","), len(bad)))
    assert not bad, bad[:5]

    # 尖銳性：350 不是保守估計，距離 351 就已經可能失敗
    assert filled(349, 699, 701) and not filled(349, 700, 701)
    print("  尖銳性反例：序列長 701 的視窗 %s" % (windows(701),))
    print("    (349, 699) 距離 350 → 填；(349, 700) 距離 351 → 不填")
    print("    >>> 保證值 %d 是**緊的**，多 1 個殘基就可能落空，不是保守估計。" % worst)
    return worst


# ---------------------------------------------------------------- (B)(D)
def scan_threshold():
    print()
    print("=" * 72)
    print("(B) α 鏈構築長度的臨界值，以及它與 β 鏈長的關係")
    print("=" * 72)
    betas = [417, 421, 445, 481, 500, 692]
    print("  %-8s %-10s %-s" % ("β 鏈長", "首個不可見 α", "狀態翻轉次數（掃 α=200..1200）"))
    thresholds = set()
    for b in betas:
        flips, prev, first_fail = [], None, None
        for a in range(200, 1201):
            v = visible(a, b)
            if prev is not None and v != prev:
                flips.append(a)
            if not v and first_fail is None:
                first_fail = a
            prev = v
        thresholds.add(first_fail)
        print("  %-8d %-10s %d  %s" % (b, first_fail, len(flips), flips))
    print()
    if len(thresholds) == 1:
        print("  >>> 首個不可見的 α = %d（= 700 − p_β + 1，此處 p_β = %d），\n      對全部 β 鏈長相同 ✓" % (thresholds.pop(), BETA_POS_1B))
    else:
        print("  >>> ⚠️ 臨界值隨 β 改變：%s" % sorted(thresholds))

    # (D) 退化區：β 極短時總長 ≤ 700，不分窗
    print()
    print("=" * 72)
    print("(D) ⚠️ 邊界檢查：β 多短時『不分窗』會讓超長 α 仍然可見")
    print("=" * 72)
    # 三分類（Codex 2026-12-03 複核提出）：把「殘基不存在」與「未填」分開，
    # 否則 β < 119 的越界格會被誤計為「安全」。
    vis = unf = und = 0
    for a in range(max_visible_alpha(BETA_POS_1B) + 1, 1201):
        for b in range(0, 501):
            if a < ALPHA_POS_1B or b < BETA_POS_1B:
                und += 1          # Asp218 或 Asp119 不存在 → 題目無意義
            elif visible(a, b):
                vis += 1          # 真正的例外
            else:
                unf += 1          # 殘基存在但格子未填
    print("  三分類掃描 α = (700−p_β+1)..1200 × β = 0..500（共 %s 組）："
          % format(vis + unf + und, ","))
    print("    visible（真例外）           = %d" % vis)
    print("    valid but unfilled          = %s" % format(unf, ","))
    print("    undefined（β < %d，Asp%d 不存在）= %s"
          % (BETA_POS_1B, BETA_POS_1B, format(und, ",")))
    assert vis == 0, vis

    exceptions = []
    for b in range(1, 500):
        for a in range(max_visible_alpha(BETA_POS_1B) + 1, 701):
            if visible(a, b):
                exceptions.append((a, b, a + b))
    if exceptions:
        max_b = max(e[1] for e in exceptions)
        print("  找到 %d 組 (α 超過臨界但仍可見)，全部的 β ≤ %d" % (len(exceptions), max_b))
        print("  原因：α+β ≤ %d 時走第 177 行的單次全長分支，根本不分窗。" % WINDOW)
        print("  整合素 β 鏈最短的實測構築為 417 殘基 → %s"
              % ("落在例外區，臨界值敘述需加條件 ⚠️" if max_b >= 417
                 else "遠大於 %d，不落在例外區 ✓" % max_b))
    else:
        print("  掃 β = 1..499 × α = (700−p_β+1)..700：例外 0 組。")
        print("  原因（兩種情形都排除掉了）：")
        # 2026-12-09: was "β ≥ p_β+1", hard-coded, while the other branch prints
        # "β < p_β". That left β = p_β in neither case, one line after claiming both
        # were excluded. Case 1 does cover it: α ≥ 700−p_β+1 and β = p_β give
        # α+β ≥ 701 > 700, so the sequence is windowed.
        print("    β ≥ %d：α 超過臨界 ⟹ 總長 > %d ⟹ 必定分窗；" % (BETA_POS_1B, WINDOW))
        print("             而 i = %d < %d ⟹ 唯一可用視窗是 [0, %d) ⟹ 需 j < %d，"
              % (ALPHA_POS_1B - 1, INTERVAL, WINDOW, WINDOW))
        print("             與 j = α + %d ≥ 700 矛盾。" % (BETA_POS_1B - 1))
        print("    β < %d：β 鏈根本沒有第 %d 號殘基，Asp%d 不存在 ——"
              % (BETA_POS_1B, BETA_POS_1B, BETA_POS_1B))
        print("             這是索引越界，不是『可見』，題目本身無意義。")
    print("  >>> 稿件敘述應為：在 β 鏈含有 Asp%d（即 β ≥ %d）的所有情形下，"
          % (BETA_POS_1B, BETA_POS_1B))
    print("      α > 700 − p_β ⟹ 跨鏈介面恆為零。實測整合素 β 鏈最短為 417，遠在此條件內。")
    return max_visible_alpha(BETA_POS_1B)


# ---------------------------------------------------------------- (C)(E)
# (亞型, 模板, α 構築長, β 構築長, α 鏈 key, β 鏈 key)
# 構築長度與「構築內位置 = 成熟編號」皆已對 RCSB polymer_entity_align 核實。
TEMPLATES = [
    ("αvβ3",  "1L5G", 957, 692, "av", "b3"),
    ("αvβ6",  "9CZD", 605, 481, "av", "b6"),
    ("αvβ8",  "6OM2", 598, 421, "av", "b8"),
    ("α5β1",  "4WK0", 452, 445, "a5", "b1"),
    ("最小構築", "—",  438, 417, "av", "b3"),
]


def check_templates(_threshold_unused=None):
    print()
    print("=" * 72)
    print("(C)(E) 五個模板：介面可見性 + DeepPurpose 截斷")
    print("=" * 72)
    hdr = ("%-10s %-6s %5s %5s %4s %4s %6s %7s %6s %7s  %-10s %-s"
           % ("亞型", "模板", "α", "β", "p_α", "p_β", "串接", "介面距",
              "臨界", "距臨界", "PSICHIC", "DeepPurpose"))
    print("  " + hdr)
    print("  " + "-" * (len(hdr) + 6))
    rows = []
    for name, pdb, a, b, akey, bkey in TEMPLATES:
        pa = ALPHA_ARG_CONTACT_1B[akey]
        pb = BETA_MIDAS_1B[bkey]
        i, j = interface_indices(a, pa, pb)
        total = a + b
        vis = visible(a, b, pa, pb)
        dp_ok = j < MAX_SEQ_DP          # DeepPurpose 硬截斷到前 1000 個殘基
        thr = max_visible_alpha(pb)     # 每個亞型自己的臨界值
        delta = a - thr
        print("  %-10s %-6s %5d %5d %4d %4d %6d %7d %6d %+7d  %-10s %-s"
              % (name, pdb, a, b, pa, pb, total, j - i, thr, delta,
                 "✓ 計算" if vis else "✗ 恆為零",
                 "✓ 保留" if dp_ok else "✗ 截斷後消失"))
        rows.append(dict(name=name, pdb=pdb, a=a, b=b, pa=pa, pb=pb, total=total,
                         dist=j - i, thr=thr, delta=delta, psichic=vis, dp=dp_ok))
    print()
    ok_sep = all(r["dist"] == r["a"] - r["pa"] + r["pb"] for r in rows)
    ok_thr = all(r["psichic"] == (r["a"] <= r["thr"]) for r in rows)
    print("  健全性：介面距離 = (α − p_α) + p_β，逐列核對 %s" % ("✓" if ok_sep else "✗"))
    print("  健全性：可見 ⟺ α ≤ 700 − p_β，逐列核對 %s" % ("✓" if ok_thr else "✗"))
    print("  臨界值隨 β 鏈而異：%s"
          % "、".join("%s=%d" % (k, max_visible_alpha(v))
                      for k, v in sorted(BETA_MIDAS_1B.items())))
    assert ok_sep and ok_thr
    near = [r for r in rows if 0 < r["delta"] <= 30]
    print("  僅以 30 殘基內之差落在錯誤一側者：%s"
          % ("、".join("%s(+%d)" % (r["name"], r["delta"]) for r in near) or "無"))
    short = [r for r in rows if r["dist"] < WINDOW and not r["psichic"]]
    print("  介面距離 < 視窗寬 %d 卻仍恆為零者：%s"
          % (WINDOW,
             "、".join("%s(距%d)" % (r["name"], r["dist"]) for r in short) or "無"))
    return rows


def main():
    g = check_guarantee()
    t = scan_threshold()
    rows = check_templates(t)
    print()
    print("=" * 72)
    print("稿件可引用的三句話")
    print("=" * 72)
    print("  1. 50%% 重疊 tiling 的位置無關保證距離是 %d，不是視窗寬 %d。" % (g, WINDOW))
    thrs = sorted(max_visible_alpha(v) for v in BETA_MIDAS_1B.values())
    print("  2. 可見的最大 α 構築長度 = 700 − p_β，**隨 β 鏈而異**："
          "跨六亞型落在 %d–%d；與 β 鏈長度無關，與 p_α 亦無關。"
          % (thrs[0], thrs[-1]))
    print("  3. 六亞型中 %s 僅分別超過臨界值 %s 個殘基。"
          % ("、".join(r["name"] for r in rows if 0 < r["delta"] <= 30),
             "、".join(str(r["delta"]) for r in rows if 0 < r["delta"] <= 30)))


if __name__ == "__main__":
    main()
