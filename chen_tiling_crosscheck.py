# -*- coding: utf-8 -*-
"""對 Chen 2026 的獨立資料交叉驗證「位置無關保證距離」（2026-12-04）。

**為什麼做這個**：我方 §6 主張 50% 重疊滑窗的保證距離是 w−stride，是一個
位置無關的下界；而 Chen 2026 報的「50% 重疊只分開 0.8% 的接觸」是單鏈
經驗統計。兩者是不同性質的量。先前這只是論述，沒有定量證據。

**資料來源（全部一手讀自 GitHub，未下載任何檔案）**
  repo    github.com/ccccy666/plm-window-position
  commit  d6d06e4ba87d42b6a7aa49b2e5163a42ba7f8eb8 (2026-11-17)
  數字    experiments/phase3/b2_contacts_afdb/summary.json 的 "tiling" 區塊
  定義    src/calibrate/structure.py @ 8cd87b9cd4536c238df110abf63587e2be524eb8

  tiling_split(i, j, w, stride) := (i // stride) * stride + w - 1 < j
  stride = max(1, round(w * frac))，frac ∈ {1.0, 0.5, 0.25}
  pairs  = 1178 個 ESM-2 高信心長程接觸，**預註冊**的 separation 範圍 30–200，
           99 個蛋白（預註冊時間 2026-11-16，在下載任何結構之前）

**我方公式的推導**（與上式等價，不是重新定義）
  令 r = i mod stride，則 i 所在的最後一個視窗起點 s = i − r。
  分開 ⟺ j > s + w − 1 ⟺ (j − i) > w − 1 − r ⟺ d ≥ w − r。
  r 的最大值是 stride − 1，故 d ≤ w − stride 時**對任何 i 都不分開**。
  保證距離 g := w − stride。

**兩個檢驗**
  檢驗 A：g ≥ max_separation 的設定，分開率必須恰為 0。
  檢驗 B：若「i mod stride 均勻且與 d 獨立」成立，三組 non-overlap
          （g=0）必須反推出同一個 E[d]。若不同，則經驗分開率混入了位置
          分布 —— 這正是我方「經驗統計 ≠ 保證」的定量證據。
"""
import sys

# ── Chen 2026 summary.json 的九格,逐字抄錄,未四捨五入 ──────────────────
OBS = {
    "all": {
        (128, 1.00): 0.4100169779286927,
        (128, 0.50): 0.11714770797962648,
        (128, 0.25): 0.07045840407470289,
        (256, 1.00): 0.19100169779286927,
        (256, 0.50): 0.008488964346349746,
        (256, 0.25): 0.0,
        (384, 1.00): 0.10441426146010187,
        (384, 0.50): 0.0,
        (384, 0.25): 0.0,
    },
    "verified": {
        (128, 1.00): 0.41189931350114417,
        (128, 0.50): 0.13043478260869565,
        (128, 0.25): 0.07780320366132723,
        (256, 1.00): 0.18306636155606407,
        (256, 0.50): 0.008009153318077803,
        (256, 0.25): 0.0,
        (384, 1.00): 0.10983981693363844,
        (384, 0.50): 0.0,
        (384, 0.25): 0.0,
    },
}
SEP_MIN, SEP_MAX = 30, 200          # 預註冊,見上
NAME = {1.00: "non-overlap", 0.50: "50% overlap", 0.25: "75% overlap"}


def stride_of(w, frac):
    """完全照抄 Chen 的 scripts/phase3/b2_contacts_afdb.py:126。"""
    return max(1, int(round(w * frac)))


def guaranteed(w, frac):
    """位置無關保證距離 g = w − stride。d ≤ g ⟹ 對任何 i 都同窗。"""
    return w - stride_of(w, frac)


def brute_force_check():
    """不信推導,直接窮舉 tiling_split 驗證 g 的定義。"""
    bad = 0
    for w in (128, 256, 384):
        for frac in (1.00, 0.50, 0.25):
            s, g = stride_of(w, frac), guaranteed(w, frac)
            for i in range(0, 4 * s + 7):          # 涵蓋多個完整週期
                for d in range(1, w + s + 3):
                    j = i + d
                    sep = (i // s) * s + w - 1 < j  # Chen 的原式
                    if d <= g and sep:
                        bad += 1
                        if bad <= 3:
                            print(f"    反例 w={w} stride={s} i={i} d={d}")
                    if d > g and i % s == s - 1 and not sep:
                        bad += 1                    # 最壞位置下應必分開
    return bad


def main():
    print("=" * 78)
    print("對 Chen 2026 tiling 資料交叉驗證位置無關保證距離（2026-12-04）")
    print("=" * 78)
    print(f"接觸 separation 預註冊範圍：{SEP_MIN}–{SEP_MAX}；1178 對，99 個蛋白\n")

    print("【定義自檢】窮舉 Chen 原式，確認 g = w − stride 是正確的保證下界")
    bad = brute_force_check()
    if bad:
        sys.exit(f"  定義不符，{bad} 個反例 —— 推導有誤，停止")
    print("  9 組設定全部通過：d ≤ g 時無任何 i 會分開，且 d > g 在最壞位置必分開\n")

    for subset in ("all", "verified"):
        print(f"【檢驗 A：零預測】subset = {subset}")
        print("  w    重疊        stride   g=w-stride   g≥200?   實測分開率")
        rows = []
        for (w, frac), obs in sorted(OBS[subset].items()):
            g = guaranteed(w, frac)
            zero_pred = g >= SEP_MAX
            rows.append((w, frac, g, zero_pred, obs))
            flag = "✓ 是" if zero_pred else "   否"
            print(f"  {w:<4} {NAME[frac]:<12} {stride_of(w, frac):<8} "
                  f"{g:<12} {flag:<8} {obs * 100:7.4f}%")

        viol = [r for r in rows if r[3] and r[4] != 0.0]
        nz = [r for r in rows if not r[3] and r[4] == 0.0]
        print(f"  → 零預測 {sum(1 for r in rows if r[3])} 格，違反 {len(viol)} 格")
        print(f"  → 非零預測格中實測為 0 的（一致但非決定性）：{len(nz)} 格")
        for w, frac, g, _, _ in nz:
            print(f"      w={w} {NAME[frac]}：g={g}，只剩 ({g}, {SEP_MAX}] "
                  f"共 {SEP_MAX - g} 個殘基的窄帶可能分開")
        if viol:
            sys.exit("  ✗ 保證被違反 —— 我方公式有誤")
        print("  ✓ 零反例\n")

    print("【檢驗 B：均勻假設的自洽性】")
    print("  若 i mod stride 均勻且與 d 獨立，non-overlap（g=0, stride=w）滿足")
    print("    分開率 = E[min(d, w)] / w，而 d ≤ 200 < 256 < 384")
    print("  故 w=256 與 w=384 必須反推出同一個 E[d]。\n")
    for subset in ("all", "verified"):
        e256 = OBS[subset][(256, 1.00)] * 256
        e384 = OBS[subset][(384, 1.00)] * 384
        e128 = OBS[subset][(128, 1.00)] * 128      # 這是 E[min(d,128)]，非 E[d]
        rel = abs(e256 - e384) / ((e256 + e384) / 2) * 100
        print(f"  {subset:<9} w=256 → E[d]           = {e256:6.2f}")
        print(f"  {' ':<9} w=384 → E[d]           = {e384:6.2f}    相對差 {rel:.1f}%")
        print(f"  {' ':<9} w=128 → E[min(d,128)]  = {e128:6.2f}")
        if rel < 1.0:
            print("  → B1：兩個 E[d] 一致，無法據此主張經驗統計混入位置分布")
        else:
            print("  → B1：兩個本該相等的 E[d] 不一致 ⟹ i mod stride 並非均勻")
            print("        或與 d 相關，即經驗分開率內含位置分布。")
        # B2：不需要任何分布假設的矛盾。min(d,128) <= d 恆成立,
        #     故均勻假設下必有 E[min(d,128)] <= E[d]。
        worst = max(e256, e384)
        if e128 > worst:
            print(f"  → B2（更強，不需分布假設）：min(d,128) ≤ d 恆成立，故均勻假設下")
            print(f"        必有 E[min(d,128)] ≤ E[d]。實測 {e128:.2f} > {worst:.2f}，")
            print(f"        連這個無條件不等式都違反 ⟹ 均勻假設確定不成立。")
        else:
            print(f"  → B2：E[min(d,128)]={e128:.2f} ≤ max E[d]={worst:.2f}，不等式未被違反。")
        print()

    print("=" * 78)
    print("結論")
    print("=" * 78)
    print("""
1. 我方的保證距離 g = w − stride 在 Chen 的 1178 對獨立接觸上**零反例**。
   其中 w=384 / 75% 重疊（g=288 > 200）是唯一的嚴格零預測，實測為 0。

2. 另外兩格實測 0（w=256/75%、w=384/50%，兩者 g=192）屬一致但非決定性：
   公式只允許 (192, 200] 這 8 個殘基的窄帶分開，實測為 0 與之相容。

3. 檢驗 B 顯示，若把經驗分開率當成位置無關的量，會得到互相矛盾的結果：
   (B1) w=256 與 w=384 反推出的兩個本該相等的 E[d] 差了 10–20%；
   (B2) 更強的是，min(d,128) ≤ d 恆成立，故均勻假設下必有
        E[min(d,128)] ≤ E[d]，但實測方向相反 —— 這個矛盾**不需要
        對 d 的分布做任何假設**。
   **這是「0.8% 是經驗統計、不是保證」的定量證據**，也是我方在稿件中
   改用保證距離而非引用經驗比例的理由。

⚠️ 措辭限制（寫入稿件時必須遵守）
   - 這不是在說 Chen 的數字有誤。他的量測與預註冊都無問題，
     我方只是指出那個量的性質，以及它不能充當保證。
   - 檢驗 A 的三格零值中只有一格是嚴格零預測，不可寫成「三格全部驗證」。
   - Chen 的資料是**單鏈**，我方的 581 殘基臨界值是異二聚體串接特有的，
     **不能宣稱已在他的資料上驗證過 581**。
""")


if __name__ == "__main__":
    main()
