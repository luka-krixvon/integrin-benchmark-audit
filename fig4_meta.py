#!/usr/bin/env python3
"""為 Figure 4 panel (b) 產出 fig4_psichic_meta.json。

與 fig4_entity_meta.json 的差別：這裡用的是 **PSICHIC 釋出資料裡的序列**
（= 結構中「有座標」的殘基），而不是 RCSB 的 entity 全長。兩者結論相反，
稿件 §6.4 / §6.5 分別對應，此檔供 §6.5 的圖使用。

重用 interface_span_scan.py 的解析與映射，不另寫一份。
"""
import argparse, csv, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from interface_span_scan import parse, chain_seq, fetch_pdb, windows, wset, CUT  # noqa: E402

PDB, RID, A_CH, B_CH = "4UM9", "id_4um9", "C", "D"
LIG_CH = ["E", "F"]
A_ANCHOR_AUTH = 218          # αv Asp218，與配體 Arg 成鹽橋
B_ANCHOR_AUTH = 123          # β6 DXSXS 的 Asp（成熟編號 119）


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.environ.get("PSICHIC_DATA", ""))
    ap.add_argument("--cache", default=os.path.join(HERE, "pdb_cache"))
    a = ap.parse_args()
    if not a.data or not os.path.isdir(a.data):
        sys.exit("需要 --data 指向含 PSICHIC train/valid/test.csv 的目錄")
    csv.field_size_limit(10 ** 7)

    row = None
    for sp in ("train", "valid", "test"):
        f = os.path.join(a.data, f"{sp}.csv")
        if not os.path.exists(f):
            continue
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["ID"] == RID:
                    row, split = r, sp
                    break
        if row:
            break
    assert row, f"{RID} 不在資料集中"

    P, TC = row["Protein"], row["Target_Chain"]
    res = parse(fetch_pdb(PDB, a.cache))

    # Target_Chain 切段 → 每條鏈在串接序列的 offset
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

    info = {}
    for ch in (A_CH, B_CH):
        s_pdb, keys = chain_seq(res, ch)
        hit = None
        for o, ln in offs.get(ch, []):
            if P[o:o + ln] == s_pdb:
                hit = (o, ln, keys); break
        assert hit, f"鏈 {ch} 無法 exact 映射"
        info[ch] = {"off": hit[0], "len": hit[1], "keys": hit[2]}

    total = len(P)
    wins = windows(total)

    def concat0(ch, auth):
        """auth 編號 → 串接序列 0-based index（經 exact 映射，無歧義）。"""
        keys = info[ch]["keys"]
        idx = [i for i, k in enumerate(keys) if k[1] == auth]
        assert len(idx) == 1, f"鏈 {ch} auth {auth} 命中 {len(idx)} 次"
        return info[ch]["off"] + idx[0]

    a0, b0 = concat0(A_CH, A_ANCHOR_AUTH), concat0(B_CH, B_ANCHOR_AUTH)

    # 接觸殘基直接取自 interface_span_scan.json（同一判準、同一配體選取），
    # 不在此重新實作；下面 assert 兩者的鏈長與總長一致。
    scan = [d for d in json.load(open(os.path.join(HERE, "interface_span_scan.json")))
            if d["pdb"] == PDB and d["chains"] == [A_CH, B_CH]]
    assert len(scan) == 1, "interface_span_scan.json 中 4UM9 應恰有一組"
    scan = scan[0]
    assert scan["total"] == total, (scan["total"], total)
    # 注意：interface_span_scan.json 的 "concat" 已是 **1-based**（idx+1+offset）。
    contacts = {ch: [c["concat"] for c in scan["contacts"][ch]] for ch in (A_CH, B_CH)}
    allc = sorted(contacts[A_CH] + contacts[B_CH])
    span = {"lo": allc[0], "hi": allc[-1], "width": allc[-1] - allc[0] + 1}
    assert span == scan["span"], (span, scan["span"])

    out = {
        "source": "PSICHIC PDBBind-2020 split (resolved residues), not RCSB entity",
        "pdb": PDB, "id": RID, "split": split,
        "a_chain": A_CH, "b_chain": B_CH,
        "a_len": info[A_CH]["len"], "b_len": info[B_CH]["len"], "total": total,
        "ligand": scan["ligand"],
        "windows_0based": wins,
        "window_width": 700, "window_step": 350,
        "anchor_a": {"auth": A_ANCHOR_AUTH, "concat1": a0 + 1,
                     "windows": sorted(set(wset(a0, total)))},
        "anchor_b": {"auth": B_ANCHOR_AUTH, "concat1": b0 + 1,
                     "windows": sorted(set(wset(b0, total)))},
        "anchors_share_window": sorted(set(wset(a0, total)) & set(wset(b0, total))),
        "contacts1_a": contacts[A_CH],
        "contacts1_b": contacts[B_CH],
        "n_contacts": len(allc),
        "span1": span,
        "span_fits_any_window": [w for w, (x, y) in enumerate(wins)
                                 if x <= span["lo"] - 1 and span["hi"] - 1 < y],
    }
    # entity 全長 vs 釋出 split（座標殘基）的對照：同一結構、同一對錨點，結論相反
    ent = json.load(open(os.path.join(HERE, "fig4_entity_meta.json")))
    p_b_split = out["anchor_b"]["concat1"] - out["a_len"]       # 錨點在 β 鏈內 1-based
    p_b_entity = ent["b6_anchor_pos"]
    out["threshold_compare"] = {
        "entity": {"a_len": ent["av_entity_len"], "p_b": p_b_entity,
                   "threshold": 700 - p_b_entity,
                   "exceeds": ent["av_entity_len"] - (700 - p_b_entity)},
        "split":  {"a_len": out["a_len"], "p_b": p_b_split,
                   "threshold": 700 - p_b_split,
                   "exceeds": out["a_len"] - (700 - p_b_split)},
    }
    tc = out["threshold_compare"]
    assert tc["entity"]["exceeds"] > 0, "entity 版應超出閾值（兩錨點不同窗）"
    assert tc["split"]["exceeds"] <= 0, "split 版應未超出（兩錨點同窗）"
    assert (tc["split"]["exceeds"] == 0) == (out["anchors_share_window"] == [0]), \
        "剛好不超出，應恰好同屬窗 0"
    assert out["b_len"] + out["a_len"] == total
    assert out["span_fits_any_window"] == scan["span_fits"], "與掃描結果不一致"
    assert not out["span_fits_any_window"], "span 竟然裝得下，與先前結論不符"
    assert out["anchor_a"]["concat1"] == scan["nearest"]["a"]["concat"], "αv 錨點恰為最近接觸，應一致"
    json.dump(out, open(os.path.join(HERE, "fig4_psichic_meta.json"), "w"),
              indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items()
                      if k not in ("contacts1_a", "contacts1_b")},
                     ensure_ascii=False, indent=1))
    print(f"接觸 {out['n_contacts']} 個；跨度 {out['span1']['width']} "
          f"vs 窗長 {out['window_width']}")
    for k, v in out["threshold_compare"].items():
        print(f"  {k:7s} αv={v['a_len']}  p_β={v['p_b']}  閾值={v['threshold']}  "
              f"超出={v['exceeds']:+d}  → 兩錨點{'不' if v['exceeds'] > 0 else ''}同窗")


if __name__ == "__main__":
    main()
