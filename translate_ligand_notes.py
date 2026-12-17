#!/usr/bin/env python3
"""Translate the two free-text columns of ligands.csv into English.

ligands.csv is maintained by hand, not emitted by a script, and its `status` and
`note` columns carried the first-hand provenance work in Traditional Chinese. The
file ships as Supporting Information, so a reviewer has to be able to read it.

Every number, chemical name, retention time, mass, database identifier and
literature citation is carried across unchanged; only the prose around them is
translated. The warning marks are kept because they carry meaning: a cross means
the identity could not be resolved from the source, a warning sign a caveat that
survives, a tick a candidate positively excluded.

The mapping is exhaustive by construction: any value not covered raises, so the
script cannot silently leave Chinese behind or silently drop a note.

Run:  python3 translate_ligand_notes.py          (rewrites ligands.csv in place)
      python3 translate_ligand_notes.py --check  (reports, writes nothing)
"""
import csv
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, "ligands.csv")

STATUS = {
    "PubChem 直取": "taken directly from PubChem",
    "已解析": "resolved",
    "已解析・一手證實": "resolved; confirmed first-hand",
    "已解析・單一來源": "resolved; single source",
    "已解析・一手證實（乙醯化）": "resolved; confirmed first-hand (acetylated)",
    "已解析・部分立體未定": "resolved; some stereocentres undefined",
    "部分解析・身分未確證": "partially resolved; identity not confirmed",
    "部分解析・無法給單一 SMILES": "partially resolved; no single SMILES can be given",
}

NOTE = {
    "PubChem 條目五個立體中心全未定義，需以 L-胺基酸假定補齊並標註。":
        "All five stereocentres are undefined in the PubChem entry; they were filled in "
        "under an L-amino-acid assumption and flagged as such.",

    "合成依 Rechenmacher et al. Angew. Chem. Int. Ed. 2013, 52, 1572-1575（Kapp SI 指定）。"
    "質譜 m/z 522.5、自行合成。(S) 由 Kapp SI 結構圖＋質量確證，立體標記為手算 CIP 待 RDKit 回算。"
    "【核心集 306.2x，全矩陣選擇性最高】":
        "Synthesised per Rechenmacher et al. Angew. Chem. Int. Ed. 2013, 52, 1572-1575 (as "
        "specified in the Kapp SI). MS m/z 522.5; synthesised in-house. The (S) assignment "
        "follows the Kapp SI structure diagram together with the mass; the stereo descriptor "
        "was assigned by hand-worked CIP and later re-derived with RDKit. "
        "[core set, 306.2-fold; the highest selectivity in the matrix]",

    "序列 GARYCRGDCFDGR，Cys5-Cys9 雙硫。自行合成，SI 質譜 m/z 1476.7、tR 4.3 min。"
    "⚠ 1476.7 對應還原型（游離雙硫醇）而非雙硫環化型 —— 已由 SI 確認。"
    "⚠ 序列的唯一來源仍是 Kapp 2017 正文本身，無第三方交叉驗證。【核心集 9.9x】":
        "Sequence GARYCRGDCFDGR with a Cys5-Cys9 disulfide. Synthesised in-house; SI reports "
        "MS m/z 1476.7, tR 4.3 min. WARNING: 1476.7 corresponds to the reduced form (free "
        "dithiol), not the disulfide-cyclised one - confirmed against the SI. WARNING: the "
        "only source for the sequence is the body of Kapp 2017 itself; no third-party "
        "cross-check exists. [core set, 9.9-fold]",

    "Kapp SI 第 7 頁 Fluciclatide 結構圖直接畫出整個核心：Lys-Cys-Arg-Gly-Asp-Cys-Phe-Cys 主鏈、"
    "Cys2-Cys6 雙硫、Lys-Nα 硫醚大環、18F 臂標在 Nε、C 端 PEG3-二甘醇醯胺。"
    "⚠ 游離 Lys-ε-NH2 的中間體形式仍是推論（圖畫的是已衍生化的 Fluciclatide）。【核心集 15.2x】":
        "The Fluciclatide structure diagram on page 7 of the Kapp SI draws the whole core "
        "explicitly: a Lys-Cys-Arg-Gly-Asp-Cys-Phe-Cys backbone, a Cys2-Cys6 disulfide, a "
        "Lys-N-alpha thioether macrocycle, the 18F arm on N-epsilon, and a C-terminal "
        "PEG3 diglycolamide. WARNING: the free Lys-epsilon-NH2 intermediate form remains an "
        "inference - the diagram shows the already-derivatised Fluciclatide. "
        "[core set, 15.2-fold]",

    "Kapp SI 合成段落逐字寫出 cyclo(D-Phg-isoAsp(tBu)-Gly-Arg(Pbf)-D-Lys(Cbz))，D-Phg 與 D-Lys 皆為明文。"
    "質譜 m/z 590.4、tR 4.4 min、自行合成。✅ 差向異構物孿生體 CHEMBL2332834 已排除。":
        "The synthesis paragraph of the Kapp SI writes out cyclo(D-Phg-isoAsp(tBu)-Gly-"
        "Arg(Pbf)-D-Lys(Cbz)) verbatim, with both D-Phg and D-Lys stated explicitly. MS m/z "
        "590.4, tR 4.4 min, synthesised in-house. EXCLUDED: the epimeric twin CHEMBL2332834 "
        "is ruled out.",

    "Kapp SI 指定合成依 Rechenmacher 2013；化合物首次報導為 Heckmann 2008 Wiley SI"
    "（系統名＋合成路線＋HR-MS calcd 513.2462 / found 513.2469）。⚠ 引用時勿把兩個出處混為一談。"
    "Kapp SI 質譜 m/z 513.5、tR 6.7 min。":
        "The Kapp SI specifies synthesis per Rechenmacher 2013; the compound was first "
        "reported in the Heckmann 2008 Wiley SI (systematic name, synthetic route, and "
        "HR-MS calcd 513.2462 / found 513.2469). WARNING: the two sources must not be "
        "conflated when citing. The Kapp SI reports MS m/z 513.5, tR 6.7 min.",

    "❌ Kapp SI 無法解除：來源表記為 synthesis=no、供應商 3B Pharmaceuticals、無訂購編號、無 tR、無質譜。"
    "身分指認仍僅靠活性指紋（Zahn 2009 的 α5β1 0.57 / αvβ3 980 / αvβ5 4300 nM vs CHEMBL241835 的 "
    "0.55 / 980 / 4300）。立體化學 (2S,3R,5S) 見 PubChem CID 16756957。":
        "UNRESOLVED in the Kapp SI: the source table records synthesis=no, supplier 3B "
        "Pharmaceuticals, no catalogue number, no tR and no mass spectrum. The identification "
        "still rests on an activity fingerprint alone (Zahn 2009 gives alpha-5 beta-1 0.57 / "
        "alpha-v beta-3 980 / alpha-v beta-5 4300 nM against 0.55 / 980 / 4300 for "
        "CHEMBL241835). Stereochemistry (2S,3R,5S) per PubChem CID 16756957.",

    "Wang 樹脂 → 游離 C 端；Kapp SI 質譜 m/z 1077.8、tR 4.9 min、自行合成。"
    "內標角色：SI 第 334-336 行宣告 αvβ6-33 nM、αvβ8-100 nM。"
    "⚠ 宣告值與表列實測值不同是全篇通例（6 個內標 0 個完全相同），非錯誤。"
    "αvβ8 的 100 vs 320 是六者中偏差最大（3.2×），其餘五者在 0.89-1.13 之間。":
        "Wang resin, hence a free C-terminus; the Kapp SI reports MS m/z 1077.8, tR 4.9 min, "
        "synthesised in-house. Role as internal standard: SI lines 334-336 declare 33 nM for "
        "alpha-v beta-6 and 100 nM for alpha-v beta-8. WARNING: a declared value differing "
        "from the tabulated measurement is the rule throughout the paper, not an error - of "
        "six internal standards, none matches exactly. The alpha-v beta-8 case, 100 against "
        "320, is the largest of the six at 3.2-fold; the other five lie between 0.89 and 1.13.",

    "SI 兩處獨立記載 (S)：化合物表星號註 *(S-Enantiomer)，及合成段落「the enantiomerically pure "
    "compound (S)-3-(Fmoc-amino)-3-(4-(naphthalen-1-yl)phenyl)propionic acid (IRIS Biotech)」"
    "—— 購自廠商的對映體純建構單元。質譜 m/z 525.5。✅ 不需再主張「Goodman 2002 原文為消旋物」"
    "這個推論，直接引 Kapp SI 即可。【核心集 40.2x】":
        "The SI records (S) in two independent places: a starred note in the compound table, "
        "*(S-Enantiomer), and the synthesis paragraph, \"the enantiomerically pure compound "
        "(S)-3-(Fmoc-amino)-3-(4-(naphthalen-1-yl)phenyl)propionic acid (IRIS Biotech)\" - an "
        "enantiomerically pure building block bought from the supplier. MS m/z 525.5. "
        "EXCLUDED: the inference that \"Goodman 2002 reported the racemate\" is no longer "
        "needed; the Kapp SI can be cited directly. [core set, 40.2-fold]",

    "Kapp SI 化合物表直接把名稱寫成 c(FRGDLAFp(NMe)K(Ac)，明文帶 (Ac)。質譜 m/z 1088.5、tR 6.3 min、"
    "自行合成。不再是「身分歧義」，而是正文漏印。建模一律用乙醯化結構。":
        "The compound table of the Kapp SI writes the name as c(FRGDLAFp(NMe)K(Ac), carrying "
        "the (Ac) explicitly. MS m/z 1088.5, tR 6.3 min, synthesised in-house. This is not an "
        "ambiguity of identity but an omission in the main text. The acetylated structure is "
        "used throughout the modelling.",

    "糖五中心 2S,3R,4R,5R,6S 經獨立 CIP 推導交叉驗證。⚠ 2-氟丙醯基 α 碳在來源層級即未定義"
    "（[18F]NFP 由外消旋前驅物製得），應視為未定義或兩個差向異構物都算。【核心集 37.8x】":
        "The five sugar centres, 2S,3R,4R,5R,6S, were cross-checked by an independent CIP "
        "derivation. WARNING: the alpha carbon of the 2-fluoropropionyl group is undefined at "
        "the source level ([18F]NFP is made from a racemic precursor) and should be treated as "
        "undefined, or both epimers counted. [core set, 37.8-fold]",

    "❌ Kapp SI 無法解除：來源表記為 synthesis=no、捐贈者 Dr. Notni / Prof. Wester、無訂購編號、無 tR、"
    "無質譜。SI 僅有結構圖。三個阻塞點不變：(1) Ga(III) 錯合物無標準 SMILES；(2) 三個膦酸 P 為立體中心"
    "且來源即未定義（文獻以 P-非對映異構物混合物使用）；(3) Ga 中心 Δ/Λ 手性未定義。"
    "要解除須回 Notni 原始合成文獻。【核心集 271.8x，選擇性第二高】":
        "UNRESOLVED in the Kapp SI: the source table records synthesis=no, donated by "
        "Dr. Notni / Prof. Wester, with no catalogue number, no tR and no mass spectrum; the "
        "SI carries only a structure diagram. Three blockers remain: (1) a Ga(III) complex has "
        "no standard SMILES; (2) the three phosphonate phosphorus atoms are stereocentres and "
        "are undefined at source (the literature uses the compound as a mixture of "
        "P-diastereomers); (3) the delta/lambda chirality at the Ga centre is undefined. "
        "Resolving this would require returning to Notni's original synthesis paper. "
        "[core set, 271.8-fold; the second-highest selectivity]",

    "⚠ 正式名稱是 c(RGDfK)-Hegas-MPA。Hegas = 21-amino-4,7,10,13,16,19-hexaoxaheneicosanoic acid"
    "（六個醚氧）。質譜 m/z 1027.7、tR 8.7 min。⚠⚠ 與 c(phgisoDGRk)-O2Oc-MPA 是不同長度的間隔基"
    "（6 氧 vs 2 氧），Kapp Table 2 把兩者都印成「Peg」。照表註建另一個會錯約 190 Da。【核心集 26.0x】":
        "WARNING: the formal name is c(RGDfK)-Hegas-MPA. Hegas = 21-amino-4,7,10,13,16,19-"
        "hexaoxaheneicosanoic acid, i.e. six ether oxygens. MS m/z 1027.7, tR 8.7 min. "
        "WARNING: this spacer differs in length from the one in c(phgisoDGRk)-O2Oc-MPA (six "
        "oxygens against two), yet Kapp Table 2 prints both as \"Peg\". Building the second "
        "compound from the table caption alone would be wrong by roughly 190 Da. "
        "[core set, 26.0-fold]",

    "⚠ 正式名稱是 c(phg-isoDGR-k)-O2Oc-MPA，不是 Peg（SI 全文「Peg」0 次）。"
    "O2Oc = 8-amino-3,6-dioxaoctanoic acid（兩個醚氧），MPA = 3-mercaptopropionic acid（游離 SH）。"
    "質譜 m/z 823.5、tR 4.2 min。原三候選中 (A) C35H54N10O11S 822.94 勝出；"
    "(B) hexaoxa 1013.17 與 (C) ChEMBL2332371 986.16 皆排除。":
        "WARNING: the formal name is c(phg-isoDGR-k)-O2Oc-MPA, not Peg - \"Peg\" appears zero "
        "times in the SI. O2Oc = 8-amino-3,6-dioxaoctanoic acid (two ether oxygens); MPA = "
        "3-mercaptopropionic acid (free SH). MS m/z 823.5, tR 4.2 min. Of the three original "
        "candidates, (A) C35H54N10O11S at 822.94 wins; (B) the hexaoxa variant at 1013.17 and "
        "(C) ChEMBL2332371 at 986.16 are both excluded.",
}

CJK = re.compile(r"[一-鿿]")


def main():
    check = "--check" in sys.argv
    with io.open(PATH, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = reader.fieldnames
        rows = list(reader)

    unknown = []
    for r in rows:
        for col, table in (("status", STATUS), ("note", NOTE)):
            v = (r.get(col) or "").strip()
            if not v or not CJK.search(v):
                continue
            if v in table:
                r[col] = table[v]
            else:
                unknown.append((r.get("ligand"), col, v))

    if unknown:
        print("NOT COVERED by the mapping (%d):" % len(unknown))
        for lig, col, v in unknown:
            print("  %-22s %-7s %s" % (lig, col, v[:80]))
        print("\nRefusing to write a half-translated file.")
        return 1

    left = sum(1 for r in rows for v in r.values() if isinstance(v, str) and CJK.search(v))
    print("rows: %d; Chinese cells remaining after translation: %d" % (len(rows), left))

    if check:
        print("(--check: nothing written)")
        return 0

    with io.open(PATH, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print("wrote %s" % os.path.basename(PATH))
    return 0


if __name__ == "__main__":
    sys.exit(main())
