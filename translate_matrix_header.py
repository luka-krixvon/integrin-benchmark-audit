#!/usr/bin/env python3
"""Replace the Traditional-Chinese header block of kapp2017_IC50_matrix.csv with English.

The file ships as Supporting Information. Its 55-line header carries the transcription
methodology and the adjudication of four apparent contradictions in the source paper -
two of which were upheld and two withdrawn on review. A reviewer has to be able to read
that, so it is translated here. Every number, quotation, identifier and URL is carried
across unchanged.

The 205 data rows are not touched: the script asserts they are byte-identical before and
after, and refuses to write otherwise.

Run:  python3 translate_matrix_header.py [--check]
"""
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, "kapp2017_IC50_matrix.csv")

HEADER = """# Kapp et al. 2017, Sci Rep 7:39805, DOI 10.1038/srep39805 (CC BY 4.0, open access)
# "A Comprehensive Evaluation of the Activity and Selectivity Profile of Ligands for RGD-binding Integrins"
# Source: Table 1 (29 ligands) and Table 2 (5 functionalised compounds). Neither table
#   exists in machine-readable form in the published paper.
#
# === v2, finalised 2026-12-03 after an independent re-transcription and a two-way check ===
# Transcribed from: the Nature publisher PDF (https://www.nature.com/articles/srep39805.pdf),
#   pages 3 and 4. Both tables are vector-drawn in that PDF, not raster; they were rendered
#   at 600 dpi and cut into high-resolution tiles for reading: 10 for Table 1, and
#   Table 2 read in 3 overlapping views. (An earlier version of this header said
#   "12 tiles" and then accounted for 10 + 3; the tiling itself was not recorded at
#   the time, so the allocation of instances below -- which was -- is what we state.)
#   Verified: scaled down to the size of the PMC table JPEGs, the rendering differs from them
#   by zero pixels after binarisation, for both tables. The PMC images and the published
#   version therefore do not diverge. Europe PMC lists no erratum or correction.
# How it was checked: 45 independent language-model instances, none able to see another's
#   output (36 reading 10 tiles for Table 1, 9 reading 3 views for Table 2). Cell-by-cell
#   majority vote, then a cell-by-cell comparison against the v1 transcription. All 204
#   values agree; the instances disagreed on exactly one cell, which was adjudicated. The
#   `highlighted` column was derived independently from raw pixel greyscale and matches the
#   45 instances' reports 100%.
#
# Units: nM. IC50 values come from a competitive ELISA (from 20 uM, 1:5 dilutions down to
#   6.4 nM), each subtype using its own natural ligand as the immobilised competitor, and
#   every value referenced to that subtype's internal standard - so absolute values are NOT
#   on one common scale across subtypes.
# censored=1 marks a value printed as "> 10000" in the source: the upper measurement bound
#   set by the highest concentration reached in the well, 10 uM: the series starts at 20 uM
#   and 50 uL of it is combined with an equal volume, so 10000 nM is the ceiling the assay
#   can report, not an arbitrary cut. For those rows
#   ic50_nM is recorded as 10000 and sd_nM is left empty.
# ligand = an identifier suitable for programmatic matching; ligand_as_printed = exactly as
#   the table prints it, footnote asterisks included.
#   The original table uses italics to carry chemical meaning (c = cyclo-, phgiso, and so on),
#   which CSV cannot preserve; consult the source when using that column.
# highlighted = the subtype shaded grey in the original table (the caption calls it the
#   "specificity or subtype with the lowest IC50-value"). Note that all six cells of the
#   Echistatin row are shaded, which does not fit that description; read it as a marker for
#   the reference compound.
# table: 1=Table 1, 2=Table 2 (functionalised)
#
# !! The `ref` column gives the provenance of the COMPOUND, not of the number. The source
#   states plainly: "we consider that a direct comparison under identical conditions is very
#   important and thus only represent the data determined during this work". Every cell is
#   first-hand data the group measured on one uniform ELISA panel. Treating `ref` as the source
#   of the values would mislabel a primary table as a secondary compilation. (This has already
#   happened in the literature: PMC11313252 reports fluciclatide as "EA-Hy926 Ki = 2.3 nM",
#   taking the cell line from Indrevoll 2006 and the number from Table 2 of this paper.)
#
# ! Internal contradictions in the source paper: an initial reading on 2026-12-03 judged all
#   four cases to be "table right, text wrong". Two of those four were WITHDRAWN on review
#   the same day. The initial reading made one systematic error: having established that `ref`
#   gives compound provenance and that every cell is Kapp's own measurement, it nevertheless
#   compared table values against numbers in the cited original papers. Since the values do
#   not come from those papers, the comparison was never valid. What follows is the reviewed
#   version. The two upheld adjudications now rest ONLY on internal evidence - the table and
#   the body text of the same paper - and on no external source.
#
#   [UPHELD] alpha-v beta-6 range for the cyclic peptides: the text says "49-75 nM", while the
#       same batch of cyclic peptides reads 49 / 55 / 86 / 121 in the table.
#       Adjudication: the table is right; the upper bound of 75 in the text should be 121. The
#       basis is purely internal consistency - in the same passage the alpha-v beta-3 (1.5-6),
#       alpha-v beta-5 (250-503) and alpha-5 beta-1 (141-236) ranges all match the table, and
#       only this one does not.
#   [UPHELD] NC100717 / alpha-v beta-5: the table gives 16.7 +/- 2.1, the text says
#       "alpha-v beta-5 (41 nM) in our test system".
#       Adjudication: the table is right; 41 looks like a copy slipped across cells. Basis:
#       41 +/- 2.9 is the only value in the whole paper in the 40-42 range, and it sits at
#       F-Galacto-c(RGDfK) / alpha-5 beta-1 in Table 2. A control shows the text is usually
#       accurate - the same passage says of RGD-10 that "the alpha-v beta-5 affinity drops to
#       102 nM", and the table reads exactly 102 +/- 11.
#   [WITHDRAWN] Eptifibatide / alpha-IIb beta-3: the table gives 2.44 +/- 0.45, the text says
#       "Eptifibatide (2.8 nM)". But 2.44 + 0.45 = 2.89, so the text value falls inside the
#       table's own SD, and Tirofiban's 1.3 in the same passage matches the table exactly.
#       This is not a contradiction. The initial claim that "2.8 cannot be an experimental
#       value and can only be a misstatement of this table" over-read the evidence; withdrawn.
#   [WITHDRAWN] RTDLDSLRT / alpha-v beta-8: the internal standard is declared at 100 nM while
#       the table measures 320 +/- 25. The initial reading called this "a mis-attributed source,
#       since Kraft 1999 never measured alpha-v beta-8" - which is wrong. Kapp's Methods state
#       it explicitly, twice in the paper: "The following compounds were used as internal
#       standards: ... linear peptide RTDLDSLRT (alpha-v beta-6 - 33 nM; alpha-v beta-8 - 100
#       nM) ...", adding that "All determined IC50 were referenced to the activity of the
#       internal standard". The figure is Kapp's own laboratory's declared standard, not a
#       quotation from Kraft, so "Kraft did not measure alpha-v beta-8" does not contradict it
#       at all. A declared standard and a tabulated measurement are free to differ, and do for
#       alpha-v beta-6 as well: 33 against 29.5. Corroboration: Meena 2020 (BMCL) independently
#       lists the same peptide at alpha-v beta-6 33 nM / alpha-v beta-8 100 nM. Writing the
#       initial reading into a manuscript would have levelled an unfounded accusation at a
#       published paper.
#   Corrected conclusion: two cases are a copy slip or a typo in the body text, and two initial
#   readings were themselves wrong. The 204 tabulated values are unaffected; not one was changed.
#   - The Table 2 caption defines a ** footnote (= Peg), but no name in that table is printed
#     with **.
#   - Drug-name spelling: the table prints "Flucilatide"; the generic name is fluciclatide.
"""

CJK = re.compile(r"[一-鿿]")


def main():
    check = "--check" in sys.argv
    text = io.open(PATH, encoding="utf-8").read()
    lines = text.split("\n")

    n_head = 0
    for l in lines:
        if l.startswith("#"):
            n_head += 1
        else:
            break
    if n_head != sum(1 for l in lines if l.startswith("#")):
        print("header is not a contiguous prefix; refusing to touch the file")
        return 1

    # 2026-12-09: refuse to re-run on an already-translated file. This script carries
    # its own copy of the English header, so a second run silently reverts any later
    # edit to the file's header -- which is exactly what happened: a correction made to
    # the CSV on 2026-12-09 was undone the next time the script ran, restoring a count
    # the correction had removed. Translating is a one-way, one-time operation.
    if not CJK.search("\n".join(lines[:n_head])):
        print("header is already English; nothing to translate.")
        print("Refusing to rewrite it: this script holds its own copy of that text and")
        print("would revert any edit made to the file since the translation.")
        return 0

    body = "\n".join(lines[n_head:])
    if CJK.search(body):
        print("the data rows contain Chinese; this script only handles the header")
        return 1

    new_head = HEADER if HEADER.endswith("\n") else HEADER + "\n"
    if CJK.search(new_head):
        print("the replacement header still contains Chinese; refusing")
        return 1

    out = new_head + body
    # the data must be byte-identical
    assert "\n".join(out.split("\n")[len(new_head.rstrip("\n").split("\n")):]) == body, \
        "data rows would change"

    print("header lines: %d -> %d ; data rows unchanged: %d"
          % (n_head, len(new_head.rstrip("\n").split("\n")), len([l for l in body.split("\n") if l])))
    if check:
        print("(--check: nothing written)")
        return 0
    io.open(PATH, "w", encoding="utf-8").write(out)
    print("wrote %s" % os.path.basename(PATH))
    return 0


if __name__ == "__main__":
    sys.exit(main())
