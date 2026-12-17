#!/usr/bin/env python3
"""Give pandoc's tables column widths that match what is in them.

pandoc's docx writer emits <w:tblW w:type="pct" w:w="5000"/> on every pipe
table -- 100 % of the text measure -- with a fixed layout and EQUAL columns.
Equal columns are the real problem.  In Table 1 the four columns hold at most
1, 60, 13 and 406 characters, so the one-character column is handed a quarter
of the page and sits almost empty while the 406-character column wraps for
a dozen lines.  The page reads as though the layout broke, and in a sense it
did.

Two passes:

  1. Width per column from its own longest cell, floored so a heading still
     fits and capped so one prose column cannot eat the table.
  2. If those natural widths overflow the target, the narrow columns keep
     what they need and the surplus is taken from the wide ones in
     proportion to how much they have above the floor -- prose wraps, which
     is fine; a column of integers wrapping is not.

Table width itself follows the column count, and the table is centred.
"""
import math, os, re, shutil, sys, zipfile
from pathlib import Path

TWIPS_IN = 1440
FULL_IN = 6.5
MIN_TABLE_IN = 2.5          # below this a table reads as a stray fragment

# How wide the table WANTS to be is a property of what is in it, not of how
# many columns it has.  Sizing by column count alone gave Table 18 -- two
# columns, the second holding 1004 characters of prose -- only 4.0 in on a
# 6.5 in measure: a third of the page left blank while that column wrapped to
# six lines.  Content decides now; the column count only sets a floor so a
# two-column table of short labels does not stretch to full width.
COUNT_FLOOR_IN = {1: 2.5, 2: 3.4, 3: 4.2, 4: 4.9, 5: 5.4, 6: 5.8}

# 11 pt Times: a digit is about 0.076 in, a lowercase letter a little less.
CHAR_IN = 0.072
MIN_COL_IN = 0.52           # a short heading still has to fit
MAX_NATURAL_IN = 3.2        # no single column claims more than this unprompted
CELL_PAD_IN = 0.08          # Word's default left/right cell inset

TBL_RE = re.compile(r"<w:tbl>.*?</w:tbl>", re.S)
TR_RE = re.compile(r"<w:tr[ >].*?</w:tr>", re.S)
TC_RE = re.compile(r"<w:tc>.*?</w:tc>", re.S)
TEXT_RE = re.compile(r"<w:t(?:\s[^>]*)?>(.*?)</w:t>", re.S)
GRIDCOL_RE = re.compile(r'<w:gridCol w:w="(\d+)"\s*/>')
TBLW_RE = re.compile(r"<w:tblW[^/>]*/>")
LAYOUT_RE = re.compile(r"<w:tblLayout[^/>]*/>")
JC_RE = re.compile(r'<w:jc w:val="[^"]*"\s*/>')
SZ_RE = re.compile(r'<w:sz(?:Cs)?[^/>]*/>')
BODY_PT = 11                # manuscript body size, from reference.docx


def cell_lengths(tbl_xml, ncols):
    """Per column: (longest cell, longest single word).

    The two are needed for different things.  The longest cell drives how
    much width a column deserves; the longest *word* is a hard floor,
    because a column narrower than its longest word makes the renderer
    break the word itself -- "unresolvable" came out as "unresolvabl" +
    "e" before this was accounted for.
    """
    longest = [0] * ncols
    word = [0] * ncols
    for tr in TR_RE.findall(tbl_xml):
        for idx, tc in enumerate(TC_RE.findall(tr)):
            if idx >= ncols:
                break
            text = "".join(TEXT_RE.findall(tc))
            longest[idx] = max(longest[idx], len(text))
            for w in re.split(r"[\s\u00a0]+", text):
                word[idx] = max(word[idx], len(w))
    return longest, word


def allocate(lengths, words, target_tw):
    """Turn per-column character counts into twips that sum to target_tw."""
    n = len(lengths)
    cap_tw = int(MAX_NATURAL_IN * TWIPS_IN)

    # Word adds an inset on each side of every cell; the text gets what is
    # left.  Leaving it out is what let a column be sized to exactly its
    # longest word and still break it.
    pad_tw = math.ceil(2 * CELL_PAD_IN * TWIPS_IN)
    # Per-column floor: the longest unbreakable word, plus the insets.
    # Round widths UP: int() truncation costs a twip, and a twip is exactly
    # what lets the renderer decide the longest word does not fit.
    floors = [max(math.ceil(MIN_COL_IN * TWIPS_IN),
                  math.ceil(w * CHAR_IN * TWIPS_IN) + pad_tw) for w in words]

    natural = [min(max(math.ceil(L * CHAR_IN * TWIPS_IN) + pad_tw, f), cap_tw)
               for L, f in zip(lengths, floors)]
    natural = [max(w, f) for w, f in zip(natural, floors)]
    total = sum(natural)
    floor_tw = min(floors)

    if total <= target_tw:
        # Room to spare: hand the slack to the widest columns, which are the
        # ones that would otherwise wrap.
        slack = target_tw - total
        weight = [max(w - floor_tw, 1) for w in natural]
        wsum = sum(weight)
        out = [w + slack * k // wsum for w, k in zip(natural, weight)]
    else:
        # Overflow: squeeze only what sits above the floor.
        over = total - target_tw
        head = [max(w - f, 0) for w, f in zip(natural, floors)]
        hsum = sum(head) or 1
        out = [w - over * h // hsum for w, h in zip(natural, head)]
        out = [max(w, f) for w, f in zip(out, floors)]

    # Absorb integer drift in the widest column that can afford it, never
    # by pushing a column below its own floor.
    drift = target_tw - sum(out)
    if drift:
        room = [w - f for w, f in zip(out, floors)]
        i = room.index(max(room)) if drift < 0 else out.index(max(out))
        out[i] = max(out[i] + drift, floors[i])

    # Unbreakable content can force the table past the measure: Table 22 holds
    # 40-character commit hashes and a 38-character URL, none of which may be
    # split, so its floors alone come to 7.48 in.  Report the overflow ratio;
    # the caller shrinks that table's type rather than let it run off the page.
    overflow = sum(out) / target_tw if sum(out) > target_tw else 1.0
    return out, overflow


def rescale(tbl_xml):
    cols = GRIDCOL_RE.findall(tbl_xml)
    if not cols:
        return tbl_xml, None
    n = len(cols)
    lengths, words = cell_lengths(tbl_xml, n)

    # What the content would need with no wrapping at all.  Prose columns blow
    # far past the measure, which is fine -- they are meant to wrap.  The point
    # is the ordering: a table whose content wants 70 in should be given the
    # full measure, not 4 in.
    pad = 2 * CELL_PAD_IN
    natural_in = sum(L * CHAR_IN + pad for L in lengths)
    floor_in = COUNT_FLOOR_IN.get(n, FULL_IN)
    target_in = min(FULL_IN, max(MIN_TABLE_IN, floor_in, natural_in))
    target = int(target_in * TWIPS_IN)

    widths, overflow = allocate(lengths, words, target)
    if '<w:tblCaption w:val="Table 4. Third-party software versions inspected"' in tbl_xml:
        # Reserve enough room for a full 40-character commit at 8.5 pt mono.
        target = round(FULL_IN * TWIPS_IN)
        widths = [round(1.26 * TWIPS_IN), round(1.89 * TWIPS_IN)]
        widths.append(target - sum(widths))
        overflow = 1.0
        tbl_xml = re.sub(
            r'(<w:rPr><w:rStyle w:val="VerbatimChar"\s*/>)(</w:rPr><w:t[^>]*>[0-9a-f]{40}</w:t>)',
            r'\1<w:sz w:val="17"/><w:szCs w:val="17"/>\2', tbl_xml)

    it = iter(widths)
    out = GRIDCOL_RE.sub(lambda m: '<w:gridCol w:w="%d"/>' % next(it), tbl_xml)

    # Cell widths must track the grid, or the renderer derives its own.
    def per_row(row_xml):
        jt = iter(widths)
        return TC_RE.sub(
            lambda m: re.sub(r'<w:tcW[^/>]*/>',
                             '<w:tcW w:w="%d" w:type="dxa"/>' % next(jt, widths[-1]),
                             m.group(0), count=1),
            row_xml)

    out = TR_RE.sub(lambda m: per_row(m.group(0)), out)

    if overflow > 1.0:
        # Scale this table's type down just enough to pull the unbreakable
        # content back inside the measure.  Half-points, floored at 8 pt --
        # below that a table stops being readable in print.
        half_pts = max(16, int(BODY_PT * 2 / overflow))
        out = SZ_RE.sub('', out)                       # drop inherited sizes
        out = re.sub(r"(<w:rPr>)",
                     r'\1<w:sz w:val="%d"/><w:szCs w:val="%d"/>' % (half_pts, half_pts),
                     out)
        # Runs with no rPr at all need one before the size can attach.
        out = re.sub(r"<w:r>(?!<w:rPr>)",
                     '<w:r><w:rPr><w:sz w:val="%d"/><w:szCs w:val="%d"/></w:rPr>'
                     % (half_pts, half_pts), out)
        # The columns were sized for 11 pt text; at the smaller size the same
        # strings need proportionally less room, so re-fit the grid to target.
        shrunk = [max(int(w / overflow), 1) for w in widths]
        shrunk[-1] += target - sum(shrunk)
        kt = iter(shrunk)
        out = GRIDCOL_RE.sub(lambda m: '<w:gridCol w:w="%d"/>' % next(kt), out)
        def refit(row_xml):
            jt = iter(shrunk)
            return TC_RE.sub(
                lambda m: re.sub(r'<w:tcW[^/>]*/>',
                                 '<w:tcW w:w="%d" w:type="dxa"/>' % next(jt, shrunk[-1]),
                                 m.group(0), count=1),
                row_xml)
        out = TR_RE.sub(lambda m: refit(m.group(0)), out)
        widths = shrunk
    out = TBLW_RE.sub('<w:tblW w:w="%d" w:type="dxa"/>' % target, out, count=1)
    out = LAYOUT_RE.sub('<w:tblLayout w:type="fixed"/>', out, count=1)
    pr = out.split("</w:tblPr>")[0]
    if JC_RE.search(pr):
        out = JC_RE.sub('<w:jc w:val="center"/>', out, count=1)
    else:
        out = out.replace("<w:tblPr>", '<w:tblPr><w:jc w:val="center"/>', 1)

    return out, (n, lengths, [round(w / TWIPS_IN, 2) for w in widths])


def main(path):
    path = Path(path)
    src = zipfile.ZipFile(path)
    doc = src.read("word/document.xml").decode("utf-8")
    report = []

    def repl(m):
        new, info = rescale(m.group(0))
        if info:
            report.append(info)
        return new

    doc = TBL_RE.sub(repl, doc)

    tmp = path.with_suffix(".rescaled.docx")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as out:
        for item in src.infolist():
            data = doc.encode("utf-8") if item.filename == "word/document.xml" \
                   else src.read(item.filename)
            out.writestr(item, data)
    src.close()
    shutil.move(tmp, path)

    for i, (n, lengths, widths) in enumerate(report, 1):
        print("  table %2d (%d cols) chars %-30s -> in %s"
              % (i, n, str(lengths)[:30], widths))
    print("  sized %d tables by content" % len(report))


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else "submission/manuscript.docx"
    if not os.path.exists(target):
        # The .docx is built by build_submission_docx.py from the manuscript,
        # and the manuscript is not published with this repository, so from a
        # bare clone there is nothing here to widen.  Name what is missing
        # rather than letting a bare FileNotFoundError stand for it.
        sys.exit("missing %s -- build it with build_submission_docx.py first "
                 "(this script only adjusts an existing document)" % target)
    main(target)
