#!/usr/bin/env python3
"""Turn the derived submission copy into the submitted DOCX and PDF.

Why this exists as a script rather than a one-off pandoc call:

1. **The figures have to get in.** The manuscript carries captions and some
   Markdown previews; the figure masters are separate vector PDFs. Each figure
   and caption moves to its substantive discussion, so a reviewer meets the
   artwork where the text argues from it. Word will not place a PDF, so each one
   is rasterised first at 300 dpi, the usual floor for colour art.
2. **Two formats, one source.** The DOCX is the submission file; the PDF is
   derived from that same DOCX by LibreOffice rather than from the markdown, so
   what a reviewer sees in the PDF is what the DOCX contains. Building them
   along two separate paths is how they drift.
3. **It refuses to write a file that lost something.** pandoc is quiet about
   dropping a table or a glyph. The checks below compare counts against the
   source and stop on a mismatch, in the manner of prepare_submission.py.

Usage:  python3.11 build_submission_docx.py [--manuscript-only] [--soffice PATH]
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import NamedTuple

try:
    from prepare_submission import SRC, strip_notes
except ImportError:
    # prepare_submission.py is deliberately not published with this repository:
    # it reads the manuscript and writes the submission copy, and neither of
    # those belongs here (see .gitignore).  Say so plainly rather than letting
    # a bare ImportError stand in for the explanation.
    sys.exit("missing prepare_submission.py -- it is not published with this "
             "repository because it reads the manuscript, which is not published "
             "either; this script reproduces the document build, not the paper")

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DOCX = os.path.join(HERE, "submission", "manuscript.docx")
OUT_PDF = os.path.join(HERE, "submission", "manuscript.pdf")
OUT_SI = Path(HERE, "submission", "supporting_information")

SOFFICE = "/Applications/LibreOffice.app/Contents/MacOS/soffice"
PANDOC = "/opt/homebrew/bin/pandoc"
PDFTOPPM = "/opt/homebrew/bin/pdftoppm"
PDFTOPS = "/opt/homebrew/bin/pdftops"
PDFTOHTML = "/opt/homebrew/bin/pdftohtml"

OUT_FIGS = os.path.join(HERE, "submission", "figures")

# Colour art at the usual 300 dpi floor. The figures are vector; this is
# only the raster the Word file carries for reading. The vector originals are
# what gets uploaded as the figure files themselves.
DPI = 300
FIGURE_WIDTH_IN = 6.5

# ACS wants the TOC graphic on the last page of the manuscript under this
# label, at its actual printed size (no larger than 3.25 x 1.75 in).
TOC_LABEL = "For Table of Contents Only"
TOC_IMAGE = "toc_graphic.png"
TOC_WIDTH_EMU = round(3.25 * 914400)
# Set by --no-toc: journals other than ACS do not ask for the graphic.
NO_TOC = False
TWIPS_PER_POINT = 20
EMU_PER_POINT = 12700
PDF_TOLERANCE_PT = 0.25
CENTER_TOLERANCE_PT = 6  # Visible ink can be off-center within its line boxes.
PARAGRAPH_XML = re.compile(rb"<w:p(?:\s[^>]*)?>.*?</w:p>", re.S)

# The source artwork keeps its original filenames. Each callout must match
# exactly one line of discussion in the manuscript body.
FIGS = [
    ("Figure 1.", "fig_overview", "Figure 1 outlines both checks.", FIGURE_WIDTH_IN),
    ("Figure 2.", "fig_ic50_scoring", "Figure 2 illustrates how one IC50 comparison is scored.",
     FIGURE_WIDTH_IN),
    ("Figure 3.", "fig1_blind_ceiling_distribution", "Figure 3 shows the full distribution",
     FIGURE_WIDTH_IN),
    ("Figure 4.", "table07_loco_thresholds", "Figure 4 shows the observed shift",
     FIGURE_WIDTH_IN),
    ("Figure 5.", "fig2_subset_selection_two_axes", "Figure 5 plots this index", FIGURE_WIDTH_IN),
    ("Figure 6.", "fig_window_workflow",
     "Figure 6 shows how the contact map records pairs of in-range positions.", FIGURE_WIDTH_IN),
    ("Figure 7.", "fig_coverage_mask", "Figure 7 shows the unwritten", FIGURE_WIDTH_IN),
    ("Figure 8.", "fig_construct_cutoffs", "Figure 8 shows the α-chain lengths", FIGURE_WIDTH_IN),
    ("Figure 9.", "fig_offset_limit", "Figure 9 shows the five landmark separations",
     FIGURE_WIDTH_IN),
    ("Figure 10.", "fig4_interface_vs_sequence", "The full 4UM9 interface exceeds the window",
     FIGURE_WIDTH_IN),
]

# The manuscript now carries its own table captions ("Table: **Table 1.** ..."
# immediately above each pipe table), written there when the table set was
# reorganised.  This script used to inject them, which would now produce two
# captions per table.  What remains is a check that the captions in the source
# still line up with the tables that are actually there.
EXPECTED_TABLE_HEADERS = [
    "| Tanimoto cutoff |",
    "| \u03b2 chain |",
    "| Construct |",
    "| Package and branch |",
]


def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        sys.exit("FAILED: %s\n%s" % (" ".join(str(c) for c in cmd[:4]),
                                     (r.stderr or r.stdout or "")[:800]))
    return r


def count_tables(md):
    """Markdown pipe tables, counted by their header separator row."""
    return len(re.findall(r"^\|[\s:|-]+\|$", md, re.M))


def rewrite_document_xml(source, target, transform):
    """Change document.xml in a staged DOCX while preserving the other parts."""
    with zipfile.ZipFile(source) as original:
        with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as updated:
            for name in original.namelist():
                part = original.read(name)
                if name == "word/document.xml":
                    part = transform(part)
                updated.writestr(name, part)


def letter_reference(work, source):
    reference = Path(work, "reference-letter.docx")

    def set_page_geometry(xml):
        # Declare the existing Letter page and one-inch margins for Pandoc's
        # image sizing. The reference leaves them implicit.
        page_geometry = (
            b'<w:pgSz w:w="12240" w:h="15840"/>'
            b'<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" '
            b'w:header="720" w:footer="720" w:gutter="0"/>'
        )
        if xml.count(b"</w:sectPr>") != 1:
            sys.exit("unexpected page geometry in %s" % source.name)
        if b"<w:pgSz" in xml and b"<w:pgMar" in xml:
            return xml
        if b"<w:pgSz" in xml or b"<w:pgMar" in xml:
            sys.exit("incomplete page geometry in %s" % source.name)
        return xml.replace(b"</w:sectPr>", page_geometry + b"</w:sectPr>")

    rewrite_document_xml(source, reference, set_page_geometry)
    return reference


def submission_markdown(src):
    """Place existing figure captions and label the native pipe tables."""
    body, heading, back = src.partition("\n## Figures\n")
    if not heading:
        sys.exit("missing source figure-caption section")
    captions = []
    for label, stem, callout, width in FIGS:
        # Markdown previews use the same artwork. The DOCX uses a raster
        # made from its PDF and the separate caption, so drop any preview.
        preview = rf"^!\[[^\]\n]*\]\({re.escape(stem)}\.png\)\{{width=[0-9.]+in\}}\n\n"
        body = re.sub(preview, "", body, flags=re.M)
        caption = re.findall(r"^\*\*" + re.escape(label) + r"\*\* .+$", back, re.M)
        anchor = re.findall(r"^.*" + re.escape(callout) + r".*$", body, re.M)
        if len(caption) != 1 or len(anchor) != 1:
            sys.exit("expected one caption and one discussion anchor for %s" % label)
        captions.append(caption[0])
        figure = "![%s](%s.png){width=%gin}" % (caption[0], stem, width)
        # The callout may sit in a paragraph that spans multiple source lines.
        # Insert the graphic after the entire paragraph.
        at = body.index(anchor[0])
        end = body.find("\n\n", at)
        if end == -1:
            end = len(body)
        paragraph = body[at:end]
        body = body[:at] + paragraph + "\n\n" + figure + body[end:]

    tail = back
    for caption in captions:
        tail = tail.replace(caption, "", 1)
    toc_head = "**%s**" % TOC_LABEL
    if not tail.strip().startswith(toc_head) or TOC_IMAGE not in tail:
        sys.exit("expected the labelled TOC graphic after the figure captions")
    tail = tail.replace(toc_head, '```{=openxml}\n<w:p><w:pPr><w:keepNext/><w:keepLines/>'
                        '<w:spacing w:before="60" w:after="0"/><w:jc w:val="center"/></w:pPr>'
                        '<w:r><w:rPr><w:b/></w:rPr><w:t>%s</w:t></w:r></w:p>\n```'
                        % TOC_LABEL, 1)
    if NO_TOC:
        body = body.rstrip() + "\n"
    else:
        body = body.rstrip() + "\n\n" + tail.strip() + "\n"

    for number, header in enumerate(EXPECTED_TABLE_HEADERS, 1):
        matches = re.findall(r"^" + re.escape(header) + r".*$", body, re.M)
        if len(matches) != 1:
            sys.exit("expected one source table beginning %s" % header)
        # The caption has to be the line just above the table, or pandoc will
        # not bind the two together.
        row = body.index(matches[0])
        preceding = body[:row].rstrip().rsplit("\n", 1)[-1]
        if not preceding.startswith("Table: **Table %d.**" % number):
            sys.exit("table %d is not preceded by its caption (found: %.60s)"
                     % (number, preceding))

    # Pandoc's pipe-table reader accepts pipes inside an inline code span.
    # Escaping them there leaves literal backslashes in the generated document.
    body = body.replace(r"`S = \|i − j\| + (min(i, j) mod I)`",
                        "`S = |i − j| + (min(i, j) mod I)`")
    # [DOI] is deliberate, not a leftover: prepare_submission.py whitelists it as
    # BRACKET_PUBLISHER and prints "left for the publisher to fill at proof stage".
    # The section already meets the ACS requirement on its own -- a nonsentence
    # description of each file with its extension -- and this is the standard
    # lead-in sentence that the publisher completes. Do not strip it.
    # Numbering our own tables makes every bare "Table N" in the prose ambiguous,
    # because all four of them point at Kapp et al.'s tables, not ours. One already
    # reads "their Table 1"; the other three are qualified here.
    body = body.replace("at F-Galacto-c(RGDfK)/α5β1 (Table 2)",
                        "at F-Galacto-c(RGDfK)/α5β1 (Kapp et al.'s Table 2)")
    body = body.replace(
        "It is printed as two tables, not one: Table 1 carries the 29 unfunctionalized "
        "ligands and Table 2 the 5 functionalized ones",
        "It is printed as two tables, not one: their Table 1 carries the 29 "
        "unfunctionalized ligands and their Table 2 the 5 functionalized ones")
    return body


def tighten_toc_spacing(xml):
    """Remove the source separator, tighten TOC spacing, and center the graphic."""
    paragraphs = list(PARAGRAPH_XML.finditer(xml))
    label_text = f"<w:t>{TOC_LABEL}</w:t>".encode()
    labels = [i for i, paragraph in enumerate(paragraphs) if label_text in paragraph[0]]
    if len(labels) != 1 or labels[0] < 2 or labels[0] + 2 != len(paragraphs):
        sys.exit("expected the TOC label and graphic at the end of the DOCX")
    label_index = labels[0]
    toc_paragraphs = paragraphs[label_index - 2:label_index + 2]
    reference, separator, _label, figure = toc_paragraphs
    if (b"<w:drawing>" not in figure[0]
            or any(xml[left.end():right.start()].strip()
                   for left, right in zip(toc_paragraphs, toc_paragraphs[1:]))):
        sys.exit("expected adjacent reference, separator, TOC label and graphic paragraphs")

    # Pandoc kept the Markdown divider that preceded the figure-caption section.
    # Inspect its VML before removing it, while preserving the surrounding XML bytes.
    w = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    hr = "{urn:schemas-microsoft-com:office:office}hr"
    try:
        paragraph = ET.fromstring(
            b'<root xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
            b'xmlns:v="urn:schemas-microsoft-com:vml" '
            b'xmlns:o="urn:schemas-microsoft-com:office:office">' + separator[0] + b"</root>"
        )[0]
    except ET.ParseError as error:
        sys.exit(f"invalid XML in the paragraph before the TOC label: {error}")
    runs = [child for child in paragraph if child.tag != w + "pPr"]
    if len(runs) != 1 or runs[0].tag != w + "r":
        sys.exit("expected a pict-only horizontal rule immediately before the TOC label")
    content = [child for child in runs[0] if child.tag != w + "rPr"]
    if (len(content) != 1 or content[0].tag != w + "pict"
            or len(content[0]) != 1 or hr not in content[0][0].attrib):
        sys.exit("expected a pict-only horizontal rule immediately before the TOC label")

    reference_text = b"".join(re.findall(rb"<w:t(?:\s[^>]*)?>(.*?)</w:t>", reference[0], re.S))
    if (not re.search(rb'<w:pStyle\s+w:val="BodyText"\s*/>', reference[0])
            or not re.match(rb"\[\d+\]\s", reference_text)):
        sys.exit("expected a numbered BodyText reference before the TOC separator")
    if b"</w:pPr>" not in reference[0] or b"</w:pPr>" not in figure[0]:
        sys.exit("missing paragraph properties for TOC spacing")

    reference_xml = reference[0].replace(b"</w:pPr>", b'<w:spacing w:after="0"/></w:pPr>', 1)
    figure_xml = figure[0].replace(
        b"</w:pPr>", b'<w:keepLines/><w:spacing w:before="0" w:after="0"/>'
        b'<w:jc w:val="center"/></w:pPr>', 1
    )
    return (xml[:reference.start()] + reference_xml + xml[reference.end():separator.start()]
            + xml[separator.end():figure.start()]
            + figure_xml + xml[figure.end():])


class Box(NamedTuple):
    left: float
    top: float
    width: float
    height: float

    @property
    def right(self):
        return self.left + self.width

    @property
    def bottom(self):
        return self.top + self.height


class TocLayout(NamedTuple):
    reference_page: int
    label_page: int
    image_page: int
    last_page: int
    remaining: float
    within_margins: bool
    center_offset: float

    @property
    def on_last_page(self):
        return self.within_margins and self.label_page == self.image_page == self.last_page


def read_toc_layout(pdf, body, image_width, image_height):
    """Measure the typeset reference tail, label and inline image in PDF points."""
    # Poppler writes extracted images beside the input, which is staged in work.
    rendered = run([PDFTOHTML, "-q", "-xml", "-stdout", "-noroundcoord", "-zoom", "1", pdf])
    pages = ET.fromstring(rendered.stdout).findall("page")
    labels, images, text = [], [], []
    for number, page in enumerate(pages, 1):
        for item in page:
            if item.tag not in ("text", "image"):
                continue
            box = Box(*(float(item.get(key)) for key in ("left", "top", "width", "height")))
            if item.tag == "text":
                words = " ".join("".join(item.itertext()).split())
                if words == TOC_LABEL:
                    labels.append((number, box))
                elif words and body.top - PDF_TOLERANCE_PT <= box.top < body.bottom:
                    text.append((number, box.top, box.bottom))
            elif (abs(box.width - image_width) <= PDF_TOLERANCE_PT
                  and abs(box.height - image_height) <= PDF_TOLERANCE_PT):
                images.append((number, box))
    if len(labels) != 1 or len(images) != 1:
        return None

    label_page, label = labels[0]
    image_page, image = images[0]
    # References are the last body text before the label. Use the last line
    # even when the final reference starts on a different page.
    before_label = [(page, bottom) for page, top, bottom in text
                    if (page, top) < (label_page, label.top)]
    if not before_label:
        return None
    ref_page, ref_bottom = max(before_label)
    within_margins = (
        all(box.left >= body.left - PDF_TOLERANCE_PT
            and box.right <= body.right + PDF_TOLERANCE_PT
            and box.top >= body.top - PDF_TOLERANCE_PT
            and box.bottom <= body.bottom + PDF_TOLERANCE_PT for box in (label, image))
        and image.top >= label.bottom - PDF_TOLERANCE_PT
        and (ref_page != label_page or label.top >= ref_bottom - PDF_TOLERANCE_PT)
    )
    center_offset = (label.top + image.bottom - body.top - body.bottom) / 2
    return TocLayout(ref_page, label_page, image_page, len(pages),
                     body.bottom - ref_bottom, within_margins, center_offset)


def center_toc_on_new_page(xml, body):
    """Put the existing TOC paragraphs in one vertically centered, fixed row."""
    reference, label, figure = list(PARAGRAPH_XML.finditer(xml))[-3:]
    tail = re.match(
        rb'((?:\s*<w:bookmarkEnd\b[^>]*?/>)*\s*)(<w:sectPr(?:\s[^>]*)?>.*?</w:sectPr>)'
        rb'(\s*</w:body>\s*</w:document>\s*)$',
        xml[figure.end():], re.S,
    )
    if (tail is None or f"<w:t>{TOC_LABEL}</w:t>".encode() not in label[0]
            or b"<wp:inline" not in figure[0] or b"</w:pPr>" not in reference[0]):
        sys.exit("expected the final reference, adjacent TOC paragraphs and section properties")
    bookmarks, section, closing = tail.groups()
    if b"<w:pgSz " not in section:
        sys.exit("unexpected section properties in the TOC layout")
    next_section, replaced = re.subn(rb'<w:type\b[^>]*/>', b'<w:type w:val="nextPage"/>', section)
    if not replaced:
        next_section = section.replace(b"<w:pgSz ", b'<w:type w:val="nextPage"/><w:pgSz ', 1)
    reference_xml = reference[0].replace(b"</w:pPr>", section + b"</w:pPr>", 1)

    width = round(body.width * TWIPS_PER_POINT)
    # Leave 6 pt after the table for Word's terminal 1 pt paragraph and rounding.
    # The same inset inside the top of the cell keeps its center at body center.
    reserve = 6 * TWIPS_PER_POINT
    height = round(body.height * TWIPS_PER_POINT) - reserve
    # The manuscript's default table style can add a rule to the first row.
    no_cell_borders = "".join(f'<w:{edge} w:val="nil"/>' for edge in ("top", "left", "bottom", "right"))
    cell = (f'<w:tbl><w:tblPr><w:tblW w:w="{width}" w:type="dxa"/>'
            '<w:tblLayout w:type="fixed"/><w:tblCellMar>'
            f'<w:top w:w="{reserve}" w:type="dxa"/><w:left w:w="0" w:type="dxa"/>'
            '<w:bottom w:w="0" w:type="dxa"/><w:right w:w="0" w:type="dxa"/>'
            '</w:tblCellMar></w:tblPr>'
            f'<w:tblGrid><w:gridCol w:w="{width}"/></w:tblGrid>'
            f'<w:tr><w:trPr><w:cantSplit/><w:trHeight w:val="{height}" w:hRule="exact"/>'
            f'</w:trPr><w:tc><w:tcPr><w:tcW w:w="{width}" w:type="dxa"/>'
            f'<w:tcBorders>{no_cell_borders}</w:tcBorders>'
            '<w:vAlign w:val="center"/></w:tcPr>').encode()
    terminal = (b'<w:p><w:pPr><w:spacing w:before="0" w:after="0" w:line="20" '
                b'w:lineRule="exact"/><w:rPr><w:sz w:val="2"/></w:rPr></w:pPr></w:p>')
    return (xml[:reference.start()] + reference_xml + xml[reference.end():label.start()]
            + cell + xml[label.start():figure.end()] + b"</w:tc></w:tr></w:tbl>"
            + bookmarks + terminal + next_section + closing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manuscript-only", action="store_true",
                        help="skip regenerating the separate graphics")
    parser.add_argument("--no-toc", action="store_true",
                        help="omit the ACS table-of-contents graphic")
    parser.add_argument("--soffice", default=SOFFICE,
                        help="LibreOffice executable to use for PDF export")
    args = parser.parse_args()
    global NO_TOC
    NO_TOC = args.no_toc
    required_tools = [(PANDOC, "pandoc"), (PDFTOPPM, "pdftoppm"), (PDFTOHTML, "pdftohtml"),
                      (args.soffice, "LibreOffice")]
    if not args.manuscript_only:
        required_tools.append((PDFTOPS, "pdftops"))
    for tool, name in required_tools:
        if not os.path.exists(tool):
            sys.exit("missing %s at %s" % (name, tool))
    if not os.path.exists(SRC):
        sys.exit("missing source manuscript: %s" % os.path.basename(SRC))

    with tempfile.TemporaryDirectory(prefix="docx-") as work:
        build(work, args)


def build(work, args):
    # Build from the frozen source even when the final preparation step has
    # yet to refresh manuscript_submission.md.
    src, _notes = strip_notes(Path(SRC).read_text(encoding="utf-8"))
    docx = Path(work, "manuscript.docx")
    pdf = Path(work, "manuscript.pdf")

    for _label, stem, _callout, _width in FIGS:
        source_pdf = os.path.join(HERE, stem + ".pdf")
        if not os.path.exists(source_pdf):
            sys.exit("missing figure: %s" % source_pdf)
        run([PDFTOPPM, "-png", "-r", str(DPI), "-singlefile",
             source_pdf, os.path.join(work, stem)])

    if not NO_TOC:
        if not os.path.exists(os.path.join(HERE, TOC_IMAGE)):
            sys.exit("missing TOC graphic: %s" % TOC_IMAGE)
        shutil.copy2(os.path.join(HERE, TOC_IMAGE), work)

    md = Path(work, "submission.md")
    md.write_text(submission_markdown(src), encoding="utf-8")

    # reference.docx carries the styles: Times throughout, headings in black
    # at 13/12/11 pt rather than pandoc's default 20 pt in theme blue, which
    # reads as a Word document rather than a paper.
    ref = Path(HERE, "reference.docx")
    if not ref.is_file():
        ref = Path(HERE, "reference_base.docx")
    pandoc_docx = Path(work, "pandoc.docx")
    run([PANDOC, md, "-f", "markdown", "-t", "docx",
         "--reference-doc", letter_reference(work, ref),
         "--resource-path", work, "-o", pandoc_docx], cwd=work)
    def place_figures(xml):
        if not NO_TOC:
            xml = tighten_toc_spacing(xml)
        # Writer otherwise infers a horizontal inset on inline drawings.
        xml = xml.replace(b"<wp:inline>", b'<wp:inline distL="0" distR="0">')
        # The figure style already keeps the drawing with the next paragraph.
        # Keep all lines of that caption together on the same page.
        xml = re.sub(rb'(<w:pStyle w:val="ImageCaption"\s*/>)',
                     rb'\1<w:keepLines/>', xml)
        # The four short manuscript tables fit on one page each. Attach the
        # caption, then keep every row but the last with the following row.
        xml = re.sub(rb'(<w:pStyle w:val="TableCaption"\s*/>)',
                     rb'\1<w:keepNext/><w:keepLines/>', xml)

        def keep_table(match):
            table = match[0]
            rows = list(re.finditer(rb"<w:tr>.*?</w:tr>", table, re.S))
            if not rows:
                return table
            before_last = table[:rows[-1].start()]
            return re.sub(rb'(<w:pStyle w:val="Compact"\s*/>)',
                          rb'\1<w:keepNext/>', before_last) + table[rows[-1].start():]

        return re.sub(rb"<w:tbl>.*?</w:tbl>", keep_table, xml, flags=re.S)

    rewrite_document_xml(pandoc_docx, docx, place_figures)

    # pandoc stretches every table to the full text column, so a two-column
    # table gets 2.75 in per cell for what is often one word. Rescale by
    # column count and centre. Leaves 7-column-and-wider tables at full width.
    fixer = os.path.join(HERE, "fix_table_widths.py")
    if os.path.isfile(fixer):
        run([sys.executable, fixer, docx])

    # --- checks: pandoc drops things quietly, so compare against the source ---
    txt = run([PANDOC, docx, "-t", "plain"]).stdout

    problems = []

    want_tables = count_tables(src)

    for glyph in ("α", "β", "≥", "±", "Å"):
        if src.count(glyph) and not txt.count(glyph):
            problems.append("glyph %r survived the source but not the docx" % glyph)

    # Read the DOCX structures so a caption cannot stand in for absent artwork.
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
          "wp": "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"}
    with zipfile.ZipFile(docx) as z:
        document = ET.fromstring(z.read("word/document.xml"))
        media = [n for n in z.namelist() if n.startswith("word/media/")]
        for name in media:
            if z.getinfo(name).file_size < 10000:
                problems.append("image %s is too small to be the expected raster" % name)

    blocks = list(document.find("w:body", ns))
    tables = document.findall("w:body/w:tbl", ns)
    if len(tables) != want_tables or len(tables) != len(EXPECTED_TABLE_HEADERS):
        problems.append("tables: source has %d, expected %d titles, DOCX has %d"
                        % (want_tables, len(EXPECTED_TABLE_HEADERS), len(tables)))
    for number, table in enumerate(tables, 1):
        previous = blocks[blocks.index(table) - 1]
        title = "".join(n.text or "" for n in previous.findall(".//w:t", ns))
        if not title.startswith("Table %d. " % number):
            problems.append("title missing immediately above table %d" % number)

    drawings = [i for i, block in enumerate(blocks) if block.find(".//w:drawing", ns) is not None]
    if len(drawings) != len(FIGS) + (0 if NO_TOC else 1):
        problems.append("expected %d body graphics%s, found %d drawings"
                        % (len(FIGS), "" if NO_TOC else " and one TOC graphic",
                           len(drawings)))
    elif NO_TOC:
        toc = None
    else:
        toc = blocks[drawings[-1]].find(".//wp:inline/wp:extent", ns)
        label = "".join(n.text or "" for n in blocks[drawings[-1] - 1].findall(".//w:t", ns))
        if toc is None or int(toc.get("cx", "0")) != TOC_WIDTH_EMU or label != TOC_LABEL:
            problems.append("TOC graphic is not 3.25 in wide under its label")
    graphics_in_order = sorted(FIGS, key=lambda graphic: src.index(graphic[2]))
    for position, (label, _stem, callout, width) in zip(drawings, graphics_in_order):
        inline = blocks[position].find(".//wp:inline", ns)
        extent = None if inline is None else inline.find("wp:extent", ns)
        if (extent is None or int(extent.get("cx", "0")) != round(width * 914400)
                or inline.get("distL") != "0" or inline.get("distR") != "0"):
            problems.append("graphic does not have its %g-inch width: %s" % (width, label))
        caption = "".join(n.text or "" for n in blocks[position + 1].findall(".//w:t", ns))
        discussion = "".join(n.text or "" for n in blocks[position - 1].findall(".//w:t", ns))
        if not caption.startswith(label + " ") or callout.replace("**", "") not in discussion:
            problems.append("figure or caption outside its discussion: %s" % label)
    expected_media = len(FIGS) + (0 if NO_TOC else 1)
    if len(media) != expected_media:
        problems.append("images: expected %d in word/media/, found %d"
                        % (expected_media, len(media)))

    refs_src = re.findall(r"^\[(\d+)\]", src, re.M)
    paragraphs = ["".join(n.text or "" for n in p.findall(".//w:t", ns))
                  for p in document.findall("w:body/w:p", ns)]
    if "References" not in paragraphs:
        problems.append("References section missing from DOCX")
    else:
        references = paragraphs[paragraphs.index("References") + 1:]
        refs_out = re.findall(r"^\[(\d+)\]", "\n".join(references), re.M)
        if refs_out != refs_src:
            problems.append("reference numbers differ between source and DOCX")

    if problems:
        sys.exit("NOT WRITTEN -- the docx lost something:\n  " + "\n  ".join(problems))

    # Render in an isolated profile and stage both files before replacing either.
    profile = Path(work, "libreoffice").resolve().as_uri()
    # Plain "--convert-to pdf" lets LibreOffice re-encode every embedded image
    # as JPEG at its default quality. On line art -- axes, tick labels, 6 pt
    # subscripts -- that produces ringing around every stroke. The filter data
    # below turns that off: lossless compression, and no resolution reduction.
    pdf_filter = ("pdf:writer_pdf_Export:{"
                  '"UseLosslessCompression":{"type":"boolean","value":"true"},'
                  '"ReduceImageResolution":{"type":"boolean","value":"false"}}')
    def render(staged_docx, staged_pdf):
        run([args.soffice, "-env:UserInstallation=" + profile, "--headless",
             "--convert-to", pdf_filter, "--outdir", staged_pdf.parent, staged_docx])
        if not staged_pdf.is_file() or staged_pdf.stat().st_size == 0:
            sys.exit("LibreOffice produced no PDF")

    section = document.find("w:body/w:sectPr", ns)
    margins = section.find("w:pgMar", ns)
    size = section.find("w:pgSz", ns)
    w = "{%s}" % ns["w"]
    left, top, right, bottom = [int(margins.get(w + side)) / TWIPS_PER_POINT
                                for side in ("left", "top", "right", "bottom")]
    body = Box(left, top, int(size.get(w + "w")) / TWIPS_PER_POINT - left - right,
               int(size.get(w + "h")) / TWIPS_PER_POINT - top - bottom)
    image_width = image_height = 0
    if not NO_TOC:
        image_width = int(toc.get("cx")) / EMU_PER_POINT
        image_height = int(toc.get("cy")) / EMU_PER_POINT
        if image_height <= 0 or image_height >= body.height or image_width > body.width:
            sys.exit("NOT WRITTEN -- the TOC image cannot fit inside the page margins")

    # Let the PDF renderer do the actual fit test with the final manuscript
    # layout, including font metrics, figures and tables.
    render(docx, pdf)
    trial = None if NO_TOC else read_toc_layout(pdf, body, image_width, image_height)
    if NO_TOC:
        placement = remaining = None
    elif trial is not None and trial.on_last_page and trial.reference_page == trial.label_page:
        placement = "shared with the final reference"
        remaining = trial.remaining
    else:
        centered = Path(work, "centered-toc")
        centered.mkdir()
        centered_docx = centered / docx.name
        centered_pdf = centered / pdf.name
        rewrite_document_xml(docx, centered_docx, lambda xml: center_toc_on_new_page(xml, body))
        render(centered_docx, centered_pdf)
        final = read_toc_layout(centered_pdf, body, image_width, image_height)
        if (final is None or not final.on_last_page or final.label_page != final.reference_page + 1
                or abs(final.center_offset) > CENTER_TOLERANCE_PT):
            sys.exit("NOT WRITTEN -- the TOC did not fit centered on the page after the references")
        docx, pdf = centered_docx, centered_pdf
        placement = "centered on a dedicated last page"
        remaining = final.remaining

    # Publish reader-facing copies while preserving the source caption files.
    si_captions = {}
    for name in ("figure_captions.md", "figS1_caption.md"):
        source = Path(HERE, name).read_text(encoding="utf-8")
        source = re.sub(r"(?m)^> (?:Generated by `make_figures\.py`|Per ACS, a caption).+\n", "", source)
        source = re.sub(r"(?ms)^<!-- (?:Caption for the Supporting Information figure\.|"
                        r"BEGIN fig4\b|END fig4\b).*?-->\n*", "", source)
        si_captions[name] = re.sub(r"\n{3,}", "\n\n", source).strip() + "\n"

    os.makedirs(os.path.dirname(OUT_DOCX), exist_ok=True)
    shutil.copyfile(docx, OUT_DOCX)
    shutil.copyfile(pdf, OUT_PDF)
    OUT_SI.mkdir(exist_ok=True)
    for name, caption in si_captions.items():
        (OUT_SI / name).write_text(caption, encoding="utf-8")
    if not args.manuscript_only:
        export_figures()
    if NO_TOC:
        print("graphics placed : %d (no TOC graphic)" % len(drawings))
    else:
        print("graphics placed : %d + TOC graphic" % (len(drawings) - 1))
        print("TOC placement   : %s (%.1f pt after the final reference)"
              % (placement, remaining))
    print("tables          : %d" % len(tables))
    print("references      : %d" % len(refs_src))
    for out in (OUT_DOCX, OUT_PDF):
        print("wrote %s (%.0f KB)" % (os.path.relpath(out, HERE), os.path.getsize(out) / 1024.0))


def export_figures():
    os.makedirs(OUT_FIGS, exist_ok=True)
    stems = [stem for _label, stem, _callout, _width in FIGS]
    stems.append("figS1_permutation_nulls")
    for stem in stems:
        src_pdf = os.path.join(HERE, stem + ".pdf")
        if not os.path.exists(src_pdf):
            sys.exit("missing figure file: %s" % src_pdf)
        shutil.copy2(src_pdf, os.path.join(OUT_FIGS, stem + ".pdf"))
        run([PDFTOPS, "-eps", src_pdf, os.path.join(OUT_FIGS, stem + ".eps")])
        png = os.path.join(HERE, stem + ".png")
        if os.path.exists(png):
            shutil.copy2(png, os.path.join(OUT_FIGS, stem + ".png"))
    for toc in ("toc_graphic.tif", "toc_graphic.eps", "toc_graphic.png"):
        p = os.path.join(HERE, toc)
        if not os.path.exists(p):
            sys.exit("missing TOC graphic: %s" % toc)
        shutil.copy2(p, os.path.join(OUT_FIGS, toc))

    print("figure files    : %d (PDF + EPS, PNG where present) + TOC graphic" % len(stems))


if __name__ == "__main__":
    main()
