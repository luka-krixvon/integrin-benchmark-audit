#!/usr/bin/env python3
"""Build the Supporting Information files listed in the manuscript.

The manuscript inventory must match the file mapping before the figure and
table PDFs and supporting datasets are published to the bundle.
Pandoc, soffice, and the Poppler utilities must be on PATH.

Invoked by prepare_submission.py for the full bundle after its checks pass.
Standalone usage: python3 build_si_bundle.py
"""

import json
import re
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "manuscript_submission.md"
DEST = HERE / "submission" / "supporting_information"
VISUALIZATIONS = "si_visualizations.pdf"
TABLES = "si_tables.pdf"
TABLE_SOURCE = HERE / "si_tables.md"
SI_TABLE_NUMBERS = (1, 2, 3, 4)
FIGURE_S1 = "figS1_permutation_nulls.pdf"
FIGURE_S1_ART = "figS1_permutation_nulls.png"
FIGURE_S1_SOURCE = "figS1_caption.md"
FIGURE_S1_ALT = (
    "Ten rows of permutation null draws, one per similarity threshold and "
    "scoring set, each with the observed shift and the null's fifth "
    "percentile marked.")
GENERATED_PDFS = (VISUALIZATIONS, TABLES, FIGURE_S1)
PAGE_BREAK = '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'

# Figure number, source artwork, alternate text, publication caption.
SI_FIGURES = (
    (2, "table03_ic50_censoring",
     "Horizontal bars compare uncensored IC50 counts across the six subtypes.",
     "IC50 matrix size and censoring. Of the 204 measurements "
     "(34 ligands × six subtypes), 89 (43.6%) are right-censored above 10 000 nM. "
     "Bars give the uncensored counts for αvβ3, αvβ5, αvβ6, αvβ8, α5β1, "
     "and αIIbβ3, respectively 25, 23, 23, 10, 29, and 5."),
    (3, "table19_subset_eligibility",
     "A step plot counts pairs that clear each sample-size floor, and two "
     "marker tracks show whether the main and control pairs clear it.",
     "Sensitivity to the minimum number of resolvable comparisons. "
     "The upper panel counts subtype pairs that pass each floor from 5 to 15. "
     "The lower panel shows that the main pair passes across this range and "
     "that the control pair is excluded at floors of 11 and above. Filled "
     "circles denote passing the sample-size floor. Crosses denote exclusion."),
    (4, "fig_curation_workflow",
     "A measurement-pair key connects the IC50 matrix to three censoring "
     "classes and two scoring sets.",
     "From the curated IC50 matrix to two scoring sets. Each within-ligand "
     "subtype pair contributes to one censoring class. The main set uses two "
     "measured values per comparison. The expanded set also accepts "
     "comparisons with exactly one right-censored value."),
    (5, "fig_scoring_workflow",
     "Two prediction paths show how the same ligand's subtype comparisons "
     "become C-index contributions.",
     "Pairwise C-index scoring for a ligand-only predictor and a fixed subtype "
     "ranking. Tied predicted scores earn half credit and remain in the "
     "denominator. The ligand-only identity follows from tying every "
     "comparison. The fixed-ranking ceiling is the maximum across strict "
     "rankings on each scoring set."),
)

# (fragment that must appear in the manuscript's list item, files for that item)
# The fragment is matched, not the whole line, so wording may be edited without
# breaking this -- but an item added or removed will.
ITEMS = [
    ("Pairwise diagnostics for all 15 subtype pairs",
     ["table1_pairwise_diagnostics.csv"]),
    ("Ligand provenance, structural status, and InChIKey",
     ["ligands.csv"]),
    ("Curated 204-cell IC50 matrix",
     ["kapp2017_IC50_matrix.csv"]),
    ("Assay conditions for all six subtypes",
     ["si_assay_conditions.csv"]),
    ("Window-coverage scan",
     ["si_window_coverage_scan.csv"]),
    ("Cluster permutation test over five similarity thresholds",
     ["si_cluster_permutation.csv"]),
    ("Every permutation draw behind that test",
     ["si_cluster_permutation_nulls.csv"]),
    ("Figure S1: the ten permutation null distributions",
     ["figS1_permutation_nulls.pdf", "figS1_caption.md"]),
    ("visualizations of IC50 censoring, sensitivity to the minimum number of comparisons, "
     "data curation, and pairwise scoring", [VISUALIZATIONS]),
    ("scaffold holdout statistics, subtype-pair diagnostics, MIDAS numbering, "
     "and released-interface coverage", [TABLES]),
    ("Figure captions for Figures 1–10",
     ["figure_captions.md"]),
]


def manuscript_si_items(md):
    """The file descriptions in the SI section, excluding its lead-in."""
    m = re.search(r"^## Supporting Information\s*$(.*?)^---\s*$", md, re.M | re.S)
    if not m:
        raise ValueError("could not find the Supporting Information section")
    out = []
    for line in m.group(1).split("\n"):
        line = line.strip()
        if not line or line.startswith(("The Supporting Information is available",
                                        "The following files accompany this manuscript.")):
            continue
        out.append(line)
    return out


def check_table_captions(md, prefix, expected=None):
    """Require one ordered caption immediately before each native table."""
    captions = re.findall(
        rf"^Table: \*\*Table {prefix}(\d+)\.\*\* [^\n]+\n+"
        r"(?=\|[^\n]+\n\|[ \t:|-]+\|[ \t]*$)", md, re.M)
    numbers = tuple(map(int, captions))
    count = len(re.findall(r"^\|[ \t:|-]+\|[ \t]*$", md, re.M))
    if expected is None:
        expected = tuple(range(1, count + 1))
    if numbers != expected or count != len(expected):
        label = "SI" if prefix else "main"
        return numbers, [f"{label} tables: {count} native tables, ordered caption numbers "
                         f"{numbers}, expected {expected}"]
    return numbers, []


def check_si_references(md):
    """Match manuscript exhibit callouts against native captions and the SI inventory."""
    try:
        items = manuscript_si_items(md)
    except ValueError as exc:
        return [str(exc)]

    main_tables, problems = check_table_captions(md, "")
    if TABLE_SOURCE.is_file():
        si_tables, table_problems = check_table_captions(
            TABLE_SOURCE.read_text(encoding="utf-8"), "S", SI_TABLE_NUMBERS)
        problems.extend(table_problems)
    else:
        si_tables = ()
        problems.append(f"missing table source: {TABLE_SOURCE.name}")

    figure_captions = re.findall(r"^\*\*Figure (\d+)\.\*\* (.+)$", md, re.M)
    main_figures = tuple(int(number) for number, _ in figure_captions)
    main_panels = {
        int(number): set(re.findall(r"\(([a-z])\)", caption))
        for number, caption in figure_captions
    }
    if main_figures != tuple(range(1, len(main_figures) + 1)):
        problems.append(f"main figure captions are out of sequence: {main_figures}")
    first, last = SI_FIGURES[0][0], SI_FIGURES[-1][0]
    if not any(re.match(rf"^Figures S{first}[–-]S{last}\b", item) for item in items):
        problems.append(f"SI inventory must declare Figures S{first}–S{last}")
    if not any(re.match(r"^Tables S1[–-]S4\b", item) for item in items):
        problems.append("SI inventory must declare Tables S1–S4")
    targets = {
        ("Figure", ""): set(main_figures),
        ("Figure", "S"): {1, *(number for number, *_ in SI_FIGURES)},
        ("Table", ""): set(main_tables),
        ("Table", "S"): set(si_tables),
    }
    body, _, back = md.partition("\n## References\n")
    _, _, captions = back.partition("\n## Figures\n")
    scan = body + "\n" + captions
    pattern = r"\b(Figures?|Tables?)\s+(S?)(\d+)([a-z]?)(?:\s*[–-]\s*(S?)(\d+))?\b"
    bad_references = set()
    for match in re.finditer(pattern, scan):
        label, prefix, start, panel, end_prefix, end = match.groups()
        context = scan[max(0, match.start() - 40):match.start()]
        if label.startswith("Table") and not prefix and re.search(
                r"(?:their|(?:Kapp|Kim) et al\.[’']s)\s+$", context):
            continue
        first_number, last_number = int(start), int(end or start)
        allowed = targets[label.rstrip("s"), prefix]
        span = sum(first_number <= number <= last_number for number in allowed)
        bad_panel = panel and (label != "Figure" or end or (
            not prefix and panel not in main_panels.get(first_number, set())))
        if bad_panel or (end_prefix and end_prefix != prefix) or first_number > last_number or (
                span != last_number - first_number + 1):
            bad_references.add(match[0])
    problems.extend(f"{ref} references a missing or invalid exhibit" for ref in sorted(bad_references))
    return problems


def check_bundle_inputs(listed):
    problems = []
    if len(listed) != len(ITEMS):
        problems.append("the manuscript lists %d SI items, this script maps %d"
                        % (len(listed), len(ITEMS)))
    else:
        for i, ((frag, _files), line) in enumerate(zip(ITEMS, listed), 1):
            if frag not in line:
                problems.append("item %d: mapping expects %r, manuscript says %r"
                                % (i, frag, line))

    for _frag, files in ITEMS:
        for f in files:
            if f not in GENERATED_PDFS and not (HERE / f).is_file():
                problems.append("missing file: %s" % f)
    for _number, stem, _alt, _caption in SI_FIGURES:
        if not (HERE / f"{stem}.png").is_file():
            problems.append(f"missing artwork: {stem}.png")

    # every listed item must declare its file type, as ACS requires
    for i, line in enumerate(listed, 1):
        if not re.search(r"\((?:CSV|PDF|MD|XLSX|ZIP|TXT)\)", line):
            problems.append("item %d declares no file type in parentheses: %r" % (i, line))

    if problems:
        raise ValueError("SI bundle inputs:\n  " + "\n  ".join(problems))


def build_figure_s1_pdf(work, output):
    """Put Figure S1's caption into Figure S1's own PDF.

    S2–S5 go through build_visualizations_pdf, which emits art and caption
    together.  S1 predates that path: its artwork was published on its own and
    the caption lived beside it in figS1_caption.md, so a reader opening the
    figure saw no caption at all.  Same rendering path as the others now; the
    markdown file stays in the bundle as a plain-text copy.

    S1 has its own caption source and remains a standalone SI file.
    """
    from PIL import Image

    from build_submission_docx import FIGURE_WIDTH_IN, run

    caption = (HERE / FIGURE_S1_SOURCE).read_text(encoding="utf-8")
    caption = re.sub(r"(?m)^> (?:Generated by |Per ACS, a caption).+\n", "", caption)
    caption = re.sub(r"<!--.*?-->", "", caption, flags=re.S)
    caption = re.sub(r"\n{3,}", "\n\n", caption).strip()

    with Image.open(HERE / FIGURE_S1_ART) as image:
        rgba = image.convert("RGBA")
        if rgba.getchannel("A").getextrema() != (255, 255):
            raise ValueError("SI figure contains transparent pixels: " + FIGURE_S1_ART)
        rgba.convert("RGB").save(work / FIGURE_S1_ART, dpi=(300, 300))

    markdown = "\n\n".join([
        "![%s](%s){width=%gin}" % (FIGURE_S1_ALT, FIGURE_S1_ART, FIGURE_WIDTH_IN),
        caption,
    ]) + "\n"
    pdf = render_tagged_pdf(work, markdown, output.stem)
    structure = run(["pdfinfo", "-struct", pdf]).stdout
    if not re.search(r'^\s*Figure \["[^"]+"\]:', structure, re.M):
        raise ValueError("expected alternate text on Figure S1")
    text = run(["pdftotext", pdf, "-"]).stdout
    if "Figure S1." not in text:
        raise ValueError("Figure S1 caption did not reach the PDF")
    shutil.copy(pdf, output)
    return output


def build_visualizations_pdf(work, output, md):
    """Place one actual visual per page, with tagged art and selectable captions."""
    from PIL import Image

    from build_submission_docx import FIGURE_WIDTH_IN, run

    dpi = 300
    title = md.splitlines()[0].removeprefix("# ")
    markdown = [title]
    for index, (number, stem, alt, caption) in enumerate(SI_FIGURES):
        if index:
            markdown.append(PAGE_BREAK)
        artwork = f"{stem}.png"
        with Image.open(HERE / artwork) as image:
            rgba = image.convert("RGBA")
            if rgba.getchannel("A").getextrema() != (255, 255):
                raise ValueError(f"SI figure contains transparent pixels: {artwork}")
            rgba.convert("RGB").save(work / artwork, dpi=(dpi, dpi))
        markdown.append(f"![{alt}]({artwork}){{width={FIGURE_WIDTH_IN:g}in}}")
        markdown.append(f"**Figure S{number}.** {caption}")
    pdf = render_tagged_pdf(work, "\n\n".join(markdown) + "\n", output.stem)
    info = run(["pdfinfo", pdf]).stdout
    if not re.search(rf"^Pages:\s+{len(SI_FIGURES)}$", info, re.M):
        raise ValueError("expected one page per SI visualization")
    structure = run(["pdfinfo", "-struct", pdf]).stdout
    if len(re.findall(r'^\s*Figure \["[^"]+"\]:', structure, re.M)) != len(SI_FIGURES):
        raise ValueError("expected alternate text on every SI visualization")
    images = run(["pdfimages", "-list", pdf]).stdout
    image_rows = [line.split() for line in images.splitlines() if re.match(
        r"^\s*\d+\s+\d+\s+", line)]
    expected = [(page, "image", round(FIGURE_WIDTH_IN * dpi), "rgb", dpi, dpi)
                for page in range(1, len(SI_FIGURES) + 1)]
    actual = [(int(row[0]), row[2], int(row[3]), row[5], int(row[12]), int(row[13]))
              for row in image_rows]
    if actual != expected:
        raise ValueError(f"expected one opaque {FIGURE_WIDTH_IN:g} in/{dpi} dpi RGB image per SI page")
    for page, (number, _stem, _alt, _caption) in enumerate(SI_FIGURES, 1):
        page_text = run(["pdftotext", "-f", str(page), "-l", str(page), pdf, "-"]).stdout
        if f"Figure S{number}." not in page_text:
            raise ValueError(f"Figure S{number} caption is missing from page {page}")
    pdf.replace(output)


def build_tables_pdf(work, output, md):
    """Render the numbered SI tables as selectable, tagged text."""
    from build_submission_docx import run

    title = md.splitlines()[0].removeprefix("# ")
    markdown = TABLE_SOURCE.read_text(encoding="utf-8")
    markdown = markdown.replace("# Supporting Information tables", title, 1)
    markdown = markdown.replace("<!-- pagebreak -->", PAGE_BREAK)
    pdf = render_tagged_pdf(work, markdown, output.stem, size_tables=True)
    structure = run(["pdfinfo", "-struct", pdf]).stdout
    if len(re.findall(r"^\s*Table\b", structure, re.M)) != len(SI_TABLE_NUMBERS):
        raise ValueError("expected exactly one tagged PDF table per source table")
    page_text = run(["pdftotext", pdf, "-"]).stdout
    captions = tuple(map(int, re.findall(r"\bTable S(\d+)\.", page_text)))
    if captions != SI_TABLE_NUMBERS:
        raise ValueError(f"SI table captions in rendered PDF: {captions}, expected {SI_TABLE_NUMBERS}")
    pdf.replace(output)


def render_tagged_pdf(work, markdown, stem, *, size_tables=False):
    """Use the shared submission reference and accessible PDF export."""
    from build_submission_docx import letter_reference, run

    source = work / f"{stem}.md"
    source.write_text(markdown, encoding="utf-8")
    pandoc_docx = work / f"{stem}-pandoc.docx"
    reference = HERE / "reference.docx"
    if not reference.is_file():
        reference = HERE / "reference_base.docx"
    run(["pandoc", source, "-f", "markdown-implicit_figures", "-t", "docx",
         "--reference-doc", letter_reference(work, reference),
         "--resource-path", work, "-M", "lang=en-US", "-M", "title=Supporting Information",
         "-o", pandoc_docx])

    docx = work / f"{stem}.docx"
    with zipfile.ZipFile(pandoc_docx) as original, \
            zipfile.ZipFile(docx, "w", compression=zipfile.ZIP_DEFLATED) as updated:
        for name in original.namelist():
            part = original.read(name)
            if name == "word/document.xml":
                part = part.replace(b"<wp:inline>", b'<wp:inline distL="0" distR="0">')
            elif name == "word/styles.xml":
                # Writer otherwise uses the reference's East Asian locale for
                # the PDF document language, overriding Pandoc's English metadata.
                part = re.sub(rb'w:eastAsia="[^"]+"', b'w:eastAsia="en-US"', part)
            updated.writestr(name, part)

    if size_tables:
        run([sys.executable, HERE / "fix_table_widths.py", docx])

    options = {name: {"type": "boolean", "value": value} for name, value in (
        ("UseLosslessCompression", "true"), ("ReduceImageResolution", "false"),
        ("UseTaggedPDF", "true"), ("PDFUACompliance", "true"),
    )}
    profile = (work / "lo-profile").as_uri()
    run(["soffice", "-env:UserInstallation=" + profile, "--headless",
         "--convert-to", "pdf:writer_pdf_Export:" + json.dumps(options),
         "--outdir", work, docx])
    pdf = work / f"{stem}.pdf"
    if not pdf.is_file() or not pdf.stat().st_size:
        raise ValueError(f"LibreOffice produced no {pdf.name}")

    info = run(["pdfinfo", pdf]).stdout
    if not re.search(r"^Tagged:\s+yes$", info, re.M):
        raise ValueError(f"{pdf.name} is missing accessibility tags")
    return pdf


def publish(md):
    listed = manuscript_si_items(md)
    problems = check_si_references(md)
    if problems:
        raise ValueError("SI bundle references:\n  " + "\n  ".join(problems))
    check_bundle_inputs(listed)

    # Stage all files on the destination filesystem before replacing any output.
    DEST.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="si-", dir=DEST.parent) as tmp:
        work = Path(tmp)
        staged = work / "bundle"
        staged.mkdir()
        build_figure_s1_pdf(work, staged / FIGURE_S1)
        build_visualizations_pdf(work, staged / VISUALIZATIONS, md)
        build_tables_pdf(work, staged / TABLES, md)
        for _frag, files in ITEMS:
            for name in files:
                if name in GENERATED_PDFS:
                    continue
                if name.endswith("_caption.md") or name == "figure_captions.md":
                    captions = (HERE / name).read_text(encoding="utf-8")
                    captions = re.sub(r"(?m)^> (?:Generated by |Per ACS, a caption).+\n", "",
                                      captions)
                    captions = re.sub(r"<!--.*?-->", "", captions, flags=re.S)
                    captions = re.sub(r"\n{3,}", "\n\n", captions).strip() + "\n"
                    (staged / name).write_text(captions, encoding="utf-8")
                else:
                    shutil.copy2(HERE / name, staged / name)

        DEST.mkdir(exist_ok=True)
        for path in sorted(staged.iterdir()):
            path.replace(DEST / path.name)

    print(f"SI bundle  : {len(listed)} manuscript items in {DEST.relative_to(HERE)}/")
    print(f"SI figures : S{SI_FIGURES[0][0]}–S{SI_FIGURES[-1][0]} in {VISUALIZATIONS}")
    print(f"SI tables  : S{SI_TABLE_NUMBERS[0]}–S{SI_TABLE_NUMBERS[-1]} in {TABLES}")


def main():
    if not SRC.is_file():
        sys.exit(f"missing {SRC.name} -- run prepare_submission.py first")
    try:
        publish(SRC.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        sys.exit(f"NOT BUILT: {exc}")


if __name__ == "__main__":
    main()
