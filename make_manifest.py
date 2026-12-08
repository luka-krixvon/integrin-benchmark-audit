#!/usr/bin/env python3
"""Regenerate MANIFEST_SUBMISSION.json.

The manifest is a timestamp record, not a publication asset list: it fixes the
form in which a set of files existed at a moment in time, so it deliberately
includes internal working documents alongside the submitted manuscript.

Usage:
    python3 make_manifest.py            # write MANIFEST_SUBMISSION.json
    python3 make_manifest.py --check    # report drift against the existing file, write nothing
"""
import hashlib
import io
import json
import os
import sys
import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "MANIFEST_SUBMISSION.json")

# Carried over from the 2026-12-04 manifest, in the same order, plus the
# 2026-12-08 reference-audit round at the end.
ENTRIES = [
    "manuscript_submission.md",
    "manuscript_v1_20261204.md",
    "figure_captions.md",
    "prepare_submission.py",
    "blind_baseline_diagnostics.py",
    "leave_one_cluster_out.py",
    "near_duplicate_check.py",
    "window_threshold_scan.py",
    "phase0_rdkit_gate.py",
    "make_figures.py",
    "make_toc_graphic.py",
    "kapp2017_IC50_matrix.csv",
    "ligands.csv",
    "table1_pairwise_diagnostics.csv",
    "kapp2017_SI解讀_20261203.md",
    "LOCO_結果_20261204.txt",
    "interface_span_scan.py",
    "interface_span_scan.json",
    "fig4_meta.py",
    "fig4_psichic_meta.json",
    "copy_distances.py",
    "fig4_distances.json",
    "verify_4um9_contacts.py",
    "verify_4um9_contacts.json",
    "render_structure_panel.py",
    "fig4a_anchors.json",
    "make_figure4.py",
    "4UM9.pdb",
    "fig1_blind_ceiling_distribution.pdf",
    "fig2_subset_selection_two_axes.pdf",
    "fig3_window_threshold.pdf",
    "fig4_interface_vs_sequence.pdf",
    "toc_graphic.tif",
    "toc_graphic.eps",
    "codex_review_prompt.md",
    "codex_review_out.txt",
    "改稿紀錄_20261204_PSICHIC實證.md",
    # 2026-12-08 round: source-only audit of the three colliding papers
    "codex_refs_recheck_prompt.md",
    "codex_refs_out.txt",
    "Kim2026_原文核對_20261204.md",
    "Ye_Chen_原文核對_20261204.md",
    "改稿紀錄_20261208_Codex三篇複核.md",
    "make_manifest.py",
    # 2026-12-08, second half: the three-dimension JCIM readiness audit
    "export_si.py",
    "si_assay_conditions.csv",
    "si_window_coverage_scan.csv",
    "si_cluster_permutation.csv",
    "translate_ligand_notes.py",
    "translate_matrix_header.py",
    "LOCO_\u7d50\u679c_20261208.txt",
]

NOTE = (
    "Submission-ready manuscript and every script, input and figure that produces a "
    "number in it. Supersedes the 2026-12-04 submission manifest. This revision records "
    "the state after a source-only audit of the three closest recent works (Ye 2026, "
    "Chen 2026, Kim et al. 2026) in which every citation in the manuscript was checked "
    "against the published text: eleven passages were tightened, one external objection "
    "was checked against the source and rejected, and two unverifiable issue numbers were "
    "removed from the reference list. No computation changed in this round; the scripts, "
    "input tables and figures carry the same digests as before where they were not edited. "
    "MANIFEST_MANUSCRIPT_V1.json remains valid as the timestamp of the first complete draft."
)


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build():
    entries, missing = [], []
    for rel in ENTRIES:
        p = os.path.join(HERE, rel)
        if not os.path.exists(p):
            missing.append(rel)
            continue
        entries.append({"path": rel, "sha256": digest(p), "bytes": os.path.getsize(p)})
    return entries, missing


def main():
    check = "--check" in sys.argv
    entries, missing = build()
    if missing:
        print("MISSING (%d):" % len(missing))
        for m in missing:
            print("   ", m)
        print("\nRefusing to write a manifest that silently drops files.")
        return 1

    if check:
        if not os.path.exists(OUT):
            print("no existing manifest to compare against")
            return 1
        old = json.load(io.open(OUT, encoding="utf-8"))
        oldmap = {e["path"]: e["sha256"] for e in old["entries"]}
        newmap = {e["path"]: e["sha256"] for e in entries}
        changed = [p for p in newmap if p in oldmap and oldmap[p] != newmap[p]]
        added = [p for p in newmap if p not in oldmap]
        dropped = [p for p in oldmap if p not in newmap]
        print("stamped : %s" % old.get("created_utc"))
        print("changed : %d" % len(changed))
        for p in changed:
            print("    ~", p)
        print("added   : %d" % len(added))
        for p in added:
            print("    +", p)
        print("dropped : %d" % len(dropped))
        for p in dropped:
            print("    -", p)
        return 0

    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    doc = {
        "created_utc": now,
        "schema": "integrin-benchmark-audit/submission/1",
        "study": "integrin-selectivity-benchmark-audit",
        "supersedes": "MANIFEST_SUBMISSION.json (2026-12-04T01:55:10Z)",
        "note": NOTE,
        "entries": entries,
        "n_entries": len(entries),
    }
    with io.open(OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    print("wrote %s with %d entries at %s" % (os.path.basename(OUT), len(entries), now))
    print("manifest sha256: %s" % digest(OUT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
