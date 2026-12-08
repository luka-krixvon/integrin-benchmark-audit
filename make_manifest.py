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
    # 2026-12-08, third round: the PLAYBOOK upgrade review
    "\u5347\u7d1a\u5be9\u67e5_20261208_PLAYBOOK.md",
    "codex_upgrade_verify_prompt.md",
    # 2026-12-08, fourth round: the three worth-upgrading items of that review
    "si_cluster_permutation_nulls.csv",
    "make_figure_s1.py",
    "figS1_permutation_nulls.pdf",
    "figS1_caption.md",
    "\u6539\u7a3f\u7d00\u9304_20261208_\u4e09\u9805\u5347\u7d1a.md",
]

NOTE = (
    "Submission-ready manuscript and every script, input and figure that produces a "
    "number in it. Supersedes the manifest stamped 2026-12-08T02:07:43Z in Bitcoin blocks "
    "979227 and 979253, which recorded the state after the cross-paper-playbook upgrade "
    "review; that file is kept beside this one as "
    "MANIFEST_SUBMISSION_20261208_playbook-review.json with its proof, and remains valid "
    "as the timestamp of that state; "
    "the pre-review state is stamped separately as "
    "MANIFEST_SUBMISSION_20261208_pre-upgrade.json and preserved in "
    "FROZEN_20261208_pre-upgrade/. This revision records the state after completing the "
    "three items that review listed as worth upgrading but did not do, and after an "
    "independent recomputation of all three by ten agents that reproduced every number "
    "from the sources rather than reading it from the text. That pass raised fourteen "
    "defects; six were confirmed by returning to the data and fixed, two were checked and "
    "rejected, and the rest were minor and fixed with them. Three of the confirmed six were "
    "introduced by this revision itself: a count of observations left at four when a fifth "
    "was added, a superlative about which pair loses most that holds only among the pairs "
    "clearing the sample-size floor, and a caption claiming strict proportionality for a "
    "marker area that carries a visibility floor. Two were older and had survived earlier "
    "rounds: a p-value rounded twice, and a public README describing as customary practice "
    "the very thing the citation census of Section 1 found nobody has done. Rejecting one "
    "of the two allegations surfaced a real gap that neither it nor this revision had "
    "named, and Section 7.1 now states it: the two-landmark form of the construct-length "
    "criterion admits constructs that still split the interface Section 9 rests on, by "
    "sixty-one residues. Section 9 now rests "
    "on the 769-residue interface span measured on the released data rather than on two "
    "construct-length margins that inherit a sequence convention. The pairwise table of "
    "Section 5 gained the ligand-blind ceiling and mixing index over the "
    "resolvable + directional set - columns whose values were already in the released "
    "diagnostics but had never been shown - together with an observation that reads them, "
    "including the two readings that tell against the paper's own control. The permutation "
    "test of Section 4 gained a Supporting Information figure drawn from a new lossless "
    "histogram of all 20000 null draws, which the writing script asserts recovers every "
    "statistic previously reported from those draws. No number published before this "
    "revision changed: si_cluster_permutation.csv is byte-identical to its stamped copy, "
    "and the four main figures carry the digests they had. "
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
        "supersedes": "MANIFEST_SUBMISSION_20261208_playbook-review.json (2026-12-08T02:07:43Z, Bitcoin blocks 979227 and 979253)",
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
