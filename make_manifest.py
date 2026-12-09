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
    # The cover letter makes factual claims to the editor about what a bare clone
    # of the repository does. Those claims deserve a timestamp as much as the
    # manuscript's numbers do.
    "submission/cover_letter.md",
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
    "MANIFEST_MANUSCRIPT_V1.json remains valid as the timestamp of the first complete draft. "
    "A further pass on 2026-12-09, run by giving an agent the sources and asking it to "
    "recompute rather than to judge, found that the caption fix listed above was itself "
    "wrong. It had caught the visibility floor and so corrected the stated ratio from 1673 "
    "to 46, but kept 1673 as the largest marker; 1673 is the maximum of one row, and the "
    "two Tanimoto >= 0.9 rows put all 2000 draws on a single value, so the largest marker "
    "stands for 2000 and the realised ratio is 110/2 = 55. The figure's own legend had read "
    "'1 to 2000' through both passes. The same agent found that only the "
    "leave-one-cluster-out table had been moved to four decimal places; the "
    "leave-one-scaffold-out table beside it still carried three, as did the sentence "
    "comparing them, in a subsection whose text explains why four are needed. Both are now "
    "four, matching what leave_one_scaffold_out.py prints. The figure itself is unchanged "
    "and carries the digest it had: only its caption, the comment above AREA_PER_DRAW, and "
    "five digits of the manuscript moved."    "\n\n"
    "2026-12-09, second half. The frozen submission was sent to an outside model under a "
    "read-only sandbox with sixteen questions, each phrased so that the model had to "
    "recompute the quantity from the raw inputs rather than check a stated answer; nine "
    "further agents then recomputed a second set of claims the same way, with no expected "
    "answer supplied. Every surviving finding was recomputed again by hand before any text "
    "changed. The heaviest one: section 7.1 derived its whole-interface criterion as though "
    "the 700-residue window could be placed freely, giving alpha <= 520, and concluded that "
    "the minimal construct of 438 satisfied it. PSICHIC's windows start at multiples of 350, "
    "so the first 4UM9 contact at concatenated index 146 can only be covered by window 0 and "
    "the bound is alpha <= 374. The minimal construct fails it by 64 residues, and no "
    "construct can satisfy it while keeping the 438-residue beta-propeller. Section 7.2's own "
    "diagnostic, S = |i - j| + (min(i,j) mod I), returns 374 directly; the paper had carried "
    "the two numbers side by side without reconciling them. Also corrected: the fifth "
    "percentile of a discrete permutation null was being reported as a detection floor, where "
    "a shift landing on it gives p = 0.0910 at Tanimoto >= 0.7 and the >= 0.8 null rejects at "
    "-0.0041 despite being 93.8 percent zeros; the per-subtype rescaling invariance in the "
    "limitations was stated as if-and-only-if when the condition is necessary only, and the "
    "matrix supplies its own counterexample; figure 3(c) plotted every template at the alpha-v "
    "landmark index; figure 4's caption bounded the inter-copy difference at 0.14 A when the "
    "MIDAS aspartate-to-metal distance differs by 0.60 A; the citation census counted 676 "
    "records as 676 works where 17 are duplicates and 96 carry no abstract, and the released "
    "script never pooled the two graphs so it could not print the quoted figure at all. "
    "Twenty-two text locations, four scripts and three figures changed; two findings from the "
    "outside pass were set aside after recomputation."    "\n\n"
    "2026-12-09, third pass. The question this time was whether the corrections above were "
    "themselves right. An outside model recomputed twelve of them under a read-only sandbox, "
    "thirty agents recomputed every quantity twice from independent implementations with no "
    "expected answer supplied, and six more scanned the submission for the same quantity "
    "stated twice. Every surviving finding was recomputed by hand. The corrections held, but "
    "several had been applied in one place and not another, and two of the fixes introduced "
    "new faults. The largest finding is older than any of them: section 7.1 subtracted a "
    "two-landmark threshold read in mature numbering from a whole-interface threshold read in "
    "the released row's resolved numbering, giving a gap of 207 residues. In either numbering "
    "alone the gap is 215 - 589 minus 374 resolved, 581 minus 366 mature - and in the resolved "
    "numbering the two-landmark threshold coincides with the construct length the row actually "
    "uses, so the same sentence reported one quantity as both 207 and 215. The minimal "
    "construct's clearance and shortfall crossed the same two conventions. Also corrected: the "
    "SI permutation CSV still instructed readers to read the fifth percentile as the detection "
    "floor, which this file's previous entry had already retracted, and now carries the "
    "rejectable floor as a column of its own; figure 4's caption described a 3.55 A "
    "aspartate-to-metal separation as reached through a bridging water, where 3.55 A is the "
    "direct distance and the water-mediated path is 2.07 plus 2.68; the assay table left two "
    "of six coating concentrations empty while the text claimed all six; the enumeration rate "
    "behind the K-factorial projections was measured by no released script and varies by a "
    "third across Python installations on one machine; the concatenated-length column runs "
    "past the integrin heterodimer for four entries, carrying a crystallization Fab or a second "
    "copy, which no caption said. Twenty-three text locations, six scripts and two data files "
    "changed; two findings were set aside after recomputation."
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
        "supersedes": "the manifest of sha256 39004f35... written ~2026-12-08T21:53Z, whose proof is kept as MANIFEST_SUBMISSION_20261209_codex-pass.json.ots; that JSON was overwritten before being archived and cannot be regenerated, because the format stamps its own created_utc - see the .MISSING note beside the proof. The intact stamped predecessor is MANIFEST_SUBMISSION_20261209_pre-codex.json (sha256 c6d5f954..., 2026-12-08T20:59:10Z).",
        "note": NOTE,
        "pass_20261209_fullscripts": (
            "Fifth pass of 2026-12-09, and the first to run every script in the published "
            "repository from a fresh clone rather than the five the README lists. Three "
            "defects only an execution check can see: make_toc_graphic.py could not import at "
            "all after a constant rename, so the released TOC graphic predates it; "
            "copy_distances.py and verify_4um9_contacts.py crashed on a missing PDB with a bare "
            "traceback naming an absolute path from the author's machine, while a third script "
            "in the same repository already exited properly with the RCSB download URL. "
            "Worse, translate_matrix_header.py carried its own copy of the CSV header it "
            "writes and rewrote it unconditionally, so a correction made to "
            "kapp2017_IC50_matrix.csv earlier the same day was reverted the next time that "
            "script ran. It now refuses to re-run on an already-translated file.\n\n"
            "A nine-dimension recomputation then confirmed, after adversarial verification and "
            "a first-hand recomputation of each, that: the body never cited Figures 1, 2 or 3 "
            "(only Figure 4 and S1 were referenced, which is the paper's own convention); the "
            "Figure 1 panels share a y axis, so the second panel was scaled against a limit the "
            "first had just set; 3V4V is alpha-4/beta-7, which recognises LDV rather than RGD, "
            "so nine instances could not all be 'bound at the RGD site'; the exhaustive "
            "equivalence scan claimed to include the four concatenations of Section 6.4 but "
            "omitted two lengths, 855 and 897, now added (6,246,079 cells, still zero "
            "disagreements); a work was named in Section 1 with no citation marker and no "
            "reference entry; a subtype pair was said to carry the largest medicinal-chemistry "
            "literature of the six, which nothing here establishes; and the Figure 4 caption "
            "gave a metal-coordination difference as 0.059 A where the deposited coordinates "
            "give 0.058. The references are renumbered in order of first citation. Two saved "
            "console logs were regenerated: both had been left behind by edits to the scripts "
            "that write them, one still teaching a reading of the permutation null that the "
            "paper itself had withdrawn. The previous manifest is archived with its proof as "
            "MANIFEST_SUBMISSION_20261209_fullscripts-pass.json."
        ),
        "entries": entries,
        "n_entries": len(entries),
    }
    # Writing OUT in place used to orphan the .ots stamped over the previous
    # bytes: the proof survived, the file it attested to did not. A manifest
    # carrying no stamp can be overwritten freely -- nothing attests to it.
    # One carrying a stamp must leave with it.
    if os.path.exists(OUT) and os.path.exists(OUT + ".ots"):
        old_sha = digest(OUT)
        twin = next(
            (os.path.join(HERE, f) for f in sorted(os.listdir(HERE))
             if f.startswith("MANIFEST_SUBMISSION") and f.endswith(".json")
             and f != os.path.basename(OUT)
             and digest(os.path.join(HERE, f)) == old_sha),
            None,
        )
        if twin is None:
            keep = os.path.join(HERE, "MANIFEST_SUBMISSION_superseded_%s.json" % old_sha[:12])
            os.rename(OUT, keep)
            os.rename(OUT + ".ots", keep + ".ots")
            print("kept the outgoing manifest as %s, with its stamp" % os.path.basename(keep))
        elif not os.path.exists(twin + ".ots"):
            os.rename(OUT + ".ots", twin + ".ots")
            print("moved the outgoing stamp onto %s, which holds the same bytes"
                  % os.path.basename(twin))
        else:
            os.remove(OUT + ".ots")
            print("dropped the outgoing stamp: %s already carries one over the same bytes"
                  % os.path.basename(twin))

    with io.open(OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    print("wrote %s with %d entries at %s" % (os.path.basename(OUT), len(entries), now))
    print("manifest sha256: %s" % digest(OUT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
