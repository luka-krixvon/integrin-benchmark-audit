# Corrections

Corrections made to this repository after its files were first published, newest first.
Each entry states what changed, why, and what it does not change. Nothing here alters a
measurement or a reported number.

## 2026-12-25 — the same overstatement in the README

**What was wrong.** The README said `kapp2017_IC50_matrix.csv` "is transcribed by hand from
Tables 1 and 2". That overstates the human share in the same way the matrix header did before
the correction below, and it does not agree with the manuscript, which states that only the
subset printed in the source's first table was transcribed manually by the author, the
remainder by an ensemble of independent language-model instances under majority vote.

**What changed.** That sentence now reads "is a transcription of Tables 1 and 2", and the
section states who transcribed which part, in the manuscript's own words. The licensing
paragraph was also extended to say which files the MIT licence does not cover.

**What did not change.** No data file, no number, no result. The transcription itself and its
check are unchanged.

**Why it was missed on 2026-12-24.** That pass searched for "blind readers" and "readers",
which the README never used. The lesson for any future pass: search for the claim, not for the
phrasing — "by hand", "manually", "human" and "independent" all carry it.

## 2026-12-24 — provenance wording in the matrix header

**What was wrong.** The header of `kapp2017_IC50_matrix.csv` described the transcription
check as having been done by "45 blind readers who could not see each other's work", and
twice more referred to those agents as "readers". The 45 agents were independent instances
of a language model, not people. The wording invited a reader to take the check for human
double-entry, which it was not.

**What changed.** Three passages in the header, in `kapp2017_IC50_matrix.csv` and in the
copy of that header held inside `translate_matrix_header.py`:

- "45 blind readers who could not see each other's work" is now "45 independent
  language-model instances, none able to see another's output".
- "the readers disagreed on exactly one cell" is now "the instances disagreed on exactly
  one cell".
- "matches the 45 readers' reports 100%" is now "matches the 45 instances' reports 100%".
- One earlier sentence referring to "the reader allocation below" now reads "the allocation
  of instances below".

The design of the check is unchanged and is still described in full: 36 instances reading
10 tiles for Table 1 and 9 reading 3 views for Table 2, cell-by-cell majority vote, then a
cell-by-cell comparison against the v1 transcription, with one cell adjudicated.

**What did not change.** The 205 data rows are byte-identical before and after
(sha256 of the non-comment lines, both before and after:
`068d3dc8cd882c48a8f6d6114551b17905f5462f30a0a45aacc28d362ac3bcd5`). No value, no
adjudication, and no result anywhere in this repository or in the manuscript depends on
this edit.

**Effect on the timestamped manifests.** `MANIFEST_SUBMISSION.json` records the
pre-correction bytes of both files:

| file | manifest records | now |
|---|---|---|
| `kapp2017_IC50_matrix.csv` | `497d034d…`, 16,080 B | `842fa2f6…`, 16,116 B |
| `translate_matrix_header.py` | `f99600be…`, 10,379 B | `756d5460…`, 10,415 B |

That manifest and its OpenTimestamps proof (`MANIFEST_SUBMISSION.json.ots`) are left
untouched: they attest to the state of these files before this correction, which is what a
timestamp is for. Neither has been regenerated and no new timestamp has been made, so a
verifier will find these two entries no longer matching — by design, with this note as the
explanation. `MANIFEST_MANUSCRIPT_V1.json` records an earlier version of the CSV
(`bfc76ac0…`, 14,144 B) that already differed from the file in this repository before this
correction, and is unaffected.
