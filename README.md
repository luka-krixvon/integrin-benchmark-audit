# Ligand-Blind Ceilings and Construct-Length Limits on Landmark Coverage in Integrin Selectivity Benchmarks

Code, input tables and figures for the manuscript of the same title.

The manuscript is under submission at a peer-reviewed journal.
The ChemRxiv preprint is available under CC BY 4.0 ([DOI 10.26434/chemrxiv.15013902/v1](https://doi.org/10.26434/chemrxiv.15013902/v1)); it was posted under the earlier title.

Everything here is deterministic and runs on a laptop in under a minute. No GPU
and no model weights. The only stochastic component is a permutation test, and its
seed is fixed in the source (`20261204`).

Three scripts reach the network: `citation_census.py` queries OpenAlex and Semantic
Scholar (use `--offline` to re-run against the cached retrieval the paper reports),
and `interface_span_scan.py` and `verify_4um9_contacts.py` fetch structures and
UniProt records. Everything else runs from the files in this repository.

## What this is

The reference dataset for integrin subtype selectivity is the 34-ligand ×
6-subtype IC50 matrix of Kapp et al. (2017). This repository audits that
dataset, and the way a pharmacologically motivated user would subset it and
feed it to sequence models, against two bounds that require no model at all:

- a **ligand-only** predictor, which reads the ligand and ignores the subtype;
- a **ligand-blind** predictor, which ignores the ligand entirely and applies
  one fixed ranking of the six subtypes to every compound.

Both are trivial. The point is what they reveal about the benchmark.

**This audit is prospective.** Before writing any of it we took a census of
everything citing the source matrix — 676 records after DOI deduplication -- 659 distinct works after a second merge on
normalised title -- across two citation
graphs — and read every computational hit. None uses the 34 × 6 matrix as
training or evaluation data. So nothing here is a claim that the field has
already made these mistakes; it is a claim about what a reasonable user would
hit if they started tomorrow, which is why the findings are stated as
properties of the dataset rather than as criticisms of anyone's practice.

## The three findings

**1. The ligand-blind ceiling is 0.789.** Enumerating all 720 fixed subtype
orderings and keeping the best gives a C-index of 0.7888 over the 161 strictly
resolvable directional pairs. A method that reads no chemistry at all is
therefore already most of the way to the top of the achievable range. The
ligand-only predictor, by contrast, scores exactly 0.500 — that is an identity
of the pairwise framing, not an empirical baseline.

**2. The subset a pharmacologically motivated selection is most exposed to has
zero discriminative power.** For the αvβ3/αvβ5 pair — the two
vitronectin-binding subtypes, and the pairing cilengitide was developed
against — all
23 resolvable comparisons point the same direction, so the ligand-blind ceiling
is 1.000. Any two methods that both
predict the majority direction are indistinguishable on this subset, however
they differ elsewhere.

**3. Whether the binding site reaches the model is decided by construct
length.** When a heterodimeric receptor is concatenated α-then-β into a single
sequence and chunked by a sliding window, the RGD site falls outside every
window unless the **α-chain** construct is short enough — the β chain's length
does not enter. The threshold is **not a single number**: the two anchor residues of
the RGD site -- the αv propeller aspartate and the β-chain MIDAS aspartate --
share a window if and only if the α-chain construct length is **at most**
700 − p_β, where p_β is the position of the MIDAS aspartate **within the β
chain**, and it runs from **570 (β1) to 588 (β8)** across the five β chains
tabulated. That is the weakest useful form of the requirement: asking that the
*whole* contact span share a window is stricter, and on 4UM9 it has no solution
that keeps the β-propeller intact (§7.1 of the paper works this out). Three of the four pairings tabulated in the
paper exceed their own threshold, two of them by only 10 and 24 residues —
αvβ8 by 10 against a threshold of 588, αvβ6 by 24 against 581. Learning "keep the α
construct under 581" is therefore wrong for β8 in the safe direction and for
β1 in the unsafe one. This is a property of the sequence bookkeeping, not of
the biology, and neither PSICHIC nor DeepPurpose emits a warning when it
happens.

That tabulation asks what a user would get building each construct from the
deposited entity sequence, so it inherits that convention. The statement that
inherits none of it is measured on the released training data as distributed:
one complex's ligand interface spans **769 concatenated positions**, wider
than the 700-residue window itself, so no window at any phase contains it and
the contact-map cell of any residue pair sharing no window is never written.
That figure reads 793 if the construct is built from entity sequences instead,
does not move when the ligand's capping groups are counted, and does not
depend on which residue is taken as the chain-side anchor.

A leave-one-cluster-out analysis (Butina clustering on Tanimoto similarity,
2000 permutations) is included. Its result is reported as a **detection floor**,
not as a p-value: at the main threshold, 83.7% of random regroupings also give
Δ = 0, so the observed Δ = 0 is uninformative on its own. The honest statement
is "no detectable effect at this sample size", not "no effect".
`si_cluster_permutation_nulls.csv` carries every one of those 20 000 draws as a
value-and-count histogram, and `make_figure_s1.py` draws all ten distributions
so the shape of each null — its spike at zero, its 5th percentile, where the
observed shift falls — can be read directly rather than inferred from five
summary statistics.

## Reproducing the results

Three interpreters are needed. They are not merged here because the RDKit, the
matplotlib and the PyMOL builds live in separate environments on the author's
machine; merging them is left to the reader rather than claimed untested. An
earlier version of this paragraph said two, which left `render_structure_panel.py`
with no documented environment at all.

**Environment A** — python 3.11, `numpy==2.2.6`, `matplotlib==3.10.9`:

```bash
python3.11 blind_baseline_diagnostics.py     # Results 1 and 2, ~2 s
```

```bash
python3.11 window_threshold_scan.py          # Result 3, ~5 s
```

```bash
python3.11 make_overview_figures.py          # Figures 1 and 2
python3.11 make_figures.py                   # Figures 3–7 and supporting visualizations
python3.11 make_figure4.py                   # Figure 10, also needs Pillow
```

```bash
python3.11 make_figure_s1.py                 # Figure S1, <1 s
```

`make_figure_s1.py` reads `si_cluster_permutation_nulls.csv` rather than
rerunning the permutation test, so it needs Environment A only. Run
`leave_one_cluster_out.py` first if that file is absent.

**Environment B** — python 3.11, `rdkit==2026.9.3`, `numpy==2.4.6`,
`pillow==13.0.0`:

```bash
python leave_one_cluster_out.py              # permutation test, ~30 s
```

```bash
python near_duplicate_check.py               # Tanimoto audit, ~5 s
```

```bash
python phase0_rdkit_gate.py                  # formula/stereo reconciliation
```

Every script resolves its inputs relative to its own location, so run them from
this directory and keep the layout flat.

`leave_one_cluster_out.py` computes each quantity twice — once by direct
enumeration and once by a vectorised table lookup — and aborts if the two
disagree on any of 12 checks, including a cross-check that reproduces
leave-one-ligand-out when every ligand is placed in its own cluster.
`blind_baseline_diagnostics.py` likewise regenerates
`table1_pairwise_diagnostics.csv` rather than reading it, so the table cannot
drift from the text.

## Files

| File | What it is |
| --- | --- |
| `kapp2017_IC50_matrix.csv` | The 34 × 6 IC50 matrix, transcribed from Kapp et al. (2017) Tables 1 and 2. Censored values are preserved as such, not imputed. |
| `ligands.csv` | Resolved ligand identities: PubChem CID, formula, InChIKey, SMILES, declared stereocentres and their provenance. |
| `table1_pairwise_diagnostics.csv` | Per-subtype-pair diagnostics for all 15 pairs (regenerated, not hand-entered). |
| `blind_baseline_diagnostics.py` | Results 1 and 2. |
| `window_threshold_scan.py` | Result 3: reproduces the sliding-window control flow and locates the threshold by direct scan rather than by algebra. |
| `leave_one_cluster_out.py` | Leave-one-cluster-out C-index plus the cluster-permutation null. |
| `near_duplicate_check.py` | Duplicate and near-duplicate audit over the ligand set. |
| `phase0_rdkit_gate.py` | Reconciles declared formulas and stereocentres against RDKit. |
| `chen_tiling_crosscheck.py` | Cross-checks the position-independent guarantee `w - stride` against the released tiling data of Chen (2026), pinned to commit `d6d06e4`. Reads nine published split rates; downloads nothing and runs no model. |
| `make_overview_figures.py` | Figures 1 and 2, from the IC50 matrix and the released 4UM9 sequence metadata. |
| `make_figures.py`, `figure_workflows.py` | Figures 3–5, 7–9 and supporting visualizations. The workflow module draws Figure 6 and the curation and scoring workflows. |
| `make_figure4.py`, `render_structure_panel.py` | Figure 10 and its PyMOL structure panel. |
| `LOCO_結果_20261204.txt` | Saved output of the permutation test, including the automatic warnings it emits when a p-value is not interpretable. |
| `CHEN交叉驗證_結果_20261204.txt` | Saved output of the cross-check above. |
| `figure_captions.md` | Figure captions for the ten main-text figures, synchronized with the manuscript. |
| `build_submission_docx.py`, `build_si_bundle.py` | Turn the manuscript Markdown into the submitted DOCX/PDF and the Supporting Information bundle. |
| `fix_table_widths.py` | Sizes each table's columns from what the cells actually hold, so a column of integers is not given the same width as a column of prose. |
| `si_assay_conditions.csv` | Assay conditions for all six subtypes: coating protein, coating concentration, internal standard and reference IC50. Written by `export_si.py`. |
| `si_window_coverage_scan.csv` | Measured and closed-form maximum separation at each of the 350 offsets in the 700/350 tiling, with a column recording agreement. Written by `export_si.py`. |
| `si_cluster_permutation.csv` | Cluster permutation test over five similarity thresholds and both scoring sets, with the null-distribution summary, each null's 5th percentile and the rejection floor. |
| `si_cluster_permutation_nulls.csv` | Every permutation draw behind the test above, as a lossless value-and-count histogram. The one-sided p, the 5th percentile and the mass at zero are all recoverable from it. |
| `make_figure_s1.py`, `figS1_caption.md` | Figure S1 and its caption. The script re-derives each row's statistics from the histogram and prints them, so the figure can be checked against `si_cluster_permutation.csv` without rerunning anything. |
| `MANIFEST_MANUSCRIPT_V1.json(.ots)` | See "Priority timestamp" below. |

## Running the scripts

Every script runs from a clone with no arguments, with the exceptions below, all
of which exit with a message saying what they need:

- `copy_distances.py`, `verify_4um9_contacts.py` and `render_structure_panel.py`
  read 4UM9 coordinates. PDB files are not shipped here -- they are large and
  already public -- so fetch the file first:
  `curl -O https://files.rcsb.org/download/4UM9.pdb` (and a copy at
  `pdb_cache/4UM9.pdb`, which is where `copy_distances.py` looks).
- `interface_span_scan.py` additionally reads seven more structures -- 3NIF,
  3V4V, 4WK2, 4Z7N, 4Z7O, 4Z7Q and 6OM2 -- one per released integrin row, from
  `pdb_cache/`. Fetch them the same way:
  `for id in 3NIF 3V4V 4WK2 4Z7N 4Z7O 4Z7Q 6OM2; do curl -o pdb_cache/$id.pdb https://files.rcsb.org/download/$id.pdb; done`
- `fig4_meta.py` and `interface_span_scan.py` need `--data` pointing at a
  directory holding PSICHIC's `train.csv`, `valid.csv` and `test.csv`. Those are
  that project's files, not ours, and the paper cites where to get them.
- `citation_census.py` queries OpenAlex and Semantic Scholar, so a bare run
  updates `citation_census_cache.json` with whatever the indexes hold today --
  the count grows over time. Pass `--offline` to re-run it against the cached
  retrieval the paper reports.
- `build_submission_docx.py` and `build_si_bundle.py` record how the submitted
  files were built. They read the manuscript and the submission copy derived
  from it, and neither those nor `prepare_submission.py` is published here (see
  `.gitignore`), so in a clone each exits saying so. They are here to document
  the document build, not to reproduce the paper.

`make_manifest.py` is a project-side tool. It covers files that are deliberately
not published here, so in a clone it refuses to write a manifest rather than
write one that silently drops them. That refusal is the correct behaviour.

Regenerated figure files differ from the released ones only in their embedded
creation timestamps. With `/CreationDate` and `/ModDate` stripped from the PDFs
and `%%CreationDate` from the EPS, they are byte-identical.

**Environment C** — python 3.11, `pymol-open-source==3.2.0a0`, `pillow==13.0.0`:

```bash
python3.11 render_structure_panel.py         # fig4a_struct.png, needs 4UM9.pdb
```

This panel is provided as `fig4a_struct.png` because `make_figure4.py` reads it as
an input. A reader without PyMOL, or without the coordinates, can still rebuild
Figure 10 from the saved panel and its annotation coordinates.

Every file the paper cites as Supporting Information is in English: the seven CSV
files, the figure captions, and the figure and table PDFs.

Traditional Chinese remains in three places, and an earlier version of this
paragraph understated the third. (1) In-code comments throughout. (2) Four saved
console logs - the LOCO permutation run, the Chen tiling cross-check, the window
scan, and the residue-numbering verification. (3) **The console output of thirteen
of the twenty-one scripts**, which is what a reader who runs them actually sees;
`chen_tiling_crosscheck.py` is one of them, so its own output is not an English
equivalent of anything. None of this is cited as Supporting Information and nothing
in the paper depends on reading it, but (3) is a real obstacle to anyone checking
the work by running it, and translating it is outstanding. The structured English
equivalents of the first two logs are `si_cluster_permutation.csv` and
`si_window_coverage_scan.csv`.

Neither the working draft of the manuscript nor the submission copy derived
from it is in this repository. The journal's prior-publication policy permits a
preprint only on a recognised preprint server, so the preprint is posted on
ChemRxiv and no copy of the manuscript is kept here.
`MANIFEST_SUBMISSION.json` lists both files by SHA-256, so their
existence on the stamped date can be proven without publishing either.

## Data provenance and licensing

`kapp2017_IC50_matrix.csv` is a transcription of Tables 1 and 2 of:

> Kapp, T. G. et al. A Comprehensive Evaluation of the Activity and Selectivity
> Profile of Ligands for RGD-binding Integrins. *Sci. Rep.* **7**, 39805 (2017).
> DOI [10.1038/srep39805](https://doi.org/10.1038/srep39805)

That article is open access under CC BY 4.0. The original tables are not
published in any machine-readable form; this transcription is redistributed
under the same CC BY 4.0 terms, with attribution to the original authors. Any
transcription error is ours, and the file header records the exact source rows.

The subset printed in the source's first table was transcribed manually by the author;
the remainder was transcribed by an ensemble of independent language-model instances
under majority vote, and the two agree on every cell they share. The matrix has not been
independently adjudicated. The file header records how that check was run, and
`CORRECTIONS.md` records a 2026-12-24 correction to the wording of that header.

`ligands.csv` is assembled from PubChem, which the U.S. National Library of
Medicine places in the public domain.

Code in this repository is MIT licensed; see `LICENSE`. The data files are not covered by
that licence: `kapp2017_IC50_matrix.csv` is CC BY 4.0 as described above, and `ligands.csv`
is public domain. The Zenodo record for this repository is registered under CC BY 4.0, the
more restrictive of the two, so that the attribution owed to Kapp et al. travels with it.

## Priority timestamp

`MANIFEST_MANUSCRIPT_V1.json` lists the SHA-256 of the first complete
manuscript draft and of every script, input table and figure that produces a
number appearing in it. `MANIFEST_MANUSCRIPT_V1.json.ots` is an OpenTimestamps
proof anchoring that manifest to the Bitcoin blockchain.

To verify:

```bash
ots verify MANIFEST_MANUSCRIPT_V1.json.ots
```

This proves only that the listed files existed in exactly their listed form at
the stamped time. It discloses nothing about their contents, and it is not a
claim of correctness.

## Citation

A link to the published paper and its archival DOI will be added here. Until
then, cite the ChemRxiv preprint ([DOI 10.26434/chemrxiv.15013902/v1](https://doi.org/10.26434/chemrxiv.15013902/v1)).
For the code, cite this repository by its commit hash.

Contact: ymchen.bi04g@g2.nctu.edu.tw
