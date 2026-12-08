# Ligand-blind ceilings and input-layer blind spots in integrin selectivity benchmarks

**Author:** Teng-Ruei Chen (陳騰瑞)

**Affiliations (the author holds both):**

1. Institute of Bioinformatics and Systems Biology, National Yang Ming Chiao Tung University, Hsinchu 300, Taiwan
2. Krixvon, Taipei 100, Taiwan

**Corresponding author:** luka@krixvon.com

---

## Abstract

On the task of ranking a single ligand across six integrin subtypes, two predictors that read no receptor-specific chemistry already bracket what is achievable: a ligand-only predictor attains a C-index of exactly 0.500 — an identity, not an empirical baseline — while exhaustively enumerating all 720 fixed subtype orderings shows that a predictor reading no ligand information reaches 0.789. Auditing the 34-ligand × 6-subtype IC50 matrix of Kapp et al. (2017) — the most complete single-laboratory reference data for this problem — against these bounds, we find that its αvβ3/αvβ5 subset, the two vitronectin-binding subtypes cilengitide was designed to block, has a ligand-blind ceiling of 1.000: all 23 resolvable pairs point the same way, so no method can beat a constant predictor there and no score on it evidences reading the ligand. A second failure mode occurs at the input layer: when a heterodimeric receptor is concatenated into one sequence, whether the two sides of the RGD site are ever represented together is decided by the α-chain construct length, a parameter with no biological meaning and no documentation, and in the released training data one complex has a ligand interface spanning 769 positions — wider than the 700-residue window itself, so no window at any phase holds it. Neither failure mode raises any warning, and we therefore provide a subset-selection rule based on a sample-size floor and a direction-mixing read-out, a construct-length convention that restores joint coverage of the interface, and a reproducible diagnostic over all 15 subtype pairs.

**Keywords:** benchmark auditing; integrin subtype selectivity; C-index; protein language models; sliding-window featurization; data curation

---

## 1. Introduction

A benchmark is only informative if some methods can fail it and others can pass it. This paper asks, for a dataset that has every property needed to become one, whether that condition would hold — and finds that it does not, for two independent reasons that produce no error message.

The task is receptor subtype selectivity: given one ligand and two closely related receptor subtypes, predict which subtype binds it more tightly. We study it on the integrin family, and we begin with two baselines that read almost nothing.

The first is a **ligand-only** predictor: it sees the ligand and nothing about the receptor, and must therefore assign the same score to every subtype. Under the selectivity framing — same ligand, different subtypes — such a predictor produces no ordering at all, and if ties are scored at one half, its C-index is **exactly 0.500**. This is an algebraic identity, not an estimate; it carries no confidence interval.

The second is a **ligand-blind** predictor: it never sees the ligand, and can only assign one fixed score to each subtype — that is, commit to a single global ordering of the six subtypes. There are 6! = 720 strict orderings, and because any weak ordering scores no better than the best of the strict orderings it refines (Section 3), **enumerating all 720 exhausts the entire method class**. The resulting ceiling is not a sampled estimate and is not subject to a sample-size objection. On the reference matrix it is **0.789**.

The distance between these two numbers is the subject of this paper. A method that claims to understand subtype selectivity must beat both: 0.500 shows it uses the receptor, 0.789 shows it uses the ligand. The second comparison is the one this paper supplies; we are aware of no published evaluation of receptor subtype selectivity that reports an exhaustive ligand-blind ceiling, and Section 6 shows what omitting it can hide.

**Why integrins, and why this matrix.** Integrin αv subtypes share the RGD recognition motif and have highly homologous βI domains; αvβ3 and αvβ5 both bind vitronectin. Selectivity among them is a real pharmacological problem — the clinical failure of cilengitide, a cyclic RGD pentapeptide developed as an αvβ3/αvβ5 antagonist, is frequently discussed in terms of insufficient subtype discrimination [12, 13]. The matrix of Kapp et al. (2017) [1] has the three properties that turn a dataset into a reference benchmark: a single laboratory, a single standardized solid-phase competition assay, and complete coverage of six subtypes. Those are exactly the properties that would make it reusable — and, as we show, exactly the properties that would make the resulting evaluations easy to misread.

**This audit is prospective, not retrospective.** Before writing the sections that follow we checked whether the failure modes we describe have already been committed, by taking a census of everything that cites the matrix. Two independent citation graphs (OpenAlex and Semantic Scholar, retrieved 2026-12-03) return 676 distinct citing works after deduplication. Screening every title and abstract against a deliberately over-inclusive keyword list — machine learning, benchmark, C-index, cross-validation, drug–target interaction, QSAR and twenty-odd others — leaves a handful of computational hits, and reading each one individually, none uses the 34 × 6 matrix as training or evaluation data for a selectivity predictor; they cite it as an experimental reference while docking or simulating a single subtype. The census script, its cached results and the full keyword list are in the repository, so the screen can be re-run and disagreed with. We therefore make no claim that anyone has misused this matrix. The claim is narrower and, we think, more useful: a dataset with these three properties is a benchmark waiting to happen, the two failure modes below are already present in it, and neither would announce itself to whoever uses it first. Its coverage caveat should be stated plainly — citation graphs index preprints unevenly, and a census can only bound what is visible to them.

**Relation to three recent works.** Ye (2026) [2] reports a paired 5-HT2A/5-HT2B evaluation in which docking-score differences carry little information about experimental selectivity on the continuous endpoint (Pearson r = 0.097, 95 % CI 0.020–0.173; Spearman ρ = 0.057, 95 % CI −0.039–0.151, both intervals falling below a practical threshold of |r| = 0.20 declared before the reported comparisons), while binary discrimination at |ΔpX| ≥ 1.0 was left unresolved rather than refuted (AUROC 0.544, 95 % CI 0.427–0.664). Adding docking features to a predictor built from ligand descriptors alone produced no detectable improvement under scaffold cross-validation (ΔRMSE −0.014, 95 % CI −0.037 to 0.007, an interval containing zero and excluding a 0.05 pX gain); adding them to a fingerprint predictor bought a detectable but practically negligible 0.037 pX. Chen (2026) [3] tests eight protein language model backbones and finds that window position matters *where the window cuts context an output depends on* — a conditional conclusion, since with the residue's context held fixed the center-favored effect is absent, leaving only a faint boost of at most 3.4 pp beside the sequence ends — and reports that at a window width of 256 residues, 50 %-overlap tiling separates the partners of 0.8 % of the contacts it tracks. Kim, Kang, and Yoo (2026) [4] show for TAS2R receptors that random splits inflate AUC by up to 0.21 through near-duplicate chemistry, and that restricting the receptor encoding to binding-pocket residues confers no advantage — with the qualification, which they state and we carry forward, that across combinations of representation and input width no ranking among receptor encodings is reproducible, the training fit having saturated at 1.000 throughout.

We cite all three affirmatively; none is contradicted here. What separates them from the present work is not a disagreement but a gap in reach. **None of the three works with a receptor made of two different chains.** Chen's benchmark is built from single sequences drawn from a pre-2024 reviewed-human UniProt set, one target per protein, and Kim's from 23 single-chain class A GPCRs; Ye's receptors are single-chain GPCRs too, but the more basic point there is that the study docks ligands into fixed structures and runs no sequence model at all, so the question of how a sequence is windowed does not arise for it. The cross-chain interface created when a heterodimeric receptor is concatenated into one input sequence is where our second failure mode lives, and it is not reachable from any of their designs. Our debt to Ye is methodological rather than structural: the control ladder, and the practice of reading a result against a practical threshold fixed in advance rather than against statistical significance alone. That work also makes the move we make in the paragraph above — it checks what the literature actually does before characterising it, and concludes that score comparison can be described as an existing practice "but not as a universally established one."

**What this paper does not do.** We do not rank the predictive performance of any method. Ye (2026) ran that comparison on its own paired serotonin benchmark, and repeating the exercise here would add nothing. We do not train a receptor-aware model. We evaluate whether the evaluation itself is decidable.

---

## 2. Data Curation and Definitions

### 2.1 Provenance

The primary data are the 34-ligand × 6-subtype IC50 matrix of Kapp et al. (2017) [1], published under CC BY and reproduced here with attribution. It is printed as two tables, not one: Table 1 carries the 29 unfunctionalized ligands and Table 2 the 5 functionalized ones (F-Galacto-c(RGDfK), c(RGDfK)-Peg-MPA, (Ga)NOPO-c(RGDfK), c(phgisoDGRk)-Peg-MPA and Flucilatide), both over the same six subtypes. We assemble the two into a single matrix and say so here because a reader checking one table will find 29 rows, not 34. The six subtypes are αvβ3, αvβ5, αvβ6, αvβ8, α5β1, and αIIbβ3.

Assay conditions were taken from the Supporting Information of the same paper, which records for each subtype the immobilized competition protein, its coating concentration, the internal standard compound, and that standard's reference value. This SI is load-bearing for Section 5: without it the assay confounding reported there would be undetectable. The underlying assay protocol is attributed by that SI to Frank et al. (2010) [5].

### 2.2 Cell-by-cell verification

All 204 cells were verified individually against the source; this was not a sample. **No cell value was changed.**

One general rule was established during verification and governs the adjudications below:

> The `Ref` column of the source tables identifies the **provenance of the compound**, not the provenance of the number. The table is first-party data from a single standardized ELISA panel run by that laboratory, not a compilation from the cited literature.

This rule is stated explicitly because violating it is what produced our own initial errors (§2.3).

### 2.3 Discrepancy adjudication

Four numerical discrepancies exist between the running text and the tables of the source. Each was adjudicated. **Two are sustained; two initial findings of ours were withdrawn.**

| # | Discrepancy | Adjudication | Basis |
|---|---|---|---|
| 1 | Cyclic peptide αvβ6 range: text upper bound 75 vs. table 121 | **Sustained** | Internal evidence only — the ranges quoted in the same sentence for the other three subtypes agree with the table exactly |
| 2 | NC100717/αvβ5: table 16.7 ± 2.1 vs. text 41 | **Sustained** | 41 ± 2.9 is the unique entry in either table in the 40–42 interval, located at F-Galacto-c(RGDfK)/α5β1 (Table 2) — a row/column transposition. Control: RGD-10's value of 102 in the same sentence matches the table exactly |
| 3 | Eptifibatide/αIIbβ3: table 2.44 ± 0.45 vs. text 2.8 | **Withdrawn** | 2.8 lies within the stated standard deviation; this is not a discrepancy |
| 4 | RTDLDSLRT/αvβ8: text 100 nM | **Withdrawn** | 100 nM is the internal-standard reference value declared in that paper's own Methods, appearing twice, not a value imported from a cited source. An internal standard differing from a measured value is normal (αvβ6: 33 vs. 29.5). Independent corroboration: Meena et al. (2020) [14] list the same 33/100 pair |

We report the two withdrawals rather than silently dropping them. Our initial reading — that all four discrepancies were text errors — was wrong precisely because it violated the rule stated in §2.2: we compared table values against numbers in the cited primary literature, but the values do not come from that literature. Publishing the initial reading would have amounted to an unsupported allegation against a published paper.

### 2.4 Chemical structure curation

**Structure availability.** Of the 34 ligands, **21 have machine-readable structures** (PubChem SMILES with InChIKey) and **13 do not**. We state this explicitly because every structure-based analysis below is restricted to the 21.

The 13 without machine-readable structures were assigned to compound series by name, using a rule list fixed in code before inspection (`SERIES_RULES` in `near_duplicate_check.py`): cyclic RGD pentapeptide (3), peptide–linker conjugate (2), isoDGR mimetic (1), linear peptide (1), RGD imaging tracer (1), **code name — series not resolvable from the name (4)**, unclassified (1). The four code-named compounds are reported as unresolved rather than assigned by guess.

Molecular formula, heavy-atom count, and declared stereocentres were recomputed from the deposited structures and reconciled against the source records.

**Duplicates and near-duplicates.** Over the 21 structures (210 pairs), Morgan fingerprints (radius 2, 2048 bits) give a maximum Tanimoto similarity of **0.882** (GRGDSP/GRGDNP, differing by one residue), a median of 0.196, 3 pairs at ≥0.85, and **17 pairs (8.1 %) at ≥0.70**. No two ligands share an InChIKey skeleton block.

**A silent failure in our own code.** An earlier version of this section reported that Murcko scaffolds have no discriminative power here — that all 21 structures fall into one class because none contains a ring system, and that leave-one-scaffold-out therefore degenerates to leave-all-out. That was wrong, and the manner of the error is the paper's own subject in the first person. Our clustering code wrapped `MurckoScaffoldSmiles` in a bare `except` that substituted an empty string on failure, so every ligand was assigned to a group labelled "no ring system", and the resulting single group was read as a property of the dataset. In fact RDKit 2026.09.3's `Chem.MurckoDecompose` raises `RuntimeError: bad any cast` on every input in our environment, including on cyclohexylphenylacetic acid — a two-ring, non-peptide control — so the failure belonged to the library build and not to the chemistry. Seventeen of the 21 structures contain at least one ring; echistatin contains seven. The code now probes the API against that non-peptide control before use, reports the exception rather than swallowing it, and falls back to an explicit framework implementation.

Computing Bemis–Murcko frameworks that way — iterative removal of terminal acyclic atoms — gives **11 distinct frameworks** over the 21 structures: five GRGDSP-series peptides sharing a proline ring, four cilengitide-family cyclopeptides sharing a cyclic backbone, four acyclic short peptides, and eight singletons. Leave-one-scaffold-out is therefore runnable. At 24 folds, once the 13 ligands without machine-readable structures are each given their own fold, it is a stricter holdout than the similarity clustering below; its results are reported in Section 4.

We also clustered by similarity. Butina clustering at Tanimoto ≥0.7 yields **12 clusters** over the 21 structures, with a largest cluster of 5:

| Size | Members |
|---|---|
| 5 | c(RGDfC), c(RGDfV), **cilengitide**, c(RGDfK), c(RGDyK) |
| 4 | GRGDNP, GRGDSP, GRGDSPK, GRGDTP |
| 3 | GRGDS, RGDS, GRGD |

**Why this matters for our own analysis.** The leave-one-out estimate we report in Section 3 holds out one *ligand*. Holding out c(RGDfK) leaves c(RGDfV), c(RGDyK), c(RGDfC), and cilengitide in the training set — the same near-duplicate mechanism that Kim et al. [4] identify as at least part of the cause of inflation. We therefore ran the cluster-level test on ourselves; results in §3.3.

### 2.5 Definitions and data summary

| Quantity | Value |
|---|---|
| Cells | 204 (34 ligands × 6 subtypes) |
| Right-censored (> 10 000 nM) | **89 / 204 = 43.6 %** |
| Uncensored cells per subtype | αvβ3 25, αvβ5 23, αvβ6 23, αvβ8 10, α5β1 29, αIIbβ3 5 |

Right-censoring is a **measurement ceiling, not an arbitrary cut-off**. The SI records a dilution series running from 20 µM down to 6.4 nM in 1:5 steps, and 50 µL of that series is combined in each well with an equal volume of integrin solution; the highest final concentration a compound reaches is therefore 10 µM. A cell reported as > 10 000 nM is a compound that failed to reach half-maximal inhibition at the highest concentration actually present, not a value truncated by editorial convention. (10 µM is not itself a member of the dilution series — the series runs 20, 4, 0.8, 0.16, 0.032, 0.0064 µM — and the ceiling follows from the two-fold dilution on mixing, not from the series.)

Two properties of the curated matrix follow from this and are relied on below. First, the **largest uncensored value in the whole matrix is 6233 nM**, comfortably below the 10 000 nM censoring threshold; for a directional pair the uncensored side is therefore necessarily the tighter binder, so the direction is certain even though the ratio is bounded only from below. Second, **no cell pair is a true tie** — there is no ligand for which two subtypes carry identical uncensored IC50 values, zero cases out of 161 — so the tie-handling convention of §3.1 is a statement about the method class, not a device that changes any number reported here.

Under the selectivity framing (same ligand, two subtypes), the 34 × C(6,2) = 510 ligand–pair cells partition as:

| Class | Definition | n |
|---|---|---|
| resolvable | neither cell censored | **161** |
| directional | exactly one cell censored (direction certain, ratio bounded below only) | **253** |
| unresolvable | both cells censored | 96 |

The **main analysis is restricted to the 161 resolvable pairs** throughout. Results on the 414 resolvable + directional pairs are reported separately and **must not be compared side by side with the resolvable results**: the scoring sets differ, so the two C-index values are not on a common scale.

---

## 3. Computational Methods

### 3.1 The ligand-blind class and why 720 orderings exhaust it

A ligand-blind predictor assigns one fixed score per subtype and therefore induces one ordering of the six subtypes. We enumerate all 6! = 720 strict orderings and score each on the pair set.

Weak orderings (allowing ties) need not be enumerated separately. Breaking a tie group uniformly at random leaves between-group directions unchanged and gives within-group pairs a one-half chance each, so a weak ordering's expected C-index equals the mean over its strict refinements, which cannot exceed their maximum. Enumerating the strict orderings therefore exhausts the class.

This argument has two boundaries, both of which must be stated:

**(i) Ties must be scored at one half and counted in the denominator.** If tied predictions are instead excluded from the denominator, a weak ordering can exceed every strict ordering by answering only a subset of pairs. Counter-example: with two ligands whose true orders are `C>A>B` and `A>B>C`, the best strict ordering scores 4/6, while the weak ordering `A>B=C` scores 3/4 if B/C pairs may be skipped. We count ties in the denominator throughout.

**(ii) A broader ligand-blind rule could choose a direction per subtype pair independently**, without deriving them from one global ordering. Such rules are not covered by the 720 and can in principle do better, because per-pair majority directions may form a cycle (with three ligands realizing `A>B>C`, `B>C>A`, `C>A>B`, per-pair majority scores 6/9 while no strict ordering exceeds 5/9). We checked this directly on the matrix rather than assuming it away: the 12 pairs with a majority direction in the resolvable set, and the 15 in the resolvable + directional set, are **all simultaneously satisfiable by a single strict ordering** — the optimal one. Relaxing to per-pair decisions therefore does not raise the ceiling here.

### 3.2 Leave-one-out and leave-one-cluster-out

Leave-one-out (LOO) holds out one ligand, re-derives the optimal ordering on the remainder, and scores the held-out ligand's pairs. Leave-one-cluster-out (LOCO) holds out an entire Butina cluster.

In both, **when several orderings tie for optimal on the training fold, the held-out pairs are scored under each and averaged.** Selecting one tied ordering using the held-out data would introduce optimistic bias. Folds containing no scorable pairs are reported as empty rather than dropped silently.

For LOCO, the 21 structurally resolved ligands are clustered as in §2.4 and the 13 without machine-readable structures are each placed in a singleton cluster. **This makes the reported LOCO optimistic**: fewer merges leave more near-neighbours in the training fold, so if any of the 13 is in fact similar to a resolved ligand, the true LOCO can only be lower.

### 3.3 Cluster permutation test

A single LOCO value cannot be interpreted on its own, and reporting one would have been misleading. On this matrix, holding out the Tanimoto ≥0.7 clusters leaves the resolvable C-index completely unchanged (Δ = 0.0000) — which reads as a clean result, but is not evidence. Randomly reassigning cluster membership while preserving the cluster-size distribution, over 2000 permutations, puts **83.7 % of the null Δ values at exactly 0.0000 as well**. Δ = 0 is the normal state of this estimator on this dataset.

We therefore report a permutation test. The null preserves the cluster-size distribution at each threshold and shuffles only the 21 structurally resolved ligands, with the 13 unresolved ones held as singletons — exactly matching how the observed clustering is built. The test is one-sided (we ask whether structure-based clusters depress C more than random ones) with p = (1 + #{Δ_null ≤ Δ_obs}) / (1 + 2000); seed 20261204. Every similarity threshold is reported against its own null, which also answers directly whether the 0.7 threshold was chosen post hoc.

### 3.4 Reproduction of the model indexing logic

The window-coverage results in Section 6 were obtained by reimplementing the control flow and index arithmetic of the released source of PSICHIC [7] (`utils/protein_init.py`, github.com/huankoh/PSICHIC, branch `main` at commit `cc445aa`) and DeepPurpose [6] (`DeepPurpose/utils.py`, github.com/kexinhuang12345/DeepPurpose, branch `master`, file last modified at commit `4036bfc`) and scanning them exhaustively, not by analytic derivation alone. We cite commits rather than line numbers because line numbers drift between releases; the code excerpts in Section 6.1 are verbatim from those commits. The scan covers i = 0–1999 for the closed form, 310 620 (α, β) construct-length combinations for the three-way visibility classification, and 5 477 386 cells for closed-form equivalence across the windowed and non-windowed branches and all boundary lengths.

All scoring is implemented twice — a direct enumeration and a vectorized 720 × 30 lookup — and the two are compared digit-for-digit on 12 configurations, including the consistency check that LOO equals LOCO with every ligand as its own cluster. Execution aborts on any mismatch. All numbers below carry both implementations.

### 3.5 Software

RDKit 2026.09.3 [15] for structure handling, Morgan fingerprints [9], Butina clustering [8], and Bemis–Murcko scaffolds [10]. The analysis and the cheminformatics work ran in two separate Python 3.11.15 environments that were deliberately not merged; exact per-environment package versions are listed once, in the Data and Software Availability section, rather than repeated here. Figure 4 was rendered with the open-source build of PyMOL 3.2.0a0 [17] directly from the deposited coordinates of PDB 4UM9 [16]; the distances annotated on it were computed from those coordinates by `verify_4um9_contacts.py`, not taken from the entry's own annotations. Panel (b) of the same figure is drawn from the released PSICHIC split rather than from RCSB entity sequences, by `fig4_meta.py`. All analyses ran on a single CPU; no GPU was used and no model was executed.

### 3.6 Use of AI tools

Two derivations in this paper were produced with the assistance of an AI coding tool (OpenAI Codex CLI 0.170.0, model `gpt-6.2-sol` at its maximum reasoning setting, 2026-12-03), and this is disclosed here in full because the use was substantive rather than editorial.

Specifically: (a) the symmetric closed form `|i − j| + (min(i, j) mod I) ≤ W − 1` given in §6.2 was proposed by that tool; (b) the generalization of the fill condition to arbitrary window width and stride in §7.2, together with an independent brute-force verification over 6664 (W, I, N) configurations and 5.17 million cells, was carried out by it from a specification containing no code or results of ours.

Three constraints were applied and are reported so the reader can judge the role of the tool:

1. **Every number that enters this manuscript was independently recomputed by local scripts**, which are released with seeds.
2. The two independent reviews returned **zero disagreements** with our analytic forms over the scan ranges stated above; one of them additionally identified an off-by-one error in our own prose (§7.2), which we corrected.
3. The tool's role was confined to independent recomputation and adversarial checking. It performed no data curation, made no inclusion or exclusion decision, and contributed no conclusion.

AI tools are not authors of this work.

---

## 4. Result 1: The ligand-blind ceiling

Enumerating all 720 fixed subtype orderings gives:

| Scoring set | n | Ligand-blind ceiling | Median over 720 | Worst |
|---|---|---|---|---|
| resolvable | 161 | **0.7888** | **0.5000** | 0.2112 |
| resolvable + directional | 414 | **0.8019** | 0.5000 | 0.1981 |

The optimal ordering is `αvβ3 > α5β1 > αvβ5 > αvβ6 > αvβ8 > αIIbβ3`.

The distribution over the 720 orderings is symmetric about 0.500, which follows from reversal symmetry: reversing any ordering maps C to 1 − C. The median is therefore 0.500 by construction, and coincides with the ligand-only identity for a different reason.

**Both baselines must be reported.** A ligand-only method attains exactly 0.500 here, and a method reading no ligand attains up to 0.789. A method claiming to have learned subtype selectivity must exceed both. Current practice compares against the first only — which means a reported C-index of, say, 0.65 is not a modest success but a result below what is achievable without looking at the chemistry at all.

**Leave-one-out.**

| Scoring set | n | In-sample ceiling | **LOO** | Optimal orderings tied |
|---|---|---|---|---|
| resolvable | 161 | 0.7888 | **0.7702** | 4 |
| resolvable + directional | 414 | 0.8019 | **0.8019** | 1 |

Two observations. On 414 pairs the LOO value equals the in-sample ceiling exactly: the optimal ordering is unique and leave-one-out does not change it, indicating that the ordering is a structural property of the data rather than an overfit. On 161 pairs LOO drops by 0.0186, because four orderings tie for optimal — αIIbβ3 has only 10 resolvable pairs, so its position in the ordering barely affects the total.

**Leave-one-cluster-out and the permutation test.** The structure-based cluster holdout gives, against its own permutation null at each threshold. The fold count is the number of held-out groups in total: at Tanimoto ≥0.7 this is 25 — the 12 Butina clusters over the structurally resolved ligands (§2.4) plus the 13 singletons (§3.2) — rising to 34 at ≥0.9, where every ligand is its own fold and LOCO coincides with LOO by construction.

| Tanimoto | Folds | resolvable (n=161) Δ | p | resolvable + directional (n=414) Δ | p |
|---|---|---|---|---|---|
| ≥0.5 | 20 | −0.0093 | 0.192 | **−0.0193** | **0.013** |
| ≥0.6 | 24 | −0.0093 | 0.132 | **−0.0169** | **0.015** |
| ≥0.7 | 25 | ±0.0000 | 0.947 | **−0.0133** | **0.034** |
| ≥0.8 | 28 | ±0.0000 | 0.969 | −0.0036 | 0.305 |
| ≥0.9 | 34 | ±0.0000 | 1.000 | ±0.0000 | 1.000 |

The two scoring sets disagree, and both results are reported.

On the **resolvable** set used for the main analysis, no near-duplicate effect is detectable. The wording is deliberate: the null Δ distribution is heavily discretized with 83.7 % of its mass at exactly zero, so a one-sided p of 0.947 says only that the null is mostly zero too — it is not evidence that the effect is absent, and accepting a null hypothesis would be a fallacy. What the test does establish is a **detection floor**: the 5th percentile of the null sits at 0.0248 for ≥0.5 and at 0.0093 for ≥0.6 and ≥0.7, so a shift of that size or larger would have landed in the rejection region under this null most of the time. That is a property of the null's spread, not a confidence interval for the effect, and we do not claim to have bounded the effect itself — that would need a power analysis we did not run. At ≥0.8 and above the null has 95 % of its mass at zero — the test has no power there, and those rows are listed for completeness only and should not be cited as evidence.

On the **resolvable + directional** set the effect reaches nominal significance at three thresholds (p = 0.0130, 0.0150 and 0.0335 at Tanimoto ≥ 0.5, ≥ 0.6 and ≥ 0.7), and lies in the same direction under a wider null that shuffles all 34 ligands (p = 0.0155). Permutation p-values are reported to four places because they are discrete: with 2000 permutations and the (1 + n_le)/(1 + n_perm) estimator, the attainable values are multiples of 1/2001 ≈ 0.0005, and rounding to three places moves two of these figures across a boundary. **These are nominal p-values and we have not corrected them.** Five Tanimoto thresholds were run on each of the two scoring sets, so ten one-sided tests were performed; a Bonferroni correction at α = 0.05 would require p < 0.005, which none of them meets. We report every threshold and both scoring sets rather than the strongest one, and we draw no conclusion here that rests on a significance verdict: the point of this subsection is the direction and size of the shift and the detection floor underneath it, not whether a p-value clears a line. The mechanism is interpretable: in directional pairs the direction is determined entirely by which cell is censored, and censoring status is strongly correlated within a chemical series, since congeners often fail to register against the same subtype. Holding out a whole cluster therefore removes more of the censoring pattern than a random holdout does. This is itself an aspect of the benchmark's limited discriminative content, and so supports rather than undermines the argument of this paper.

**Leave-one-scaffold-out.** The same test run over Bemis–Murcko frameworks rather than similarity clusters (§2.4) gives a stricter holdout: 24 folds, in which the five GRGDSP-series peptides are held out together, as are the four cilengitide-family cyclopeptides.

| Scoring set | n | LOO | LOSO | Δ | p | null median | null 5th pct | null mass at Δ = 0 |
|---|---|---|---|---|---|---|---|---|
| resolvable | 161 | 0.7702 | 0.7702 | ±0.0000 | 0.941 | ±0.0000 | −0.0093 | 80.0 % |
| resolvable + directional | 414 | 0.8019 | 0.7886 | −0.0133 | 0.052 | −0.0036 | −0.0133 | 41.9 % |

On the resolvable set the conclusion is unchanged: no detectable effect, with the same detection floor of 0.0093 that the cluster test gives. The second row is the more instructive one. Its effect size, −0.0133, is **identical to that of the cluster test at Tanimoto ≥0.7**, yet its one-sided p is 0.052 where the cluster test gives 0.033. Nothing about the data changed; only the grouping did, and with it the size structure of the null. A result that would be reported as significant under one defensible grouping is not significant under another, equally defensible one.

We draw the obvious moral rather than choosing the grouping we prefer: at this sample size the p-value is not a stable summary of this effect, and the detection floor is. Both groupings agree on what matters — that on the resolvable set used for the main analysis, no near-duplicate effect larger than about 0.01 is detectable, and that on the censored-inclusive set an effect of roughly −0.013 is present under either grouping.

> Reporting both groupings is deliberate. Running two and reporting the one that crosses 0.05 is precisely the practice this paper exists to discourage.

---

## 5. Result 2: Subset degeneracy and assay confounding

Restricted to a single subtype pair, a ligand-blind predictor has only two choices, so its ceiling is max(p, 1 − p) where p is the fraction of ligands favouring the first subtype. We define

> **mixing index = 1 − (ligand-blind ceiling)**

as a direct read-out of that ceiling: 0 means every ligand agrees and the subset is degenerate, 0.5 means maximal disagreement.

| Subtype pair | n_res | n_dir | p | Blind C | **Mixing** | Assay conditions |
|---|---|---|---|---|---|---|
| αvβ5 / αIIbβ3 | **2** | 24 | 0.500 | 0.500 | 0.500 | coating protein differs |
| αvβ6 / αIIbβ3 | **2** | 24 | 0.500 | 0.500 | 0.500 | coating protein differs |
| αvβ8 / αIIbβ3 | **2** | 11 | 0.500 | 0.500 | 0.500 | coating protein differs |
| **αvβ5 / αvβ6** | 15 | 16 | 0.600 | 0.600 | **0.400** | vitronectin vs. LAP |
| αvβ3 / αvβ8 | 6 | 23 | 0.667 | 0.667 | 0.333 | vitronectin vs. LAP |
| **αvβ6 / αvβ8** | 10 | 13 | 0.700 | 0.700 | 0.300 | same protein, same coating concentration, same standard compound; **that standard's reference value differs, 33 vs 100 nM** |
| αvβ6 / α5β1 | 21 | 10 | 0.286 | 0.714 | 0.286 | LAP vs. fibronectin |
| αvβ5 / α5β1 | 23 | 6 | 0.261 | 0.739 | 0.261 | vitronectin vs. fibronectin |
| αvβ5 / αvβ8 | **4** | 25 | 0.750 | 0.750 | 0.250 | vitronectin vs. LAP |
| αvβ8 / α5β1 | 8 | 23 | 0.250 | 0.750 | 0.250 | LAP vs. fibronectin |
| αvβ3 / αvβ6 | 17 | 14 | 0.824 | 0.824 | 0.176 | vitronectin vs. LAP |
| αvβ3 / α5β1 | 24 | 6 | 0.917 | 0.917 | 0.083 | vitronectin vs. fibronectin |
| **αvβ3 / αvβ5** | 23 | 2 | 1.000 | 1.000 | **0.000** | same protein, **5× concentration difference** |
| αvβ3 / αIIbβ3 | **2** | 26 | 1.000 | 1.000 | 0.000 | coating protein differs |
| α5β1 / αIIbβ3 | **2** | 30 | 1.000 | 1.000 | 0.000 | coating protein differs |

The last column records only the most salient difference. On the fourth recorded condition — the internal standard's reference value — **no two subtypes agree anywhere in the matrix**: cilengitide is referenced at 0.54, 8 and 15.4 nM for αvβ3, αvβ5 and α5β1; RTDLDSLRT at 33 and 100 nM for αvβ6 and αvβ8; tirofiban at 1.2 nM for αIIbβ3. Since the SI states that every reported IC50 was referenced to its subtype's internal standard, the absolute scale is not shared across columns of this matrix. Our analysis uses only the direction of each within-ligand comparison, which is invariant to a per-subtype rescaling only if that rescaling is monotone and ligand-independent; we assume it is, and flag the assumption in §8.

Four observations follow.

**(a) The αvβ3/αvβ5 subset is degenerate.** All 23 resolvable pairs point the same way, so its ligand-blind ceiling is 1.000: a constant predictor solves it. No method can exceed a constant predictor on this subset, so a score above chance there is not evidence that a method reads the ligand — two methods scoring 0.95 and 0.55 are still cleanly separated, but neither separation nor either score tells you anything about chemistry. It is also the subset a pharmacologically motivated selection is most exposed to: αvβ3 and αvβ5 share vitronectin as a ligand, carry the largest medicinal-chemistry literature of the six, and are the pairing against which cilengitide was developed [12, 13]. Nothing warns that these are the same properties that make the subset undiscriminating.

**(b) No pair is clean enough to separate affinity differences from assay differences.** Three pairs reach a ceiling of 1.000. Two of them involve αIIbβ3 and rest on two resolvable ligands each; the third is the αvβ3/αvβ5 subset of (a), which carries 23. Across the fifteen pairs the ceiling does not order with assay similarity in any simple way, and it is worth stating plainly that this cuts against the obvious reading: αvβ3/αvβ5 is the **only** pair whose two subtypes share an immobilized protein — vitronectin, at 1.0 against 5.0 µg mL⁻¹ — and it has the highest ceiling of all fifteen, while αvβ5/αvβ6, which differs in the coating protein itself, sits near the bottom at 0.600 over 15 ligands. A high ceiling is therefore not a marker of assay mismatch, nor a low one a certificate of cleanliness. The closest thing to a clean control is αvβ6/αvβ8, which shares the immobilized protein, the coating concentration and the internal standard compound. Even there the fourth recorded condition is unmatched — that standard's declared reference value is 33 nM for αvβ6 against 100 nM for αvβ8 (§2.3) — and the pair carries only 10 resolvable ligands, on which a ceiling of 0.700 is a 7-of-10 split that no test would separate from chance. We therefore do not claim that the global 0.789 is free of assay artifact, and we do not claim the converse either. What this matrix supports is the weaker statement that it contains no pair clean enough to tell genuine affinity differences from assay differences — which is itself a reason it cannot settle the question it is used to settle.

**(c) Mixing index alone breaks.** The three pairs with the highest mixing (0.500) all have n_res = 2. Perfect direction mixing over two ligands is noise, not discriminative power. Subset selection must require **both** a sample-size floor and high mixing; using either alone fails in a different direction, since selecting on n alone picks αvβ3/α5β1 (n = 24, mixing 0.083).

**(d) Three pairs have a ceiling of 1.000**, but only one of them (n = 23) is statistically meaningful; the other two have n = 2. Mixing must always be reported with n.

Assay conditions were taken from the source SI (lines 363–404), which tabulates the immobilized protein, its coating concentration, the integrin concentration, and the detection antibody for each of the six subtypes.

---

## 6. Result 3: A construct-length cliff at the input layer

### 6.1 Mechanism

Sequence-based drug–target interaction models bound the protein input in one of two ways, and the difference matters for what follows. One kind imposes a hard maximum and slices whatever exceeds it; §6.2 examines such an implementation, and we make no claim about models we did not read. The other kind does neither: the PSICHIC featurizer that builds the model's protein input has **no** length cap and never truncates the sequence. That is a statement about the featurization path we read — `utils/protein_init.py` in the released repository — and not about every utility shipped alongside it. Instead it runs its protein language model over overlapping windows and assembles the per-residue features and the residue–residue contact map from them. Every residue therefore reaches the downstream network; what the windowing decides is not which residues are present but **which pairs of residues ever have a contact probability computed for them**. We examine one implementation of each kind.

**PSICHIC** processes sequences of length ≤ 700 in a single pass. For longer sequences it allocates a contact probability map of zeros over the full length and fills it window by window, with `interval = 350`:

```python
interval = 350
i = math.ceil(len(seq) / interval)
for s in range(i):
    start = s * interval
    end   = min((s + 2) * interval, len(seq))
```

Each window therefore starts at 350 s and is 700 residues wide, overlapping its neighbour by 350, with the final window clipped to the sequence end; only the diagonal block `[start:end, start:end]` of each window is written back (the overlap region is subsequently halved). The clipping and the early exit when `end` reaches the sequence length do not change which in-range cells are reachable, because a clipped window is a subset of the preceding one. A cell (i, j) is therefore filled **iff** there exists s with `350 s ≤ i` and `j < 350 s + 700`. Residues outside every window do not exist: the token representation is allocated over the full length (`np.zeros((len(seq), dim))`) and the graph is built with `num_nodes = len(seq)`, so the network sees the whole chain. The contact graph also receives unconditional backbone edges at sequence separation 1 and 2, independent of the windows. What a window boundary removes is a *pair*, not a residue — and on a concatenated heterodimer those unconditional backbone edges additionally fuse the C-terminus of the first chain to the N-terminus of the second, an adjacency that does not exist in the complex.

**DeepPurpose** truncates hard at `MAX_SEQ_PROTEIN = 1000`, with no warning and no logging — the sequence is simply sliced. Its transformer path additionally imposes `max_p = 545`, but that limit is applied **after** subword segmentation (`pbpe.process_line(x).split()`), so it counts **BPE tokens, not amino-acid residues**. Only the CNN path's limit of 1000 is a residue count. This distinction must be preserved in any description of the behaviour; the number of residues covered by 545 tokens is not fixed and is not stated in the code.

### 6.2 What 50 % overlap actually guarantees

Taking the best window `s = ⌊i/350⌋`, the fill condition reduces to `j − i < 700 − (i mod 350)`, or in the symmetric closed form

> **|i − j| + (min(i, j) mod 350) ≤ 699**

The two are algebraically equivalent for i ≤ j. We verified them against an exhaustive scan of 5 477 386 cells, covering both the windowed and non-windowed branches and the boundary lengths N = 350, 700, 701, 1050, 1051: **zero disagreements**. The closed form does not reference sequence length and applies only to cells inside the matrix; out-of-range cells are *undefined*, not *unfilled*, and the distinction matters (§6.3).

The maximum safe separation thus depends on where in the sequence the contact sits:

| i mod 350 | Maximum safe separation |
|---|---|
| 0 | 699 |
| 174 | 525 |
| 349 | **350** |

**The position-independent guarantee is 350, not 700.** The value 700 holds only when i is an exact multiple of 350; the mean over one full period of i mod 350 is 524.5. This bound is tight, not conservative: for a sequence of length 701 the windows are [0, 700) and [350, 701), and the cell (349, 699) at separation 350 is filled while (349, 700) at separation 351 is not. **One residue decides it.**

This is the point at which our result departs from Chen (2026) [3]. At a window width of 256 residues, that work measures a 0.8 % split rate under 50 % overlap, and its practical guidance is to overlap tiles *by at least 50 %* while avoiding windows much shorter than 256 residues — a floor with a condition attached, not a claim that 50 % is enough. Two things about that figure limit what it can be asked to do here. It is an empirical statistic over the contact distribution of the sequences it was measured on, each of which is one UniProt entry; and the contacts it counts are not structural contacts but the pairs the model itself predicts with high confidence in full context, which the authors are explicit about — they describe the measurement as self-consistency, "not accuracy against experimental structures." The contact distribution of a concatenated heterodimer is different in both respects, and neither 0.8 % nor any other empirical rate is a guarantee.

**A cross-check on that work's own data.** That an empirical split rate is not a position-independent guarantee can be tested directly against the data of ref 3, with no model run. Its released summary (repository `ccccy666/plm-window-position`, commit `d6d06e4ba87d42b6a7aa49b2e5163a42ba7f8eb8`) reports split rates for nine tiling settings — widths 128, 256 and 384 crossed with non-overlapping, 50 % and 75 % overlap — over the 1178 pairs its contact head predicts confidently in full context across 99 proteins. That work selects those pairs at sequence separation 30–200; we adopted the same range and fixed it before running anything, so nothing below was tuned on the outcome. The splitting rule implemented in that repository, `(i // stride) * stride + w - 1 < j`, is equivalent to the condition of §6.2 and yields the same guarantee, g = w − stride: no pair at separation ≤ g is separated, for any i. (The paper itself states overlap as a percentage and does not use the term *stride*; we use it here because the arithmetic requires naming the step.) Two results follow.

First, across all nine settings there is no counterexample to the guarantee. Exactly one setting has g ≥ 200 and therefore carries a strict zero prediction — width 384 at 75 % overlap, g = 288 — and its observed rate is 0. Two further settings (both g = 192) leave only the 8-residue band (192, 200] available, and are also observed at 0; that is consistent but not decisive. The remaining six settings have g ≤ 128 and all have non-zero rates.

Second, treating the split rate as position-independent produces a contradiction inside that same table. Were the window offset i mod stride uniform and independent of the separation d, every non-overlapping setting would satisfy split rate = E[min(d, w)]/w; since d ≤ 200, the width-256 and width-384 settings would both return E[d]. They return 48.90 and 40.10 (46.86 and 42.18 on structure-verified contacts). Stronger, min(d, 128) ≤ d holds unconditionally, so E[min(d, 128)] ≤ E[d] must hold under that assumption — yet the observed values run the other way, 52.48 against 48.90 and 52.72 against 46.86. This last step assumes nothing whatever about the distribution of d.

Neither observation impugns the measurements of ref 3. They establish what kind of quantity an empirical split rate is: one that carries the position distribution of the proteins it was measured on. The guarantee g = w − stride does not, which is why we state our result in those terms. That work makes the same point in its own terms, and more usefully for us than for itself: its split rate climbs from 14.7 % for contacts separated by 30–60 residues to 52.8 % at 120–150, flat across protein-length quartiles, and it concludes that the rate "is governed by separation relative to W, not by protein length." Our case is that statement carried past the range it was measured over — a separation of 769 against a window of 700. This cross-check runs on one-entry-per-sequence data; it says nothing about the construct-length threshold of §6.3, which is specific to concatenated heterodimers.

### 6.3 The threshold is not one number

**Residue numbering convention.** Two conventions meet here and conflating them costs one residue. All residue positions below are **1-based mature-protein numbering**, with the signal peptide removed. This is also the position within the deposited construct: for every template used in this section, the RCSB `rcsb_polymer_entity_align` record gives a `ref_beg_seq_id` exactly equal to that chain's signal-peptide length plus one (1L5G αv 31 / β3 27; 9CZD αv 31 / β6 22; 6OM2 αv 31 / β8 43; 4WK0 α5 42 / β1 21, against UniProt signal peptides ending at 30, 26, 21, 42, 41 and 20). Construct position therefore equals mature numbering for those four constructs — a fact we checked rather than assumed, and one that does not generalise. The window arithmetic of §6.1 is 0-based, following the Python slicing it reproduces; the conversion is applied exactly once, where the two meet.

**The two residues play different roles.** In an RGD–integrin complex the ligand's Arg and Asp side chains point in opposite directions: the Arg contacts the α-subunit β-propeller, the Asp completes the coordination of the β-subunit MIDAS cation. They are not in contact with each other. We therefore track two positions — `p_α`, the α-chain residue contacting the ligand Arg, and `p_β`, the β-chain MIDAS Asp — **each as its position within the deposited construct**, which equals mature numbering whenever the construct begins at the mature N-terminus but not otherwise (see below) — and the quantity that matters at the input layer is the separation between them once the chains are concatenated:

> separation = (α-chain construct length − p_α) + p_β

**`p_β` is not a constant.** The integrin literature refers to the β-subunit MIDAS aspartate as "Asp119", but that is a naming convention anchored on β3, not the position in every β chain. From UniProt:

| β chain | UniProt | signal peptide | MIDAS Asp (mature) |
|---|---|---|---|
| β1 | P05556 | 1–20 | **130** |
| β3 | P05106 | 1–26 | **119** |
| β5 | P18084 | 1–23 | **122** |
| β6 | P18564 | 1–21 | **119** |
| β8 | P26012 | 1–42 | **112** |

The spread is 18 residues. For β6 and β8 the aspartate is annotated directly as a Mg(II) binding site; for β1, β3 and β5 it is two positions before the first annotated serine of the DXSXS motif.

**When construct position and mature numbering diverge.** The equality asserted above holds for the four templates of this section, but it is a property of those constructs, not a rule. PDB 4UM9 [16] — the αvβ6 ectodomain bound to the RGD motif of proTGF-β3, and the complex shown in Figure 4 — reports `ref_beg_seq_id` = 18 for its β6 entity, that is, the construct begins *inside* the signal peptide, which ends at residue 21. The MIDAS aspartate therefore sits at position **123** of that construct while its mature number is still 119, and the author-assigned residue numbers in the coordinate file follow the construct, not the mature chain. Reading `p_β` off the mature sequence would understate it by four and overstate the threshold by the same amount: the true cutoff for this construct is 700 − 123 = **577**, not 581. Its αv entity is 604 residues, so it misses by 27. We verified both anchors directly from the deposited coordinates rather than from the literature numbering — the αv aspartate by scanning every acidic side chain for a salt bridge to the ligand arginine (Asp218, 2.70 Å, unique below 4 Å; all distances in this paragraph and in Figure 4 come from copy C/D/F, the one the released row uses), and the β6 motif by locating the first coordination shell of the MIDAS metal and walking back from the directly coordinating serine. `verify_4um9_contacts.py` reproduces this and asserts each step.

**Derivation.** The α-chain contact sits in the β-propeller, well inside the first 350 residues, so its 0-based index satisfies ⌊i/350⌋ = 0 and the only window that can contain it is the first, [0, 700). That window contains the β-chain residue if and only if its 0-based index α + p_β − 1 ≤ 699. Hence:

> **the interface is representable if and only if the α-chain construct length does not exceed 700 − p_β.**

The threshold depends on the β chain and on nothing else — not on the β chain's length, and not on `p_α`, provided `p_α` < 350, which the β-propeller architecture guarantees. Across the five β chains above it ranges from **570 (β1) to 588 (β8)**:

| Pairing | `p_β` | Max representable α-chain length |
|---|---|---|
| ·β1 | 130 | **570** |
| ·β5 | 122 | **578** |
| ·β3, ·β6 | 119 | **581** |
| ·β8 | 112 | **588** |

That the threshold is not a single memorable number is the point. A user who learns "keep the α construct under 581" is still wrong for β8 in the safe direction and for β1 in the unsafe one.

**Robustness to the α-chain assignment.** The threshold is insensitive to `p_α`. This matters because `p_α` is the less certain of the two: UniProt annotates a protein-ligand contact for α5 (precursor 262 and 269, mature 221 and 228, consistent with the Q221/D227 reported in the structure of the α5β1 ectodomain) but annotates no such contact for αv. Any value below 350 gives the same threshold, so the conclusions of §6.4 do not depend on resolving it. Only the reported separation does.

**Short β chains.** If the concatenated length is at most 700 the sequence is not windowed at all, so a reviewer will ask whether a short β chain can rescue a long α chain. It cannot, and we verify this by exhaustion rather than by argument. Scanning α from just past the threshold to 1200 against β = 0–500 (310 119 combinations) and classifying three ways:

| Class | Count |
|---|---|
| visible (a genuine exception) | **0** |
| valid but unfilled (residue exists, cell not filled) | 236 458 |
| undefined (β shorter than `p_β`; the residue does not exist) | 73 661 |

The three-way split is necessary: folding *undefined* into *safe* would count out-of-range cells as exceptions and reverse the conclusion. The shortest integrin β-chain construct in our set is 417 residues, far inside the valid region.

### 6.4 Consequences for evaluation

The table below is a statement about **constructs, not about any particular released dataset**: it asks what happens if a user builds each pairing from the full deposited entity sequence of the structure named in the first column. Section 6.5 asks the separate, empirical question of what the released PSICHIC training data actually contains, and the two answers differ.

| Subtype / template | α | β | `p_α` | `p_β` | Concatenated | Separation | Threshold | **Over / under** | PSICHIC | DeepPurpose |
|---|---|---|---|---|---|---|---|---|---|---|
| αvβ3 / 1L5G | 957 | 692 | 218 | 119 | 1649 | 858 | 581 | **+376** | never filled | lost to truncation |
| **αvβ6 / 9CZD** | **605** | 481 | 218 | 119 | 1086 | 506 | 581 | **+24** | never filled | retained |
| **αvβ8 / 6OM2** | **598** | 421 | 218 | **112** | 1019 | 492 | **588** | **+10** | never filled | retained |
| α5β1 / 4WK0 | 452 | 445 | **227** | **130** | 897 | 355 | **570** | −118 | computed | retained |
| Minimal construct | 438 | 417 | 218 | 119 | 855 | 339 | 581 | −143 | computed | retained |

In the PSICHIC column, *never filled* means the contact-map cell for that residue pair is never written, not that the residues are absent — they reach the network either way (§6.1). In the DeepPurpose column, *lost to truncation* means the residues themselves are discarded. Each row carries its own threshold, because each carries its own `p_β`. The αvβ8 row is the clearest case of why a single remembered number is not enough: its threshold is the **highest** of the five at 588, and it still fails — by ten residues.

The αvβ6 and αvβ8 rows are the sharpest numbers in this paper. Their interface separations — 506 and 492 — are **far below the window width of 700**, so a reader checking the obvious quantity concludes they are safe. They are not: each exceeds its own threshold, by 24 and 10 residues respectively. Choosing a slightly shorter PDB template reverses the outcome, and the user has no indication that this parameter is being set.

Three of the four subtypes with experimental structures have an RGD interface cell that is never written, so the contact probability between the two chain-side contacts is identically zero for every construct of that length; one does not. Cross-subtype comparison is therefore not conducted on equal footing, and no warning is produced at any stage.

**This is avoidable.** Switching uniformly to the minimal construct (β-propeller plus βI domain; α = 438, concatenated ≈ 855 residues) restores all four — 438 is below even the lowest threshold in the family, 570 for β1, so the remedy does not require knowing `p_β` for the pairing at hand. We therefore characterize this as an undocumented trap, **not** as a reason these models cannot be applied to integrins. The remedy proposed in [3] — domain-centred windows, recovering 98 % of the edge loss — points the same way and we endorse it.

### 6.5 What the released training data actually contains

Section 6.4 asks what a construct of a given length would do. This section asks what the released data
does, which is a different question with a different answer. We scanned the three PDBBind-2020 splits
distributed with PSICHIC (19 128 rows) for concatenated integrin heterodimers. The dataset labels every
residue with its chain of origin in a parallel `Target_Chain` column, so chain boundaries are read, not
inferred; the protein sequence of each row is the sequence of *resolved* residues in the deposited
structure, which is shorter than the entity sequence wherever the crystal has gaps. Nine αβ instances
across eight rows map to their structures by exact string equality between the row's chain segment and
the chain's resolved sequence. The definition of "resolved" is load-bearing, and the data forces it: a
residue counts if it carries a backbone nitrogen. Requiring merely one atom breaks 3V4V chain A, whose
Ser559 is modelled as CA/C/O only and is absent from the released sequence (582 against 581); requiring a
complete backbone breaks 3V4V chain B, whose C-terminal Cys455 lacks its carbonyl oxygen yet is present
(375 against 374). Only the nitrogen rule reproduces all twenty chain segments exactly. Contacts are ligand heavy-atom to receptor heavy-atom at
≤ 4.5 Å, computed from the deposited coordinates. Five of the eight entries (6OM2, 4WK2, 4Z7N,
4Z7O, 4Z7Q) carry riding hydrogens added during refinement — between 6 700 and 20 300 atoms each —
and these are excluded, which changes five of the counts below by one or two and flips one
nearest-pair result; the ligand of each entry is taken from its RCSB entity
record rather than guessed.

| PDB | Subtype | Ligand | Concatenated | Contacts | Interface span | One window covers span | Nearest-pair shared window |
|---|---|---|---:|---:|---:|---|---|
| 4UM9 | αvβ6 | proTGF-β3 RGD | 1044 | 23 | **769** | **no** | **none** |
| 6OM2 (A/B) | αvβ8 | proTGF-β1 RGD | 1834 | 18 | 571 | **no** | **none** |
| 6OM2 (C/D) | αvβ8 | proTGF-β1 RGD | 1834 | 20 | 611 | **no** | W3 |
| 4WK2 | α5β1 | GRGDSP | 875 | 15 | 479 | yes | W0 |
| 4Z7N | αIIbβ3 | AGDV | 919 | 12 | 514 | yes | W0 |
| 4Z7O | αIIbβ3 | AGDV | 919 | 12 | 514 | yes | W0 |
| 4Z7Q | αIIbβ3 | AGDV-NH2 | 1350 | 12 | 515 | yes | W0 |
| 3NIF | αIIbβ3 | NIF (small molecule) | 1353 | 11 | 514 | yes | W0 |
| 3V4V | α4β7 | 0DU (small molecule) | 1384 | 14 | 555 | **no** | **none** |

**The count of failures depends on a definition nobody states.** Using the two representative residues of
§6.3 — the α-chain aspartate that salt-bridges the ligand arginine and the β-chain MIDAS aspartate — **none**
of the eight instances for which that pair is defined fails, though 4UM9 clears the boundary by exactly zero residues: its β-chain anchor sits at
0-based index 699 and window 0 ends at 699. Using instead each chain's **nearest** ≤ 4.5 Å contact, **three**
fail. In 4UM9 the closest β-chain contact is not the MIDAS aspartate but Glu223 at 2.38 Å, which lands at
concatenated position 800, in window 1, while the α-chain contact at 215 is in window 0 alone; the A/B copy
of 6OM2 pairs Asp218 at 218 with Glu212 at 720; 3V4V pairs 187 and 739, with the same outcome. Using the **whole interface**,
**four** fail. Zero, three or four, from the same data — and the first count is not even defined for all
nine instances, since 3V4V's ligand carries no arginine and its α-side landmark has nothing to transfer
from.

**The same structure gives opposite answers under the two sequence conventions.** Section 6.3
builds 4UM9 from its RCSB entity sequences (the αvβ6 row of the §6.4 table is a
different template, 9CZD): αv is 604 residues, the β6 anchor sits at position 123 of
its entity, the cutoff is 700 − 123 = 577, and the construct exceeds it by 27 — the two anchors land in
different windows. The released split instead carries the *resolved* residues: αv is 589, the same
anchor sits at position 111 of its chain, the cutoff is 700 − 111 = 589, and the construct meets it
exactly — the two anchors share window 0 with nothing to spare. Same PDB entry, same two residues, same
window arithmetic; the outcome is decided by whether unresolved residues are counted. Neither
convention is wrong, and a user downloading a FASTA from RCSB gets the first while a user reading the
released CSV gets the second. `fig4_meta.py` computes both and asserts that they disagree, so that this
contrast cannot silently decay into a transcription error.

This is not a defect of the audit but a property of the object being audited. The MIDAS aspartate is the
conventional β-side landmark in the integrin literature, yet in the eight instances whose ligand
engages the metal it lies 5.3–6.1 Å away and therefore is **not** a contact residue under the standard
4.5 Å criterion: it acts through the metal and a bridging water. The ninth is further evidence that the
landmark is a convention rather than a measurement: 3NIF's ligand is a thiadiazolo-pyrimidinone with no
carboxylate, does not engage the MIDAS metal at all, and leaves that aspartate **12.7 Å** away. A benchmark that reports whether a model "sees the binding site" inherits
this ambiguity in full, and we are aware of no evaluation that states which definition it uses.

**One statement survives every definition** (Figure 4). In 4UM9 the ligand's contact residues span concatenated
positions 147 to 915 — a width of **769 residues, greater than the 700-residue window itself**. No window,
at any phase, contains the whole interface; this is a property of the construct and the window width alone,
independent of which residue one nominates as the anchor. It is also independent of the two sequence
conventions of the previous paragraph: built from the entity sequences the same interface spans positions
150 to 942, a width of **793**, and the three windows that a 1087-residue construct yields cover no more
of it than the two windows of the released 1044-residue one. The two 6OM2 instances span 571 and 611, below
the window width but across a boundary, so for those the outcome is phase-dependent in the sense of §6.2.

**The main result is insensitive to how the ligand is delimited.** The 4UM9 ligand is a synthetic
peptide carrying an N-terminal acetyl group and a C-terminal amide, both deposited as `HETATM`
records. Counting those capping atoms as part of the ligand raises the contact count from 23 to 24 —
the addition is β6 Asp254 at concatenated position 831 — and leaves the span at 147–915 exactly
unchanged, because 831 falls inside it. The 769-residue figure therefore does not depend on this
choice. We report the 23-contact count, which excludes the caps.

Two caveats bound this section. Five of the nine ligands — the four αIIbβ3 entries and 3V4V — are AGDV,
AGDV-NH2 or a small molecule, none carrying an RGD arginine, so for those rows the α-side landmark of §6.3
is a pocket position transferred from a reference structure rather than a contact in that complex, and for
3V4V no such transfer is available at all. Most importantly, **we did not run the model.** Everything above concerns which cells of the contact map are ever written; whether a
missing cell changes a prediction is a separate question that we do not answer, and no claim in this paper
depends on it.

### 6.6 Relation to prior work

| | Chen 2026 [3] | This work |
|---|---|---|
| Proteins | 200 entries from a pre-2024 reviewed-human UniProt set, one target per protein; 99 of them carry the contact analysis | **α and β chains concatenated into one sequence** |
| Models | 8 PLM backbones (7 bidirectional, 1 causal) | PSICHIC / DeepPurpose (downstream DTI) |
| Contacts counted | pairs the model itself predicts confidently in full context, separation 30–200 | **≤ 4.5 Å heavy-atom contacts in deposited coordinates, spanning up to 769** |
| What the number measures | self-consistency of the model under windowing | whether a structurally real contact is ever computed |
| Who sets the window | the practitioner, as tile width and overlap | **700/350 is fixed in the code; the practitioner sets the sequence length instead** |
| On 50 % overlap | 0.8 % split rate at W = 256; guidance is *at least* 50 %, and not much below W = 256 | position-independent guarantee is 350, and one deposited interface is wider than the window itself |

The mechanism by which a window that cuts context changes a protein representation was established by Chen [3], and we do not claim it. Our contribution sits on the other side of the same parameter. That work's own result is that the split rate is governed by contact separation relative to the window width and not by protein length; a concatenated heterodimer drives that ratio past one — not because the receptor is long, but because a construct length chosen for reasons having nothing to do with the model put the two halves of the binding site that far apart.

Kim et al. [4] report two results that bear on ours, and both support it. The second does so more strongly in the form the authors finally give it than in the form their headline numbers suggest.

First, random splits inflate AUC by up to 0.21 relative to Murcko scaffold splits. The figure is measured on their one-hot XGBoost baseline: TAS2R39 moves by 0.210 and TAS2R14 by 0.188, and the broad-selectivity tier mean falls from 0.853 under random splitting to 0.727 under scaffold splitting. The inflation tracks chemical similarity — median nearest-training Tanimoto is 0.66 under random splitting against 0.41 under scaffold splitting, and binned prediction AUC rises from 0.64 for the most novel test compounds to a plateau near 0.95 once a close training analogue is present.

Second, their receptor-encoding results do not establish a ranking at all. With every representation tiled to the same 2560-dimensional input, a residue drawn at random from outside the binding pocket scores 0.735 ± 0.010, against 0.721 ± 0.010 for a single central pocket residue and 0.741 ± 0.004 for the whole pocket mean-pooled: the arbitrary nonpocket residue lands within 0.006 of the pocket it was built as a control for. At each representation's native width the ordering reverses — pocket pooling leads full-sequence pooling by ΔAUC = +0.057 — and the authors draw the consequence themselves: the two ablations use the same data, the same model and the same split, and differ only in whether the receptor-encoder input width is held constant. They withdraw the pocket-aware interpretation that an earlier version of their own work had advanced on the native-width ablation alone. Sweeping seven representations across six input widths, all 42 settings fall in 0.708–0.771 with training AUC at 1.000 in every one of them; the rank correlation against the 2560-dimensional ordering swings between −0.31 and +0.75 as width changes; and the single highest value in the sweep belongs to amino-acid composition at width 32, a representation with no learned model at all. Their conclusion is accordingly not that pocket restriction loses, but that *no ranking of these representations is reproducible* across the settings in which such comparisons are usually made, and that a training fit saturated at 1.000 bounds what a data set of this size can establish about receptor encodings at all. The qualification is already in their abstract: comparisons between receptor representations "are not established by a single setting."

> **Note on three pocket baselines.** 0.721 (one central pocket residue), 0.735 (one random nonpocket residue) and 0.741 (the whole pocket, mean-pooled) all come from the matched-width column of their Table 1. They are not interchangeable with each other, and none is interchangeable with the native-width column, where the same representations order differently; the two single-residue controls were run only at matched width. Quoting any one of them without naming the width condition hides the comparison condition whose neglect led the authors to withdraw a conclusion of their own.

Their finding that *a residue drawn at random from outside the pocket scores as well as the pocket itself, and that no ordering among the encodings survives a change of input width* and our finding that *the two sides of the binding site are never jointly represented while scores are produced regardless* point at the same thing from two sides: evaluations of this kind are not testing whether the model understands the receptor. Two distinctions must be stated. Their receptors are single-chain class A GPCRs; the 23 they model are drawn from the 28 reviewed human TAS2R entries in UniProt, which we checked run from 291 to 338 residues, so neither the 700-residue windowing branch nor the 1000-residue truncation is ever reached, and even two of them concatenated would sit inside a single window. And their result does not carry over to the concatenated setting in the direction a reader might expect. They do not recommend full-sequence pooling over pocket pooling; what they report is that the whole sequence is *as good as* the pocket and that no ordering among the encodings survives a change of input width. On a concatenated heterodimer the encoder is not the variable that matters: the construct is. It is the construct that decides whether the two sides of the binding site are ever represented together at all, and no choice of pooling can recover a contact probability that was never computed.

**On near-duplicates, we applied their mechanism to ourselves** (§3.3, §4). Three points, in order. (i) We ran a cluster permutation test rather than quoting a single hold-out number, and report both scoring sets: no detectable effect on the resolvable set used for the main analysis, with a detection floor of 0.0093; a nominally significant effect on the resolvable + directional set (p = 0.0335 at Tanimoto ≥ 0.7, uncorrected for the ten tests run; §4). (ii) The mechanisms are not the same and should not be conflated: inflation by near-duplicates in Kim et al. operates through a **learned model that, in their words, memorizes the training associations** — they attribute the random-split inflation to similarity leakage "at least in part" — whereas a ligand-blind ceiling has no memory — it selects one global ordering — and the effect we detect in the directional set arises from within-series correlation of censoring status. (iii) It follows that their finding does not apply to our baseline, **but applies in full to a learned model evaluated on this matrix, and that evaluation has not been performed here** (§8).

---

## 7. What a usable selectivity benchmark requires

> **The mixing index is not a new method.** It is a direct reading of the ligand-blind ceiling established in Section 4: mixing = 1 − C_blind. We make no claim that it outperforms any existing metric, and we do not propose it as a method to be benchmarked. The deliverable of this paper is a diagnostic read-out and a checklist, not a new metric.

**Self-assessment against the OECD principles [11].** This is not a QSAR modelling paper, but the ligand-blind ceiling is a fully enumerated model class and the selection rule below is stated generally, so we map it explicitly rather than leaving the reader to do so.

| OECD principle | Correspondence here |
|---|---|
| (1) Defined endpoint | C-index under the selectivity framing, with the scoring set stated explicitly (resolvable n = 161 and resolvable + directional n = 414 reported separately) |
| (2) Unambiguous algorithm | Exhaustive enumeration of 6! = 720 orderings; ties scored at one half and counted in the denominator; the two boundary conditions of §3.1 |
| (3) Defined domain of applicability | See below |
| (4) Goodness-of-fit, robustness, predictivity | The ceiling is an exactly enumerated value, not a fit; robustness is assessed by LOO, LOCO, and a 2000-permutation cluster test reporting detection floors |
| (5) Mechanistic interpretation | The ceiling equals max(p, 1 − p), where p is the fraction of concordant pairs; the mechanism is directional concordance |

For (3), three statements. First, the origin of n_min is given below. Second, the K! enumeration is feasible on a single machine for K ≤ 12: at approximately 0.01 ms per ordering on the present pair set, K = 8 takes 0.4 s, K = 10 takes 37 s, and K = 12 takes 82 min. (This assumes n fixed; in practice n grows with K, so K = 12 should be read as optimistic.) Third, the negative statement: the rule applies to a single panel with a single scoring set and an enumerable number of subtypes, and does not apply across panels, across assay platforms, or for K > 12.

### 7.1 Five recommendations

**1. Select subsets by sample-size floor and direction mixing, not by selectivity fold-change.** The criterion is: *among pairs with n ≥ n_min, take the highest mixing index*. Current practice selects the subset with the largest selectivity ratio, which picks exactly the most directionally concordant — least informative — subset. But mixing alone fails too, as the three highest-mixing pairs here have n = 2. Applying n_min = 10 leaves seven usable pairs on this matrix, with **αvβ5/αvβ6** (n = 15, mixing 0.400) as the main analysis and **αvβ6/αvβ8** (n = 10, mixing 0.300, the closest to matched assay conditions on this matrix — three of the four recorded conditions agree; see §5(b)) as the control.

**Where n_min = 10 comes from.** With mixing = min(k, n − k)/n for k concordant pairs out of n, flipping a single direction label moves mixing by at most 1/n, and this bound is tight. Requiring that one misread direction label perturb mixing by no more than 0.10 gives 1/n ≤ 0.10, hence **n ≥ 10**. The tolerance of 0.10 is a convention, not a quantity derived from the data. Over all 15 pairs the mixing index spans 0–0.500 on this matrix, so 0.10 is one fifth of the largest observed value. We state the range that way deliberately: the narrower 0–0.400 is the range of the seven pairs that survive n ≥ 10, and justifying the threshold by a range that exists only after the threshold has been applied would be circular. A reader preferring a different tolerance reads n_min off the same inequality — 0.05 gives n ≥ 20, which retains four pairs here.

The attainable values of mixing are spaced exactly 1/n apart, which gives the correct reason to reject the three highest-mixing pairs: at n = 2, **mixing can only be 0 or 0.5 — there are no intermediate values** — so the number carries no information. This is a statement about the resolution of the quantity, not about estimation error.

Sensitivity over the observed pair sizes (2, 2, 2, 2, 2, 4, 6, 8, 10, 15, 17, 21, 23, 23, 24):

| n_min | Pairs passing | Main (n = 15) | Control (n = 10) |
|---|---|---|---|
| 5–6 | 9 | ✓ | ✓ |
| 7–8 | 8 | ✓ | ✓ |
| **9–10** | **7** | ✓ | ✓ |
| 11–15 | 6 | ✓ | **✗** |

Both the main analysis and the control survive for n_min in **5–10**; at n_min ≥ 11 the control is excluded. We note that n_min = 9 and n_min = 10 retain exactly the same seven pairs, so the distribution alone does not single out 10 — the justification is the 1/n argument above, not a gap in the data.

**2. Always report both baselines**: the ligand-only identity at 0.500 and the ligand-blind ceiling max(p, 1 − p) for the specific subset in use.

**3. Choose a construct length that lets the interface into the input.** The first part is a hard criterion, the second is bookkeeping.

*(i) Criterion.* Choose the α-chain construct length so that the cross-chain interface satisfies `S = |i − j| + (min(i, j) mod I) < W`. For the integrin RGD interface, i = 218 is fixed by the αv chain and j = α + 119, which for PSICHIC's W = 700, I = 350 gives **α ≤ 580**.

*(ii) Default.* Use the minimal construct (β-propeller plus βI domain, α = 438, concatenated ≈ 855 residues), which restores all four subtypes. Note that the obvious alternative — standardizing on one long construct for comparability — does not solve the problem: it makes all six subtypes fail *consistently*.

*(iii) Bookkeeping.* Record and publish the construct length alongside the random seed. That is traceability, not correctness; (i) is what puts the two interface sides in a common window; whether that changes a prediction is untested here (§8).

**4. Check assay conditions before comparing subtypes.** For pairs whose conditions differ, a median shift in the selectivity ratio cannot be interpreted biologically.

**5. Stratify censored data**: resolvable pairs for the main analysis, directional pairs for direction-consistency checks only, reported separately.

### 7.2 A checklist

Five questions to answer before using any receptor subtype selectivity benchmark.

| # | Question | If the answer is… | What to do |
|---|---|---|---|
| 1 | What is the **ligand-blind ceiling** of your subset? | **= 1.000** → a constant predictor is optimal, so no score on this subset is evidence of ligand-reading | Change subsets. αvβ3/αvβ5 here is exactly this case |
| 2 | What is **n** for that subset? | **< n_min** → high mixing is noise | Apply the sample-size floor before comparing mixing. The three highest-mixing pairs here have n = 2 |
| 3 | Are the **assay conditions identical** for the two subtypes (immobilized protein, coating concentration, internal standard compound, and that standard's reference value)? | Different → the median shift in selectivity ratio is **not** biological | Check the source SI. On this matrix no pair matches on all four; αvβ6/αvβ8 matches on the first three and differs on the fourth (33 vs 100 nM) |
| 4 | How **long** is your receptor sequence, does it trigger truncation or windowing, and what is the **index separation** of the binding site? | **S ≥ W** → that interface cell is **never** written | **Diagnose:** compute `S = \|i − j\| + (min(i, j) mod I)`; **S ≥ W means never fillable**. The check-free safe separation is `W − I`. **Remedy:** shorten the construct until S < W — for integrins the minimal construct (α = 438) suffices, with no change of model. Heterodimers require computing the cross-chain separation specifically |
| 5 | Are you reporting **resolvable or resolvable + directional**? | Different denominators | Report separately; do not compare side by side |

> **Off-by-one.** Generalizing to window width W and stride I (I ≤ W), the condition for a cell to be fillable is `S < W`; equivalently, **`S ≥ W` means never fillable**. Writing this as "S exceeds W" (S > W) is wrong — it omits the entire class S = W, and the sharpest counter-example in this paper belongs to that class: (349, 700) has S = 351 + 349 = 700 = W, which the incorrect form classifies as fillable when it is not. The check-free version: separations ≤ W − I are guaranteed fillable, and the bound is tight ((I − 1, W − 1) is fillable, (I − 1, W) is not); for PSICHIC's W = 700, I = 350 this gives 350.

**If any one of the five is answered wrongly, the benchmark result does not mean what it appears to mean — and no error is raised.**

### 7.3 Two recommendations for data producers

1. **Publish the assay conditions table alongside the IC50 values** — per subtype: competition protein, coating concentration, internal standard compound and its reference value. Kapp et al. did this, in the SI, and that is the only reason the analysis in Section 5 was possible at all. Without it, assay confounding is undetectable.
2. **Report the construct length.** Treat it as an experimental parameter of the same standing as a random seed, because it determines whether the two sides of the binding site are ever jointly represented (Section 6).

---

## 8. Limitations

1. **A single data source.** All results derive from one matrix. The specific ligand-blind ceiling does not extrapolate to other receptor families; the methodology — exhaustive enumeration of the ligand-blind class — does.

2. **The scope of the leave-one-out estimate.** LOO here estimates performance on the same study, the same six-subtype panel, and the same scoring set. It does not validate new subtypes, new assays, or ligands outside the existing chemical series. With four orderings tied for optimal on the 161-pair set, the averaging convention of §3.2 is load-bearing.

3. **Threshold survival is not robustness.** That a given pair passes every n_min threshold shows only that it is eligible. With the scoring protocol and that pair's data fixed, its score is mechanically unchanged — survival is a matter of definition, not evidence. What does change with the threshold is the aggregate and the ranking, and, if a single common blind ordering is fitted, the comparison baseline itself.

4. **The near-duplicate test covers the ligand-blind baseline, not a learned model.** The permutation test of §3.3 characterizes an estimator with no memory. The mechanism Kim et al. [4] describe applies to learned models, and evaluating a learned model on this matrix under cluster-aware splits remains to be done. Until then, no claim is made here about near-duplicate inflation for learned predictors on this benchmark.

5. **The LOCO value is optimistic, but not provably an upper bound.** The 13 ligands without machine-readable structures are held as singleton clusters, which makes each holdout smaller and each training set larger than a fully clustered analysis would. The expected direction is therefore that a complete clustering would lower it. We stop short of calling it a bound: merging clusters also changes which ordering is fitted on the remainder, and a different fitted ordering can move held-out concordance either way.

6. **The extracellular segment of αvβ5 has no experimental structure.** UniProt P18084 appears in the PDB only as entries 7S46, 7S47, and 7S48, all of which are cytoplasmic-tail (residues 743–774) complexes with PAK4. The construct-length analysis of Section 6 therefore cannot cover αvβ5.

7. **No method's predictive performance is evaluated.** This is deliberate. The corresponding comparison on a different target pair — docking-score features against ligand-only baselines on a paired 5-HT2A/5-HT2B set — is what Ye (2026) [2] reported; no such ranking has been run on the integrin matrix, here or elsewhere.

8. **Only two implementations were examined** for input-length behaviour. Other DTI models were not checked.

9. **We did not run any model.** Section 6 establishes which cells of a contact map are never written and which residues are discarded. Whether an unwritten cell measurably changes a prediction is a separate question requiring GPU training runs we did not perform, and no claim in this paper depends on the answer. A reader should not read Section 6 as a demonstration that these models predict integrin selectivity badly; it is a demonstration that an evaluation using them is not comparing subtypes on equal input.

10. **"The binding site" has no single operational definition.** Section 6.5 shows that the number of released training instances whose interface is split by a window boundary is zero, three or four depending on whether one takes two representative residues (zero, and undefined for one instance), each chain's
nearest contact (three), or the whole ≤ 4.5 Å interface (four). We report all three rather than choose; any single number quoted from this paper should carry its definition.

11. **Every IC50 was measured under a cation condition that is not physiological.** The assay buffer is `20 mM Tris-HCl, 150 mM NaCl, 1 mM CaCl2, 1 mM MgCl2, 1 mM MnCl2, pH 7.5, 1% BSA` (SI of ref 1, verbatim), and both the blocking step and the one-hour competition step run in it. Millimolar Mn(II) is a standard additive in solid-phase integrin binding assays and is not an error; the consequence for this work is that the entire matrix reports selectivity under one fixed, uniformly applied activating condition, and nothing here establishes that the direction of a within-ligand comparison is preserved at physiological cation concentrations. That assumption is inherited from the source data, not tested by us. Because the condition is identical across all six subtypes, it does not by itself explain the degeneracy reported in Section 5 — but a reader should not read the ligand-blind ceiling as a statement about selectivity in cells.

---

## 9. Conclusions

Two failure modes, each sufficient on its own to make an integrin subtype selectivity evaluation uninterpretable, operate silently on the reference benchmark for this problem.

The first is that the subset a pharmacologically motivated selection is most exposed to — the one §1's citation census shows nobody has used as a benchmark yet — is degenerate: a constant predictor solves αvβ3/αvβ5 exactly, and across the full matrix a predictor that never sees a ligand reaches 0.789 — a number that is an exhaustively enumerated bound, not a sampled estimate. The second is that the two sides of the binding site may never be represented together, decided by a construct-length parameter whose threshold is set by the β chain's MIDAS position — 570 to 588 across the family — and which two of six subtypes miss by 10 and 24 residues.

Neither produces a warning, and both are correctable: select subsets by sample-size floor and direction mixing rather than selectivity fold-change, and choose a construct length satisfying S < W. We provide the diagnostic for all 15 subtype pairs and the scripts that generate it.

The broader point is the one in the title of Section 7. Before asking whether a method passes a benchmark, it is worth establishing that the benchmark can tell the difference.

---

## Supporting Information

The Supporting Information is available free of charge at [DOI].

Pairwise diagnostics for all 15 subtype pairs (CSV)

Ligand provenance, structural status, and InChIKey for 34 ligands (CSV)

Curated 204-cell IC50 matrix with censoring flags (CSV)

Assay conditions for all six subtypes - coating protein, coating concentration, internal standard and its reference value (CSV)

Window-coverage scan: the position-dependent safe separation under the 700/350 tiling, and the construct-length threshold per subtype (CSV)

Cluster permutation test over five similarity thresholds and both scoring sets, with the null-distribution summary and the detectability floor (CSV)

Figure captions for Figures 1-4, as generated by `make_figures.py` (MD)

---

## Acknowledgments

An AI coding tool (OpenAI Codex CLI) was used during analysis to independently re-derive the window-coverage closed form and its generalization, and to adversarially check the statistical arguments; full details, including the constraints applied and one error it identified in our own text, are given in Section 3.6. AI tools are not authors of this work.

## Funding

This research received no external funding.

## Conflict of Interest

The author is the founder of Krixvon. This work audits public academic benchmarks and open-source models and has no direct commercial relationship to the company's business. The author declares no other competing interests.

## Data and Software Availability

All data and code required to reproduce every number, table, and figure in this paper are available at <https://github.com/luka-krixvon/integrin-benchmark-audit>. On acceptance the same contents will be deposited at Zenodo under a CC BY 4.0 licence and the archival DOI recorded here.

| Asset | Contents |
|---|---|
| `kapp2017_IC50_matrix.csv` | Curated 204-cell matrix with censoring flags |
| `ligands.csv` | Provenance, structural status, InChIKey for all 34 ligands |
| `table1_pairwise_diagnostics.csv` | Complete diagnostics for 15 subtype pairs, both scoring sets |
| `blind_baseline_diagnostics.py` | Ligand-blind enumeration, LOO, four sanity checks |
| `near_duplicate_check.py` | Tanimoto distribution, Murcko degeneracy check, Butina clustering |
| `leave_one_cluster_out.py` | LOCO, cluster permutation test, dual-implementation consistency check |
| `leave_one_scaffold_out.py` | LOSO over Bemis–Murcko frameworks, with the API-failure probe described in §2.4 |
| `window_threshold_scan.py` | Index-logic reproduction, threshold scan, closed-form equivalence |
| `phase0_rdkit_gate.py` | Formula and stereocentre reconciliation against RDKit |
| `chen_tiling_crosscheck.py` | Cross-check of the position-independent guarantee against the released tiling data of ref 3 |
| `citation_census.py` | Census of works citing ref 1, with the keyword screen used in §1; `--offline` re-runs it against the cached retrieval |
| `citation_census_cache.json` | Cached OpenAlex and Semantic Scholar responses, retrieved 2026-12-03 |
| `verify_4um9_contacts.py` | First-hand re-derivation of both interface anchors and of the numbering system of PDB 4UM9, from coordinates and sequence rather than from literature numbering |
| `interface_span_scan.py` | Maps the released integrin rows onto their structures, picks the bound ligand instance, and computes contacts, interface spans and window membership under all three definitions of §6.5 |
| `copy_distances.py` | The four annotated distances of Figure 4a, for both crystallographic copies of 4UM9, with the MIDAS first-shell check that decides which residues coordinate the metal directly |
| `render_structure_panel.py` | PyMOL rendering of Figure 4a, including the screen-space location of each annotated marker |
| `fig4_meta.py` | Resolves 4UM9 as it appears in the released split — chain lengths, anchor positions, contact list, interface span — asserting agreement with `interface_span_scan.py` |
| `make_figure4.py` | Figure 4; reads the panel above and the metadata from `fig4_meta.py`, and self-checks contrast, trim size and raster density before writing |
| `make_figures.py` | Figures 1–3; every number sourced from the above scripts |
| `export_si.py` | Writes the two Supporting Information tables below, re-deriving the position-independent guarantee and the mean safe separation and refusing to write if either drifts |
| `si_assay_conditions.csv` | Coating protein, coating concentration, internal standard and its reference IC50 for all six subtypes |
| `si_window_coverage_scan.csv` | Measured and closed-form safe separation at each of the 350 window offsets, with an agreement column |
| `si_cluster_permutation.csv` | Leave-one-cluster-out C-index, delta against leave-one-ligand, one-sided p, and the null summary at five Tanimoto thresholds for both scoring sets |

Third-party software whose behaviour is analysed in Section 6, pinned to the commits inspected:

| Package | Repository | Branch | Commit |
|---|---|---|---|
| PSICHIC | github.com/huankoh/PSICHIC | `main` | `cc445aa28d044c6212023705208b1a7704a00622` (2026-04-09) |
| DeepPurpose | github.com/kexinhuang12345/DeepPurpose | `master` | `4036bfcd61de69494f3d76283e65632e6c6eb2cf` (last commit touching `DeepPurpose/utils.py`, 2022-11-22) |

Neither package was executed for the results in Section 6; the analysis reimplements their index arithmetic and verifies it exhaustively (§3.4). Other software, recorded per environment because the two were not merged: the analysis and figure scripts ran under Python 3.11.15 with NumPy 2.2.6 and Matplotlib 3.10.9; the cheminformatics scripts ran under Python 3.11.15 with RDKit 2026.09.3 and NumPy 2.4.6. The TOC graphic requires both Matplotlib and Pillow and was produced in the first environment, with Pillow 12.2.0. No result depends on the NumPy difference: the only array operations are exact integer tallies.

The repository also carries `MANIFEST_MANUSCRIPT_V1.json`, which records the SHA-256 digest of the first complete draft of this manuscript and of every script, input table and figure behind a number in it, together with an OpenTimestamps proof (`.ots`) anchoring that manifest to the Bitcoin blockchain. It establishes the date on which those files existed in exactly that form; it is not a claim about their correctness, and subsequent revisions of this manuscript are deliberately outside its scope.

The source matrix is reproduced from Kapp et al. (2017) [1] under CC BY 4.0.

---

## References

[1] Kapp, T. G.; Rechenmacher, F.; Neubauer, S.; Maltsev, O. V.; Cavalcanti-Adam, E. A.; Zarka, R.; Reuning, U.; Notni, J.; Wester, H.-J.; Mas-Moruno, C.; Spatz, J.; Geiger, B.; Kessler, H. A Comprehensive Evaluation of the Activity and Selectivity Profile of Ligands for RGD-Binding Integrins. *Sci. Rep.* **2017**, *7*, 39805. DOI: 10.1038/srep39805.

[2] Ye, S. Can Docking-Score Differences Support 5-HT2A/5-HT2B Subtype-Selectivity Decisions? An Audited Paired Benchmark. *In Silico Pharmacol.* **2026**, *14*, 230. DOI: 10.1007/s40203-026-00745-x.

[3] Chen, Y. When Does Window Position Matter in Protein Language Models? A Controlled Benchmark and Cross-Architecture Taxonomy. *Trans. Mach. Learn. Res.* **2026**. https://openreview.net/forum?id=kEpikXuZfK (accessed 2026-12-04). Code: https://github.com/ccccy666/plm-window-position.

[4] Kim, J.; Kang, K.; Yoo, J. Benchmarking TAS2R Subtype-Selectivity Prediction under Scaffold-Aware Evaluation: A Controlled Analysis of Receptor Representations. *J. Chem. Inf. Model.* **2026**, *66*, 13570–13585. DOI: 10.1021/acs.jcim.6c02473.

[5] Frank, A. O.; Otto, E.; Mas-Moruno, C.; Schiller, H. B.; Marinelli, L.; Cosconati, S.; Bochen, A.; Vossmeyer, D.; Zahn, G.; Stragies, R.; Novellino, E.; Kessler, H. Conformational Control of Integrin-Subtype Selectivity in isoDGR Peptide Motifs: A Biological Switch. *Angew. Chem. Int. Ed.* **2010**, *49* (48), 9278–9281. DOI: 10.1002/anie.201004363.

[6] Huang, K.; Fu, T.; Glass, L. M.; Zitnik, M.; Xiao, C.; Sun, J. DeepPurpose: A Deep Learning Library for Drug–Target Interaction Prediction. *Bioinformatics* **2020**, *36* (22–23), 5545–5547. DOI: 10.1093/bioinformatics/btaa1005.

[7] Koh, H. Y.; Nguyen, A. T. N.; Pan, S.; May, L. T.; Webb, G. I. Physicochemical Graph Neural Network for Learning Protein–Ligand Interaction Fingerprints from Sequence Data. *Nat. Mach. Intell.* **2024**, *6* (6), 673–687. DOI: 10.1038/s42256-024-00847-1.

[8] Butina, D. Unsupervised Data Base Clustering Based on Daylight's Fingerprint and Tanimoto Similarity: A Fast and Automated Way To Cluster Small and Large Data Sets. *J. Chem. Inf. Comput. Sci.* **1999**, *39* (4), 747–750. DOI: 10.1021/ci9803381.

[9] Rogers, D.; Hahn, M. Extended-Connectivity Fingerprints. *J. Chem. Inf. Model.* **2010**, *50* (5), 742–754. DOI: 10.1021/ci100050t.

[10] Bemis, G. W.; Murcko, M. A. The Properties of Known Drugs. 1. Molecular Frameworks. *J. Med. Chem.* **1996**, *39* (15), 2887–2893. DOI: 10.1021/jm9602928.

[11] OECD. *Guidance Document on the Validation of (Quantitative) Structure-Activity Relationship [(Q)SAR] Models*; OECD Series on Testing and Assessment No. 69; OECD Publishing: Paris, **2007**.

[12] Stupp, R.; Hegi, M. E.; Gorlia, T.; Erridge, S. C.; Perry, J.; Hong, Y.-K.; Aldape, K. D.; Lhermitte, B.; Pietsch, T.; Grujicic, D.; et al. Cilengitide Combined with Standard Treatment for Patients with Newly Diagnosed Glioblastoma with Methylated MGMT Promoter (CENTRIC EORTC 26071-22072 Study): A Multicentre, Randomised, Open-Label, Phase 3 Trial. *Lancet Oncol.* **2014**, *15* (10), 1100–1108. DOI: 10.1016/S1470-2045(14)70379-1.

[13] Mas-Moruno, C.; Rechenmacher, F.; Kessler, H. Cilengitide: The First Anti-Angiogenic Small Molecule Drug Candidate. Design, Synthesis and Clinical Evaluation. *Anti-Cancer Agents Med. Chem.* **2010**, *10* (10), 753–768. DOI: 10.2174/187152010794728639.

[14] Meena, C. L.; Singh, D.; Weinmüller, M.; Reichart, F.; Dangi, A.; Marelli, U. K.; Zahler, S.; Sanjayan, G. J. Novel Cilengitide-Based Cyclic RGD Peptides as αvβ3 Integrin Inhibitors. *Bioorg. Med. Chem. Lett.* **2020**, *30* (8), 127039. DOI: 10.1016/j.bmcl.2020.127039.

[15] RDKit: Open-Source Cheminformatics. https://www.rdkit.org (release 2026.09.3).

[16] Dong, X.; Hudson, N. E.; Lu, C.; Springer, T. A. Structural Determinants of Integrin β-Subunit Specificity for Latent TGF-β. *Nat. Struct. Mol. Biol.* **2014**, *21* (12), 1091–1096. DOI: 10.1038/nsmb.2905.

[17] The PyMOL Molecular Graphics System, open-source build, version 3.2.0a0. https://github.com/schrodinger/pymol-open-source.

---

## Figures

**Figure 1.** Distribution of C-index over all 720 fixed subtype orderings. (a) resolvable pairs, n = 161; (b) resolvable + directional pairs, n = 414. Each panel marks 0.500 — simultaneously the ligand-only identity and, by reversal symmetry, the distribution median — together with that panel's ceiling (0.7888 and 0.8019) and its mirror image. The two panels' ceilings are not directly comparable; the scoring sets differ.

**Figure 2.** Subset selection requires two criteria. Mixing index (x) against number of resolvable pairs (y) for all 15 subtype pairs; marker shape and color encode assay-condition differences. The n_min = 10 threshold line and the two failure regions are drawn: below, where high mixing is noise; to the left, where the subset is degenerate and a constant predictor suffices. Labelled: αvβ5/αvβ6 (main analysis), αvβ6/αvβ8 (control), αvβ3/αvβ5 (degenerate). All five pairs involving αIIbβ3 have n = 2 and fall into two coincident groups, three at (0.500, 2) and two at (0.000, 2); both groups are annotated on the figure.

**Figure 3.** The construct-length cliff. (a) Sliding-window coverage mask for the 1086-residue αvβ6 concatenation, with the interface cell (217, 723) marked outside every window's diagonal block. (b) α-chain construct length for five templates as horizontal bars, each against **its own** threshold (700 − `p_β`; 581, 581, 588, 570, 581), with the distance annotated (+376 / +24 / +10 / −118 / −143). (c) The safe-separation line j − i ≤ 699 − (i mod 350), read at i = 217 as 482, with the five templates' interface separations overlaid: 506 and 492 are both far below the window width of 700 yet both above the line.

**Figure 4.** The ligand interface of a deposited integrin complex is wider than the featurization window itself. (a) The αvβ6 headpiece bound to the RGD motif of proTGF-β3 (PDB 4UM9, 2.50 Å, copy C/D/F) [16]; the ligand is the synthetic peptide Ac-HGRGDLGRLKK-NH2, mapped by the entry to UniProt P10600 residues 259-269. The ligand bridges both chains: its Arg forms a salt bridge with αv Asp218 (2.7 Å) and its Asp completes the coordination sphere of the β6 MIDAS Mg(II) (2.13 Å), with only 6.97 Å between the two ligand Cα atoms. The two chain-side anchors (spheres) are 20.22 Å apart, Cα to Cα (black dashes). Asp119 is the first residue of the beta-chain DXSXS motif; it reaches the metal through a bridging water at 3.55 Å, whereas Ser121 and Glu219 coordinate it directly — Ser123, the motif's second serine, does not, at 3.38 Å — so taking Asp119 as the beta-side anchor is the choice most favourable to the model. All distances were computed from the deposited coordinates of this copy; the other copy (A/B/E) differs by up to 0.14 A. (b) The same complex as it appears in the released PSICHIC PDBBind-2020 training split, where each chain is its sequence of resolved residues (αv 589 aa + β6 455 aa = 1044 aa, not the longer RCSB entity sequences used in the table of §6.4). Ticks mark the 23 receptor residues within 4.5 Å of the ligand; they span positions 147-915, a width of **769 residues**. The protein language model is run over 700-residue windows advancing in 350-residue steps, giving this construct the two windows shown. 769 > 700, so no window at any phase contains the whole interface, and the contact-map cell of any residue pair that shares no window is never written. The two anchors of panel (a) (circles) both fall in window 0, the β6 one by a single residue — which is why the number of affected instances depends on whether one takes two landmark residues, each chain's nearest contact, or the whole interface (§6.5).

**TOC graphic.** Supplied separately as `toc_graphic.tif` (975 × 525 px at 300 dpi, i.e. 3.25 × 1.75 in) with an EPS companion, `toc_graphic.eps`. Sans-serif throughout at ≥ 6 pt; it is not reused from any in-text figure.
