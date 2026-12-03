# Figure captions

> 由 `make_figures.py` 產生。**不要手改這個檔**，改 `CAPTIONS`。
> ACS 規定 caption 置於圖下方、可脫離正文讀懂；符號對照放圖內不放 caption。

## `fig1_blind_ceiling_distribution`

Figure 1. Receptor-blind C-index over all 6! = 720 orderings of the six subtypes, for the resolvable set (n = 161, left) and the resolvable + directional set (n = 414, right). Each ordering and its reverse sum to C = 1, so each distribution is symmetric about 0.500 and its median is exactly 0.500 (0/720 violations in both panels). The ceiling (solid red) and its mirror (dotted red) are the best and worst values attainable by any rule that never looks at the receptor.

## `fig2_subset_selection_two_axes`

Figure 2. Every subtype pair placed on two axes that must be read together: the mixing index (1 - ligand-blind C) on the abscissa and the number of scorable ligand pairs on the ordinate. Marker shape encodes assay comparability. A pair is usable only outside both shaded regions: below n_min the mixing index is noise, and at mixing = 0 the subset has no discriminative power for any method.

## `fig3_window_threshold`

Figure 3. (a) Which residue pairs of a concatenated alpha-beta integrin enter the model at all, for a 700-residue window advancing in 350-residue steps; the RGD interface contact falls outside every window. (b) Five construct lengths, each against its own threshold: the cutoff is 700 minus the beta-chain MIDAS position, which ranges from 570 to 588 across the family, so the shaded band spans every threshold and the tick on each bar marks that pairing's own. (c) A 50%-overlapping tiling fills (i, j) only when one window contains both indices, so the guaranteed distance is 350 residues, not the 700-residue window width: at i mod 350 = 349 the safe distance collapses to 350. The alpha-chain contact sits inside the first 350 residues for every subtype, so the threshold is set by the beta chain alone and does not depend on the alpha-chain assignment or on beta-chain length.

