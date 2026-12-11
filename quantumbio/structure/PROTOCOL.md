# Focused terminal-tryptophan comparison

Protocol recorded before running the new calculations, 16 November 2026.

Question: Which differences near the last chain tryptophan remain when we use explicit corresponding sites and change the alignment reference?

Five existing deposited structures: 4GU5 and 4K03 (two entries of fly cryptochrome), 6PU0 (pigeon CRY4), 3CVV (fly 6-4 photolyase with DNA and F0), and 1DNP (E. coli photolyase). The two fly cryptochrome entries are not independent proteins or a controlled light/dark experiment. This is a deliberately small case comparison, not a representative family survey.

Reuse the archived BLOSUM62 pairwise sequence correspondences, retaining their author-residue labels. Match atom names within complete FAD and Trp rings. Verify that the nominated chain sites agree with that sequence mapping. Residues A-D mean positions along an annotated electron-transfer route, not increasing sequence numbers. The E. coli route has three nominated sites, and its endpoint C is not a fourth-site counterpart.

Recalculate proper-rotation Kabsch fits in five common reference frames: the 14 FAD ring atoms, all eligible mapped C-alpha atoms, and cores trimmed at 2, 3 and 4 Angstrom. Exclude every nominated chain site and its +/-2 author-number neighbors from all backbone fitting sets. Use the 3-Angstrom core as the main scaffold comparison. Report retained pair counts, fit residuals and full mapped residuals. A residue-local N/CA/C fit is a separate side-chain-pose diagnostic. It does not compare global positions. Delete each tenth core-anchor subset in turn to measure sensitivity to anchor selection; the resulting range is not a confidence interval.

Measure ring RMSD, centroid displacement, acute plane angle and C-alpha displacement for each mapped chain site. Report chi1 and chi2, internal ring gaps, FAD-to-CG proxy distances and all chain-A protein contacts within 4 Angstrom of each target ring. A contact is not automatically a hydrogen bond.

New exposure calculation: deterministic Shrake-Rupley solvent-accessible area, probe radius 1.4 Angstrom and documented element radii, 3840 Fibonacci points per atom. Repeat with 960 points and a rotated 3840-point mesh. Primary occluders are observed chain-A protein atoms and the selected FAD. Also calculate exposure with all deposited nonwater atoms to reveal shielding by partners or other copies. No crystal symmetry expansion is performed. Report absolute ring and whole-residue area; do not label these relative solvent accessibility or solution-state exposure. Missing atoms and missing chains can affect the result.

Check W/Y graph connectivity at 4, 5, 6 and 8 Angstrom minimum ring-atom cutoffs. These are geometric screening rules, not electron-transfer rate laws. Geometry and exposure are unchanged by rigid alignment; alignment is needed to compare coordinates between structures, not to calculate within-structure distances or surface area.

Validate known rigid transforms against an independent SciPy rotation solution; verify an isolated sphere and an analytically overlapping two-sphere SASA case; reproduce the previous FAD-aligned fly-pigeon ring RMSDs; check distance invariance. Report mesh convergence and input SHA-256 hashes. Preserve source coordinates and full mapping audit in the reproducibility package.

No p-values, machine-learning prediction of yields, or new reaction measurements will be claimed from this small set. Published robin mutation kinetics are distinct evidence and will not be assigned to these pigeon or fly coordinates.

## Exploratory extension after the initial five-entry calculation

The contact analysis identified pigeon Y319 adjacent to W369. The associated primary paper and PDB record identify a same-protein Y319D structure, 6PTZ, absent from the earlier archive. Add 6PTZ as a sixth entry and compare it with 6PU0 using the same frozen measurement definitions. Verify that the deposited SEQRES constructs have equal length and exactly one change, Y319D, before matching common author residue numbers. This is a follow-up prompted by the initial results, not an independent prospective validation. Preserve the newly downloaded raw PDB and its hash.

Extract only the paper's PHR wild-type and Y319D first photoreduction quantum yields (phi1), retaining the reported +/- values without assigning an uncertainty type not verified in the source. Do not equate these photoreduction yields with a spin-specific radical-pair yield, magnetic response, or the robin ET3 assay. The corresponding crystal structures were determined under crystallographic conditions, not the solution measurement conditions. This matched case can test the adequacy of geometric features; it cannot establish a predictive relationship by itself.

Additional numerical diagnostic: leave out each of the 14 FAD fitting atoms in turn and refit, recording terminal RMSD. This assesses sensitivity to a single anchor, not experimental uncertainty.
