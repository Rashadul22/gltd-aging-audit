# Amendments and implementation clarifications to protocol_v1 (each dated; pre-unblinding unless marked)

## A1 - 2026-12-18 (pre-unblinding, written while coding scripts 11-15; no real age statistic computed)
Implementation choices where protocol_v1 was silent or ambiguous. None was chosen after seeing any result.
1. Size factors (TMM reference, median-of-ratios pseudo-reference, invariant-gene set) are computed once on the
   full stratum and kept fixed in bootstrap/permutation replicates, exactly like the gene filter. Per-unit factors
   do not change under resampling; refits are recomputed in every replicate.
2. Age coefficients are computed by the Frisch-Waugh-Lovell identity (weighted for bootstrap multiplicities);
   verified equal to OLS and to row duplication in scripts/tests/test_lib.py.
3. Donor bootstrap draws are generated per dataset from (seed, dataset, b) and shared by every stratum and
   module, so per-tissue medians and neuron-glia differences use aligned replicates (joint bootstrap).
   GTEx draws are over all GTEx donors, shared by all tissues.
4. Permutations: within dataset (x sex when mixed), seed (20261218, spec key, 1).
5. Null calibration uses one fixed permutation (seed key 99) and its own 1,000-permutation p-value.
6. S4 thinning target = 10th percentile of unit totals across both platforms of a label; units below it are
   kept unthinned.
7. S6 drops scDblFinder "Unknown" rows from the affected units (counts rebuilt without them); units falling
   below 10,000 counts are dropped.
8. Ambient rule S7 uses other labels with >= 3 QC-passing units in the same tissue and dataset.
9. GTEx: same sample set in every step of a tissue (samples missing SMRIN, SMTSISCH, SMCENTER or SMGEBTCHD are
   dropped; SMNTRNRT/SM3PBMN missing values set to the tissue median in W5); one sample per donor per tissue.
   Expression batch date SMGEBTCHD is converted to decimal year.
10. GTEx W1 ordinal sensitivity = linear contrast of age-bracket means with centered bracket midpoints.
11. GTEx non-brain composition markers: cellNexus units of the GTEx broad tissue (SMTS) matched by a fixed
    regex table (scripts/14_gtex_waterfall.py TISSUE_MAP); labels with >= 5 QC-passing specific units;
    markers need mean CPM >= 10 in the label. Tissues without a match have no W4/W5 (reported as such).
12. Brain neuron-score check: Spearman rho between gene-wise neuron-score coefficients (W3 covariates + age) and L.
13. Mechanism: genes lacking a canonical 3'UTR or GC value are excluded from the Module 3 regression only.
14. Module 3 call INTRON-DRIVEN requires that neither mature nor 3'UTR coefficient CI is entirely < 0.
15. Brain tissues for the "muscle" exclusion: tissue names matching cortex|gyrus|Brodmann|brain|cerebell|
    hippocamp|caudate nucleus|putamen|thalam|amygdala (not kidney).
16. Software: venv upgraded to statsmodels 0.15.0, pandas 3.1.2, numpy 2.4.6, scipy 1.15.3 (pandas/statsmodels
    incompatibility found in testing).
17. GC% source changed to Ensembl 110 GRCh38 primary-assembly FASTA (identical GRCh38 sequence to GENCODE 44; EBI GENCODE mirror too slow); chromosome names mapped to chr*.

## A2 - 2026-12-18 (pre-unblinding; found in the permuted-age dry run, no real age statistic computed)
1. Module 2: rho is invariant (up to the prior count) to per-unit size factors, because N1-N3 change log-expression
   by a per-unit constant, which shifts every gene's age coefficient by the same amount and leaves the gene ranks
   unchanged (dry run: N0 = N1 = N2 = N3 to 3 decimals). The "class changes under >= 2 of N1-N4" rule therefore
   cannot detect closure. Replaced by: closure-sensitive = (a) class changes under N4 (module removal), OR
   (b) for a DECLINE stratum, the longest-quintile mean beta has CI upper bound >= 0 under >= 2 of N1-N3
   ("short-gene rise, not long-gene fall"). Path C uses this definition. Without spike-ins, (b) is interpretive.
2. P2 sex check: signed t (Y genes higher in males, XIST higher in females) > 4 in every mixed-sex stratum
   (was |t| > 10; dry run on real sex labels showed t = 4.7 in a 26-donor stratum, so 10 tests size, not the pipeline).

## A3 - 2026-12-18 (pre-unblinding; dry-run bug)
Module 3 regression: a feature with zero variance across the stratum's genes (detection rate = 1 for every gene
in deeply sampled neuron strata) is dropped from that stratum's regression and listed in M3_dropped_constant.

## A4 - 2026-12-18 (POST HOC, written AFTER the real run; approved by the user)
Reason: the single-cell null calibration showed |rho| up to 0.43 under a random age, and bootstrap CIs excluded 0 in
25 strata while only 4 survived permutation + BH. GTEx inference was bootstrap-only by protocol. Added analysis,
specified before it is run and reported as POST HOC (scripts/16_gtex_permutation_posthoc.py):
1. Statistic unchanged: rho_t = Spearman(beta_g, log10 intron length) at W1, W3, W4 (same genes, covariates, scores).
2. Null A (primary post hoc): 1,000 permutations of AGE among GTEx donors, one global donor->age map per permutation,
   shared by all tissues (keeps the cross-tissue donor structure). Two-sided p = (1 + #|rho_perm| >= |rho|) / 1,001;
   BH across tissues within each step.
3. Null B (sensitivity): same, but ages permuted only within DTHHRDY category (keeps the age-Hardy association).
4. Brain-minus-body contrast of median rho: p from the same shared permutations.
5. Reading: a tissue "shows GTEx GLTD" post hoc only if rho < 0 and BH q < 0.05 under BOTH nulls.
No other change; the pre-registered results stay as reported.

## A5 - 2026-12-18 (POST HOC, after external review of manuscript v1 by Gemini; user-directed)
Checks added from existing results only, plus one rerun of the A4 statistic (scripts/17, 18):
1. GTEx brain-minus-body contrast on the same 17 body tissues at W1, W3, W4 (null A and B, A4 permutations).
2. W3 covariates on the W4 gene set (marker genes removed), null A, to separate gene-set change from composition.
3. Bootstrap attenuation (bootstrap mean / observed rho) and basic bootstrap intervals; single-cell CDKN2A control;
   REVERSE-strata mechanism; span vs intron rho; per-dataset blood rho; suspension type (cell / nucleus) by tissue.
No pre-registered result or class is changed; all are reported as post hoc.

## A6 - 2026-12-18 (POST HOC, after second external review of manuscript v2; user-directed)
1. Single-cell joint donor-age permutation (scripts/19): P = 10,000; one donor-to-age map per permutation (within
   dataset x sex), shared by all strata of a dataset; per-stratum P and BH q; joint nulls for the blood 10x 5' minus
   10x 3' median rho (17 paired labels) and for tissue x platform medians. Statistic identical to the main run.
2. GTEx W5 permutation (scripts/22): nulls A and B as in A4, W5 covariates, marker-free gene set.
3. Additional file 1 (scripts/23): datasets, strata, tissues, composition markers, feature coefficients.
No pre-registered result or class is changed.
