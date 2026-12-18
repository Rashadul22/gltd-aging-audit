# Pre-registered protocol v1 - Gene-length-dependent transcription decline (GLTD) in human aging

Version 1, written 2026-12-18 after the blinded Phase 1 audit (docs/phase1_findings.md) and before any
age-expression or age-length statistic was computed on real data. Frozen by SHA-256 in logs/hashes.txt.
Any later change is a dated amendment (protocols/protocol_v1_amendments.md) and analyses that it adds are
labelled post hoc. Failed or null pre-registered tests are reported.

## 0. Research question
Inside adult human cell types, with the donor as the unit, does age-associated long-gene decline exist, does it
survive platform (10x 3' vs 10x 5'), normalization and confounder controls, and is it carried by intron length
(transcription) or by mature-transcript / 3'UTR length (decay, capture, degradation)? A GTEx bulk module
reconciles Stoeger 2022, Nature 2025 (brain) and Preprints.org 202611.0551 (not a novelty claim).

Design change from the original brief (approved 2026-12-18): Smart-seq2 has no stratum with >= 15 adult healthy
donors in cellNexus (max 5), so the Smart-seq2 arm is dropped from inference and kept descriptive only.
Full-length evidence comes from GTEx (TruSeq full-length, with intronic-rate and 3'-bias metrics).

## 1. Data (fixed inputs; hashes in logs/hashes.txt)
- D1 cellNexus pseudobulk, Zenodo 10.5281/zenodo.22668580 v10, pseudobulk_se.h5ad (md5 d297ab3e1453c308406c767cb30353de),
  raw counts, 15,404 genes.
- D2 Census cell metadata census_cell_metadata.2.3.0.parquet (cellNexus Nectar store), collapsed per sample_id.
- D3 GTEx v10 open access: GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz, SampleAttributesDS, SubjectPhenotypesDS.
- D4 GENCODE v44 basic GTF; GRCh38 primary assembly FASTA (GENCODE release 44) for GC%.

## 2. Single-cell units and inclusion (Modules 1-3, 5)
1. Pseudobulk row id = sample_id + "___" + label; split on the LAST "___". Labels with a ".N" suffix are
   duplicate rows of the same sample and label: strip the suffix and sum.
2. Assays by ontology ID: 10x 3' v2 EFO:0009899, v3 EFO:0009922 (platform 10x3); 10x 5' v1 EFO:0011025,
   v2 EFO:0009900 (platform 10x5). Smart-seq2 EFO:0008931 descriptive only.
3. disease == "normal"; age_days present and >= 18 x 365.25; exclude samples whose parseable
   development_stage ("NN-year-old") differs from age_days by > 2 years.
4. Exclude rows with scDblFinder.class == "doublet" (none present); keep "Unknown" (sensitivity S6 drops them).
5. Donor unit = sum of counts over all samples of one (dataset_id, donor_id, platform, assay version, tissue,
   label). A donor appearing in two datasets counts as two units only if in different strata; within a stratum
   that pools datasets, a donor_id present in >1 dataset keeps the unit with more cells (the other is dropped).
6. Unit QC: >= 20 aggregated cells and >= 10,000 total counts (sensitivity S1: >= 50 cells).
7. Non-specific labels excluded from the primary set: Unknown, other, immune, progenitor, t, b, cytotoxic,
   muscle (in brain tissues). Coarse brain labels "neuron" and "glial" are kept and described as coarse.
8. Stratum = (tissue, label, platform). Primary strata: >= 25 donor units after QC, age span >= 30 years,
   age SD >= 8 years, >= 5 units of each sex OR single-sex (then sex term dropped).
9. Genes per stratum: protein-coding (GENCODE v44), multi-exon, not on chrY or chrM, XIST excluded,
   CPM >= 1 in >= 50% of units. Strata with < 3,000 such genes are excluded.

## 3. Primary gene model (per stratum)
- Expression: log2-CPM with library-size normalization, prior count 1 (primary, matches prior literature).
- Per gene OLS: log2CPM_g ~ age_decades + sex + log10(total counts) + assay version (if > 1)
  + dataset (fixed effect, if > 1 dataset). beta_g = age coefficient (log2 per decade).
- Length metric (primary): L = log10(intron length) = log10(gene span - union exon length) (rho with span 0.997).
- Primary GLTD statistic per stratum: rho_s = Spearman(beta_g, L) across the stratum's genes.
  Secondary: OLS slope of beta_g on L.
- Inference (unit = donor):
  - 95% CI: donor-cluster bootstrap, B = 1,000, resampling donor units with replacement within dataset;
    the whole pipeline (CPM, gene model, rho) is recomputed; gene filter fixed from the original data.
  - p-value: 1,000 permutations of age among donor units within dataset (and within sex where both present),
    two-sided p = (1 + #|rho_perm| >= |rho_obs|) / 1,001.
  - BH-FDR at q < 0.05 across all primary strata.
  - Gene-level p-values are never used as evidence.
- Stratum classes:
  - DECLINE (GLTD present): rho_s < 0, CI entirely < 0, BH q < 0.05.
  - REVERSE: rho_s > 0, CI entirely > 0, BH q < 0.05.
  - ABSENT: 95% CI entirely within (-0.05, +0.05).
  - INCONCLUSIVE: anything else.
- Pooled datasets: for strata with >= 2 datasets each with >= 10 units, rho per dataset is also combined by
  DerSimonian-Laird random-effects on Fisher z (sensitivity S2; must agree in sign to be called robust).
- Summary across strata: counts per class by tissue and platform; median rho_s per tissue with CI from a
  joint bootstrap that resamples each dataset's donors once and applies the draw to all strata of that
  dataset (donors shared across cell types).

## 4. Module 1 - platform contrast (blood, 10x3 vs 10x5)
- Pairs: blood labels with primary strata on both platforms. Delta = rho_10x5 - rho_10x3, CI from
  independent bootstraps (different cohorts). Described as a platform-and-cohort contrast.
- Sensitivities: S3 common age window (both platforms restricted to the overlapping age range);
  S4 binomial thinning of every unit to the same total counts (the 10th percentile across both platforms);
  S5 version-specific strata (10x3 v2, v3; 10x5 v1, v2) descriptive; S7 ambient leakage: drop genes whose
  mean CPM in any other label of the same tissue and dataset is >= 4x higher than in the stratum's label.
- Platform effect called only if Delta CI excludes 0 in >= 50% of pairs, in the same direction, and survives S3+S4.

## 5. Module 2 - normalization closure
- Re-run every primary stratum under: N1 TMM (edgeR algorithm, reference = unit with upper quartile closest to
  mean); N2 DESeq2 median-of-ratios; N3 invariant-gene size factors (500 genes with lowest CV of log2CPM across
  units, selected without using age); N4 module removal: drop RPS*/RPL*, MT-*, HLA-*, immediate-early genes
  (FOS, FOSB, JUN, JUNB, JUND, EGR1, EGR2, EGR3, IER2, IER3, ATF3, NR4A1, NR4A2, NR4A3, DUSP1, KLF2, KLF4, KLF6,
  ZFP36, HSPA1A, HSPA1B, DNAJB1), CCL*/CXCL*/IL* cytokines, S100A8, S100A9, then re-normalize by library size.
- ERCC spike-ins are absent in D1: absolute scale is not identifiable; stated as a limitation.
- Short-gene-rise vs long-gene-fall: mean beta in the shortest and longest L quintiles under each
  normalization, bootstrap CI.
- Closure-sensitive stratum: class changes (DECLINE -> not DECLINE, or REVERSE -> not REVERSE) under >= 2 of N1-N4.

## 6. Module 3 - mechanism
- Per stratum, OLS of beta_g on z-scored: log10 intron length, log10 canonical mature length, log10 canonical
  3'UTR length, canonical exon GC%, log2 mean CPM, log2 number of transcripts, detection rate. Standardized
  coefficients with donor-bootstrap CI (same draws as section 3).
- Matched pairs: genes in the top intron tertile and bottom mature tertile vs bottom intron tertile and top
  mature tertile, matched 1:1 on mean-expression decile and GC tertile; mean beta difference with bootstrap CI.
- Call per DECLINE stratum:
  - INTRON-DRIVEN: intron coefficient CI < 0, and mature and 3'UTR CIs include 0 or are > 0.
  - MATURE/3'UTR-DRIVEN: mature or 3'UTR coefficient CI < 0, and intron CI includes 0.
  - MIXED: both. UNRESOLVED: neither.

## 7. Module 4 - GTEx v10 waterfall (secondary, reconciliation)
- Tissues: SMAFRZE == "RNASEQ", >= 100 donors, excluding "Cells - *". Genes: protein-coding, multi-exon,
  in GENCODE v44 by stripped Ensembl ID, CPM >= 1 in >= 50% of samples. Expression log2-CPM (TMM as sensitivity).
- Age = bracket midpoint (25, 35, ..., 75) per decade; ordinal sensitivity with bracket as factor (linear contrast).
- Steps (per tissue): W1 age only; W2 + SMRIN + SMTSISCH; W3 + DTHHRDY (categorical, missing as own level)
  + SEX (if both) + SMCENTER (categorical) + expression batch date (SMGEBTCHD as decimal year);
  W4 + composition scores; W5 (sensitivity) W4 + SMNTRNRT + SM3PBMN.
- Composition: brain = canonical markers (neuron SNAP25 SYT1 RBFOX3 GAD1 SLC17A7; astrocyte GFAP AQP4 SLC1A2
  ALDH1L1; oligodendrocyte MBP MOBP PLP1 MOG; microglia CX3CR1 P2RY12 CSF1R C1QB; OPC PDGFRA VCAN OLIG1;
  endothelial CLDN5 FLT1 VWF): score = mean z-scored log2CPM. Other tissues: top 50 markers per label from D1
  pseudobulk of the matching tissue (specificity = mean CPM in label / max mean CPM in other labels), same score.
  Marker genes are removed from the rho computation of W4.
- Statistic per step: rho_t = Spearman(beta_g, L). Fraction of W1 explained at step k = 1 - rho_k / rho_1 with
  donor-bootstrap CI (B = 1,000). Cross-tissue summaries resample donors once and apply to all their tissues.
- CNS: all 13 brain regions; report rho_t at W1-W4 and the W4 neuron-score coefficient; test the brain vs body
  contrast in median rho_t at W1 and W4 with the joint donor bootstrap.

## 8. Module 5 - controls
- P1 (literature recovery, not a hypothesis): W1 rho_t negative in the majority of GTEx body tissues
  (Stoeger 2022); reported whether or not it holds.
- P2 pipeline check: sex genes (RPS4Y1, DDX3Y, UTY, KDM5D vs XIST via unfiltered model) give |t| > 10 for sex in
  every mixed-sex stratum; CDKN2A age beta reported in GTEx tissues and strata where expressed.
- P3 degradation detector: in GTEx, replace age by SMRIN, SMTSISCH and SM3PBMN (one at a time, W3 covariates);
  rho of those coefficients with L and with 3'UTR length must have CI excluding 0 in >= 50% of tissues, else the
  pipeline is declared unable to detect degradation bias and Path B cannot be called.
- Null calibration: one fixed permutation of age (seed 20261218) run through the full classifier; the share of
  DECLINE + REVERSE strata must be <= 10%; otherwise inference is declared anti-conservative and reported.
- Biological contrast: neuron vs glial (MTG, DLPFC, cerebral cortex), and brain vs blood/lung/kidney strata.
- Robustness: leave-one-chromosome-out and leave-out families (RPS/RPL, OR*, COL*, HLA-*, histone genes
  H1-*/H2A*/H2B*/H3*/H4*, synaptic SYN*/SYT*/GRI*/GRM*/CACN*); a DECLINE/REVERSE call is "robust" only if rho
  keeps its sign in every leave-out.

## 9. Sensitivities (all reported; none changes the primary class)
S1 >= 50 cells; S2 random-effects across datasets; S3 common age window; S4 count thinning; S5 assay version;
S6 drop scDblFinder Unknown; S7 ambient-leakage gene removal; S8 span instead of intron; S9 lncRNA genes added.

## 10. Phase 4 decision rules (per tissue / cell-type group)
- Path A (biological, intron-driven): >= 50% of the group's primary strata DECLINE, robust, not closure-
  sensitive, INTRON-DRIVEN, and (blood) same class on 10x3 and 10x5.
- Path B (measurement/degradation): GTEx W2-W3 explain >= 50% of W1 rho (CI of fraction > 0.25) with P3 passed,
  and/or single-cell DECLINE strata are MATURE/3'UTR-DRIVEN or present on 10x3 only with Delta CI excluding 0.
- Path C (closure): >= 50% of DECLINE strata closure-sensitive.
- Path D (hybrid): different paths in different groups, or brain REVERSE/ABSENT with body DECLINE.
- No path: all strata ABSENT/INCONCLUSIVE -> reported as a null with its power (MDE).

## 11. Execution order and freezing
1. Write analysis scripts (scripts/10_* to 16_*).
2. Dry run on permuted ages (seed 20261218) only; fix bugs; no real-age output is produced.
3. Hash all scripts into logs/hashes.txt; then run on real ages once.
4. Any bug found after unblinding: fix, log in amendments with before/after, label results post hoc.
Seeds: 20261218 (+ stratum index). Software: Python 3.13.5, numpy/scipy/pandas/statsmodels versions logged per run.
