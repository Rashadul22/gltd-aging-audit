# Phase 1 findings and proposed design changes (2026-12-18) - GATE: needs the user's sign-off

Source: results/blinded_coverage_report.md + results/phase1_*.csv (run log logs/run01d_stdout.txt).
Blinding intact: no expression matrix read, no age-expression or age-length statistic computed.

## Engineering fixes made during the run (before any outcome; logged, not post hoc science)
1. Zenodo connection dropped -> obs read column by column with retries and caching.
2. The cellNexus *_sample_metadata files are 50k-cell subsets -> sample-level table built from the full
   census_cell_metadata.2.3.0.parquet (44,016,075 cells, 41,937 samples). No sample has >1 donor/assay/sex/
   disease/tissue/stage value inside it.
3. Pseudobulk row id = sample_id___cell_type, and some sample_ids contain "___" -> split on the LAST "___".
   Join rate went from 0.52 to 1.00. First-run outputs kept in results/_old_20261218_run1/.
4. 3'UTR: GENCODE UTR features overlap the stop codon -> anchored on the last CDS base (3'UTR available for
   13,742 of 15,404 genes, was 552).

## Facts
- Pseudobulk is pre-QC'd: all rows alive, non-empty, not high-mito; 1,761 rows scDblFinder "Unknown".
  cell_type_unified_ensemble has 106 levels, coarse in brain (neuron, glial), fine in blood (cd4 tcm, treg...).
- Inclusion: 244,454 rows / 4,843 donors -> target assays 4,517 -> normal 3,347 -> adult (>=18 y) 2,997 donors
  (93,045 pseudobulk rows). is_primary_data removed nothing.
- Age check: 7,943 rows without age_days; 689 rows where age_days and development_stage differ by >2 y
  (rule needed: exclude or prefer one source).
- Strata with >=25 donors and age span >=30 y: 10x3 = 189 strata (blood 38, lung 27, kidney 28, brain cortex
  regions ~20, liver 9, breast 8); 10x5 = 54; Smart-seq2 = 0 (largest Smart-seq2 stratum: 5 donors, lung).
- Cross-platform overlap at >=25 donors: 33 tissue x cell-type pairs, ALL blood, 10x3 vs 10x5 only
  (~1,000-1,080 vs ~540 donors). No pair with all three platforms.
- In blood, the largest dataset holds ~94% of donors on each platform -> platform is confounded with cohort.
- Brain: "cerebral cortex" 10x3, ~90 donors across 31 datasets, age 29-60 (narrow, old ages missing);
  middle temporal gyrus 46 donors, 1 dataset, age 42-89, ~10,000 neurons per donor; DLPFC 44 donors, 1 dataset.
- Power (donor-level |r| detectable, alpha 0.05, 80% power): n=25 -> 0.54; n=100 -> 0.27; n=540 -> 0.12.
- Length metrics (15,404 genes, all found in GENCODE v44; 14,728 multi-exon): log intron vs log span rho 0.997;
  log intron vs canonical mature length 0.49; mature vs 3'UTR 0.77 -> intron and mature/3'UTR are separable,
  span and intron are not (use one of them).
- GTEx v10: 981 donors, 19,788 RNA-seq samples, 68 tissue labels; AGE brackets 20-29 (84) ... 70-79 (33);
  DTHHRDY 0 = 511, 1 = 35, 2 = 239, 3 = 57, 4 = 120, missing 19; Cramer's V(AGE, DTHHRDY) = 0.21;
  RIN, ischemic time, 3'-bias and intronic-rate metrics present for ~all samples; median 21 tissues per donor.

## Consequences (my recommendation)
1. The Smart-seq2 arm of the "three-platform" core cannot be run on cellNexus/Census: drop it as a primary aim.
   Full-length evidence comes instead from GTEx bulk (full-length TruSeq, with intronic-rate and 3'-bias
   metrics), which is a stronger degradation/capture test anyway.
2. The 10x 3' vs 10x 5' comparison is feasible only in blood immune cell types and is confounded with cohort;
   report it as "platform-and-cohort" contrast, with the per-dataset random-effects model and the smaller
   10x3 blood datasets as a check. It cannot by itself prove a platform effect.
3. Primary novel core becomes: donor-level, within-cell-type GLTD across ~250 10x strata (blood, lung, kidney,
   liver, breast, brain neurons/glia) with donor-resampling inference + intron vs mature vs 3'UTR decomposition
   + normalization-closure tests; MTG/DLPFC neurons as the direct test of the Nature 2025 brain result.
4. GTEx waterfall (Module 4) unchanged and well powered.
