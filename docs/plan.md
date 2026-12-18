# Plan (draft, 2026-12-18) - becomes protocols/protocol_v1.md after Phase 1 sign-off

## Research question (one line)
Inside pure adult human cell types, with the donor as the unit, does age-associated long-gene decline survive
across 10x 3', 10x 5' and Smart-seq2, and is it carried by intron length (transcription) or by mature/3'UTR length,
degradation, composition or normalization closure?

## Design decisions already fixed by Phase 0 facts
1. Single-cell source = cellNexus pseudobulk (Zenodo, counts only, 15,404 genes), read remotely by HTTP range;
   Census API impossible on Windows. Sex/assay ontology/is_primary_data joined from census_sample_metadata.
2. No intronic reads in single-cell data -> mechanism module in single cells uses annotation length metrics
   (intron vs canonical mature vs 3'UTR vs GC% vs isoform count). Intronic/exonic read rates are used only in GTEx
   (SMNTRNRT, SMEXNCRT) and v10 3'-bias metrics (SM3PB*) serve as the degradation detector.
3. GTEx v10 (not v8) for Module 4: more samples + 3'-bias metrics. v8 used only for Stoeger 2022 recovery.
4. Unit = donor pseudobulk per (dataset, donor, assay, tissue, cell type); multi-sample donors summed.

## Phases and gates
- Phase 1 (blinded, metadata only): run scripts/01_blinded_coverage_audit.py -> results/blinded_coverage_report.md.
  STOP for sign-off.
- Phase 2: protocol_v1.md (strata from Phase 1, QC rules, models, Go/Fail rules) + SHA-256 freeze.
- Phase 3: Modules 1-5 as specified by the user's brief, run once.
- Phase 4: decision matrix A/B/C/D.

## Candidate pre-registration choices (to be fixed in protocol_v1.md, not yet frozen)
- Inclusion: disease normal, age >= 18 y, is_primary_data, QC-passed pseudobulk, >= 20 cells per donor unit
  (sensitivity >= 50), stratum >= 15 donors and age span >= 30 y (primary >= 25 if enough strata survive).
- Gene filter: expressed in >= 50% of donor units of the stratum at CPM >= 1; protein-coding + lncRNA reported apart.
- Gene model per stratum: limma-voom / NB-GLM of log-CPM on age (continuous) + sex + log library size
  (+ dataset when pooled); per-dataset fits combined by random-effects meta-analysis.
- GLTD metric: Spearman rho and OLS slope of beta_g on log10(length metric); primary length metric decided
  before freeze (proposal: log10 intron_union for multi-exon genes, joint model with canon_mature, 3'UTR, GC, mean expr).
- Inference: donor cluster bootstrap (2,000) for CIs; 1,000 within-stratum donor-age permutations for p;
  BH-FDR across strata. Gene-level p-values are never primary evidence.
- Fail rule draft: GLTD "present" in a stratum only if the bootstrap 95% CI of the slope excludes 0 AND the
  permutation p < 0.05 after BH; "cross-platform robust" only if same sign with CI excluding 0 on >= 2 platforms.
