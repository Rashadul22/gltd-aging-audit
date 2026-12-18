# Literature notes from user-supplied PDFs (2026-12-18; text extracted to data/raw/literature/text/)

## Preprints.org 202611.0551 v1 - "Older and Younger Splicing Across 49 Human Tissues" (J. Hemming, posted 5 Nov 2026, not peer reviewed)
- Data: GTEx v8 open access (junction counts, gene TPM), recount3 coverage, GENCODE v26.
- Expression-length analysis: per gene log2(TPM + 1) ~ age + sex per tissue; Spearman of age slopes with gene length.
  CNS: negative in all 13 regions, median -0.18 (sex only), -0.17 with RIN + ischaemic time, 12/13 negative with
  cell-composition components. Body: 16 of 36 negative, median +0.03. -> The user's description is CORRECT.
- Main length analysis is different: gene span vs age slope of the exonic-to-intronic coverage contrast, negative in
  12/13 brain regions, "carried by intron length"; persists without ventilator cases and mostly after quality +
  composition adjustment; in body tissues depends on donor set. Controls for exonic/intronic GC, mRNA length,
  intron number and expression in brain (12/13 still negative).
- Coverage shifts towards the 3' end with age in 11/13 brain regions and 21/34 body tissues (sex only); 8/13 and 7/34
  with RIN + ischaemic time.
- Hardy categories used for splicing (QCH model, sex x Hardy cells); RIN, ischaemic time and cause of death NOT
  adjusted in the primary analysis by design. Permutation benchmark uses unconditional age shuffles (author notes
  they do not preserve age-Hardy association). No donor-cluster bootstrap CIs for the length correlations.
- Consequence for us: bulk intron-vs-mature dissection in brain is already partly done (descriptive, TPM scale).
  Our GTEx module stays a reconciliation (counts + TMM, categorical Hardy, joint donor bootstrap, 3'-bias metric).
  Single-cell donor-level work remains not covered by this preprint.

## HCATA - Commun Biol 2025, s42003-025-08845-8 (Human Cell Aging Transcriptome Atlas)
- Full-text search: the words "length", "gene length", "long gene" do not occur in the main text. Supplement not checked.
  -> No gene-length analysis in the article.

## Nature 2025 s41586-025-09435-8 (Jeffries, Yu, ... ageing human brain, snRNA-seq + scWGS)
- Multiple linear regression of genetic/transcriptomic features (gene length, exon length, expression) on expression
  change in ageing neurons; positive correlation of gene length with expression in elderly vs adult neurons; effect
  "driven mostly by gene length, not transcript length"; housekeeping (short) genes, ribosomal and mitochondrial genes
  decrease after ~40 years. Compared age groups (not continuous age, not donor-bootstrap).

## Nature Communications 2025 s41467-025-56623-1 (Lu ... Yu, "Transcriptome size matters for scRNA-seq normalization")
- Count-per-10K normalization ignores true transcriptome-size differences and mis-calls DE genes; proposes CLTS.
- Relevant to Module 2 (closure): cite as support that library-size normalization can create relative shifts.
  Not added to the analysis (not pre-registered); discussion only unless an amendment is approved.

## medRxiv 10.64898/2026.02.15.26346348 (Stokes, Lim, Ali, ... "A network-based atlas of human skeletal muscle aging")
- Bulk muscle; reports "novel interactions between gene length and age"; notes length-imbalance is weak in human muscle
  and reversed in liver in prior work. Must be cited in the introduction as recent bulk evidence.

## Not related
- aa64829-26_cover_letter.pdf is an astronomy cover letter (Gaia DR4); not copied into the project.
