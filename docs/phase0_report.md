# Phase 0 report: literature, novelty, data access, environment (2026-12-18)

Blinding status: no expression value and no age statistic was read. Only page text, file listings, file headers
and HDF5/parquet schemas.

## 1. Literature checks

| Item | Status | What was verified |
|---|---|---|
| Stoeger 2022 Nat Aging | not re-read | URL from user; DOI to be verified at write-up |
| Ibanez-Sole 2023 iScience | indexed | bioRxiv 10.1101/2022.07.22.501099; human scRNA lung/pancreas/skin replication |
| Soheili-Nezhad 2024 Trends Genet | indexed | cell.com S0168-9525(24)00027-1 ("Time is ticking faster for long genes in aging") |
| Nature 2025 brain atlas s41586-025-09435-8 | verified (PMC12527935) | long genes maintained/increased in ageing neurons; short housekeeping genes decline |
| PNAS 2026 e2607264123 | abstract verified | Parast, Das, He et al. (Shilatifard lab), PNAS 123(25). Mouse liver/kidney/brain 11 vs 72 wk; reduced transcription, no elongation-rate change; short-gene shift also in human tissue. Full methods NOT read |
| Preprints.org 202611.0551 | NOT ACCESSIBLE | bot protection (Akamai). Search snippet only: GTEx v8, 49 tissues, decade cohorts, recount3 junctions; gene span vs exon/intron coverage-contrast age slope negative in 12/13 brain regions. The user's numbers (rho -0.18, 16/36) are UNVERIFIED by us |
| HCATA Commun Biol s42003-025-08845-8 | NOT ACCESSIBLE | login redirect; gene-length content unknown |
| Phipson, Zappia, Oshlack 2017 F1000Research 6:595 (PMC5428526) | verified | full-length protocols show gene-length detection bias; UMI protocols roughly uniform. Mouse ESC + human PGC/organoid data. No aging test, no donor-level analysis |
| cellNexus preprint 10.64898/2026.04.14.718336 (v3) | DOI confirmed from package source | Shen ... Mangiola 2026 |

Missing from the user's conflict map (must be cited and handled):
- Debes et al. 2023 Nature (s41586-023-05922-y): Pol II elongation speed INCREASES with age in five species
  (intronic coverage of total RNA-seq). Directly conflicts with PNAS 2026 "no elongation change".
- Gyenis et al. 2023 Nature Genetics (PMC9925383): genome-wide Pol II stalling in aged mouse liver, length-dependent.
- PNAS 2024 10.1073/pnas.2416630121 "Gene length could be a critical factor in the aging of the genome".
- Stoeger 2019 bioRxiv 10.1101/691154 (length-driven transcriptome imbalance; precursor of Stoeger 2022).
- bioRxiv 2026 10.64898/2026.06.26.734659 "Causally measuring aging and rejuvenation through transcriptomic damage"
  (GTEx RNA-integrity/aberrant-structure scoring; possible overlap with our degradation module).

Novelty (claim-by-claim, after 7 web searches; NOT a proof of absence):
- Donor-level pseudobulk GLTD inside pure human cell types with donor-resampling CIs: no published test found.
- Within-tissue/cell-type 10x 3' vs 10x 5' vs Smart-seq2 comparison of age-length slopes: none found.
- Intron vs exon vs 3'UTR decomposition inside pure cell types: none found; Debes 2023 and PNAS 2026 use bulk/mouse.
- GTEx waterfall with categorical DTHHRDY + RIN + ischemic time + composition + donor bootstrap: partly done by
  202611.0551 (descriptive). Ours is a reconciliation module, not a novelty claim.
Do before protocol freeze: PubMed + bioRxiv native queries (user, see section 5).

## 2. Single-cell data (verified)
- CZI Census Python API: requires Linux/macOS (official installation page); `tiledbsoma` failed to build here.
  -> Census API is not used. No WSL installed.
- cellNexus pseudobulk: https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1
  11,092,795,685 bytes, CC-BY-4.0, HTTP range requests work (read remotely without full download).
  - X = raw "counts", float64, gzip, chunks (3983, 251); shape 244,454 pseudobulk rows x 15,404 Ensembl genes.
  - No layers (no intronic/unspliced counts). -> intron-vs-exon mechanism must use annotation-level length
    metrics, not intronic reads, in single-cell data. Gene set is pre-filtered to 15,404 genes.
  - obs columns: .aggregated_cells, age_days, alive, assay, atlas_id, cell_annotation_azimuth_l2,
    cell_type_unified_ensemble, count_upper_bound, dataset_id, disease, donor_id, empty_droplet,
    ethnicity_flagging_score, high_mitochondrion, imputed_ethnicity, inferred_distribution, is_immune,
    low_confidence_ethnicity, nfeature_expressed_threshold, sample_id, sample_identifier, scDblFinder.class,
    self_reported_ethnicity, tissue. NO sex, NO development_stage, NO is_primary_data -> join needed.
- Join tables (Nectar object store, prefix
  https://object-store.rc.nectar.org.au/v1/AUTH_06d6e008e3e642da99d806ba3ea629c5/cellNexus-metadata/):
  - census_sample_metadata.2.3.0.parquet (775,844 B, 49,979 rows): sample_id, donor_id, dataset_id, assay,
    development_stage, disease, sex, tissue, is_primary_data, cell_type, ontology IDs.
  - cellnexus_sample_metadata.2.3.0.parquet (1.7 MB): age_days, tissue_groups, QC fields, title, citation.
  - Cell-level census_cell_metadata.2.3.0.parquet (434 MB, 44,016,075 cells) only if per-cell QC is needed.
  - Which metadata version matches the Zenodo pseudobulk (HCA 2024) is checked by join coverage in Phase 1
    (atlas_versions.parquet could not be parsed by pyarrow 19; retry with duckdb).
- Assay labels (Census accepted assays): 10x 3' v2 EFO:0009899, 10x 3' v3 EFO:0009922, 10x 5' v1 EFO:0011025,
  10x 5' v2 EFO:0009900, Smart-seq2 EFO:0008931. Phase 1 matches on ontology ID, not label text.

## 3. GTEx open access (verified by GCS listing and file headers)
Base https://storage.googleapis.com/adult-gtex/
- v10: bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz (0.942 GB);
  ..._gene_tpm.gct.gz (2.257 GB); per-tissue counts in bulk-gex/v10/rna-seq/counts-by-tissue/.
- v8: GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz (0.917 GB), _gene_tpm.gct.gz (1.626 GB).
- annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt: SUBJID SEX AGE DTHHRDY.
- annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt (38 MB): includes SMRIN,
  SMTSISCH, SMCENTER, SMGEBTCH, SMNABTCH, SMTSD, SMAFRZE, SMNTRNRT (intronic rate), SMEXNCRT (exonic rate) and,
  in v10 only, 3'-bias metrics SM3PBMN/SM3PBMD/SM3PB25P/SM3PB75P. -> v10 chosen (direct degradation detector).
- GENCODE version used by GTEx v8/v10: NOT verified (portal is JavaScript-rendered). Check from the GCT gene IDs.

## 4. Annotation
- GENCODE v44 basic GTF: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz
  (29,570,410 B, HTTP 200). v26 (GTEx v8) also reachable. GC% needs the GRCh38 primary-assembly FASTA (~0.9 GB):
  deferred to Phase 1b.

## 5. Environment
Windows 11, 24 threads, RAM 34.1 GB (15.7 GB free at check), H: 87 GB free, C: 129 GB free.
.venv = Anaconda Python + pandas 2.2.3, numpy 2.1.3, scipy 1.15.3, statsmodels 0.14.4, pyarrow 19.0.0, h5py 3.12.1,
plus duckdb, anndata, fsspec, aiohttp. Not installable: tiledbsoma, cellxgene_census.

## 6. Needs the user (browser/Perplexity)
1. Preprints.org 202611.0551: download the PDF into data/raw/literature/ (blocked to automated fetch).
2. HCATA s42003-025-08845-8: full text + supplement; search for "length".
3. PubMed query: ("gene length" OR GLTD OR "long genes") AND (aging OR ageing) AND (pseudobulk OR "single-cell")
   AND 2024:2026[dp]; bioRxiv same terms. Paste titles + DOIs.
4. PNAS 2026 e2607264123 full methods (elongation-rate estimator).
