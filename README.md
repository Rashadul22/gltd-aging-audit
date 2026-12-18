# Age-associated long-gene expression decline in human cell types: a pre-registered donor-level audit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25392480.svg)](https://doi.org/10.5281/zenodo.25392480)

Code, frozen protocol, amendments, SHA-256 hashes, results and manuscript source for:

> Islam MR. *A pre-registered donor-level analysis finds no consistent age-associated decline of long-gene
> expression across human cell types.* (manuscript under submission)

## What this repository contains

| Folder | Content |
|---|---|
| `protocols/` | `protocol_v1.md` (frozen before any age statistic was computed) and `protocol_v1_amendments.md` (A1-A3 before the main run; A4-A6 post hoc, labelled) |
| `logs/hashes.txt` | SHA-256 of the protocol, amendments, scripts and result files, in the order they were frozen or produced |
| `logs/` | Run logs of every analysis step (dry runs on permuted ages, the single real run, post hoc runs) |
| `scripts/` | All analysis code, numbered in run order; `scripts/figures/` draws the figures |
| `results/` | Result tables (per stratum, per tissue, permutation nulls); `dryrun/` holds the dry run on permuted ages |
| `docs/` | Data audit, blinded coverage report, decision record, claims ledger (every number in the paper traced to a file) |
| `paper/` | LaTeX source, figures, Additional file 1 (`paper/supplement/additional_file_1.xlsx`) |

No raw data are included. All inputs are open access and are downloaded by the scripts.

## Data sources (all open access)

- cellNexus pseudobulk counts, Zenodo, https://doi.org/10.5281/zenodo.22668580 (CC BY 4.0), with the cellNexus /
  CZ CELLxGENE Census cell metadata (`census_cell_metadata.2.3.0.parquet`).
- GTEx v10 open-access gene read counts, sample attributes and subject phenotypes (https://gtexportal.org).
- GENCODE v44 basic annotation.

## Order of work

1. `01_blinded_coverage_audit.py`: coverage and power from metadata only (no expression values read).
2. Protocol frozen (`protocols/protocol_v1.md`, hashes in `logs/hashes.txt`).
3. `10*`: download inputs; `11_build_units.py`: donor-level pseudobulk units; `12_gene_features.py`: gene features.
4. `13_singlecell_analysis.py`, `14_gtex_waterfall.py`, `15_summary_decision.py`: dry run on permuted ages
   (`--dry-run`), then the single run on real ages.
5. Post hoc (labelled): `16` GTEx permutation null (A4); `17`, `18` checks (A5); `19`, `22`, `23` (A6).
6. `20_claims_ledger.py`, `21_table1.py`, `scripts/figures/*.py`: claims ledger, table and figures.

## Reproduce

Python 3.13 (tested on Windows 11, CPU only, 34 GB RAM). Install `requirements.txt`, then run the scripts in the
order above from the repository root, for example:

```
python -I scripts/13_singlecell_analysis.py --dry-run
python -I scripts/13_singlecell_analysis.py
```

Raw inputs need about 18 GB of disk. The main single-cell run took about 6 minutes with 20 worker processes.

To check that a file is the frozen version, compare `sha256sum <file>` with its line in `logs/hashes.txt`.

## Licence

Code: MIT (see `LICENSE`). Text, protocol, results and figures: CC BY 4.0.

## Use of AI tools

Analysis code and draft text were prepared with the assistance of Claude (Anthropic) under the author's direction;
the author specified the study and checked every result against the stored outputs.
