# Second outside review of manuscript v2 (2026-12-18) - triage

Checks: scripts/19 (single-cell joint permutation, 10,000), 22 (GTEx W5 nulls A/B), 23 (Additional file 1);
amendment A6 (POST HOC). Values in results/posthoc_a6/.

| # | Point | Verdict | Evidence / action |
|---|---|---|---|
| 1a | Composition did not weaken brain; it moved body to zero | VALID (our error) | Fixed-17: brain W3 -0.119 -> W4 -0.166; body 0.113 -> -0.002. Text, abstract, discussion, conclusions rewritten |
| 1b | Blood: majority sign, not every cell type | VALID | Reworded (20/21 vs 4/17) |
| 1c | Abstract lacked FDR qualifier | VALID | Added |
| 2a | No permutation test for blood platform contrast / tissue medians | VALID | Joint donor-age permutation: platform difference 0.225, P 0.0092; blood 10x5 median P 0.0128; no other tissue median P < 0.05 |
| 2b | B = 1,000 floor | VALID, result unchanged | 10,000 joint permutations: same 4 strata q < 0.05 (max 0.0082); next q 0.051 |
| 2c | Shrunken bootstrap in ABSENT rule | PARTLY | Stated; no stratum met ABSENT anyway |
| 2d | W5 not permuted; Freedman-Lane | VALID / PARTLY | W5: diff -0.109, P 0.197 (A), 0.213 (B), min q 0.49. Freedman-Lane: limitation |
| 3a | Composition scores undocumented | VALID | Additional file 1 Table S4 (markers per tissue, 30 tissues); Methods detail |
| 3b | Datasets anonymous | VALID | Table S1: 31 datasets, platform, tissues, donors, ages, nucleus share |
| 3c | Suspension in mixed organs | VALID, checked | Suspension constant within 29 of 30 datasets -> absorbed by dataset term |
| 4a | Background "one analysis" post hoc | VALID | Fixed (A4-A6) |
| 4b | CDKN2A sc, suspension unlabelled post hoc | VALID | Labelled |
| 4c | Review meta-language | VALID | Removed |
| 5a | Abstract vs Fig 2d contrast sets | VALID | Fig panel d now fixed 17 body tissues, W1/W3/W4/W5 |
| 5b | 21 vs 22 blood 10x5 strata | VALID (wording) | Large dataset contributes to 21 of 22 strata; stated |
| 5c | REVERSE mechanism incomplete | VALID | Intron (small positive) and 3'UTR (negative) added; all 7 in Table S5 |
| 5d | chrM vs N4 | VALID (wording) | Library size includes mitochondrial genes; N4 recomputes it |
| 5e | Which q in caption | VALID | Caption: larger q of the two nulls |
| 5f | "GTEX" typo | WRONG again | PDF text: "GTEX" 0 times, "GTEx" 34 |
| 5g | Placeholders | KNOWN | Need user |
Other: Ibanez-Sole reference updated to the published iScience 2023 version (Crossref 10.1016/j.isci.2023.106368);
the earlier note that no published version existed was wrong.
Title (skill: scientific-paper-writing/structure.md title procedure): descriptive-declarative, 18 words, verb tested
against primary + sensitivity results.
