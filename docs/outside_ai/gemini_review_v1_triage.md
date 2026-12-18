# Gemini review of manuscript v1 (2026-12-18) - point-by-point triage

Checks run: scripts/17_posthoc_w3_nomarker.py, scripts/18_review_checks.py (POST HOC, amendment A5);
values in results/posthoc_a5/review_checks.csv. Verdict: VALID = fix; PARTLY = fix wording / limitation;
WRONG = reply with evidence.

| # | Point | Verdict | Evidence / action |
|---|---|---|---|
| 1a | Title/claim overstated: absence not shown, solid-organ strata underpowered | VALID | Retitle and reword: "not detected as a general feature"; state power limits; blood is where inference is strong |
| 1b | Unweighted median rho / 73% dominated by blood 10x5 cohort | VALID | Drop from headline; report tissue-level medians (already joint-bootstrap) and per-dataset counts |
| 1c | CD8 naive dismissal arbitrary; rule not stated | VALID | State the pre-registered INTRON-DRIVEN rule; say CD8 naive is MIXED (intron and mature both negative) |
| 2a | Bootstrap intervals biased toward 0 | VALID | Bootstrap mean / observed rho median 0.8 (48 strata). Report as limitation; inference rests on permutation; basic interval would exclude 0 in 41 strata (more anti-conservative), so classification is not rescued by another interval |
| 2b | Cross-stratum donor reuse in global summaries | VALID | Same as 1b; tissue medians use joint donor bootstrap |
| 2c | B=1,000 floor vs BH | PARTLY | 4 strata at p=0.001 pass BH (q=0.016); a single stratum could not. Pre-registered B kept; added as limitation |
| 2d | W4 compares 17 body tissues vs 34 at W1/W3 | VALID concern, conclusion holds | Same 17 body tissues: W1 -0.298 (P 0.001), W3 -0.232 (P 0.004), W4 -0.163 (P 0.0529). Marker-gene removal alone changes rho by <= 0.014. Report |
| 2e | Null A breaks age-covariate collinearity; Freedman-Lane better | PARTLY | Null B keeps age-death type link; results agree. Freedman-Lane noted as limitation |
| 2f | W2, W5 omitted | VALID | Report all five steps (brain W2 -0.156, W5 -0.113; body W2 0.098, W5 -0.004) |
| 2g | Single-draw null calibration weak | VALID | Reword as a pipeline sanity check only; permutation P values are the calibrated test |
| 2h | ABSENT margin arbitrary; donor dedup not stated | PARTLY | Margin pre-registered (state rationale); dedup was pre-registered (protocol 2.5): state it |
| 3a | Nucleus vs cell suspension not reported | VALID | Brain 100% nucleus, retina 97%, kidney cortex 79%, blood 0%. Add column to Table 1; limitation (cannot separate tissue from suspension) |
| 3b | Cohort structure undocumented | VALID | Per-dataset blood: 10x5 large cohort 20/21 positive, two small 10x5 datasets 8/9 and 2/2 positive; 10x3 large cohort 4/17 positive, small 10x3 dataset 3/3 positive (about 11 donors each). Report |
| 3c | Smart-seq2 exclusion unexplained | VALID | Phase 1: no Smart-seq2 stratum had >= 15 donors; state it |
| 3d | Composition scores unvalidated; marker list missing | PARTLY | Supplement table of markers; marker removal effect <= 0.014; deconvolution validation = limitation |
| 3e | 83 vs >= 100 | VALID (wording) | Threshold applies to samples before covariate filtering; Kidney cortex has 83 donors after; fix text |
| 3f | GTEx 10-year bands | PARTLY | Band midpoints used; ordinal contrast pre-registered (A1 item); state it |
| 3g | Closure/mechanism only for DECLINE | VALID | REVERSE strata: mature coefficient positive (B naive 0.018, lo 0.011; Treg 0.022, lo 0.016); report symmetry |
| 3h | Pseudocount not given | VALID | Prior count 1: state |
| 4a | Intron-only metric; single-exon genes excluded | PARTLY | Span gives the same answer (corr of rho 1.0, same sign in 65/66); mature length in Module 3. Single-exon exclusion pre-registered: limitation |
| 4b | Power in non-blood strata | VALID | Limitation already; add explicit statement |
| 4c | Nucleus vs bulk brain divergence | VALID | Add as alternative explanation |
| 4d | Cohort processing effects in blood | VALID | Add |
| 4e | Non-linear ageing | PARTLY | Not tested; limitation |
| 4f | Subtype heterogeneity in coarse labels | VALID | Add to limitation |
| 5.5 | No single-cell positive control | WRONG (data exist) | CDKN2A age beta CI > 0 in 20 of 43 single-cell strata, CI < 0 in 0: report |
| 6a | N0-N4, S3/S4, INTRON-DRIVEN undefined | VALID | Define in Methods |
| 6b | Fig 4e omits 2 predictors | VALID | Figure shows 5 of 7; say so in caption |
| 6c | "gene length" ambiguous in detector | VALID | It is log10 intron length; 3' bias = SM3PBMN (GTEx 3' bias metric); state |
| 6d | Filled points vs "not significant" | VALID | Add "after BH"; smallest q 0.47 (W1), 0.141 (W3), 0.12 (W4) |
| 6e | "bioRziv", "GTEX" typos | WRONG | Not in the PDF text (checked by text extraction): "GTEX" 0 times, "bioRziv" absent; small caps in headings may look like GTEX |
| 6f | Ibanez-Sole published version | CHECKED | Crossref search found only bioRxiv and SSRN versions; keep preprint |
| 6g | Placeholders | KNOWN | Need user (funding, competing interests, repository) |
