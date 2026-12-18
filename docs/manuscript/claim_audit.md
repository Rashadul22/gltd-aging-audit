# Claim audit - draft_v1.md (2026-12-18)

check_numbers.py: OK (every number in ledger or allowlist). Verdicts below cover direction, comparison and
generalisation claims, which the number check cannot see.

| Claim (short) | Evidence | Verdict |
|---|---|---|
| 66 strata: 2 DECLINE, 2 REVERSE, 62 INCONCLUSIVE, 0 ABSENT | sc_n_* | exact |
| median rho 0.107; 73% > 0 | sc_median_rho, sc_share_pos | exact |
| tissue medians include 0 except blood 10x5 (positive) | p3_sc_tissue_medians.csv (all other lo < 0 < hi) | exact |
| DECLINE strata values and donors | sc_blood_cd14mono/cd8naive_* | exact |
| REVERSE strata values and donors | sc_blood_bnaive/treg_* | exact |
| neuron DLPFC 0.297 (-0.339, 0.429, P 0.477, 44); MTG 0.325 (-0.333, 0.423, 46) | ledger | exact |
| "direction agrees with [4]" | literature_notes: long genes maintained/increased in neurons | correct |
| 25 / 14 / 4 | sc_ci_excl0, sc_perm_p05, sc_q05 | exact |
| null |rho| median 0.059, max 0.43 | sc_nc_* | exact (one permutation draw; stated) |
| "co-regulated genes share donor noise" | interpretation | labelled as explanation, not tested |
| GTEx null SD 0.129 (W1), 0.126 (W3) | ph_W1/W3_nullsd | exact, post hoc labelled |
| brain W1 12/13 negative, median -0.195, CI<0 in 9 | gt_brain_* | exact |
| body 12/34 negative, 10 CI>0, median 0.052 | gt_body_* | exact |
| brain W3 -0.119 (3 CI<0), W4 -0.166 (3); body W4 -0.002, 17 tissues | gt_* | exact |
| no tissue significant under both nulls at any step | ph_W*_sig = 0 | exact |
| brain-body diffs and P values | ph_W*_{A,B}_{diff,p} | exact |
| "part of the bulk brain signal tracks composition" | W4 contrast P 0.0529 vs W1 0.003 | fair; wording "partly", not "explained" |
| Stoeger body-wide decline not reproduced | body 12/34 negative, 0 significant | fair; limited to GTEx v10 + this model |
| blood 17/17 higher on 10x5, 16 CI excl 0, 0.08-0.42 | m1_* | exact |
| "held in common age window and after depth matching" | p3_module1_platform.csv: S3 and S4 delta > 0 in all 17; CI excl 0 in most | WORDING: "held" = sign held in all 17; not every S3/S4 CI excludes 0 -> say "in sign" |
| RIN +0.19 (91%), 3' bias -0.2 (79%) | p3_* | exact |
| CDKN2A 21/27 | cdkn2a_* | exact |
| CD14 closure: short quintile rises, long does not fall | short_rise True; Fig 4d | exact |
| mature length negative in both; intron only in CD8 naive | M3 columns (CD14 intron CI -0.001..0.001; CD8 -0.004..-0.002) | exact |
| neither stratum intron-driven | mechanism MATURE/3UTR-DRIVEN, MIXED | exact |
| mouse shift to short genes [3] | PNAS abstract (abstract only read) | correct at abstract level |
| [9] negative in most brain, not body | literature_notes (preprint numbers) | correct; flagged preprint |
| Banned words ("first", "proves") | grep | none |

Action taken: the S3/S4 sentence is changed to "kept its sign in a common age window and after depth matching".
