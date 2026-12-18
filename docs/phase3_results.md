# Phase 3 results - pre-registered real run (2026-12-18 21:36-21:44), protocol_v1 + amendments A1-A3

Run: frozen scripts (23 hashes verified before run), 478 single-cell analyses + 47 GTEx tissues, 0 errors.
Source tables: results/p3_summary.md, results/p3_sc_primary_strata.csv, results/p3_module1_platform.csv,
results/p3_gtex_waterfall.csv, results/p3_gtex/results.parquet. All numbers below are copied from these files.

## Controls (all pre-registered)
- Pipeline sex check: 63/63 mixed-sex strata pass (signed t > 4).
- Null calibration (one fixed age permutation through the classifier): 0/66 strata DECLINE or REVERSE.
  But |rho| under that single permutation: median 0.059, max 0.43 -> gene-length correlations of age effects are
  large by chance (gene co-regulation); bootstrap CIs alone are anti-conservative.
- Degradation detector (P3): passed. GTEx median rho with gene length: SMRIN +0.19 (CI excludes 0 in 91% of tissues),
  3'-bias SM3PBMN -0.20 (79%), ischaemic time +0.01 (23%).
- CDKN2A age coefficient > 0 with CI > 0 in 21/27 GTEx tissues where expressed (positive biology control).
- P1 (Stoeger 2022 recovery): NOT recovered: W1 rho < 0 in 12/34 body tissues (CI < 0 in 3, CI > 0 in 10).

## Single cell, pure cell types (66 primary strata analysed; 1 of the 67 lost to the gene filter)
- Classes: DECLINE 2, REVERSE 2, INCONCLUSIVE 62, ABSENT 0.
  Bootstrap CI excludes 0 in 25 strata, permutation p < 0.05 in 14, BH q < 0.05 in 4.
- Median rho +0.107; 73% of strata have rho > 0 (opposite of GLTD direction), mostly not significant.
- DECLINE: blood CD14 monocytes 10x3 (rho -0.207, CI -0.223 to -0.112; closure-sensitive "short-rise";
  MATURE/3UTR-DRIVEN) and blood CD8 naive 10x3 (-0.225, CI -0.235 to -0.156; MIXED; random-effects -0.233).
- REVERSE: blood B naive 10x5 (+0.272) and Treg 10x5 (+0.287).
- Brain neurons: DLPFC +0.297 (CI -0.339 to 0.429, p 0.48), MTG +0.325 (CI -0.333 to 0.423, p 0.34): direction as
  Nature 2025 (long genes kept/increased in neurons) but not significant with 44-46 donors.
  MTG neuron minus glial rho: CI 0.06 to 0.59 (joint bootstrap; no permutation for differences).
- Tissue medians (joint donor bootstrap): blood 10x3 -0.028 (CI -0.061 to 0.004); blood 10x5 +0.178 (0.074 to 0.211);
  all other tissues CIs include 0.

## Module 1 - 10x 3' vs 10x 5' (blood, platform-and-cohort contrast)
- rho_10x5 - rho_10x3 > 0 in 17/17 labels; CI excludes 0 in 16/17 (range +0.08 to +0.42); survives common age
  window (S3) and depth thinning (S4). Pre-registered call "platform effect" = TRUE, but each platform is ~94% one
  cohort, so platform and cohort cannot be separated.

## Module 4 - GTEx v10 waterfall
- Brain (13 regions): W1 rho < 0 in 12/13, CI < 0 in 9/13; median W1 -0.195, W3 (+RIN, ischaemic time, Hardy,
  sex, centre, batch) -0.119 with CI < 0 in 3/13, W4 (+composition) -0.166 with CI < 0 in 3/13
  (hypothalamus, frontal cortex BA9, cortex). Strongest raw: nucleus accumbens -0.327, putamen -0.263.
- Body (34 tissues): median W1 +0.052, W3 +0.064, W4 -0.002 (17 tissues with composition). No body-wide GLTD.
- Brain minus body median rho: W1 -0.247 (CI -0.28 to -0.124); W4 -0.163 (CI -0.235 to 0.019).
- GTEx Path B criterion (median fraction explained by W2-W3 >= 0.5): FALSE (fractions unstable where W1 ~ 0).

## Pre-registered decision matrix (section 10, applied literally)
- blood 10x3: "C" (2/17 DECLINE, 1 of them closure-sensitive) - literal rule; the group is dominated by
  INCONCLUSIVE, so it is NOT evidence of GLTD in blood.
- blood 10x5: "mixed" (2 REVERSE). All other groups: "null" (no class change, underpowered: MDE |r| ~0.4-0.5).
- Overall: Path D-like pattern: bulk brain long-gene decline (GTEx) without a matching decline inside neurons
  (single-cell rho positive, n.s.); no GLTD in body tissues or in most pure cell types.

## Honest limits
- No stratum reached ABSENT (equivalence) - power for |rho| < 0.05 is not there; "null" = not shown, not "absent".
- GTEx inference is bootstrap-only (pre-registered); the single-cell null calibration shows bootstrap CIs can exclude 0
  by chance-scale structure (25 CI-excluding vs 4 BH-significant). GTEx claims therefore need a permutation null:
  that would be POST HOC and must be labelled so.
- Platform contrast confounded with cohort. Brain single-cell strata small (44-46 donors, coarse labels).

## POST HOC (amendment A4, written after the real run, user-approved): GTEx donor-age permutation null
Source: results/posthoc/p4_gtex_perm.csv, p4_gtex_perm_summary.md. Observed rho identical to the real run (max diff 0.0).
- Null spread is large: median SD of rho under permuted ages = 0.13 per tissue (W1, W3, W4). The bootstrap CIs
  (width ~0.2) understated this; per-tissue bootstrap "CI < 0" calls (9/13 brain) do not hold.
- Per tissue: 0/13 brain and 0/34 body tissues reach BH q < 0.05 under both nulls at any step.
  Lowest raw p (null A, W1): nucleus accumbens 0.017, spinal cord 0.031, putamen 0.042 (BH q >= 0.47).
- Brain minus body median rho (shared permutations keep donor overlap):
  W1 -0.247, p = 0.003 (A) / 0.011 (B); W3 (+quality, Hardy, batch) -0.183, p = 0.013 / 0.015;
  W4 (+composition, 30 tissues) -0.163, p = 0.053 / 0.057.
- Reading: the brain-versus-body difference survives donor-age permutation and death-type stratification, but no
  single brain region is individually significant, and after cell-composition adjustment the contrast is borderline.
  This is consistent with part of the bulk brain signal reflecting composition change with age.
