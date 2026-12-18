# Age-associated long-gene decline is not a general feature of adult human cell types: a pre-registered donor-level audit

Target: Genome Biology, Research article. DRAFT v1 (2026-12-18). Every number is from docs/claims_ledger.md or
the protocol (docs/manuscript/number_allowlist.txt). POST HOC analyses are labelled.

## Abstract

**Background.** Bulk transcriptome studies report that, with age, long genes lose expression relative to short
genes (gene-length-dependent transcription decline, GLTD). Single-nucleus data from ageing human neurons point the
other way, and gene-length correlations are sensitive to the unit of inference, sample quality, cell composition,
library chemistry and normalisation. These factors have not been tested together under a fixed analysis plan.

**Results.** We pre-registered a donor-level analysis of open single-cell pseudobulk data (cellNexus; 10x 3' and
10x 5') and GTEx v10 bulk RNA-seq, with donor-cluster bootstrap confidence intervals and donor-age permutation.
Across 66 cell-type strata, 2 met the pre-registered criteria for decline, 2 for the opposite direction and 62
were inconclusive; the median correlation between age effect and intron length was 0.107. Bootstrap intervals
excluded zero in 25 strata, but only 4 survived permutation and false-discovery control: under a permuted age,
stratum-level correlations reached 0.43 in magnitude. In GTEx, 12 of 13 brain regions had a negative age-only
correlation, but in a post hoc donor-age permutation no single tissue was significant; the brain-minus-body
difference (-0.247, permutation P = 0.003) persisted after quality and death-type adjustment (P = 0.013) and
became borderline after cell-composition adjustment (-0.163, P = 0.0529). In blood, the correlation was higher on
10x 5' than on 10x 3' in all 17 shared cell types, a contrast that cannot be separated from cohort.

**Conclusions.** Under donor-level inference, age-associated long-gene decline is not a general property of adult
human cell types. The bulk brain signal is a group-level difference that is partly explained by cell composition,
and gene-length correlations need permutation-based inference.

## Background

Several bulk transcriptome studies describe an age-associated imbalance in which long transcripts decline relative
to short ones across tissues and species [1,2]. In mouse tissues, reduced transcriptional activity with age shifts
expression toward short genes [3]. The pattern has been proposed as a systemic feature of ageing and a possible link
between DNA damage, transcription elongation and age-related decline [2,5].

Other data do not fit a single systemic mechanism. In ageing human brain, single-nucleus RNA-seq found long genes
maintained or increased in neurons while short housekeeping genes declined [4]. A recent GTEx splicing analysis
reports a negative gene-length relation in most brain regions but not across body tissues (preprint, not peer
reviewed) [9]. Single-cell atlases of ageing rarely test gene length directly [6].

Gene-length correlations are also exposed to technical factors. Full-length and 3'-tagged protocols differ in
gene-length detection bias [8]; RNA degradation produces 3' bias that scales with transcript length; cell-type
composition changes with age; and normalisation that fixes library size can create a relative decline of long genes
when short, highly expressed genes rise (closure) [7]. Inference is a further issue: thousands of genes share one
set of donors, so gene-level tests or resampling that ignores donor structure can overstate precision.

We asked in which adult human tissues and pure cell types an age-associated long-gene decline survives donor-level
inference and controls for platform, sample quality, composition and closure. All analyses were specified in a
protocol frozen before any age statistic was computed; one analysis added after the main run is labelled post hoc.

## Results

### Design and data

Single-cell data came from the cellNexus pseudobulk archive [11,12] (Table 1). From 244,454 sample-by-cell-type
rows, 92,110 met the inclusion rules (adult, normal, 10x 3' or 10x 5'). Counts were summed to one unit per donor,
dataset, platform, tissue and cell type, and strata needed at least 25 donor units, an age span of at least
30 years and an age standard deviation of at least 8 years. Sixty-six strata were analysed. Within each stratum,
a per-gene linear model estimated the age coefficient (log2 expression per decade) adjusted for sex, library size,
chemistry version and dataset; the statistic was the Spearman correlation (rho) across genes between this
coefficient and log10 intron length. Negative rho is the GLTD direction. Confidence intervals came from a
donor-cluster bootstrap and P values from permutation of donor age within dataset and sex (Methods).

Bulk data were GTEx v10 [13]: 47 tissues with 83 to 756 donors each (15,907 samples, one per donor and tissue).
The GTEx model added covariates in steps (W1 age only; W3 plus RIN, ischaemic time, death type, sex, centre and
batch year; W4 plus cell-composition scores).

Pipeline checks passed: a sex-gene check in 63 of 63 mixed-sex strata, and no stratum
classed as decline or reverse when one fixed permutation of age was passed through the classifier.

### Pure cell types show no general long-gene decline

Of 66 strata, 2 were classed DECLINE, 2 REVERSE and 62 INCONCLUSIVE; none met the equivalence criterion for ABSENT
(Fig. 2a). The median rho was 0.107, and 73% of strata had rho above zero, the opposite of the GLTD direction,
though most were not significant. Tissue medians had intervals that included zero except blood on 10x 5'
(0.178; 95% CI 0.074 to 0.211), which was positive; blood on 10x 3' was -0.028 (-0.061 to 0.004) (Fig. 2b).

The two DECLINE strata were blood CD14 monocytes (rho -0.207; 95% CI -0.223 to -0.112; 565 donors) and CD8 naive
T cells (-0.225; -0.235 to -0.156; 612 donors), both on 10x 3'. The two REVERSE strata were B naive cells (0.272;
0.139 to 0.289; 396 donors) and regulatory T cells (0.287; 0.168 to 0.293; 355 donors), both on 10x 5'.

In brain, neurons had positive rho in dorsolateral prefrontal cortex (0.297; -0.339 to 0.429; P = 0.477; 44
donors) and middle temporal gyrus (0.325; -0.333 to 0.423; 46 donors). The direction agrees with single-nucleus
data from ageing brain [4], but these strata are small and the labels coarse, so the data neither confirm nor
exclude a neuronal effect.

### Bootstrap-only inference overstates gene-length correlations

Bootstrap intervals excluded zero in 25 strata, permutation P was below 0.05 in 14, and 4 remained after
false-discovery control (Fig. 2c). Under one fixed permutation of donor age, stratum rho had a median magnitude of
0.059 and reached 0.43 (Fig. 4a). Genes that are co-regulated share donor-level noise, so the age coefficients of
thousands of genes are not independent and their correlation with any gene feature has a wide null distribution.

The pre-registered GTEx analysis used bootstrap intervals only. We therefore added a donor-age permutation null
(post hoc, specified in amendment A4 before it was run): 1,000 permutations of age across all GTEx donors, shared
by all tissues (null A), and a second null permuting age within death-type category (null B). The median null
standard deviation of rho per tissue was 0.129 at W1 and 0.126 at W3.

### Bulk brain differs from body as a group, and cell composition weakens the difference

With age only, 12 of 13 brain regions had negative rho (median -0.195), and bootstrap intervals were below zero in
9 (Fig. 1a). Body tissues did not show the pattern: 12 of 34 had negative rho, 10 had intervals above zero, and the
median was 0.052. After quality and death-type adjustment the brain median was -0.119, with 3 regions below zero;
after composition adjustment it was -0.166, again with 3 regions (Fig. 1b,c). Composition scores were available
for all brain regions and 17 body tissues (body median -0.002).

In the post hoc permutation analysis, no brain region and no body tissue was significant at any step under both
nulls (Fig. 1a-c). The brain-minus-body difference in median rho, tested with the shared permutations, was -0.247
with age only (null A P = 0.003; null B P = 0.011), -0.183 after quality and death-type adjustment (P = 0.013 and
0.015) and -0.163 after composition adjustment (P = 0.0529 and 0.0569) (Fig. 1d). The bulk brain signal is therefore
a difference between groups of tissues, not a robust effect within any region, and part of it tracks cell
composition. The body-wide decline reported in earlier bulk analyses [1] was not reproduced with donor-level
inference in this release.

### In blood, the direction depends on platform and cohort

Seventeen blood cell types had primary strata on both 10x 3' and 10x 5'. In all 17, rho was higher on 10x 5'
(difference 0.08 to 0.42), and the bootstrap interval of the difference excluded zero in 16 (Fig. 3). The difference
kept its sign in a common age window and after depth matching. Each platform's donors come mostly from one dataset, so this
is a platform-and-cohort contrast; it shows that the sign of a gene-length age effect in a given cell type can
depend on how and where the cells were profiled.

### Controls and the two DECLINE strata

The degradation detector behaved as expected (Fig. 4b): the coefficient of RIN correlated positively with gene
length (median rho 0.19; interval excluding zero in 91% of tissues) and the coefficient of 3' bias negatively
(median -0.2; 79%), so the model can detect length-related quality effects. The age coefficient of CDKN2A was
positive with an interval above zero in 21 of 27 tissues where it was expressed (Fig. 4c).

For CD14 monocytes, decline was closure-sensitive: the shortest-intron genes rose with age under alternative
normalisations while the longest did not fall (Fig. 4d). In a joint regression of the age coefficient on gene
features, mature transcript length had a negative coefficient in both strata. In CD14 monocytes intron length did
not contribute; in CD8 naive T cells both intron and mature length had negative coefficients (Fig. 4e). Neither
stratum met the pre-registered definition of an intron-driven decline.

## Discussion

Under donor-level inference with permutation, we found no general age-associated long-gene decline in adult human
cell types. Most strata were inconclusive, classified strata split evenly between the two directions, and the only
decline strata were in blood on one platform, and neither was intron-driven by the pre-registered definition. In bulk GTEx data, brain differs from body as a group, but no single region passes a permutation
test, and adjusting for composition reduces the difference to borderline.

Three features of the analysis explain much of the gap with earlier reports. One is the unit of inference.
Gene-length correlations computed from thousands of co-regulated genes have a wide null distribution, and resampling
that is correct for the mean can still understate it; here, bootstrap intervals excluded zero in 25 strata,
but only 4 strata survived permutation with false-discovery control. Another is composition: bulk brain samples change in neuronal and
glial content with age, and single-cell neuron strata, where composition is fixed, did not show decline. A third is
cohort and platform, which changed the sign of the correlation in blood cell types.

The results do not show that long-gene decline is absent. No stratum met the equivalence criterion, single-cell
brain strata had fewer than 50 donors, and coarse labels may mix neuronal subtypes. Platform and cohort are
confounded in blood. The pre-registered GTEx inference was bootstrap-only; the permutation analysis is post hoc,
although specified before it was run. Mouse data [3] and selective neuronal effects [4] remain compatible with our
findings, which concern the generality of the effect across human cell types.

## Conclusions

Age-associated long-gene decline, as measured by the correlation of age effects with gene length, is not a general
property of adult human cell types under donor-level inference. Bulk brain shows a group-level difference from body
that is partly explained by composition. Studies of gene-length effects in ageing should use donor-level permutation,
report results by cell type and platform, and test closure.

## Methods

**Pre-registration.** After a blinded coverage audit that read no expression values, the protocol was frozen with
SHA-256 hashes before any age statistic was computed. Amendments A1 to A3 (implementation details, a redefinition
of closure after a dry run on permuted ages, and a fix for constant features) were made before the main run.
Amendment A4 (GTEx permutation null) was added after the main run and is reported as post hoc. The main analysis was
run once on real ages.

**Single-cell data.** cellNexus pseudobulk counts (Zenodo archive [12]) with cell-level metadata [11]. Rows were
kept if the assay was 10x 3' (v2, v3) or 10x 5' (v1, v2), disease was normal and age at sampling was at least
18 years. Counts were summed per donor, dataset, platform, chemistry version, tissue and cell type. Units needed at
least 20 cells and 10,000 counts. Genes: protein-coding, multi-exon, GENCODE v44 basic, expressed at 1 count per
million or more in at least half of units.

**Model and inference.** Per gene, log2 counts per million were regressed on age (decades), sex, log10 library
size, chemistry version and dataset. The per-stratum statistic was rho between age coefficients and log10 intron
length (gene span minus union exon length). Confidence intervals: 1,000 donor-cluster bootstrap draws within
dataset, with the gene set fixed. P values: 1,000 permutations of age within dataset and sex, two-sided. False
discovery rate by Benjamini-Hochberg [16]. Classes: DECLINE (rho below zero, interval below zero, q below 0.05),
REVERSE (the mirror), ABSENT (interval within -0.05 to 0.05) and INCONCLUSIVE.

**Normalisation and closure.** Primary log2 counts per million; alternatives TMM [14], median-of-ratios [15],
invariant-gene size factors and removal of high-abundance gene families. Because rho is unchanged by per-unit size
factors, closure was tested by class change after gene-family removal and by whether the shortest-intron quintile
rose while the longest did not fall (amendment A2).

**Mechanism.** The age coefficient was regressed on standardised intron length, mature transcript length, 3' UTR
length, GC content, mean expression, transcript count and detection rate, with bootstrap intervals.

**GTEx.** GTEx v10 open-access gene counts and annotations [13]. One sample per donor and tissue; tissues with at
at least 100 samples. Covariates entered in steps W1 to W5; death type (Hardy scale) was categorical.
Composition scores were means of standardised marker genes (canonical markers in brain; markers from matched
cellNexus tissues in body), with marker genes removed from the length statistic at W4. Brain-minus-body differences
used a joint donor bootstrap. Degradation detector: rho between gene length and the coefficients of RIN, ischaemic
time and 3' bias.

**Post hoc permutation null (amendment A4).** For W1, W3 and W4, age was permuted 1,000 times across all GTEx
donors with one donor-to-age map per permutation shared by all tissues (null A), or within death-type category
(null B). Per-tissue two-sided P values were BH-adjusted within each step; a tissue was called significant only if
q was below 0.05 under both nulls. The brain-minus-body difference of median rho was tested against the same
permutations.

**Software and availability.** Python 3.13 with NumPy, SciPy, pandas and statsmodels. All data are open access;
scripts, protocol, amendments, hashes and results are available at [repository to be added].

## Figure legends

**Fig. 1 | GTEx brain and body tissues against a donor-age permutation null.** a-c, rho between the age
coefficient and log10 intron length per tissue, age only (a), adding sample quality, death type, sex, centre and
batch (b), and adding cell composition (c). Blue, brain; grey, body. Grey bars: central 95% of rho under 1,000
donor-age permutations (post hoc). Filled points: permutation P below 0.05, unadjusted; none survives BH
adjustment under both nulls. d, brain-minus-body difference in median rho (orange) with the 95% permutation range.
GTEx v10; 47 tissues; one sample per donor.

**Fig. 2 | Pure cell types.** a, rho with 95% donor-bootstrap interval for 66 primary strata, grouped by tissue and
platform; colour, pre-registered class. b, median rho per tissue and platform with joint donor-bootstrap interval.
c, number of strata whose bootstrap interval excludes zero, with permutation P below 0.05, and with BH q below 0.05.

**Fig. 3 | Blood cell types on 10x 3' and 10x 5'.** a, rho per cell type on each platform. b, difference (10x 5'
minus 10x 3') with 95% donor-bootstrap interval, for all donors, a common age window and depth-matched data. Each
platform's donors come mainly from one dataset.

**Fig. 4 | Controls and mechanism.** a, rho per stratum for real ages and one fixed age permutation. b, rho between
gene length and the coefficients of RIN, ischaemic time and 3' bias per GTEx tissue; filled, interval excludes zero;
bar, median. c, CDKN2A age coefficient per GTEx tissue (W3) with 95% interval; green, interval above zero. d, mean
age coefficient of the shortest and longest intron-length quintiles under five normalisations for the two DECLINE
strata. e, standardised coefficients of gene features on the age coefficient for the same strata.

**Table 1 | Data and strata** (to be generated by script from results/p3_11_inclusion_flow.csv and strata.parquet).

## References
See docs/manuscript/outline.md (16 references, DOIs verified 2026-12-18).
