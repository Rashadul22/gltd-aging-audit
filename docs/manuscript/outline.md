# Outline, glossary and references (draft v1, 2026-12-18)

## Journal (Genome Biology, Research article) - limits NOT yet verified on the journal site
Assumed: structured abstract (Background / Results / Conclusions), Background-Results-Discussion-Conclusions-Methods,
Declarations. Verify abstract word limit, display-item rules and reference style before submission.

## Glossary (one term per concept)
- GLTD: gene-length-dependent transcription decline = age effect on expression more negative for longer genes.
- rho: Spearman correlation across genes between the donor-level age coefficient (beta, log2 per decade) and log10
  intron length. Negative rho = GLTD direction.
- Stratum: tissue x cell type x platform pseudobulk set; unit = donor (x dataset x version).
- Platform: 10x 3' or 10x 5' chemistry. Cohort: the dataset(s) that supply most donors of a platform.
- Classes: DECLINE, REVERSE, ABSENT, INCONCLUSIVE (protocol section 3).
- Waterfall steps (GTEx): W1 age only; W3 + RIN, ischaemic time, death type (Hardy), sex, centre, batch year;
  W4 + cell-composition scores. (W2, W5 in Supplement.)
- Null A / Null B: donor-age permutation across all donors / within Hardy category (post hoc, amendment A4).
- Closure: a relative long-gene decline produced by short genes rising (compositional), tested with N1-N4 and
  quintile means.

## Outline
1. Background: long-gene decline reported in bulk tissues (Stoeger 2022; Soheili-Nezhad 2024 review), mouse
   mechanism (Parast 2026), contradicting single-cell neuron data (Jeffries 2025); gene-length detection bias in
   scRNA-seq (Phipson 2017); normalisation/transcriptome size (Lu 2025); recent GTEx splicing preprint (Hemming 2026).
   Gap: donor-level inference, pure cell types, platform, and closure tested together under pre-registration.
2. Results
   2.1 Design and data (Table 1; pre-registration, blinding, amendments).
   2.2 Pure cell types show no general GLTD (Fig 2).
   2.3 Bootstrap-only inference overstates gene-length correlations (Fig 2c, Fig 4a, post hoc GTEx null).
   2.4 Bulk brain differs from body as a group, but no single region passes, and composition weakens it (Fig 1).
   2.5 Signs in blood depend on platform/cohort (Fig 3).
   2.6 Controls and the two DECLINE strata: degradation detector, CDKN2A, closure, mechanism (Fig 4).
3. Discussion: what survives; why prior claims differ (unit of inference, composition, cohort); limits (power,
   no ABSENT, cohort-platform confound, coarse brain labels, bootstrap-only pre-registered GTEx inference).
4. Methods: data; inclusion; pseudobulk; model; statistics; normalisations; mechanism; GTEx waterfall; post hoc null;
   pre-registration and amendments; software; data/code availability.

## References (DOIs verified on Crossref / Zenodo, 2026-12-18)
1. Stoeger T et al. Nat Aging 2022;2:1191-1206. 10.1038/s43587-022-00317-6
2. Soheili-Nezhad S et al. Trends Genet 2024. 10.1016/j.tig.2024.01.009
3. Parast et al. PNAS 2026. 10.1073/pnas.2607264123
4. Jeffries et al. Nature 2025;646:657-666. 10.1038/s41586-025-09435-8
5. Ibanez-Sole O et al. bioRxiv 2022. 10.1101/2022.07.22.501099
6. Bartz et al. Commun Biol 2025;8:1450 (HCATA). 10.1038/s42003-025-08845-8
7. Lu et al. Nat Commun 2025;16:1246. 10.1038/s41467-025-56623-1
8. Phipson B, Zappia L, Oshlack A. F1000Research 2017. 10.12688/f1000research.11290.1
9. Hemming J. Preprints.org 2026 (not peer reviewed). 10.20944/preprints202611.0551.v1
10. Stokes et al. medRxiv 2026. 10.64898/2026.02.15.26346348
11. Shen M et al. (cellNexus) bioRxiv 2026. 10.64898/2026.04.14.718336
12. cellNexus Pseudobulk Data Archive (HCA 2024), Zenodo 2026. 10.5281/zenodo.22668580
13. GTEx Consortium. Science 2020;369:1318-1330. 10.1126/science.aaz1776
14. Robinson MD, Oshlack A. Genome Biol 2010. 10.1186/gb-2010-11-3-r25
15. Love MI, Huber W, Anders S. Genome Biol 2014. 10.1186/s13059-014-0550-8
16. Benjamini Y, Hochberg Y. J R Stat Soc B 1995. 10.1111/j.2517-6161.1995.tb02031.x
Author lists beyond the first author to be filled from Crossref at formatting time.
