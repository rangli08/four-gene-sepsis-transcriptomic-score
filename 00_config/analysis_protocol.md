# Fixed analysis protocol

1. Analyse GSE131761, GSE134347, and GSE74224 separately; do not pool samples or apply cross-cohort batch correction.
2. Use limma with robust empirical-Bayes moderation and an intensity trend. Apply the stated cohort-specific covariates.
3. Fit DerSimonian-Laird random-effects models to available cohort estimates. Apply Benjamini-Hochberg correction before restricting screening to genes measured in all three development cohorts.
4. Apply the published reproducibility, heterogeneity, effect-size, cohort-level P-value, and GSE131761 stratum-concordance thresholds to obtain the 44 high-confidence genes.
5. Enumerate all 38 by 6 direction-compatible pairs. Sort by minimum development-cohort AUROC, then mean AUROC, then gene names. Select the first two non-overlapping pairs.
6. Evaluate the complete selection algorithm by leaving out one development cohort at a time. Derive the final formula once from all three development cohorts.
7. Apply the resulting formula without gene replacement, coefficient fitting, sign reversal, threshold selection, or external-cohort optimisation.
8. Estimate external AUROC and AP uncertainty with 5,000 participant-level stratified bootstrap replicates. Compare with the reconstructed SeptiCyte equation using paired bootstrap differences on identical participants.
9. Pool only GSE236713, GSE189400, GSE32707, and GSE9960 in the primary descriptive random-effects summaries. Retain GSE28750 as a separately labelled related-cohort cross-platform sensitivity analysis because it overlaps the GSE74224 development cohort; do not count it as independent external evidence.
10. Treat random-effects summaries as descriptive. When the pooled paired difference is close to zero and shows no consistent disadvantage across cohorts, interpret the candidate as performing comparably to, rather than worse than, the reference within the analysed datasets.
