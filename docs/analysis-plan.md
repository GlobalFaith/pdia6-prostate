# Pre-specified analysis plan

**Project:** PDIA6 expression and clinicopathological markers of aggressiveness in prostate cancer
**Written:** December 2026, before examination of any outcome data
**Status:** locked. Any deviation is recorded in the "Deviations" section at the end, with a reason and a date.

This document exists so that the analysis cannot be reshaped after seeing the results. Pre-specifying the tests, covariates and cutpoints is what separates a hypothesis test from a fishing expedition.

---

## 1. Primary endpoint

**H1.** PDIA6 expression increases monotonically across ISUP grade groups 1 to 5 in TCGA-PRAD primary tumours.

- **Test:** Jonckheere-Terpstra test for ordered alternatives (`DescTools::JonckheereTerpstraTest`).
- **Why this test:** the hypothesis is a *trend* across ordered categories, not merely a difference somewhere among them. Kruskal-Wallis ignores the ordering and loses power against a monotonic alternative.
- **Post-hoc:** Dunn's test with Benjamini-Hochberg adjustment, reported only if the trend test reaches significance.
- **Alpha:** 0.05, two-sided.

## 2. Secondary endpoints

**H2.** PDIA6 is higher in pT3/pT4 than pT2 disease.
Wilcoxon rank-sum. pT2a/b/c collapsed to pT2; pT3a/b and pT4 collapsed to pT3+.

**H3.** PDIA6 is higher in pN1 than pN0 disease.
Wilcoxon rank-sum. pNX excluded from this comparison and the exclusion count reported.

**H4.** Higher PDIA6 is associated with shorter biochemical-recurrence-free survival.
Cox proportional hazards with PDIA6 as a **continuous** variable, per one unit of log2 expression. Kaplan-Meier with log-rank on a median split for presentation only.

## 3. Exploratory endpoint

**H5.** PDIA6 remains associated with biochemical recurrence after adjustment.

Multivariate Cox with a covariate set fixed in advance:

| Covariate | Form |
| --- | --- |
| PDIA6 expression | Continuous, log2 |
| ISUP grade group | Ordered factor |
| Pre-operative PSA | Continuous, log transformed |
| Pathological T stage | pT2 vs pT3+ |
| Age at diagnosis | Continuous |

Five covariates is the ceiling set by the event count (see section 6). No covariate is added after the fact.

## 4. Replication check

Tumour versus normal, Wilcoxon rank-sum. This repeats the published finding and serves as a sanity check that the data has been assembled correctly. It is not a novel result and is reported as such.

## 5. Cutpoint policy

Dichotomising a continuous predictor at whichever threshold maximises significance inflates the false positive rate substantially. Therefore:

1. The primary survival analysis keeps PDIA6 continuous.
2. A median split is used for Kaplan-Meier display.
3. If a data-driven cutpoint is explored (`survminer::surv_cutpoint`), it is labelled exploratory, and the continuous and median-split results are reported alongside it in the same table. It never replaces them.

## 6. Power and precision

TCGA-PRAD provides approximately 404 cases with complete clinical annotation, of which roughly 56 experienced biochemical recurrence.

At the conventional ten events per variable, 56 events supports about five covariates. The model in section 3 uses exactly five. The study is likely underpowered to establish PDIA6 as an *independent* prognostic factor; it is adequately powered for the cross-sectional comparisons in sections 1 to 3.

This limitation is stated in the results rather than discovered in review.

## 7. Assumptions and diagnostics

- Normality of log2 expression checked with Shapiro-Wilk and Q-Q plots. Non-parametric tests used throughout on the expectation that normality fails.
- Proportional hazards assumption checked with `cox.zph` and Schoenfeld residual plots. If violated for PDIA6, a time-varying coefficient or a stratified model is fitted and the change recorded as a deviation.
- Missing data: complete-case analysis, with the number excluded at each step reported in a flow diagram. No imputation.

## 8. Multiple testing

Benjamini-Hochberg across the family of clinicopathological comparisons (H1-H3). The survival analyses (H4, H5) are treated as a separate family and reported unadjusted, with the number of tests stated.

## 9. Validation

H1 and H4 repeated in GSE70769 (CamCap), which carries biochemical recurrence follow-up. Validation is confirmatory only: a result that holds in TCGA but not GSE70769 is reported as not replicated.

## 10. Reporting commitment

All results are reported, including null results. Effect sizes with 95% confidence intervals accompany every p-value. If PDIA6 correlates with grade but adds nothing in the multivariate model, that is the finding and it is stated plainly in the abstract.

---

## Deviations

None to date.

| Date | Deviation | Reason |
| --- | --- | --- |
| | | |
