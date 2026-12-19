# PDIA6 expression and clinicopathological markers of aggressiveness in prostate cancer

Does elevated PDIA6 expression track with how aggressively prostate cancer behaves in patients?

**Status:** in progress. Analysis plan pre-specified; data acquisition under way. No results yet.

Scripts are written against the UCSC Xena PRAD schema. Dataset identifiers and clinical column names vary between Xena versions, so run `R/00_inspect_sources.R` first and reconcile `R/02_clean_clinical.R` against its output.

**Author:** Faith Isaac James — MSc Cancer and Molecular Diagnostics, Teesside University

---

## Background and gap

PDIA6 (protein disulfide isomerase family A member 6) is a chaperone of the endoplasmic reticulum that is overexpressed across many tumour types. In prostate cancer, *PDIA6 and Maspin in Prostate Cancer* (Anticancer Research, 2023) [1] showed PDIA6 is raised in tumour tissue compared with normal prostate, and that knocking it down reduces proliferation in DU145, PC3 and LNCaP cell lines. That study analysed TCGA RNA-seq from 100 normal and 495 primary adenocarcinoma samples, and concluded PDIA6 is a candidate therapeutic target.

It compared normal tissue against primary tumour only. It did not stratify PDIA6 by grade, stage, nodal status or outcome.

In other cancers that stratification has been informative:

- **Non-small cell lung cancer** — PDIA6 staining rose progressively with tumour stage [2].
- **Gastric cancer** — high PDIA6 was associated with poor differentiation, perineural invasion and advanced TNM stage [3].
- **Breast and ovarian cancer** — higher PDIA6 in node-positive disease, and increasing expression with progression, as reviewed in [1].

**The gap:** whether the cellular effects of PDIA6 in prostate cancer are reflected in clinical indicators of aggressiveness has not been tested.

## Research question

Is elevated PDIA6 expression associated with clinical indicators of prostate cancer aggressiveness — ISUP grade group, pathological tumour stage, lymph node involvement and biochemical recurrence?

### Hypotheses

| # | Hypothesis | Type |
| --- | --- | --- |
| H1 | PDIA6 expression increases monotonically across ISUP grade groups 1–5 | Primary |
| H2 | PDIA6 is higher in pT3/pT4 than pT2 disease | Secondary |
| H3 | PDIA6 is higher in node-positive (pN1) than node-negative (pN0) disease | Secondary |
| H4 | Higher PDIA6 is associated with shorter biochemical-recurrence-free survival | Secondary |
| H5 | PDIA6 remains associated with biochemical recurrence after adjusting for grade group, PSA, pT stage and age | Exploratory |

H5 is the one that decides whether PDIA6 adds anything beyond existing clinical variables. A null result there is reported as a finding.

## Data

| Source | Use | Access |
| --- | --- | --- |
| TCGA-PRAD (UCSC Xena) | Primary cohort: RNA-seq + clinical | Open |
| TCGA-PRAD (GDC via `TCGAbiolinks`) | Cross-check of clinical annotation | Open |
| GSE70769 (CamCap) | Independent validation, has biochemical recurrence | Open |

No controlled-access data is used, so no dbGaP application is required.

Raw and intermediate data files are **not** committed to this repository. `R/01_download_data.R` retrieves them into `data/`, which is gitignored.

## Pre-specified analysis plan

Written before any outcome data was examined. See [`docs/analysis-plan.md`](docs/analysis-plan.md) for the full version.

Summary:

1. **Expression distribution** — log2 transform, inspect, confirm non-normality (Shapiro-Wilk).
2. **Tumour vs normal** — Wilcoxon rank-sum, as a replication check against Cunliffe et al.
3. **H1, grade group** — Jonckheere-Terpstra test for ordered alternatives, which tests monotonic trend directly. Dunn's post-hoc, Benjamini-Hochberg corrected.
4. **H2, H3** — Wilcoxon rank-sum.
5. **H4** — PDIA6 kept continuous in the primary model. Kaplan-Meier with log-rank on a median split for display. Any data-driven cutpoint is reported as exploratory alongside the continuous and median-split results.
6. **H5** — Cox proportional hazards with grade group, pre-operative PSA, pT stage and age. Proportional hazards assumption checked with `cox.zph`.
7. **Multiple testing** — Benjamini-Hochberg across the clinicopathological comparisons.
8. **Validation** — H1 and H4 repeated in GSE70769.

### Power

TCGA-PRAD carries roughly 56 biochemical recurrence events among ~404 cases with complete clinical data. At ten events per variable, that supports about five covariates in a Cox model, which is why the covariate set above is fixed in advance and not expanded.

## Repository structure

```
R/
  00_inspect_sources.R    print what Xena actually holds; RUN THIS FIRST
  01_download_data.R      retrieve TCGA-PRAD and GSE70769
  02_clean_clinical.R     harmonise clinical variables, derive grade group
  03_expression_qc.R      distributions, transformation, tumour vs normal
  04_clinicopathological.R  H1-H3
  05_survival.R           H4-H5
  06_validation.R         GSE70769
  utils.R                 shared helpers
docs/
  analysis-plan.md        pre-specified plan
data/                     gitignored, populated by 01_download_data.R
results/                  figures and tables
```

## Requirements

R 4.3 or later.

```r
install.packages(c("tidyverse", "survival", "survminer", "ggpubr", "DescTools"))

if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("UCSCXenaTools", "TCGAbiolinks", "GEOquery"))
```

## Reproducing

```bash
Rscript R/00_inspect_sources.R   # inventory first; fix column names in 02
Rscript R/01_download_data.R
Rscript R/02_clean_clinical.R
Rscript R/03_expression_qc.R
Rscript R/04_clinicopathological.R
Rscript R/05_survival.R
Rscript R/06_validation.R
```

## References

1. Smulders-Srinivasan TK, Jenkinson SE, Brown LJ, Lenis VP, Bass R. PDIA6 and Maspin in Prostate Cancer. *Anticancer Research* 2023 Dec;43(12):5331–5340. doi:10.21873/anticanres.16736. PMID: 38030170.
2. Bai Y, Liu X, Qi X, Liu X, Peng F, Li H, Fu H, Pei S, Chen L, Chi X, Zhang L, Zhu X, Song Y, Wang Y, Meng S, Jiang T, Shao S. PDIA6 modulates apoptosis and autophagy of non-small cell lung cancer cells via the MAP4K1/JNK signaling pathway. *EBioMedicine* 2019 Apr;42:311–325. doi:10.1016/j.ebiom.2019.03.045.
3. Tian Z, Cheng Y, Zhou J, Li R, Sun Q, Wang D, et al. PDIA6–SCD1 Axis Rewires Lipid Metabolism to Drive Gastric Cancer Progression. *Advanced Science* 2026;13(48):e75923. doi:10.1002/advs.75923. PMID: 42234404. (Tian and Cheng contributed equally as co-first authors.)

## Licence

MIT. See `LICENSE`.
