# 01_download_data.R
# Retrieve TCGA-PRAD expression and clinical data, and the GSE70769
# validation cohort. Writes into data/, which is gitignored.
#
# Status: scaffolding, not yet run end to end. Object names returned by
# UCSCXenaTools change between dataset versions, so verify column names
# on first run before relying on downstream scripts.

source("R/utils.R")

suppressPackageStartupMessages({
  library(UCSCXenaTools)
})

# ---- TCGA-PRAD from UCSC Xena -------------------------------------------
# Xena serves pre-normalised, log2(x+1) transformed RSEM values, which is
# what the 2023 prostate paper used. Using the same source makes the
# replication check in 03 a like-for-like comparison.

xena_prad <- XenaData %>%
  filter(XenaCohorts == "TCGA Prostate Cancer (PRAD)")

# Expression: gene-level RSEM, log2(norm_count+1)
expr_query <- xena_prad %>%
  filter(str_detect(XenaDatasets, "HiSeqV2$")) %>%
  XenaGenerate() %>%
  XenaQuery()

expr_raw <- XenaDownload(expr_query, destdir = DATA_DIR, trans_slash = TRUE) %>%
  XenaPrepare()

saveRDS(expr_raw, file.path(DATA_DIR, "tcga_prad_expression.rds"))

# Phenotype: clinical annotation including Gleason patterns, pT, pN, PSA
pheno_query <- xena_prad %>%
  filter(str_detect(XenaDatasets, "clinicalMatrix$")) %>%
  XenaGenerate() %>%
  XenaQuery()

pheno_raw <- XenaDownload(pheno_query, destdir = DATA_DIR, trans_slash = TRUE) %>%
  XenaPrepare()

saveRDS(pheno_raw, file.path(DATA_DIR, "tcga_prad_phenotype.rds"))

# Survival: biochemical recurrence / disease-free interval
surv_query <- xena_prad %>%
  filter(str_detect(XenaDatasets, "survival")) %>%
  XenaGenerate() %>%
  XenaQuery()

surv_raw <- XenaDownload(surv_query, destdir = DATA_DIR, trans_slash = TRUE) %>%
  XenaPrepare()

saveRDS(surv_raw, file.path(DATA_DIR, "tcga_prad_survival.rds"))

message("TCGA-PRAD download complete.")

# ---- GSE70769 validation cohort ------------------------------------------
# Run this only when reaching 06_validation.R; it is slow.

download_validation <- function() {
  suppressPackageStartupMessages(library(GEOquery))
  gse <- getGEO("GSE70769", GSEMatrix = TRUE, destdir = DATA_DIR)
  saveRDS(gse, file.path(DATA_DIR, "gse70769.rds"))
  message("GSE70769 download complete.")
}

if (identical(Sys.getenv("FETCH_VALIDATION"), "1")) {
  download_validation()
} else {
  message("Skipping GSE70769. Set FETCH_VALIDATION=1 to download it.")
}
