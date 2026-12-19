# 00_inspect_sources.R
# Run this FIRST, before anything else.
#
# It connects to UCSC Xena and prints what is actually there: which PRAD
# datasets exist, and every column name in the clinical and survival
# tables. Nothing is analysed and nothing is written outside data/.
#
# Why this exists: Xena's clinical matrices change between dataset
# versions, so the column names in 02_clean_clinical.R must be checked
# against the live schema. Read the real names here and reconcile 02 in
# one pass rather than hitting errors one at a time.
#
# Output: data/source_inventory.txt

suppressPackageStartupMessages({
  library(UCSCXenaTools)
  library(dplyr)
  library(stringr)
})

dir.create("data", showWarnings = FALSE)
out <- file.path("data", "source_inventory.txt")
con <- file(out, open = "wt")

say <- function(...) {
  line <- paste0(...)
  cat(line, "\n", sep = "")
  writeLines(line, con)
}

say("UCSC Xena source inventory")
say("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say(strrep("=", 70))

# ---- 1. Which PRAD datasets exist? --------------------------------------
say("")
say("1. AVAILABLE TCGA-PRAD DATASETS")
say(strrep("-", 70))

prad <- XenaData %>%
  filter(XenaCohorts == "TCGA Prostate Cancer (PRAD)")

if (nrow(prad) == 0) {
  say("No datasets found under cohort 'TCGA Prostate Cancer (PRAD)'.")
  say("Cohort names change. Candidates containing 'Prostate':")
  XenaData %>%
    filter(str_detect(XenaCohorts, regex("prostate", ignore_case = TRUE))) %>%
    distinct(XenaCohorts) %>%
    pull(XenaCohorts) %>%
    walk(~ say("  ", .x))
  close(con)
  stop("Fix the cohort name in 01_download_data.R, then rerun.")
}

say("Found ", nrow(prad), " datasets. Dataset id, then label:")
for (i in seq_len(nrow(prad))) {
  say("")
  say("  [", i, "] ", prad$XenaDatasets[i])
  say("      label: ", prad$XenaDatasetsLabels[i])
  say("      type : ", prad$Type[i])
}

# Flag the three 01_download_data.R expects
say("")
say("Matches for the patterns used in 01_download_data.R:")
for (pat in c("HiSeqV2$", "clinicalMatrix$", "survival")) {
  hits <- prad$XenaDatasets[str_detect(prad$XenaDatasets, pat)]
  say("  pattern '", pat, "' -> ",
      if (length(hits) == 0) "NO MATCH, fix this in 01" else paste(hits, collapse = ", "))
}

# ---- 2. Clinical column names -------------------------------------------
say("")
say("2. CLINICAL MATRIX COLUMNS")
say(strrep("-", 70))

clin_ds <- prad$XenaDatasets[str_detect(prad$XenaDatasets, "clinicalMatrix$")]

if (length(clin_ds) == 0) {
  say("No clinical matrix found. Check the list in section 1.")
} else {
  clin <- prad %>%
    filter(XenaDatasets == clin_ds[1]) %>%
    XenaGenerate() %>% XenaQuery() %>%
    XenaDownload(destdir = "data", trans_slash = TRUE) %>%
    XenaPrepare()

  say("Dataset: ", clin_ds[1])
  say("Rows: ", nrow(clin), "   Columns: ", ncol(clin))
  say("")
  say("All column names:")
  walk(sort(names(clin)), ~ say("  ", .x))

  # The ones 02_clean_clinical.R expects
  say("")
  say("Columns 02_clean_clinical.R expects:")
  expected <- c("sampleID", "gleason_pattern_primary", "gleason_pattern_secondary",
                "pathologic_T", "pathologic_N", "psa_value",
                "age_at_initial_pathologic_diagnosis")
  for (col in expected) {
    present <- col %in% names(clin)
    say("  ", if (present) "OK      " else "MISSING ", col)
    if (!present) {
      # Suggest near matches so the fix is obvious
      stem <- str_split(col, "_")[[1]][1]
      near <- names(clin)[str_detect(names(clin), regex(stem, ignore_case = TRUE))]
      if (length(near) > 0) {
        say("            candidates: ", paste(head(near, 8), collapse = ", "))
      }
    }
  }

  # Show the values actually used, so collapsing rules can be checked
  say("")
  say("Observed values in staging and grade columns:")
  for (col in intersect(c("pathologic_T", "pathologic_N",
                          "gleason_pattern_primary", "gleason_pattern_secondary",
                          "gleason_score"), names(clin))) {
    vals <- sort(unique(as.character(clin[[col]])))
    say("  ", col, ": ", paste(head(vals, 20), collapse = " | "))
  }
}

# ---- 3. Survival / recurrence columns -----------------------------------
say("")
say("3. SURVIVAL TABLE COLUMNS")
say(strrep("-", 70))

surv_ds <- prad$XenaDatasets[str_detect(prad$XenaDatasets, "survival")]

if (length(surv_ds) == 0) {
  say("No survival dataset found. Biochemical recurrence may only be")
  say("available via the clinical matrix or cBioPortal. Check section 2.")
} else {
  surv <- prad %>%
    filter(XenaDatasets == surv_ds[1]) %>%
    XenaGenerate() %>% XenaQuery() %>%
    XenaDownload(destdir = "data", trans_slash = TRUE) %>%
    XenaPrepare()

  say("Dataset: ", surv_ds[1])
  say("Rows: ", nrow(surv), "   Columns: ", ncol(surv))
  say("")
  walk(sort(names(surv)), ~ say("  ", .x))

  # Event counts decide whether the Cox model in 05 is viable at all
  say("")
  say("Event counts (this sets the covariate ceiling in 05_survival.R):")
  for (col in intersect(c("DFI", "PFI", "OS", "DSS"), names(surv))) {
    n_ev <- sum(surv[[col]] == 1, na.rm = TRUE)
    n_ok <- sum(!is.na(surv[[col]]))
    say("  ", col, ": ", n_ev, " events out of ", n_ok, " with follow-up",
        "  -> supports ~", floor(n_ev / 10), " covariates at 10 EPV")
  }
}

# ---- 4. Is PDIA6 in the expression matrix? ------------------------------
say("")
say("4. PDIA6 IN THE EXPRESSION MATRIX")
say(strrep("-", 70))
say("Not checked here: the expression matrix is large and is downloaded")
say("by 01_download_data.R. After running it, confirm with:")
say("  expr <- readRDS('data/tcga_prad_expression.rds')")
say("  'PDIA6' %in% expr[[1]]")
say("If FALSE, the matrix may use Ensembl ids rather than gene symbols;")
say("PDIA6 is ENSG00000143870.")

say("")
say(strrep("=", 70))
say("Inventory written to ", out)
say("Next: correct the column names in R/02_clean_clinical.R to match")
say("section 2 above, then run 01_download_data.R.")

close(con)
