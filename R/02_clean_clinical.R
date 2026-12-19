# 02_clean_clinical.R
# Harmonise the clinical table, derive ISUP grade group, join PDIA6
# expression, and record how many cases are lost at each step.
#
# The exclusion counts here go into the flow diagram in the write-up.
# Record them as you go rather than reconstructing them later.
#
# The column names below follow the common Xena PRAD clinical schema.
# Confirm them against the 00_inspect_sources.R output before running;
# they vary by dataset version.

source("R/utils.R")

expr  <- readRDS(file.path(DATA_DIR, "tcga_prad_expression.rds"))
pheno <- readRDS(file.path(DATA_DIR, "tcga_prad_phenotype.rds"))
surv  <- readRDS(file.path(DATA_DIR, "tcga_prad_survival.rds"))

# ---- PDIA6 expression per sample ----------------------------------------
# Xena expression matrices come gene-by-sample with the gene id in the
# first column.

stopifnot(GENE %in% expr[[1]])

pdia6 <- expr %>%
  filter(.[[1]] == GENE) %>%
  pivot_longer(-1, names_to = "sample_id", values_to = "pdia6_log2") %>%
  select(sample_id, pdia6_log2)

message("PDIA6 measured in ", nrow(pdia6), " samples")

# ---- Sample type ---------------------------------------------------------
# TCGA barcode positions 14-15 encode sample type:
#   01 = primary tumour, 11 = solid tissue normal
pdia6 <- pdia6 %>%
  mutate(
    sample_type = case_when(
      str_sub(sample_id, 14, 15) == "01" ~ "tumour",
      str_sub(sample_id, 14, 15) == "11" ~ "normal",
      TRUE                               ~ NA_character_
    ),
    patient_id = str_sub(sample_id, 1, 12)
  )

table(pdia6$sample_type, useNA = "ifany")

# ---- Clinical variables --------------------------------------------------
clinical <- pheno %>%
  rename(patient_id = sampleID) %>%
  mutate(patient_id = str_sub(patient_id, 1, 12)) %>%
  transmute(
    patient_id,
    gleason_primary   = as.integer(gleason_pattern_primary),
    gleason_secondary = as.integer(gleason_pattern_secondary),
    t_stage_raw       = pathologic_T,
    n_stage_raw       = pathologic_N,
    psa_preop         = as.numeric(psa_value),
    age               = as.integer(age_at_initial_pathologic_diagnosis)
  ) %>%
  distinct(patient_id, .keep_all = TRUE) %>%
  mutate(
    grade_group = gleason_to_grade_group(gleason_primary, gleason_secondary),
    t_stage     = collapse_t_stage(t_stage_raw),
    n_stage     = case_when(
      str_detect(toupper(n_stage_raw), "^N0") ~ "pN0",
      str_detect(toupper(n_stage_raw), "^N1") ~ "pN1",
      TRUE                                    ~ NA_character_   # pNX dropped
    )
  )

message("Clinical rows: ", nrow(clinical))
message("Missing grade group: ", sum(is.na(clinical$grade_group)))
message("pNX or missing nodal status: ", sum(is.na(clinical$n_stage)))

# ---- Biochemical recurrence ---------------------------------------------
# TCGA-PRAD does not carry a dedicated BCR field in every release. The
# disease-free interval (DFI) is the usual proxy. Confirm which field is
# present before relying on it, and say in the write-up which was used.

recurrence <- surv %>%
  rename(patient_id = sample) %>%
  mutate(patient_id = str_sub(patient_id, 1, 12)) %>%
  transmute(
    patient_id,
    bcr_event = as.integer(DFI),
    bcr_time  = as.numeric(DFI.time)
  ) %>%
  filter(!is.na(bcr_event), !is.na(bcr_time)) %>%
  distinct(patient_id, .keep_all = TRUE)

message("Cases with recurrence follow-up: ", nrow(recurrence))
message("Recurrence events: ", sum(recurrence$bcr_event, na.rm = TRUE))

# ---- Assemble ------------------------------------------------------------
tumour <- pdia6 %>%
  filter(sample_type == "tumour") %>%
  distinct(patient_id, .keep_all = TRUE) %>%
  left_join(clinical,   by = "patient_id") %>%
  left_join(recurrence, by = "patient_id")

saveRDS(pdia6,  file.path(DATA_DIR, "pdia6_all_samples.rds"))
saveRDS(tumour, file.path(DATA_DIR, "analysis_cohort.rds"))

message("Analysis cohort: ", nrow(tumour), " primary tumours")
