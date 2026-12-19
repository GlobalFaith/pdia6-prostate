# utils.R — shared helpers
# Status: scaffolding, not yet run end to end.

suppressPackageStartupMessages({
  library(tidyverse)
})

GENE <- "PDIA6"

DATA_DIR    <- "data"
RESULTS_DIR <- "results"

dir.create(DATA_DIR,    showWarnings = FALSE)
dir.create(RESULTS_DIR, showWarnings = FALSE)

#' Map Gleason primary/secondary pattern to ISUP grade group (1-5).
#'
#' Grade group is the modern standard and is ordered, which the primary
#' trend test depends on. Deriving it from the two patterns is more
#' reliable than using the summed score, because 3+4 and 4+3 both sum to
#' 7 but are different grade groups.
gleason_to_grade_group <- function(primary, secondary) {
  total <- primary + secondary
  dplyr::case_when(
    total <= 6                      ~ 1L,
    primary == 3 & secondary == 4   ~ 2L,
    primary == 4 & secondary == 3   ~ 3L,
    total == 8                      ~ 4L,
    total %in% c(9, 10)             ~ 5L,
    TRUE                            ~ NA_integer_
  )
}

#' Collapse pathological T stage to pT2 vs pT3+.
collapse_t_stage <- function(x) {
  x <- toupper(as.character(x))
  dplyr::case_when(
    stringr::str_detect(x, "^T2") ~ "pT2",
    stringr::str_detect(x, "^T3") ~ "pT3+",
    stringr::str_detect(x, "^T4") ~ "pT3+",
    TRUE                          ~ NA_character_
  )
}

#' Write a result table and echo where it went.
save_table <- function(df, name) {
  path <- file.path(RESULTS_DIR, paste0(name, ".csv"))
  readr::write_csv(df, path)
  message("wrote ", path)
  invisible(path)
}

save_plot <- function(p, name, width = 7, height = 5) {
  path <- file.path(RESULTS_DIR, paste0(name, ".png"))
  ggplot2::ggsave(path, p, width = width, height = height, dpi = 300)
  message("wrote ", path)
  invisible(path)
}
