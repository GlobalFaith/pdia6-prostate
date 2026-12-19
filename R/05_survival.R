# 05_survival.R
# H4: higher PDIA6 associated with shorter biochemical-recurrence-free survival
# H5: does PDIA6 survive adjustment for grade group, PSA, pT stage and age?
#
# H5 is the question that decides whether PDIA6 adds anything clinically.
# A null result is the finding, not a failure. Report it either way.
#
# Status: scaffolding, not yet run.

source("R/utils.R")

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
})

cohort <- readRDS(file.path(DATA_DIR, "analysis_cohort.rds")) %>%
  filter(!is.na(bcr_time), !is.na(bcr_event), !is.na(pdia6_log2))

n_events <- sum(cohort$bcr_event)
message("Cases with follow-up: ", nrow(cohort))
message("Recurrence events: ", n_events)
message("Events per variable at 5 covariates: ", round(n_events / 5, 1))

if (n_events < 50) {
  warning("Fewer than 50 events. The multivariate model in H5 is underpowered; ",
          "report it as exploratory and say so in the abstract.")
}

surv_obj <- Surv(cohort$bcr_time, cohort$bcr_event)

# ---- H4 primary: PDIA6 continuous ---------------------------------------
cox_uni <- coxph(surv_obj ~ pdia6_log2, data = cohort)
print(summary(cox_uni))

ph_uni <- cox.zph(cox_uni)
print(ph_uni)
if (any(ph_uni$table[, "p"] < 0.05)) {
  warning("Proportional hazards assumption violated. Fit a time-varying ",
          "coefficient or stratified model and log this as a deviation.")
}

# ---- H4 display: median split -------------------------------------------
cohort <- cohort %>%
  mutate(pdia6_median = if_else(
    pdia6_log2 > median(pdia6_log2), "high", "low"
  ))

fit_km <- survfit(Surv(bcr_time, bcr_event) ~ pdia6_median, data = cohort)
lr <- survdiff(Surv(bcr_time, bcr_event) ~ pdia6_median, data = cohort)
print(lr)

p_km <- ggsurvplot(
  fit_km, data = cohort,
  pval = TRUE, risk.table = TRUE, conf.int = TRUE,
  xlab = "Days", ylab = "Recurrence-free survival",
  legend.title = "PDIA6 (median split)",
  palette = c("grey30", "grey65")
)
ggsave(file.path(RESULTS_DIR, "fig_h4_km_median.png"),
       print(p_km), width = 7, height = 7, dpi = 300)

# ---- H4 exploratory: data-driven cutpoint -------------------------------
# Reported ALONGSIDE the continuous and median results, never instead of
# them. See section 5 of the analysis plan.
cut <- surv_cutpoint(cohort, time = "bcr_time", event = "bcr_event",
                     variables = "pdia6_log2")
message("Optimal cutpoint (exploratory): ", round(cut$cutpoint$cutpoint, 3))

cohort$pdia6_optimal <- surv_categorize(cut)$pdia6_log2
cox_opt <- coxph(Surv(bcr_time, bcr_event) ~ pdia6_optimal, data = cohort)

# ---- H5: multivariate ----------------------------------------------------
mv_data <- cohort %>%
  filter(!is.na(grade_group), !is.na(psa_preop), !is.na(t_stage), !is.na(age)) %>%
  mutate(
    grade_group = factor(grade_group, levels = 1:5, ordered = TRUE),
    log_psa     = log(psa_preop + 0.1),
    t_stage     = factor(t_stage, levels = c("pT2", "pT3+"))
  )

message("H5 complete cases: ", nrow(mv_data),
        " (dropped ", nrow(cohort) - nrow(mv_data), ")")
message("H5 events: ", sum(mv_data$bcr_event))

cox_mv <- coxph(
  Surv(bcr_time, bcr_event) ~ pdia6_log2 + grade_group + log_psa + t_stage + age,
  data = mv_data
)
print(summary(cox_mv))

ph_mv <- cox.zph(cox_mv)
print(ph_mv)

# ---- Results table -------------------------------------------------------
tidy_cox <- function(model, label) {
  s  <- summary(model)
  cf <- s$coefficients
  ci <- s$conf.int
  tibble(
    model    = label,
    term     = rownames(cf),
    hr       = cf[, "exp(coef)"],
    ci_low   = ci[, "lower .95"],
    ci_high  = ci[, "upper .95"],
    p_value  = cf[, "Pr(>|z|)"]
  )
}

results <- bind_rows(
  tidy_cox(cox_uni, "H4 univariate, continuous"),
  tidy_cox(cox_opt, "H4 exploratory, optimal cutpoint"),
  tidy_cox(cox_mv,  "H5 multivariate")
)

print(results, n = Inf)
save_table(results, "survival_models")
