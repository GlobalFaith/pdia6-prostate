# 04_clinicopathological.R
# H1: PDIA6 increases monotonically across ISUP grade groups 1-5
# H2: PDIA6 higher in pT3+ than pT2
# H3: PDIA6 higher in pN1 than pN0
#
# Per the analysis plan, H1 uses the Jonckheere-Terpstra test, which tests
# an ordered alternative directly. Kruskal-Wallis is reported alongside it
# only for comparison, not as the primary result.
#
# Status: scaffolding, not yet run.

source("R/utils.R")

suppressPackageStartupMessages({
  library(DescTools)
  library(ggpubr)
})

cohort <- readRDS(file.path(DATA_DIR, "analysis_cohort.rds"))

# ---- H1: grade group -----------------------------------------------------
h1_data <- cohort %>%
  filter(!is.na(grade_group), !is.na(pdia6_log2)) %>%
  mutate(grade_group = factor(grade_group, levels = 1:5, ordered = TRUE))

message("H1 n = ", nrow(h1_data))
print(table(h1_data$grade_group))

jt <- DescTools::JonckheereTerpstraTest(
  pdia6_log2 ~ grade_group,
  data        = h1_data,
  alternative = "increasing"
)
print(jt)

kw <- kruskal.test(pdia6_log2 ~ grade_group, data = h1_data)
print(kw)

# Post-hoc only if the trend test is significant, per the plan.
if (jt$p.value < 0.05) {
  dunn <- DescTools::DunnTest(
    pdia6_log2 ~ grade_group,
    data   = h1_data,
    method = "BH"
  )
  print(dunn)
}

# Group medians with IQR, for the results table
h1_summary <- h1_data %>%
  group_by(grade_group) %>%
  summarise(
    n      = n(),
    median = median(pdia6_log2),
    q1     = quantile(pdia6_log2, 0.25),
    q3     = quantile(pdia6_log2, 0.75),
    .groups = "drop"
  )
save_table(h1_summary, "h1_grade_group_summary")

p_h1 <- ggplot(h1_data, aes(grade_group, pdia6_log2)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(width = 0.18, alpha = 0.25, size = 0.8) +
  labs(
    x = "ISUP grade group",
    y = expression(italic(PDIA6)~expression~(log[2])),
    subtitle = sprintf("Jonckheere-Terpstra trend test, p = %.3g", jt$p.value)
  ) +
  theme_classic(base_size = 12)

save_plot(p_h1, "fig_h1_grade_group")

# ---- H2: pathological T stage -------------------------------------------
h2_data <- cohort %>% filter(!is.na(t_stage), !is.na(pdia6_log2))
message("H2 n = ", nrow(h2_data))

h2 <- wilcox.test(pdia6_log2 ~ t_stage, data = h2_data, conf.int = TRUE)
print(h2)

# ---- H3: nodal status ----------------------------------------------------
h3_data <- cohort %>% filter(!is.na(n_stage), !is.na(pdia6_log2))
message("H3 n = ", nrow(h3_data),
        " (pNX and missing excluded: ", nrow(cohort) - nrow(h3_data), ")")

h3 <- wilcox.test(pdia6_log2 ~ n_stage, data = h3_data, conf.int = TRUE)
print(h3)

# ---- Multiple testing across H1-H3 --------------------------------------
family <- tibble(
  hypothesis = c("H1 grade group (trend)", "H2 pT stage", "H3 pN status"),
  test       = c("Jonckheere-Terpstra", "Wilcoxon", "Wilcoxon"),
  n          = c(nrow(h1_data), nrow(h2_data), nrow(h3_data)),
  p_raw      = c(jt$p.value, h2$p.value, h3$p.value)
) %>%
  mutate(p_bh = p.adjust(p_raw, method = "BH"))

print(family)
save_table(family, "clinicopathological_tests")
