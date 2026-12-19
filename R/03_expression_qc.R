# 03_expression_qc.R
# Expression distribution, normality check, and the tumour vs normal
# replication check.
#
# The tumour vs normal comparison is NOT a novel result. It repeats the
# published finding and confirms the data has been assembled correctly.
# Report it as a replication check.
#
# Status: scaffolding, not yet run.

source("R/utils.R")

suppressPackageStartupMessages(library(ggpubr))

pdia6 <- readRDS(file.path(DATA_DIR, "pdia6_all_samples.rds")) %>%
  filter(!is.na(sample_type), !is.na(pdia6_log2))

# ---- Distribution --------------------------------------------------------
print(summary(pdia6$pdia6_log2))

sw <- shapiro.test(sample(pdia6$pdia6_log2, min(5000, nrow(pdia6))))
print(sw)
message(
  if (sw$p.value < 0.05) {
    "Normality rejected. Non-parametric tests are appropriate, as planned."
  } else {
    "Normality not rejected. Plan still specifies non-parametric tests; record as a note, not a deviation."
  }
)

p_dist <- ggplot(pdia6, aes(pdia6_log2)) +
  geom_histogram(bins = 40, fill = "grey70", colour = "white") +
  facet_wrap(~sample_type, scales = "free_y") +
  labs(x = expression(italic(PDIA6)~expression~(log[2])), y = "Samples") +
  theme_classic(base_size = 12)

save_plot(p_dist, "fig_expression_distribution")

# ---- Tumour vs normal (replication check) -------------------------------
counts <- table(pdia6$sample_type)
message("normal n = ", counts[["normal"]], ", tumour n = ", counts[["tumour"]])

wt <- wilcox.test(pdia6_log2 ~ sample_type, data = pdia6, conf.int = TRUE)
print(wt)

p_tn <- ggplot(pdia6, aes(sample_type, pdia6_log2)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(width = 0.15, alpha = 0.2, size = 0.8) +
  labs(
    x = NULL,
    y = expression(italic(PDIA6)~expression~(log[2])),
    subtitle = sprintf("Wilcoxon rank-sum, p = %.3g (replication check)", wt$p.value)
  ) +
  theme_classic(base_size = 12)

save_plot(p_tn, "fig_tumour_vs_normal")

save_table(
  tibble(
    comparison      = "tumour vs normal",
    n_normal        = counts[["normal"]],
    n_tumour        = counts[["tumour"]],
    median_normal   = median(pdia6$pdia6_log2[pdia6$sample_type == "normal"]),
    median_tumour   = median(pdia6$pdia6_log2[pdia6$sample_type == "tumour"]),
    location_shift  = unname(wt$estimate),
    ci_low          = wt$conf.int[1],
    ci_high         = wt$conf.int[2],
    p_value         = wt$p.value
  ),
  "tumour_vs_normal"
)
