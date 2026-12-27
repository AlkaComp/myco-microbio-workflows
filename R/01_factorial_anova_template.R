# Factorial ANOVA, residual diagnostics, Tukey HSD, and publication figure
# Input schema: variety, condition, replicate, lesion_area_mm2

library(ggplot2)

input_path <- "data/example_lesion_trial.csv"
df <- read.csv(input_path, stringsAsFactors = TRUE)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# 1. Fit two-way factorial ANOVA
fit <- aov(lesion_area_mm2 ~ variety * condition, data = df)
anova_tbl <- as.data.frame(summary(fit)[[1]])
anova_tbl$term <- trimws(rownames(anova_tbl))
write.csv(anova_tbl, "output/tables/anova_summary.csv", row.names = FALSE)

# 2. Check residual normality (Shapiro-Wilk)
normality <- shapiro.test(residuals(fit))
print(normality)

# 3. Post-hoc Tukey HSD export
tukey_raw <- TukeyHSD(fit)
tukey_tbl <- do.call(rbind, lapply(names(tukey_raw), function(term_name) {
  out <- as.data.frame(tukey_raw[[term_name]])
  out$term <- term_name
  out$comparison <- rownames(out)
  out
}))
write.csv(tukey_tbl, "output/tables/tukey_results.csv", row.names = FALSE)

# 4. Mean and standard error summary for plotting
summary_df <- aggregate(
  lesion_area_mm2 ~ variety + condition,
  data = df,
  FUN = function(x) c(mean = mean(x), se = sd(x) / sqrt(length(x)))
)
summary_df <- do.call(data.frame, summary_df)
names(summary_df)[3:4] <- c("mean_area", "se_area")

# Use Times New Roman explicitly on Windows if preferred:
# windowsFonts(Times = windowsFont("Times New Roman"))
# then set base_family = "Times"
p <- ggplot(summary_df, aes(x = variety, y = mean_area, fill = condition)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_errorbar(
    aes(ymin = mean_area - se_area, ymax = mean_area + se_area),
    position = position_dodge(width = 0.7),
    width = 0.2,
    linewidth = 0.5
  ) +
  labs(
    x = "Variety",
    y = expression("Mean lesion area (mm"^2*")"),
    fill = "Fruit condition"
  ) +
  theme_classic(base_size = 11, base_family = "serif") +
  theme(legend.position = "top")

ggsave(
  filename = "output/figures/lesion_area_summary.png",
  plot = p,
  width = 6.5,
  height = 4.2,
  dpi = 300
)