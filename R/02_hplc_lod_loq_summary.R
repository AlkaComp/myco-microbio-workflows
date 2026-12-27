# HPLC mycotoxin screening summary with LOD/LOQ handling, Fisher's exact test,
# and publication-ready figure export.
# Input schema: stage, analyte, replicate, result_ppb, lod_ppb, loq_ppb

library(ggplot2)

input_path <- "data/example_hplc_mycotoxins.csv"
use_se <- FALSE # FALSE = error bars show +/- SD; TRUE = +/- SE

df <- read.csv(input_path, stringsAsFactors = FALSE)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# Preserve logical processing order for default stages; otherwise use file order
default_stages <- c("Raw Grain", "Process Water", "Fermented Dough", "Cooked Product")
if (all(df$stage %in% default_stages)) {
  df$stage <- factor(df$stage, levels = default_stages)
} else {
  df$stage <- factor(df$stage, levels = unique(df$stage))
}
df$analyte <- factor(df$analyte, levels = unique(df$analyte))

# 1. Parse raw readings and classify against analytical LOD and LOQ
# Strings such as ND, <LOD, BDL, BLQ, or any "<value" are treated as < LOD
raw_str <- trimws(toupper(as.character(df$result_ppb)))
is_censored <- startsWith(raw_str, "<") |
  raw_str %in% c("", "NA", "ND", "N.D.", "BDL", "BLQ")
df$numeric_ppb <- ifelse(is_censored, NA_real_, suppressWarnings(as.numeric(raw_str)))

df$status <- ifelse(
  is.na(df$numeric_ppb) | df$numeric_ppb < df$lod_ppb,
  "< LOD",
  ifelse(df$numeric_ppb < df$loq_ppb, "> LOD and < LOQ", ">= LOQ")
)

# 2. Summary statistics per stage and analyte (quantifiable values only)
groups <- split(df, list(df$stage, df$analyte), drop = TRUE)

summary_list <- lapply(groups, function(g) {
  vals_quant <- g$numeric_ppb[g$status == ">= LOQ"]
  n_total <- nrow(g)
  n_lt_lod <- sum(g$status == "< LOD")
  n_trace <- sum(g$status == "> LOD and < LOQ")
  n_ge_loq <- length(vals_quant)
  n_detected <- n_trace + n_ge_loq
  
  mean_q <- if (n_ge_loq >= 1) mean(vals_quant) else NA_real_
  sd_q   <- if (n_ge_loq >= 2) sd(vals_quant) else NA_real_
  se_q   <- if (n_ge_loq >= 2) sd_q / sqrt(n_ge_loq) else NA_real_
  
  reporting_label <- if (n_ge_loq >= 2) {
    err_val <- if (use_se) se_q else sd_q
    sprintf("%.2f +/- %.2f", mean_q, err_val)
  } else if (n_ge_loq == 1) {
    sprintf("%.2f (n=1 >= LOQ)", mean_q)
  } else if (n_trace > 0) {
    "> LOD and < LOQ"
  } else {
    "< LOD"
  }
  
  data.frame(
    stage = g$stage[1],
    analyte = g$analyte[1],
    n_total = n_total,
    n_lt_lod = n_lt_lod,
    n_trace = n_trace,
    n_ge_loq = n_ge_loq,
    detection_rate_pct = round(100 * n_detected / n_total, 1),
    quant_rate_pct = round(100 * n_ge_loq / n_total, 1),
    lod_ppb = g$lod_ppb[1],
    loq_ppb = g$loq_ppb[1],
    mean_quant_ppb = round(mean_q, 3),
    sd_quant_ppb = round(sd_q, 3),
    se_quant_ppb = round(se_q, 3),
    reporting_value = reporting_label,
    stringsAsFactors = FALSE
  )
})

summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL
summary_df$stage <- factor(summary_df$stage, levels = levels(df$stage))
summary_df$analyte <- factor(summary_df$analyte, levels = levels(df$analyte))
summary_df <- summary_df[order(summary_df$analyte, summary_df$stage), ]
write.csv(summary_df, "output/tables/hplc_lod_loq_summary.csv", row.names = FALSE)

print(summary_df[, c("stage", "analyte", "reporting_value", "detection_rate_pct", "quant_rate_pct")])

# 3. Fisher's exact test for detection frequency (>= LOD vs < LOD) across stages
fisher_list <- lapply(levels(df$analyte), function(an) {
  sub_df <- df[df$analyte == an, ]
  detected_flag <- factor(
    ifelse(sub_df$status == "< LOD", "< LOD", ">= LOD"),
    levels = c("< LOD", ">= LOD")
  )
  tbl <- table(sub_df$stage, detected_flag)
  valid_rows <- rowSums(tbl) > 0
  valid_cols <- colSums(tbl) > 0
  
  if (sum(valid_rows) >= 2 && sum(valid_cols) >= 2) {
    ft <- fisher.test(tbl[valid_rows, valid_cols, drop = FALSE])
    data.frame(
      analyte = an,
      test_status = "Computed",
      p_value = signif(ft$p.value, 4),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      analyte = an,
      test_status = "Skipped (no variation across detection categories)",
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )
  }
})

fisher_df <- do.call(rbind, fisher_list)
write.csv(fisher_df, "output/tables/hplc_detection_fisher_tests.csv", row.names = FALSE)
print(fisher_df)

# 4. Faceted publication plot (omits analytes with zero >= LOQ observations)
has_quant <- tapply(summary_df$n_ge_loq, summary_df$analyte, function(x) any(x >= 1))
plot_analytes <- names(has_quant)[has_quant]
omitted_analytes <- names(has_quant)[!has_quant]

if (length(omitted_analytes) > 0) {
  message("Omitted from bar chart (no values >= LOQ): ", paste(omitted_analytes, collapse = ", "))
}

if (length(plot_analytes) > 0) {
  plot_df <- summary_df[summary_df$analyte %in% plot_analytes, ]
  plot_df$analyte <- factor(plot_df$analyte, levels = plot_analytes)
  plot_df$err_val <- if (use_se) plot_df$se_quant_ppb else plot_df$sd_quant_ppb
  plot_df$label_text <- ifelse(
    plot_df$n_ge_loq >= 1,
    sprintf("%.2f", plot_df$mean_quant_ppb),
    ifelse(plot_df$n_trace > 0, "Trace*", "< LOD")
  )
  plot_df$label_y <- ifelse(
    is.na(plot_df$mean_quant_ppb),
    0,
    plot_df$mean_quant_ppb + ifelse(is.na(plot_df$err_val), 0, plot_df$err_val)
  )
  
  bar_df <- plot_df[!is.na(plot_df$mean_quant_ppb), ]
  err_df <- plot_df[!is.na(plot_df$err_val), ]
  
  err_note <- if (use_se) "mean \u00b1 SE" else "mean \u00b1 SD"
  omitted_note <- if (length(omitted_analytes) > 0) {
    paste0(" Omitted (< LOQ across all stages): ", paste(omitted_analytes, collapse = ", "), ".")
  } else {
    ""
  }
  caption_txt <- paste0(
    "Bars show ", err_note, " of quantifiable (\u2265 LOQ) replicates.",
    " *Trace = detected (> LOD and < LOQ), excluded from bar height.",
    omitted_note
  )
  
  # On Windows, uncomment below to bind Times New Roman explicitly:
  # windowsFonts(Times = windowsFont("Times New Roman"))
  # then set base_family = "Times"
  p <- ggplot(plot_df, aes(x = stage, y = mean_quant_ppb)) +
    geom_col(data = bar_df, fill = "#4C6A88", width = 0.62) +
    geom_errorbar(
      data = err_df,
      aes(ymin = pmax(0, mean_quant_ppb - err_val), ymax = mean_quant_ppb + err_val),
      width = 0.22,
      linewidth = 0.5
    ) +
    geom_text(
      aes(y = label_y, label = label_text),
      vjust = -0.45,
      size = 3.1,
      family = "serif"
    ) +
    facet_wrap(~ analyte, scales = "free_y") +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
    labs(
      x = "Processing stage",
      y = "Concentration (ppb)",
      caption = caption_txt
    ) +
    theme_classic(base_size = 11, base_family = "serif") +
    theme(
      axis.text.x = element_text(angle = 20, hjust = 1),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.caption = element_text(hjust = 0, size = 8.5)
    )
  
  ggsave(
    filename = "output/figures/hplc_concentration_summary.png",
    plot = p,
    width = 8.5,
    height = 4.2,
    dpi = 300
  )
}