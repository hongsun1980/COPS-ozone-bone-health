# ==============================================================================
# Figure 2: candidate-mediator screening and forest plot
# Generated from: 图3的数据表，带可信区间.R; Figure2.R
# Original files are preserved in Desktop\NC\code and its backup directory.
# ==============================================================================

# Prepare the female COPS mediation dataset and screen candidate mediators.
result_dir <- Sys.getenv("COPS_RESULT_DIR", unset = file.path(getwd(), "results"))
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
figure_dir <- file.path(result_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

#
# Required input:
#   exp.lag1_female: a list of sex-restricted annual lag data tables ordered
#   from Lag 0 through Lag 13. Participant rows must be aligned across elements.
#
# This script uses the conservative inner ozone interval of 90-105 ug/m3.
# The broader curve-derived empirical interval reported in the manuscript is
# approximately 85-108 ug/m3.

required_objects <- "exp.lag1_female"
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects) > 0) {
  stop(
    "Missing required input objects: ",
    paste(missing_objects, collapse = ", "),
    ". Create the female Lag 0-13 list before running this script."
  )
}

required_packages <- c("data.table", "mediation", "splines")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

library(data.table)
library(mediation)
library(splines)

set.seed(2026)

# Keep Lag 0 through Lag 13 (14 annual exposure estimates).
if (length(exp.lag1_female) < 14) {
  stop("exp.lag1_female must contain at least 14 aligned lag datasets.")
}
exp.lag1_subset <- exp.lag1_female[1:14]

row_counts <- vapply(exp.lag1_subset, nrow, integer(1))
if (length(unique(row_counts)) != 1) {
  stop("Lag datasets are not row-aligned: row counts differ across Lag 0-13.")
}
cat("Female subgroup size:", row_counts[[1]], "\n")

required_lag_columns <- c("O3", "PM2.5")
missing_lag_columns <- unique(unlist(lapply(
  exp.lag1_subset,
  function(x) setdiff(required_lag_columns, names(x))
)))
if (length(missing_lag_columns) > 0) {
  stop("Missing lag-data columns: ", paste(missing_lag_columns, collapse = ", "))
}

o3_matrix <- do.call(cbind, lapply(exp.lag1_subset, function(df) df$O3))
pm25_matrix <- do.call(cbind, lapply(exp.lag1_subset, function(df) df$PM2.5))

analysis_df <- as.data.table(copy(exp.lag1_subset[[1]]))
analysis_df[, cb_pm25_mean := rowMeans(pm25_matrix, na.rm = TRUE)]

# Conservative inner interval nested within the 85-108 ug/m3 empirical range.
conservative_o3_lower <- 90
conservative_o3_upper <- 105
in_window_matrix <- (
  o3_matrix >= conservative_o3_lower &
    o3_matrix <= conservative_o3_upper
)
analysis_df[, Years_in_Window := rowSums(in_window_matrix, na.rm = TRUE)]

# N11: total PINP (bone formation); N10: beta-CTX (bone resorption).
analysis_df[, N11_N10_Ratio := N11_fin / N10_fin]
analysis_df[!is.finite(N11_N10_Ratio), N11_N10_Ratio := NA_real_]

summary(analysis_df$N11_N10_Ratio)
summary(analysis_df$Years_in_Window)

mediators <- c(
  "N1_fin.y", "N2_fin", "N3_fin", "N4_fin", "N5_fin", "N6_fin",
  "N7_fin", "N8_fin", "N9_fin", "N10_fin", "N11_fin",
  "N11_N10_Ratio"
)
missing_mediators <- setdiff(mediators, names(analysis_df))
if (length(missing_mediators) > 0) {
  stop("Missing mediator columns: ", paste(missing_mediators, collapse = ", "))
}

mediation_results_summary <- data.frame()

for (m in mediators) {
  cat("\nProcessing mediator:", m, "\n")

  required_vars <- c(
    "Years_in_Window", m, "Osteo_Combined", "BMI_fin", "AGE",
    "tmp", "uv", "cb_pm25_mean", "N8_fin"
  )
  missing_vars <- setdiff(required_vars, names(analysis_df))
  if (length(missing_vars) > 0) {
    stop("Missing analysis columns: ", paste(missing_vars, collapse = ", "))
  }

  temp_df <- analysis_df[
    complete.cases(analysis_df[, ..required_vars]),
    ..required_vars
  ]
  cat("Complete-case sample size:", nrow(temp_df), "\n")

  med_formula <- as.formula(paste(
    m,
    "~ Years_in_Window + BMI_fin + ns(AGE, df=3) +",
    "ns(tmp, df=3) + ns(uv, df=3) + cb_pm25_mean"
  ))
  med_model <- lm(med_formula, data = temp_df)

  out_formula <- as.formula(paste(
    "I(Osteo_Combined == 2) ~ Years_in_Window +", m,
    "+ BMI_fin + ns(AGE, df=3) + ns(tmp, df=3) +",
    "ns(uv, df=3) + cb_pm25_mean"
  ))
  out_model <- glm(
    out_formula,
    family = binomial(link = "logit"),
    data = temp_df
  )

  tryCatch({
    med_out <- mediate(
      med_model,
      out_model,
      treat = "Years_in_Window",
      mediator = m,
      sims = 1000
    )
    res_summary <- summary(med_out)

    row_data <- data.frame(
      Mediator = m,
      ACME_Estimate = res_summary$d0,
      ACME_Lower = res_summary$d0.ci[1],
      ACME_Upper = res_summary$d0.ci[2],
      ACME_Pval = res_summary$d0.p,
      ADE_Estimate = res_summary$z0,
      ADE_Lower = res_summary$z0.ci[1],
      ADE_Upper = res_summary$z0.ci[2],
      ADE_Pval = res_summary$z0.p,
      Total_Estimate = res_summary$tau.coef,
      Total_Lower = res_summary$tau.ci[1],
      Total_Upper = res_summary$tau.ci[2],
      Total_Pval = res_summary$tau.p,
      Prop_Estimate = res_summary$n0,
      Prop_Lower = res_summary$n0.ci[1],
      Prop_Upper = res_summary$n0.ci[2],
      Prop_Pval = res_summary$n0.p,
      Analysis_N = nrow(temp_df),
      O3_Lower = conservative_o3_lower,
      O3_Upper = conservative_o3_upper
    )
    mediation_results_summary <- rbind(
      mediation_results_summary,
      row_data
    )
  }, error = function(e) {
    warning("Mediator ", m, " failed: ", conditionMessage(e))
  })
}

print(mediation_results_summary)

# RData output is for restricted local use only and must not be uploaded.
save(
  mediation_results_summary,
  file = file.path(result_dir, "female_mediation_results.RData")
)

# This aggregate table can be reviewed for public release and source-data use.
write.csv(
  mediation_results_summary,
  file.path(result_dir, "Figure2_mediation_results.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Build Figure 2 directly from the model output above.
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install required package: ggplot2")
}
library(ggplot2)

mediator_labels <- c(
  N1_fin.y = "Fasting Glucose",
  N2_fin = "Triglycerides",
  N3_fin = "Total Cholesterol",
  N4_fin = "LDL-C",
  N5_fin = "HDL-C",
  N6_fin = "Serum Calcium",
  N7_fin = "Serum Phosphorus",
  N8_fin = "25(OH)D",
  N9_fin = "ALP",
  N10_fin = "beta-CTX",
  N11_fin = "Total PINP",
  N11_N10_Ratio = "PINP/beta-CTX Ratio"
)

figure2_data <- mediation_results_summary
figure2_data$Mediator_Label <- unname(
  mediator_labels[figure2_data$Mediator]
)
figure2_data$Category <- c(
  rep("Glucolipid Metabolism", 5),
  rep("Ca-P and Vitamin D Metabolism", 3),
  rep("Bone Turnover Markers", 4)
)
figure2_data$Estimate <- figure2_data$Prop_Estimate * 100
figure2_data$Lower <- figure2_data$Prop_Lower * 100
figure2_data$Upper <- figure2_data$Prop_Upper * 100
figure2_data$Significance <- ifelse(
  figure2_data$Prop_Pval < 0.05,
  "Significant",
  "Non-significant"
)
figure2_data$Category <- factor(
  figure2_data$Category,
  levels = c(
    "Glucolipid Metabolism",
    "Ca-P and Vitamin D Metabolism",
    "Bone Turnover Markers"
  )
)
figure2_data$Mediator_Label <- factor(
  figure2_data$Mediator_Label,
  levels = rev(unname(mediator_labels))
)

figure2_plot <- ggplot(
  figure2_data,
  aes(x = Estimate, y = Mediator_Label, color = Significance)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray50",
    linewidth = 0.5
  ) +
  geom_errorbar(
    aes(xmin = Lower, xmax = Upper),
    width = 0.2,
    linewidth = 0.8,
    orientation = "y"
  ) +
  geom_point(size = 3.8) +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(
    values = c(
      "Non-significant" = "black",
      "Significant" = "#E63946"
    )
  ) +
  labs(x = "Proportion Mediated (%)", y = NULL) +
  theme_bw() +
  theme(
    panel.border = element_rect(
      color = "gray22",
      fill = NA,
      linewidth = 0.6
    ),
    panel.grid.major = element_line(color = "grey95", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(
      fill = "grey95",
      color = "gray22",
      linewidth = 0.6
    ),
    strip.text.y = element_text(angle = 0, face = "bold", size = 9),
    axis.text = element_text(color = "black", size = 10),
    axis.title.x = element_text(
      size = 11,
      face = "bold",
      margin = margin(t = 10)
    ),
    legend.position = "bottom",
    legend.title = element_blank()
  )

print(figure2_plot)
ggsave(
  file.path(figure_dir, "Figure2_mediation_screen.pdf"),
  figure2_plot,
  width = 9,
  height = 5,
  device = cairo_pdf
)

write.csv(
  figure2_data,
  file.path(result_dir, "Figure2_source_data.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
