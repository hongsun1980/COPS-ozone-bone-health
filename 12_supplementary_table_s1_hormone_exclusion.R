# Supplementary Table S1: mediation after excluding hormone-medication users

packages <- c("mediation", "splines", "flextable", "officer")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("female_df")) stop("Missing restricted input object: female_df")

table_dir <- Sys.getenv("COPS_TABLE_DIR", file.path(getwd(), "results", "tables"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# Confirm this coding against the final COPS data dictionary before release.
hormone_use_code <- 1
source_data <- as.data.frame(female_df)
if (!"B11_Fin" %in% names(source_data)) stop("Missing hormone-use variable: B11_Fin")

n_original <- nrow(source_data)
n_hormone_users <- sum(source_data$B11_Fin == hormone_use_code, na.rm = TRUE)
analysis_data <- source_data[
  !is.na(source_data$B11_Fin) & source_data$B11_Fin != hormone_use_code,
]
n_after_exclusion <- nrow(analysis_data)

mediators <- c(N9_fin = "ALP", N11_fin = "PINP")
base_covariates <- c(
  "BMI_fin", "Smoke", "Drink", "cb_pm25_mean",
  "AGE", "tmp", "uv"
)
results <- list()

for (mediator_name in names(mediators)) {
  required <- c(
    "Years_in_Window", mediator_name, "Osteo_Combined", base_covariates
  )
  missing_columns <- setdiff(required, names(analysis_data))
  if (length(missing_columns)) {
    stop("Missing columns: ", paste(missing_columns, collapse = ", "))
  }
  model_data <- analysis_data[
    stats::complete.cases(analysis_data[, required]), required
  ]
  model_data$osteoporosis <- as.integer(model_data$Osteo_Combined == 2)

  adjustment <- paste(
    "BMI_fin + Smoke + Drink + cb_pm25_mean",
    "+ splines::ns(AGE, df=4)",
    "+ splines::ns(tmp, df=4)",
    "+ splines::ns(uv, df=4)"
  )
  mediator_model <- stats::lm(
    stats::as.formula(paste(
      mediator_name, "~ Years_in_Window +", adjustment
    )),
    data = model_data
  )
  outcome_model <- stats::glm(
    stats::as.formula(paste(
      "osteoporosis ~ Years_in_Window +", mediator_name, "+", adjustment
    )),
    family = stats::binomial(link = "logit"),
    data = model_data
  )

  set.seed(2026)
  mediation_result <- mediation::mediate(
    mediator_model,
    outcome_model,
    treat = "Years_in_Window",
    mediator = mediator_name,
    sims = 1000
  )
  sm <- summary(mediation_result)
  results[[mediator_name]] <- data.frame(
    Mediator = unname(mediators[mediator_name]),
    N = nrow(model_data),
    ACME = sm$d.avg,
    ACME_Lower = sm$d.avg.ci[1],
    ACME_Upper = sm$d.avg.ci[2],
    ACME_P = sm$d.avg.p,
    ADE = sm$z.avg,
    ADE_Lower = sm$z.avg.ci[1],
    ADE_Upper = sm$z.avg.ci[2],
    ADE_P = sm$z.avg.p,
    Proportion_Mediated = sm$n.avg,
    Proportion_Lower = sm$n.avg.ci[1],
    Proportion_Upper = sm$n.avg.ci[2],
    Proportion_P = sm$n.avg.p
  )
}

result_data <- do.call(rbind, results)
sample_flow <- data.frame(
  Item = c(
    "Original female analysis rows",
    "Hormone-medication users excluded",
    "Rows remaining after exclusion"
  ),
  N = c(n_original, n_hormone_users, n_after_exclusion)
)
utils::write.csv(
  result_data,
  file.path(result_dir, "supplementary_table_s1_hormone_exclusion_results.csv"),
  row.names = FALSE
)
utils::write.csv(
  sample_flow,
  file.path(result_dir, "supplementary_table_s1_sample_flow.csv"),
  row.names = FALSE
)

format_ci <- function(est, lower, upper) {
  sprintf("%.4f (%.4f, %.4f)", est, lower, upper)
}
format_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
}
display_data <- data.frame(
  `Potential mediator` = result_data$Mediator,
  N = result_data$N,
  `ACME (95% CI)` = format_ci(
    result_data$ACME, result_data$ACME_Lower, result_data$ACME_Upper
  ),
  `P value` = format_p(result_data$ACME_P),
  `ADE (95% CI)` = format_ci(
    result_data$ADE, result_data$ADE_Lower, result_data$ADE_Upper
  ),
  `ADE P value` = format_p(result_data$ADE_P),
  `Proportion mediated, % (95% CI)` = sprintf(
    "%.2f (%.2f, %.2f)",
    result_data$Proportion_Mediated * 100,
    result_data$Proportion_Lower * 100,
    result_data$Proportion_Upper * 100
  ),
  check.names = FALSE
)
footer <- paste0(
  "Hormone-medication use was coded as B11_Fin = ", hormone_use_code,
  ". ", n_hormone_users, " users were excluded; ",
  n_after_exclusion, " rows remained before mediator-specific complete-case filtering. ",
  "ACME, average causal mediation effect; ADE, average direct effect. ",
  "Effects are reported on the outcome-probability scale."
)
ft <- flextable::flextable(display_data)
ft <- flextable::theme_booktabs(ft)
ft <- flextable::autofit(ft)
ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
ft <- flextable::fontsize(ft, size = 9, part = "all")
ft <- flextable::add_footer_lines(ft, values = footer)
ft <- flextable::fontsize(ft, size = 8, part = "footer")
flextable::save_as_docx(
  "Supplementary Table S1. Sensitivity analysis excluding hormone-medication users" = ft,
  path = file.path(table_dir, "Supplementary_Table_S1.docx")
)
