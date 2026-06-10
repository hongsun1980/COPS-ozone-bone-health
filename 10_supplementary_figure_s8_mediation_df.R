# Supplementary Figure S8: mediation sensitivity across covariate DF values

packages <- c("mediation", "splines", "ggplot2")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("female_df")) stop("Missing restricted input object: female_df")

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", file.path(getwd(), "results", "figures"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

mediators <- c(N9_fin = "ALP", N11_fin = "PINP")
base_covariates <- c("BMI_fin", "cb_pm25_mean", "Smoke", "Drink")
results <- list()

for (mediator_name in names(mediators)) {
  for (current_df in 2:6) {
    required <- c(
      "Years_in_Window", mediator_name, "Osteo_Combined",
      base_covariates, "AGE", "tmp", "uv"
    )
    if (length(setdiff(required, names(female_df)))) stop("Analysis data are missing required columns")
    dat <- as.data.frame(female_df[, required, with = FALSE])
    dat <- dat[stats::complete.cases(dat), ]
    dat$osteoporosis <- as.integer(dat$Osteo_Combined == 2)

    spline_terms <- sprintf(
      "splines::ns(AGE, df=%d) + splines::ns(tmp, df=%d) + splines::ns(uv, df=%d)",
      current_df, current_df, current_df
    )
    adjustment <- paste(c(base_covariates, spline_terms), collapse = " + ")
    mediator_formula <- stats::as.formula(
      paste(mediator_name, "~ Years_in_Window +", adjustment)
    )
    outcome_formula <- stats::as.formula(
      paste("osteoporosis ~ Years_in_Window +", mediator_name, "+", adjustment)
    )
    mediator_model <- stats::lm(mediator_formula, data = dat)
    outcome_model <- stats::glm(
      outcome_formula, family = stats::binomial(), data = dat
    )
    set.seed(2026)
    med <- mediation::mediate(
      mediator_model, outcome_model,
      treat = "Years_in_Window", mediator = mediator_name, sims = 1000
    )
    sm <- summary(med)
    results[[paste(mediator_name, current_df)]] <- data.frame(
      Mediator = unname(mediators[mediator_name]),
      DF = current_df,
      ACME = sm$d.avg,
      CI_Lower = sm$d.avg.ci[1],
      CI_Upper = sm$d.avg.ci[2],
      P_value = sm$d.avg.p,
      N = nrow(dat),
      AIC_Mediator = stats::AIC(mediator_model),
      AIC_Outcome = stats::AIC(outcome_model)
    )
  }
}

sensitivity_results <- do.call(rbind, results)
sensitivity_results$Mediator <- factor(sensitivity_results$Mediator, levels = c("ALP", "PINP"))
sensitivity_results$Significance <- ifelse(
  sensitivity_results$P_value < 0.05, "P < 0.05", "P >= 0.05"
)
p <- ggplot2::ggplot(
  sensitivity_results,
  ggplot2::aes(factor(DF), ACME, color = Significance)
) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = CI_Lower, ymax = CI_Upper), width = 0.2, linewidth = 0.9
  ) +
  ggplot2::geom_point(size = 3.5) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::facet_wrap(~Mediator, scales = "free_y") +
  ggplot2::scale_color_manual(values = c(`P < 0.05` = "#D55E00", `P >= 0.05` = "#999999")) +
  ggplot2::labs(
    x = "Degrees of freedom for continuous covariates",
    y = "Average causal mediation effect"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

utils::write.csv(
  sensitivity_results,
  file.path(result_dir, "supplementary_figure_s8_mediation_df_results.csv"),
  row.names = FALSE
)
ggplot2::ggsave(file.path(figure_dir, "Supplementary_Figure_S8.pdf"), p, width = 10, height = 6)
