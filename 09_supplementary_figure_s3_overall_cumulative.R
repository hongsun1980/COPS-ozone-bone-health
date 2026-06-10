# Supplementary Figure S3: overall-population 14-year cumulative O3 curve

packages <- c("dlnm", "mgcv", "ggplot2", "splines")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("exp.lag.m")) stop("Missing restricted input object: exp.lag.m")

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", file.path(getwd(), "results", "figures"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

base_data <- exp.lag.m[["0"]]
lag_years <- 0:13
o3_matrix <- sapply(
  lag_years,
  function(lag) exp.lag.m[[as.character(lag)]]$O3
)
pm25_matrix <- sapply(
  lag_years,
  function(lag) exp.lag.m[[as.character(lag)]]$PM2.5
)

required <- c("Osteo_Combined", "BMI_fin", "GENDER", "AGE", "tmp", "uv")
missing_columns <- setdiff(required, names(base_data))
if (length(missing_columns)) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}
complete_rows <- stats::complete.cases(
  as.data.frame(base_data)[, required, drop = FALSE], o3_matrix, pm25_matrix
)
model_data <- base_data[complete_rows, ]
o3_matrix <- o3_matrix[complete_rows, , drop = FALSE]
pm25_matrix <- pm25_matrix[complete_rows, , drop = FALSE]

cb_o3 <- dlnm::crossbasis(
  o3_matrix,
  lag = c(0, 13),
  argvar = list(fun = "ns", df = 3),
  arglag = list(fun = "ns", df = 3)
)
cb_pm25 <- dlnm::crossbasis(
  pm25_matrix,
  lag = c(0, 13),
  argvar = list(fun = "ns", df = 3),
  arglag = list(fun = "ns", df = 3)
)

fit <- mgcv::gam(
  I(Osteo_Combined == 2) ~ cb_o3 + cb_pm25 + BMI_fin + GENDER +
    splines::ns(AGE, df = 4) + splines::ns(tmp, df = 4) +
    splines::ns(uv, df = 4),
  family = stats::binomial(link = "logit"),
  data = model_data,
  method = "REML"
)
prediction <- dlnm::crosspred(cb_o3, fit, cen = 80, by = 1)
available <- as.numeric(names(prediction$allRRfit))
target <- 70:120
selected <- vapply(
  target, function(value) which.min(abs(available - value)), integer(1)
)
curve_data <- data.frame(
  Concentration = target,
  RR = as.numeric(prediction$allRRfit[selected]),
  Lower_RR = as.numeric(prediction$allRRlow[selected]),
  Upper_RR = as.numeric(prediction$allRRhigh[selected])
)
curve_data$Percent_change <- (curve_data$RR - 1) * 100
curve_data$Lower <- (curve_data$Lower_RR - 1) * 100
curve_data$Upper <- (curve_data$Upper_RR - 1) * 100

figure_s3 <- ggplot2::ggplot(
  curve_data, ggplot2::aes(Concentration, Percent_change)
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = Lower, ymax = Upper),
    fill = "#377EB8", alpha = 0.18
  ) +
  ggplot2::geom_line(color = "#377EB8", linewidth = 1.2) +
  ggplot2::geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
  ggplot2::geom_vline(xintercept = 80, color = "grey40", linetype = "dotted") +
  ggplot2::coord_cartesian(ylim = c(-100, 100)) +
  ggplot2::labs(
    x = expression(paste("Sustained ozone concentration (", mu, "g/", m^3, ")")),
    y = "Total cumulative change in odds (%)"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

utils::write.csv(
  curve_data,
  file.path(result_dir, "supplementary_figure_s3_curve_data.csv"),
  row.names = FALSE
)
ggplot2::ggsave(
  file.path(figure_dir, "Supplementary_Figure_S3.pdf"),
  figure_s3, width = 8, height = 6
)
