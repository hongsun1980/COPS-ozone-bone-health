# Supplementary Figure S9: 5-, 10-, and 14-year exposure-window sensitivity

packages <- c("dlnm", "mgcv", "ggplot2", "splines")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("exp.lag.m")) stop("Missing restricted input object: exp.lag.m")

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", file.path(getwd(), "results", "figures"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

run_window <- function(max_lag, label) {
  base <- exp.lag.m[["0"]]
  index <- which(base$GENDER == 2)
  lags <- 0:max_lag
  o3 <- sapply(lags, function(lag) exp.lag.m[[as.character(lag)]]$O3[index])
  pm25 <- sapply(lags, function(lag) exp.lag.m[[as.character(lag)]]$PM2.5[index])
  dat <- base[index, ]
  keep <- stats::complete.cases(
    dat[, c("Osteo_Combined", "BMI_fin", "AGE", "tmp", "uv")], o3, pm25
  )
  dat <- dat[keep, ]
  o3 <- o3[keep, , drop = FALSE]
  pm25 <- pm25[keep, , drop = FALSE]
  cb_o3 <- dlnm::crossbasis(
    o3, lag = c(0, max_lag),
    argvar = list(fun = "ns", df = 3), arglag = list(fun = "ns", df = 3)
  )
  cb_pm25 <- dlnm::crossbasis(
    pm25, lag = c(0, max_lag),
    argvar = list(fun = "ns", df = 3), arglag = list(fun = "ns", df = 3)
  )
  fit <- mgcv::gam(
    I(Osteo_Combined == 2) ~ cb_o3 + cb_pm25 + BMI_fin +
      splines::ns(AGE, 4) + splines::ns(tmp, 4) + splines::ns(uv, 4),
    family = stats::binomial(), data = dat, method = "REML"
  )
  pred <- dlnm::crosspred(cb_o3, fit, cen = 80, by = 1)
  available <- as.numeric(names(pred$allRRfit))
  target <- 70:120
  selected <- vapply(target, function(x) which.min(abs(available - x)), integer(1))
  data.frame(
    Concentration = target,
    Percent_change = (as.numeric(pred$allRRfit[selected]) - 1) * 100,
    Lower = (as.numeric(pred$allRRlow[selected]) - 1) * 100,
    Upper = (as.numeric(pred$allRRhigh[selected]) - 1) * 100,
    Exposure_window = label
  )
}

curve_data <- rbind(
  run_window(4, "5 years (Lag 0-4)"),
  run_window(9, "10 years (Lag 0-9)"),
  run_window(13, "14 years (Lag 0-13)")
)
curve_data$Exposure_window <- factor(
  curve_data$Exposure_window,
  levels = c("5 years (Lag 0-4)", "10 years (Lag 0-9)", "14 years (Lag 0-13)")
)
p <- ggplot2::ggplot(
  curve_data,
  ggplot2::aes(Concentration, Percent_change, color = Exposure_window, fill = Exposure_window)
) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = Lower, ymax = Upper), alpha = 0.15, color = NA) +
  ggplot2::geom_line(linewidth = 1.2) +
  ggplot2::geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
  ggplot2::geom_vline(xintercept = 80, color = "grey40", linetype = "dotted") +
  ggplot2::scale_color_manual(values = c("#4DAF4A", "#377EB8", "#E41A1C")) +
  ggplot2::scale_fill_manual(values = c("#4DAF4A", "#377EB8", "#E41A1C")) +
  ggplot2::coord_cartesian(ylim = c(-100, 100)) +
  ggplot2::labs(
    x = expression(paste("Sustained ozone concentration (", mu, "g/", m^3, ")")),
    y = "Total cumulative change in odds (%)"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

utils::write.csv(curve_data, file.path(result_dir, "supplementary_figure_s9_curve_data.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(figure_dir, "Supplementary_Figure_S9.pdf"), p, width = 9, height = 6)
