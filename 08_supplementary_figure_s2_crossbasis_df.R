# Supplementary Figure S2: cross-basis degrees-of-freedom sensitivity

packages <- c("dlnm", "mgcv", "ggplot2", "splines")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("exp.lag.m")) stop("Missing restricted input object: exp.lag.m")

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", file.path(getwd(), "results", "figures"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

run_model <- function(sex_code, sex_label, basis_df) {
  base <- exp.lag.m[["0"]]
  index <- which(base$GENDER == sex_code)
  lags <- 0:13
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
    o3, lag = c(0, 13),
    argvar = list(fun = "ns", df = basis_df),
    arglag = list(fun = "ns", df = basis_df)
  )
  cb_pm25 <- dlnm::crossbasis(
    pm25, lag = c(0, 13),
    argvar = list(fun = "ns", df = basis_df),
    arglag = list(fun = "ns", df = basis_df)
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
    Sex = sex_label, DF = factor(basis_df)
  )
}

curve_data <- do.call(rbind, lapply(2:4, function(df) {
  rbind(run_model(1, "Male", df), run_model(2, "Female", df))
}))
curve_data$Sex <- factor(curve_data$Sex, levels = c("Female", "Male"))
p <- ggplot2::ggplot(
  curve_data,
  ggplot2::aes(Concentration, Percent_change, color = DF, fill = DF, linetype = DF)
) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = Lower, ymax = Upper), alpha = 0.10, color = NA) +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::geom_hline(yintercept = 0) +
  ggplot2::geom_vline(xintercept = 80, color = "grey40", linetype = "dotted") +
  ggplot2::facet_wrap(~Sex, ncol = 2) +
  ggplot2::scale_color_manual(values = c(`2` = "#E69F00", `3` = "#56B4E9", `4` = "#009E73")) +
  ggplot2::scale_fill_manual(values = c(`2` = "#E69F00", `3` = "#56B4E9", `4` = "#009E73")) +
  ggplot2::scale_linetype_manual(values = c(`2` = "dashed", `3` = "solid", `4` = "dotdash")) +
  ggplot2::coord_cartesian(ylim = c(-100, 100)) +
  ggplot2::labs(
    x = expression(paste("Sustained ozone concentration (", mu, "g/", m^3, ")")),
    y = "Total cumulative change in odds (%)"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

utils::write.csv(curve_data, file.path(result_dir, "supplementary_figure_s2_curve_data.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(figure_dir, "Supplementary_Figure_S2.pdf"), p, width = 10, height = 6)
