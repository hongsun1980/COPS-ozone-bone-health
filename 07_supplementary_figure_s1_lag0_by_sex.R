# Supplementary Figure S1: sex-specific O3 exposure-response curves at Lag 0

packages <- c("data.table", "ggplot2", "mgcv")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!exists("exp.lag.m") || is.null(exp.lag.m[["0"]])) {
  stop("Missing restricted input object: exp.lag.m[['0']]")
}

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", file.path(getwd(), "results", "figures"))
result_dir <- Sys.getenv("COPS_RESULT_DIR", file.path(getwd(), "results"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

reference_o3 <- 84
lag0 <- data.table::copy(exp.lag.m[["0"]])
required <- c("Osteo_Combined", "GENDER", "O3", "PM2.5", "BMI_fin", "AGE", "tmp", "uv")
if (length(setdiff(required, names(lag0)))) stop("Lag-0 data are missing required columns")
lag0 <- lag0[stats::complete.cases(lag0[, ..required]) & AGE >= 40]
limits <- stats::quantile(lag0$O3, c(0.01, 0.99), na.rm = TRUE)
lag0 <- lag0[O3 > limits[1] & O3 < limits[2]]

make_curve <- function(sex_code, sex_label) {
  dat <- lag0[GENDER == sex_code]
  fit <- mgcv::gam(
    I(Osteo_Combined == 2) ~ s(O3, k = 3) + BMI_fin +
      s(AGE) + s(tmp) + s(uv) + PM2.5,
    family = stats::binomial(), data = dat, method = "REML"
  )
  newdata <- data.frame(
    O3 = seq(min(dat$O3), max(dat$O3), length.out = 200),
    BMI_fin = median(dat$BMI_fin), AGE = median(dat$AGE),
    PM2.5 = median(dat$PM2.5), tmp = median(dat$tmp), uv = median(dat$uv)
  )
  pred <- stats::predict(fit, newdata, type = "terms", se.fit = TRUE)
  ref <- newdata[1, , drop = FALSE]
  ref$O3 <- reference_o3
  ref_term <- stats::predict(fit, ref, type = "terms")[1, "s(O3)"]
  estimate <- pred$fit[, "s(O3)"] - ref_term
  se <- pred$se.fit[, "s(O3)"]
  data.frame(
    O3 = newdata$O3,
    Percent_change = (exp(estimate) - 1) * 100,
    Lower = (exp(estimate - 1.96 * se) - 1) * 100,
    Upper = (exp(estimate + 1.96 * se) - 1) * 100,
    Sex = sex_label
  )
}

curve_data <- rbind(make_curve(1, "Male"), make_curve(2, "Female"))
curve_data$Sex <- factor(curve_data$Sex, levels = c("Male", "Female"))
p <- ggplot2::ggplot(curve_data, ggplot2::aes(O3, Percent_change, color = Sex, fill = Sex)) +
  ggplot2::geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
  ggplot2::geom_vline(xintercept = reference_o3, color = "black", linetype = "dotted") +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = Lower, ymax = Upper), alpha = 0.15, color = NA) +
  ggplot2::geom_line(linewidth = 1.2) +
  ggplot2::scale_color_manual(values = c(Male = "#377EB8", Female = "#E41A1C")) +
  ggplot2::scale_fill_manual(values = c(Male = "#377EB8", Female = "#E41A1C")) +
  ggplot2::labs(
    x = expression(paste("Ozone concentration (", mu, "g/", m^3, ")")),
    y = paste0("Percent change in odds of osteoporosis (%)\n(reference: ", reference_o3, " ug/m3)")
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

utils::write.csv(curve_data, file.path(result_dir, "supplementary_figure_s1_curve_data.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(figure_dir, "Supplementary_Figure_S1.pdf"), p, width = 8, height = 6)
