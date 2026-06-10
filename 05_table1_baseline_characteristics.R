# ==============================================================================
# Table 1: baseline characteristics by sex and bone-health status
# Generated from: Table 1 code.R
# ==============================================================================

required_packages <- c("table1", "flextable", "officer", "dplyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

required_objects <- c("analysis_df_clean", "df_full")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects) > 0) {
  stop(
    "Missing restricted input objects: ",
    paste(missing_objects, collapse = ", ")
  )
}

library(table1)
library(flextable)
library(officer)
library(dplyr)

table_dir <- Sys.getenv(
  "COPS_TABLE_DIR",
  unset = file.path(getwd(), "results", "tables")
)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

if (nrow(analysis_df_clean) != nrow(df_full)) {
  stop("analysis_df_clean and df_full have different row counts.")
}

expected_gender <- as.character(analysis_df_clean$GENDER)
expected_outcome <- as.character(analysis_df_clean$Osteo_Combined)
if (
  !identical(expected_gender, as.character(df_full$GENDER)) ||
    !identical(expected_outcome, as.character(df_full$Osteo))
) {
  stop("df_full is not row-aligned with analysis_df_clean.")
}

table1_data <- data.frame(
  Sex = factor(
    expected_gender,
    levels = c("Male", "Female")
  ),
  Bone_Health = factor(
    expected_outcome,
    levels = c("Normal", "Osteopenia", "Osteoporosis")
  ),
  Age = as.numeric(analysis_df_clean$AGE),
  BMI = as.numeric(analysis_df_clean$BMI_fin),
  Current_Smoking = factor(df_full$Smoke, levels = c("No", "Yes")),
  Alcohol_Consumption = factor(df_full$Drink, levels = c("No", "Yes")),
  PINP = as.numeric(analysis_df_clean$N11_fin),
  Beta_CTX = as.numeric(analysis_df_clean$N10_fin),
  ALP = as.numeric(analysis_df_clean$N9_fin),
  Vitamin_D = as.numeric(analysis_df_clean$N8_fin),
  Calcium = as.numeric(analysis_df_clean$N6_fin),
  Phosphorus = as.numeric(analysis_df_clean$N7_fin),
  Glucose = as.numeric(analysis_df_clean$N1_fin.y),
  Triglycerides = as.numeric(analysis_df_clean$N2_fin),
  Total_Cholesterol = as.numeric(analysis_df_clean$N3_fin),
  LDL_C = as.numeric(analysis_df_clean$N4_fin),
  HDL_C = as.numeric(analysis_df_clean$N5_fin),
  Ozone = as.numeric(analysis_df_clean$cb_o3_mean),
  PM25 = as.numeric(analysis_df_clean$cb_pm25_mean),
  UV_EDD = as.numeric(analysis_df_clean$uv),
  Temperature = as.numeric(analysis_df_clean$tmp)
)

table1_data <- table1_data[!is.na(table1_data$Bone_Health), ]
analysis_n <- nrow(table1_data)
if (analysis_n != 17390) {
  stop("Unexpected Table 1 analysis N: ", analysis_n, "; expected 17,390.")
}

observed_sex_counts <- table(table1_data$Sex)
expected_sex_counts <- c(Male = 7349, Female = 10041)
if (!identical(as.integer(observed_sex_counts), as.integer(expected_sex_counts))) {
  stop("Unexpected sex totals in Table 1 data.")
}

table1_data$Sample_Size <- factor("All")

apply_labels <- function(data) {
  label(data$Sample_Size) <- "Sample Size (Prevalence)"
  label(data$Age) <- "Age (years)"
  label(data$BMI) <- "BMI (kg/m2)"
  label(data$Current_Smoking) <- "Current Smoking"
  label(data$Alcohol_Consumption) <- "Alcohol Consumption"
  label(data$PINP) <- "PINP (ng/mL)"
  label(data$Beta_CTX) <- "beta-CTX (ng/mL)"
  label(data$ALP) <- "ALP (U/L)"
  label(data$Vitamin_D) <- "25(OH)D (ng/mL)"
  label(data$Calcium) <- "Calcium (mmol/L)"
  label(data$Phosphorus) <- "Phosphorus (mmol/L)"
  label(data$Glucose) <- "Glucose (mmol/L)"
  label(data$Triglycerides) <- "Triglycerides (mmol/L)"
  label(data$Total_Cholesterol) <- "Total Cholesterol (mmol/L)"
  label(data$LDL_C) <- "LDL-C (mmol/L)"
  label(data$HDL_C) <- "HDL-C (mmol/L)"
  label(data$Ozone) <- "Ozone (ug/m3)"
  label(data$PM25) <- "PM2.5 (ug/m3)"
  label(data$UV_EDD) <- "Erythemal Daily Dose (J/m2)"
  label(data$Temperature) <- "Temperature (degrees C)"
  data
}

render_continuous <- function(x) {
  s <- stats.default(x)
  c("", "Mean (SD)" = sprintf("%.2f (%.2f)", s$MEAN, s$SD))
}

render_pvalue <- function(x, ...) {
  y <- unlist(x)
  group <- factor(rep(seq_along(x), times = vapply(x, length, integer(1))))
  if (is.numeric(y)) {
    p <- summary(aov(y ~ group))[[1]][["Pr(>F)"]][1]
  } else {
    p <- suppressWarnings(chisq.test(table(y, group))$p.value)
  }
  c("", format.pval(p, digits = 3, eps = 0.001))
}

make_sex_table <- function(data, sex_label) {
  sex_data <- data[data$Sex == sex_label, ]
  sex_data <- apply_labels(sex_data)
  table1(
    ~ Sample_Size + Age + BMI + Current_Smoking + Alcohol_Consumption +
      PINP + Beta_CTX + ALP + Vitamin_D + Calcium + Phosphorus + Glucose +
      Triglycerides + Total_Cholesterol + HDL_C + LDL_C + Ozone + PM25 +
      UV_EDD + Temperature | Bone_Health,
    data = sex_data,
    overall = FALSE,
    render.continuous = render_continuous,
    render.missing = NULL,
    extra.col = list(`P-value` = render_pvalue)
  )
}

male_table <- as.data.frame(make_sex_table(table1_data, "Male"))
female_table <- as.data.frame(make_sex_table(table1_data, "Female"))
combined <- cbind(male_table, female_table[, 2:ncol(female_table)])
colnames(combined) <- c(
  "Variable",
  "M_Normal", "M_Osteopenia", "M_Osteoporosis", "M_P",
  "F_Normal", "F_Osteopenia", "F_Osteoporosis", "F_P"
)

combined$Variable <- as.character(combined$Variable)
combined$Variable <- gsub("Sample_Size", "Sample Size", combined$Variable)
combined$Variable <- gsub("All", "", combined$Variable)

note_text <- paste(
  "Data are presented as mean (SD) for continuous variables and n (%)",
  "for categorical variables. P values were calculated using ANOVA for",
  "continuous variables and the chi-square test for categorical variables.",
  "Ozone and PM2.5 represent 14-year average concentrations.",
  "The analysis includes 17,390 participants."
)

table1_ft <- flextable(combined) |>
  set_header_labels(
    Variable = "",
    M_Normal = "Normal",
    M_Osteopenia = "Osteopenia",
    M_Osteoporosis = "Osteoporosis",
    M_P = "P value",
    F_Normal = "Normal",
    F_Osteopenia = "Osteopenia",
    F_Osteoporosis = "Osteoporosis",
    F_P = "P value"
  ) |>
  add_header_row(
    values = c("", "Male", "Female"),
    colwidths = c(1, 4, 4)
  ) |>
  theme_booktabs() |>
  autofit() |>
  fontsize(size = 8, part = "all") |>
  font(fontname = "Times New Roman", part = "all") |>
  align(align = "center", part = "all") |>
  align(j = 1, align = "left", part = "all") |>
  add_footer_lines(values = note_text) |>
  fontsize(size = 8, part = "footer") |>
  align(align = "left", part = "footer")

section_properties <- prop_section(
  page_size = page_size(orient = "landscape", width = 11.7, height = 8.3),
  type = "continuous",
  page_margins = page_mar()
)

save_as_docx(
  table1_ft,
  path = file.path(table_dir, "Table1_baseline_characteristics.docx"),
  pr_section = section_properties
)

write.csv(
  combined,
  file.path(table_dir, "Table1_source_data.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
