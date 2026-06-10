# ==============================================================================
# Figure 3: bidirectional age-threshold analysis
# Generated from: Figure3-new.R
# Original files are preserved in Desktop\NC\code and its backup directory.
# ==============================================================================

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", unset = file.path(getwd(), "results", "figures"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if (!exists("female_df")) stop("Missing restricted input object: female_df")
if (is.numeric(female_df$Osteo_Combined)) female_df$Osteo_Combined <- factor(female_df$Osteo_Combined, levels = c(0, 1, 2), labels = c("Normal", "Osteopenia", "Osteoporosis"))

library(ggplot2)
library(dplyr)
library(splines)
library(patchwork) # 用于完美拼接两张图的包

# =======================================================
# 1A. 定义扫描函数：上限扫描 (Age < X) - 作为阴性对照
# =======================================================
check_upper_threshold <- function(cutoff) {
  # 严格筛选: 只保留【小于】 cutoff 的人
  sub_df <- female_df %>% filter(AGE < cutoff)
  
  if(nrow(sub_df) < 300) return(NULL)
  
  tryCatch({
    fit <- glm(I(Osteo_Combined == "Osteoporosis") ~ Years_in_Window + 
                 BMI_fin + Smoke + Drink + 
                 ns(tmp, df=3) + ns(uv, df=3) + cb_pm25_mean + ns(AGE,df=3),
               family = binomial("logit"),
               data = sub_df)
    
    summ <- summary(fit)
    coef_val <- coef(summ)["Years_in_Window", "Estimate"]
    se_val   <- coef(summ)["Years_in_Window", "Std. Error"]
    p_val    <- coef(summ)["Years_in_Window", "Pr(>|z|)"]
    
    return(data.frame(
      Cutoff_Age = cutoff,
      Log_OR = coef_val,
      Lower = coef_val - 1.96 * se_val,
      Upper = coef_val + 1.96 * se_val,
      P_Value = p_val,
      N = nrow(sub_df)
    ))
  }, error = function(e) return(NULL))
}

# =======================================================
# 1B. 定义扫描函数：下限扫描 (Age >= X) - 作为主结论
# =======================================================
check_lower_threshold <- function(cutoff) {
  # 严格筛选: 只保留【大于等于】 cutoff 的人
  sub_df <- female_df %>% filter(AGE >= cutoff)
  
  if(nrow(sub_df) < 300) return(NULL)
  
  tryCatch({
    fit <- glm(I(Osteo_Combined == "Osteoporosis") ~ Years_in_Window + 
                 BMI_fin + Smoke + Drink + 
                 ns(tmp, df=3) + ns(uv, df=3) + cb_pm25_mean + ns(AGE,df=3),
               family = binomial("logit"),
               data = sub_df)
    
    summ <- summary(fit)
    coef_val <- coef(summ)["Years_in_Window", "Estimate"]
    se_val   <- coef(summ)["Years_in_Window", "Std. Error"]
    p_val    <- coef(summ)["Years_in_Window", "Pr(>|z|)"]
    
    return(data.frame(
      Cutoff_Age = cutoff,
      Log_OR = coef_val,
      Lower = coef_val - 1.96 * se_val,
      Upper = coef_val + 1.96 * se_val,
      P_Value = p_val,
      N = nrow(sub_df)
    ))
  }, error = function(e) return(NULL))
}

# =======================================================
# 2. 执行双向扫描
# =======================================================
cat("正在执行 Age < X 扫描...\n")
scan_data_upper <- do.call(rbind, lapply(seq(50, 75, 1), check_upper_threshold))

cat("正在执行 Age >= X 扫描...\n")
scan_data_lower <- do.call(rbind, lapply(seq(50, 75, 1), check_lower_threshold))

# =======================================================
# 3. 定义统一的绘图主题 (方便复用)
# =======================================================
my_theme <- theme_bw() + theme(
  plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 10)),
  axis.text = element_text(color = "black", size = 10),
  axis.title = element_text(face = "bold", size = 11),
  panel.grid.minor = element_blank()
)

# =======================================================
# =======================================================
# 4A. 绘制左图：上限扫描 (Age < X)
# =======================================================
p1 <- ggplot(scan_data_upper, aes(x = Cutoff_Age, y = Log_OR)) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper, color = P_Value < 0.05), width = 0.3, alpha = 0.5, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.5) +
  geom_vline(xintercept = 60, linetype = "dotted", color = "grey40", size = 0.8) +
  geom_line(color = "#2A9D8F", size = 1, alpha = 0.7) +
  geom_point(aes(color = P_Value < 0.05, size = N), alpha = 0.9) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "#E63946"), 
                     name = "Significance", labels = c("Non-significant (P≥0.05)", "Significant (P<0.05)")) +
  scale_x_continuous(breaks = seq(50, 75, 5)) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x)) + # 【新增】强制y轴保留2位小数
  labs(
    title = "Upper Limit Scan (Inclusion: Age < X)",
    x = "Age Threshold (Years)",
    y = "Adjusted Log Odds Ratio (95% CI)"
  ) +
  my_theme

# =======================================================
# 4B. 绘制右图：下限扫描 (Age >= X)
# =======================================================
p2 <- ggplot(scan_data_lower, aes(x = Cutoff_Age, y = Log_OR)) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper, color = P_Value < 0.05), width = 0.3, alpha = 0.5, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.5) +
  geom_vline(xintercept = 60, linetype = "dotted", color = "grey40", size = 0.8) +
  geom_line(color = "#2A9D8F", size = 1, alpha = 0.7) +
  geom_point(aes(color = P_Value < 0.05, size = N), alpha = 0.9) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "#E63946"), 
                     name = "Significance", labels = c("Non-significant (P≥0.05)", "Significant (P<0.05)")) +
  scale_x_continuous(breaks = seq(50, 75, 5)) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x)) + # 【新增】强制y轴保留2位小数
  labs(
    title = "Lower Limit Scan (Inclusion: Age >= X)",
    x = "Age Threshold (Years)",
    y = "Adjusted Log Odds Ratio (95% CI)"  
  ) +
  my_theme

# =======================================================
# 5. 完美拼接与输出
# =======================================================
# 使用 patchwork 语法：p1 | p2 表示左右并列
# plot_layout(guides = 'collect') 将两张图相同的图例合并成一个
# plot_annotation(tag_levels = 'A') 自动在左上角打上 A, B 标签
combined_plot <- (p1 | p2) + 
  plot_layout(guides = 'collect') + 
  plot_annotation(tag_levels = 'A') & 
  theme(legend.position = "bottom", legend.box = "horizontal")

print(combined_plot)

# 保存为 PDF（注意：宽度设置大一些，比例大约为 16:6，以容纳两张图）
ggsave(file.path(figure_dir, "Figure3_age_thresholds.pdf"), combined_plot, width = 14, height = 6, dpi = 600)