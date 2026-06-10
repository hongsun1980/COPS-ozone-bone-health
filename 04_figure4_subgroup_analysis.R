# ==============================================================================
# Figure 4: age and BMI subgroup analysis
# Generated from: 亚组分析-Figure4.R
# Original files are preserved in Desktop\NC\code and its backup directory.
# ==============================================================================

figure_dir <- Sys.getenv("COPS_FIGURE_DIR", unset = file.path(getwd(), "results", "figures"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if (!exists("female_df")) stop("Missing restricted input object: female_df")

library(ggplot2)
library(dplyr)
library(mediation)
library(splines)

# =======================================================
# 1. 设置参数 & 准备数据
# =======================================================
lean_cutoff <- 18.5  # 国际标准: <18.5 为体重过低

# 准备分组数据
subgroup_df_lean <- as.data.frame(female_df) %>%
  mutate(
    # 1. 年龄分层
    Age_Group = ifelse(AGE >= 60, "Age ≥ 60", "Age < 60"),
    
    # 2. BMI 分层 (Lean vs Not Lean)
    BMI_Group = ifelse(BMI_fin < lean_cutoff, 
                       paste0("Lean (<", lean_cutoff, ")"), 
                       paste0("Not Lean (≥", lean_cutoff, ")"))
  )

# =======================================================
# 2. 定义分析函数 (稳健版)
# =======================================================
# 定义亚组分析函数 (修正后的版本)
run_subgroup_dynamic <- function(df, group_name, mediator_name) {
  cat("正在处理亚组:", group_name, " 指标:", mediator_name, " 样本量:", nrow(df), "\n")
  
  # 1. 修正后的变量筛选逻辑 (兼容 data.frame 和 data.table)
  required_vars <- c("Years_in_Window", mediator_name, "Osteo_Combined", 
                     "BMI_fin", "AGE", "tmp", "uv", "cb_pm25_mean", "Smoke","Drink")
  
  # 确保所有需要的列都存在
  missing_vars <- setdiff(required_vars, colnames(df))
  if(length(missing_vars) > 0) {
    stop(paste("数据中缺少以下列:", paste(missing_vars, collapse = ", ")))
  }
  
  # 剔除含有 NA 的行
  temp_df <- df[complete.cases(df[, required_vars]), required_vars]
  
  # 如果样本量太小，无法建模，则返回空结果
  if(nrow(temp_df) < 30) {
    cat("跳过亚组", group_name, ": 有效样本量不足\n")
    return(NULL)
  }
  
  # 2. 模型 M
  med_formula <- as.formula(paste(mediator_name, "~ Years_in_Window + BMI_fin +Smoke+Drink+
                                   ns(AGE, df=4) + ns(tmp, df=4) + ns(uv, df=4) + cb_pm25_mean"))
  med_model <- lm(med_formula, data = temp_df)
  
  # 3. 模型 Y
  out_formula <- as.formula(paste("I(Osteo_Combined == 2) ~ Years_in_Window +", mediator_name, 
                                  "+ BMI_fin + ns(AGE, df=4) + ns(tmp, df=4) + Smoke+Drink+
                                   ns(uv, df=4) + cb_pm25_mean"))
  out_model <- glm(out_formula, family = binomial(link = "logit"), data = temp_df)
  
  # 4. 运行中介分析
  med_out <- tryCatch({
    mediate(med_model, out_model, treat = "Years_in_Window", 
            mediator = mediator_name, sims = 1000)
  }, error = function(e) {
    cat("Mediation 运行出错:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  if(is.null(med_out)) return(NULL)
  
  res <- summary(med_out)
  
  # 5. 返回结果
  return(data.frame(
    Group = group_name,
    Mediator = mediator_name,
    ADE_Est = res$z0,         
    ADE_Lower = res$z0.ci[1],  
    ADE_Upper = res$z0.ci[2],  
    ADE_P = res$z0.p          
  ))
}

# =======================================================
# 3. 执行分析
# 执行分析
mediators_list <- c("N11_fin", "N9_fin")
results_list <- list()
idx <- 1

# 自动获取 BMI 标签
bmi_labels <- unique(subgroup_df_lean$BMI_Group)
lean_label <- bmi_labels[grep("^Lean", bmi_labels)] 
not_lean_label <- bmi_labels[grep("^Not", bmi_labels)]

for (med in mediators_list) {
  # Age 亚组
  results_list[[idx]] <- run_subgroup_dynamic(subset(subgroup_df_lean, Age_Group == "Age < 60"), "Age < 60", med)
  idx <- idx + 1
  results_list[[idx]] <- run_subgroup_dynamic(subset(subgroup_df_lean, Age_Group == "Age ≥ 60"), "Age ≥ 60", med)
  idx <- idx + 1
  
  # BMI 亚组
  results_list[[idx]] <- run_subgroup_dynamic(subset(subgroup_df_lean, BMI_Group == lean_label), lean_label, med)
  idx <- idx + 1
  results_list[[idx]] <- run_subgroup_dynamic(subset(subgroup_df_lean, BMI_Group == not_lean_label), not_lean_label, med)
  idx <- idx + 1
}

# 整理数据并转换为数值型
plot_data_new <- do.call(rbind, results_list)
plot_data_new[, 3:6] <- lapply(plot_data_new[, 3:6], function(x) as.numeric(as.character(x)))
plot_data_new <- na.omit(plot_data_new)

# =======================================================
# 4. 绘图与保存 (包含居中修正)
library(ggplot2)
library(dplyr)

# 数据美化处理
plot_data_new <- plot_data_new %>%
  mutate(
    # 显著性判定 (P < 0.05)
    Significance = ifelse(ADE_P < 0.05, "Significant", "Non-significant"),
    Subgroup_Type = ifelse(grepl("Age", Group), "Age", "BMI"),
    
    # 【转换单位】：将概率差值转为百分点 (%)，让横坐标更好读
    ADE_Est_Pct = ADE_Est * 100,
    ADE_Lower_Pct = ADE_Lower * 100,
    ADE_Upper_Pct = ADE_Upper * 100,
    
    # 锁定 Y 轴显示顺序
    Group = factor(Group, levels = rev(c("Age < 60", "Age ≥ 60", lean_label, not_lean_label))),
    
    # 修改中介变量标签
    Mediator = factor(Mediator, levels = c("N11_fin", "N9_fin"), labels = c("Total PINP", "Serum ALP"))
  )

library(ggplot2)
library(dplyr)

# =======================================================
# 1. 彻底清空污染，重新从 results_list 提取干净数据
# =======================================================
plot_data_new <- do.call(rbind, results_list)
plot_data_new[, 3:6] <- lapply(plot_data_new[, 3:6], function(x) as.numeric(as.character(x)))
plot_data_new <- na.omit(plot_data_new)

# =======================================================
# 2. 安全的数据美化处理
# =======================================================
plot_data_new <- plot_data_new %>%
  mutate(
    Significance = ifelse(ADE_P < 0.05, "Significant", "Non-significant"),
    Subgroup_Type = ifelse(grepl("Age", Group), "Age", "BMI"),
    
    # 转为百分比
    ADE_Est_Pct = ADE_Est * 100,
    ADE_Lower_Pct = ADE_Lower * 100,
    ADE_Upper_Pct = ADE_Upper * 100,
    
    # 排序
    Group = factor(Group, levels = rev(c("Age < 60", "Age ≥ 60", lean_label, not_lean_label)))
  )

# 【核心修复】：老老实实用原名替换，绝对不会出现 NA
plot_data_new$Mediator <- as.character(plot_data_new$Mediator)
plot_data_new$Mediator[plot_data_new$Mediator == "N11_fin"] <- "Total PINP"
plot_data_new$Mediator[plot_data_new$Mediator == "N9_fin"] <- "Serum ALP"
plot_data_new$Mediator <- factor(plot_data_new$Mediator, levels = c("Total PINP", "Serum ALP"))

# =======================================================
# 3. 绘图 (恢复并列的分面)
# =======================================================
p <- ggplot(plot_data_new, aes(x = ADE_Est_Pct, y = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ADE_Lower_Pct, xmax = ADE_Upper_Pct, color = Significance), 
                 height = 0.2, linewidth = 0.8, alpha = 0.8) +
  geom_point(aes(shape = Subgroup_Type, color = Significance), size = 4.5) +
  
  scale_shape_manual(values = c("Age" = 16, "BMI" = 15)) + 
  scale_color_manual(values = c("Non-significant" = "black", "Significant" = "#E63946")) +
  
  # 这里会根据重新做好的 Total PINP 和 Serum ALP 乖乖分成左右两张图
  facet_wrap(~ Mediator, scales = "fixed") + 
  
  scale_x_continuous(
    limits = c(-2, 1), 
    breaks = seq(-2, 1, by = 0.5) 
  ) +
  
  labs(
    x = "Average Direct Effect (Risk Reduction, %)", 
    y = NULL, 
    color = "Significance", 
    shape = "Stratification"
  ) +
  
  theme_bw() +
  theme(
    panel.border = element_rect(color = "gray22", fill = NA, linewidth = 0.6),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_line(color = "grey95", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    
    # 蓝色标题栏
    strip.background = element_rect(fill = "grey95", color = "gray22", linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 11, color = "black"),
    
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11, face = "bold", margin = margin(t = 10)),
    
    legend.position = "bottom",
    legend.box = "horizontal",
    panel.spacing = unit(1.5, "lines")
  )

print(p)
ggsave(file.path(figure_dir, "Figure4_subgroup_analysis.pdf"), p, width = 11, height = 6)