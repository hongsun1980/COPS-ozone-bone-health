# ==============================================================================
# Figure 1: lag pattern, Lag 0 exposure-response, and sex-stratified cumulative associations
# Generated from: Figure1-lag 图。.R; 2. 2025臭氧的ER图-Figure1.R; Figure1-男女累积暴露分层.R; Figure1合并3图.R
# Original files are preserved in Desktop\NC\code and its backup directory.
# ==============================================================================

required_packages <- c("data.table", "dlnm", "mgcv", "ggplot2", "dplyr", "splines", "patchwork", "ggsci")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
if (!exists("exp.lag.m")) stop("Missing restricted input object: exp.lag.m")
library(ggsci)
figure_dir <- Sys.getenv("COPS_FIGURE_DIR", unset = file.path(getwd(), "results", "figures"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------------------------
# Component: Figure1-lag 图。.R
# ------------------------------------------------------------------------------

#step1.加载安装包
packages=c('plyr','tidyr','ggplot2','tsModel',
           'chron','lubridate','reshape2',
           'mgcv','stringr','epiDisplay',
           'splines',"zoo","dlnm","stringi","survival","data.table")
lapply(packages, library, character.only=T)#step1.加载安装包

##给exp.lag 变量改名字
# 假设exp.lag是包含数据框的列表
#exp.lag <- lapply(exp.lag, function(df) {
  #colnames(df)[colnames(df) == "pm1"] <- "pm1.0"
 # return(df)
#})

exp.lag.m1<-exp.lag.m[c(1,18:30)]
###
system.time({
  clr.result <- list()
  for (pollutant in c("O3")) {
    for (lag in names(exp.lag.m1)) {
      working <- exp.lag.m[[lag]]##非空数据
      working <- working[get(pollutant) > quantile(get(pollutant), 0.01) & get(pollutant) < quantile(get(pollutant), 0.99)]##去掉极端值
      #working<-working[,warm:=ifelse(month(working$dod)%in%c(4:10),"warm","cold")]
      clr.fit <- gam(I(Osteo_Combined == 2) ~ I(get(pollutant)/ 10) + ###co标准有异常，ifelse
                          BMI_fin + GENDER + ns(AGE,df=4)+ns(tmp,df=4)+ns(uv,df=4),family = binomial(link = "logit"),
                         data = working)
      beta <- summary(clr.fit)$p.table[2, 1]
      se <- summary(clr.fit)$p.table[2, 2]
      p.value <- summary(clr.fit)$p.table[2, 4]
      pollutant <- pollutant
      lag <- lag
      clr.result[[paste0(pollutant, lag)]] <- data.table(pollutant, lag, beta, se, p.value,aic = extractAIC(clr.fit)[2],
                                                         n = summary(clr.fit)$n)
      print(paste0(pollutant, ", ", lag, " complete!"))
    }
  }


clr.result01 <-clr.result
clr.result<-clr.result01
###提取参数
clr.result <- rbindlist(clr.result)
clr.result[, c("rr", "rrl", "rru") := .((exp(beta) - 1) * 100, (exp(beta - 1.96 * se) - 1) * 100, (exp(beta + 1.96 * se) - 1) * 100)]
clr.result[, confint := paste0(formatC(rr, format = "f", digits = 2), " (",formatC(rrl, format = "f", digits = 2),", ",formatC(rru, format = "f", digits = 2),")")]
unique(clr.result[,c("pollutant", "lag","aic")])
clr.result[, pollutant := factor(pollutant, levels = c("O3"),
                                 labels = c( "O[3]"))]
clr.result[, lag := factor(lag, levels = c("0", "01", "02", "03", "04", "05", "06", "07", "08", "09", "010", "011", "012", "013"
))]

clr.result[,ICD:="Osteoporosis"]
I25<-clr.result##暂存结果


p6<-ggplot(data = clr.result, aes(x = lag, y = rr, ymin = rrl, ymax = rru)) +
  geom_errorbar(size = 1, width = 0.15,position = position_dodge(0.6),color="#377EB8") +
  geom_hline(yintercept = 0, linetype = 2, size = 0.3, color = "red") +
  geom_pointrange(fatten = 10, size = 0.30, shape = 22, group = "ICD",fill="#377EB8",color="#377EB8",position = position_dodge2(0.6)) +
  facet_wrap(~ pollutant, nrow=3,labeller = label_parsed, scales = "free") +
  labs(x = "Lag period (year)", y = "Percent change in odds of Osteoporosis (%)") +
  theme(panel.background = element_rect(color = NA, fill = "white"),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.2), # 主网格线：浅灰，细线
        panel.grid.minor = element_line(color = "gray95", linewidth = 0.1), # 次网格线：更浅，更细
        panel.border = element_rect(color = "gray22", fill = NA, size = 0.3),
               #panel.grid.major.y = element_line(color = "gray80", size = 0.3, linetype = 2),
        axis.line = element_line(color = "gray22", size = 0.3),
        axis.text = element_text(color = "gray22", size = 10),
        axis.title = element_text(color = "gray22", size = 20),
        axis.ticks = element_line(color = "gray22", size = 0.3),
        strip.background = element_rect(fill = "grey95", color ="gray22", size = 0.3),
        strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(.1, .1, .1, .1, "cm")),
        legend.position = "top")

ggsave(file = file.path(figure_dir, "Figure1A_lag_pattern.pdf"), plot = p6, width = 15, height =5) 
})
p_lag<-p6+scale_color_npg() + scale_fill_npg()

p6+scale_color_npg() + scale_fill_npg()

# ------------------------------------------------------------------------------
# Component: 2. 2025臭氧的ER图-Figure1.R
# ------------------------------------------------------------------------------
library(data.table)
library(ggplot2)
library(mgcv)
library(lubridate)

# 设置工作目录

# 确保数据格式
exp.lag.m <- lapply(exp.lag.m, as.data.table)

system.time({
  clr.result <- list()
  target_pollutants <- c("O3") 
  
  for (pol in target_pollutants) {
    # 提取 Lag 0 数据并清理
    working <- copy(exp.lag.m[["0"]])
    working <- working[!is.na(Osteo_Combined) & !is.na(get(pol))]
    
    # 去极端值
    quants <- quantile(working[[pol]], c(0.01, 0.99), na.rm = TRUE)
    working <- working[get(pol) > quants[1] & get(pol) < quants[2]]
    working <- working[AGE >= 40]
    
    # GAM 模型拟合
    formula_str <- as.formula(paste0("I(Osteo_Combined == 2) ~ s(", pol, ", k=3) + BMI_fin + GENDER + ns(AGE,df=4) + ns(tmp,df=4) + ns(uv,df=4)"))
    clr.fit <- gam(formula_str, family = binomial(link = "logit"), data = working, method = "REML")
    
    # 创建预测序列
    pred_data <- data.frame(
      pol_seq = seq(min(working[[pol]]), max(working[[pol]]), length.out = 200)
    )
    setnames(pred_data, "pol_seq", pol)
    
    for(col in c("BMI_fin", "GENDER", "AGE", "dpt", "tmp", "uv")) {
      pred_data[[col]] <- working[[col]][1] 
    }
    
    # 预测
    term_name <- paste0("s(", pol, ")")
    pred_res <- predict(clr.fit, newdata = pred_data, type = "terms", se.fit = TRUE)
    
    # --- 寻找最高点并重新参考化 ---
    max_idx <- which.max(pred_res$fit[, term_name])
    max_val <- pred_res$fit[max_idx, term_name]
    peak_x  <- pred_data[max_idx, pol] 
    
    result_dt <- data.table(
      Original  = pred_data[[pol]],
      Predicted = pred_res$fit[, term_name] - max_val, 
      Std_Err   = pred_res$se.fit[, term_name],
      pollutant = pol,
      peak_x    = peak_x  
    )
    
    result_dt[, `:=`(
      rr  = (exp(Predicted) - 1) * 100,
      rrl = (exp(Predicted - 1.96 * Std_Err) - 1) * 100,
      rru = (exp(Predicted + 1.96 * Std_Err) - 1) * 100
    )]
    
    clr.result[[pol]] <- result_dt
  }
})

clr.result_final <- rbindlist(clr.result)
clr.result_final[, pollutant := factor(pollutant, levels = c("pm2.5", "pm10", "so2", "no2","co", "O3"),
                                       labels = c("PM[2.5]", "PM[10]","SO[2]","NO[2]","CO", "O[3]"))]

# 提取最高点坐标用于标注（去重，防止文字重叠）
peak_info <- clr.result_final[, .(peak_x = unique(peak_x)), by = pollutant]

# 绘图
p1 <- ggplot(data = clr.result_final, aes(x = Original, y = rr)) +
  # 1. 横向红虚线（最高点 RR=0）
  geom_hline(yintercept = 0, color = "red", linetype = "dashed", size = 0.3) +
  
  # 2. 纵向蓝色虚线（连接到 X 轴）
  geom_vline(data = peak_info, aes(xintercept = peak_x), color = "black", linetype = "dotted", size = 0.3) +
  
  # 3. 标注最高点的数值 (修正了 vjust 拼写错误)
  geom_text(data = peak_info, aes(x = peak_x, y = 2, label = round(peak_x, 2)), 
            color = "black", 
            hjust = -0.2, 
            vjust = 0, 
            fontface = "bold", 
            size = 4) +
  
  geom_ribbon(aes(ymin = rrl, ymax = rru), alpha = 0.2, fill = "#377EB8") +
  geom_line(color = "gray22", size = 1) +
  facet_wrap(~ pollutant, nrow = 2, labeller = label_parsed, scales = "free") +
  labs(x = "Air pollutant concentration", 
       y = "Percent change in odds of Osteoporosis (%) \n (Referenced to Peak Risk)") +
  # 地毯图
  geom_rug(data = working[sample(.N, min(.N, 1000))], aes(x = get(target_pollutants[1])), 
           sides = "b", alpha = 0.3, inherit.aes = FALSE) + 
  theme_bw() +
  theme(
    panel.grid.major = element_line(color = "gray90", linewidth = 0.2), # 主网格线：浅灰，细线
    panel.grid.minor = element_line(color = "gray95", linewidth = 0.1), # 次网格线：更浅，更细
    axis.line = element_line(color = "gray22",size=0.3),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(size = 14),
    strip.background = element_rect(fill = "gray95", color = "gray22", size = 0.3), 
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(.1, .1, .1, .1, "cm"))
  )
p1 + scale_color_npg() + scale_fill_npg() #
# 保存文件
ggsave(file = file.path(figure_dir, "Figure1B_lag0_exposure_response.pdf"), plot = p1, width = 10, height = 7, device = cairo_pdf)
p_ER<-p1 + scale_color_jama() + scale_fill_jama() 
print("绘图完成，错误已修正。")

# ------------------------------------------------------------------------------
# Component: Figure1-男女累积暴露分层.R
# ------------------------------------------------------------------------------
library(dlnm)
library(mgcv)
library(ggplot2)
library(data.table)
library(splines)
# ==============================================================================
# 1. 定义核心分析函数
#    该函数接收性别代码，自动完成数据清洗、矩阵构建、模型拟合和数据提取
# ==============================================================================
run_gender_analysis <- function(gender_code, gender_label) {
  
  cat(paste0("\n>>> 开始运行: ", gender_label, " (Code: ", gender_code, ") <<<\n"))
  
  # --- A. 获取该性别的样本索引 ---
  # 假设 exp.lag.m[["0"]] 是基准表，包含 GENDER 变量
  base_data <- exp.lag.m[["0"]]
  target_ids <- base_data$INID[base_data$GENDER == gender_code] # 假设有 ID 列，或者直接用行号
  # 如果没有 ID 列，我们假设列表内所有 data.frame 顺序一致
  subset_idx <- which(base_data$GENDER == gender_code)
  
  cat(paste0("样本量: ", length(subset_idx), "\n"))
  
  # --- B. 提取子集矩阵 (O3 和 PM2.5) ---
  # 注意：必须重新构建矩阵，以匹配子集行数
  lag_years <- 0:13
  
  # 提取 O3 子集矩阵
  o3_mat_sub <- sapply(lag_years, function(l) {
    # 提取第 l 年的数据，并只保留该性别的行
    exp.lag.m[[as.character(l)]]$O3[subset_idx]
  })
  
  # 提取 PM2.5 子集矩阵
  pm_mat_sub <- sapply(lag_years, function(l) {
    exp.lag.m[[as.character(l)]]$PM2.5[subset_idx]
  })
  
  # --- C. 构建交叉基 (Cross-basis) ---
  # 保持参数与总人群一致
  cb_o3_sub <- crossbasis(o3_mat_sub, 
                          lag = c(0, 13), 
                          argvar = list(fun = "ns", df = 3), 
                          arglag = list(fun = "ns", df = 3))
  
  cb_pm25_sub <- crossbasis(pm_mat_sub, 
                            lag = c(0, 13), 
                            argvar = list(fun = "ns", df = 3), 
                            arglag = list(fun = "ns", df = 3))
  
  # --- D. 准备模型数据 ---
  data_sub <- base_data[subset_idx, ]
  
  # --- E. 拟合 GAM 模型 ---
  # 注意：公式中移除了 GENDER，因为已经分层了
  # 确保 AGE, tmp, uv 等变量名称正确
  fit_gam <- gam(I(Osteo_Combined == 2) ~ cb_o3_sub + cb_pm25_sub +
                   BMI_fin + ns(AGE,df=4) + ns(tmp,df=4) + ns(uv,df=4),
                 family = binomial(link = "logit"), 
                 data = data_sub, 
                 method = "REML")
  
  # --- F. 预测累积效应 ---
  pred_o3 <- crosspred(cb_o3_sub, fit_gam, cen = 80, by = 1)
  
  # --- G. 提取绘图数据 ---
  target_range <- seq(70, 120, by = 1)
  all_concs <- as.numeric(names(pred_o3$allRRfit))
  
  res_list <- lapply(target_range, function(v) {
    idx <- which.min(abs(all_concs - v))
    data.frame(
      Concentration = v,
      RR = as.numeric(pred_o3$allRRfit[idx]),
      Lower = as.numeric(pred_o3$allRRlow[idx]),
      Upper = as.numeric(pred_o3$allRRhigh[idx])
    )
  })
  
  res_df <- do.call(rbind, res_list)
  
  # 转换为百分比
  res_df$Pct <- (res_df$RR - 1) * 100
  res_df$Lower_Pct <- (res_df$Lower - 1) * 100
  res_df$Upper_Pct <- (res_df$Upper - 1) * 100
  res_df$Gender <- gender_label # 标记性别
  
  return(res_df)
}

# ==============================================================================
# 2. 分别运行男性和女性
# ==============================================================================

# 假设 GENDER: 1 = Male, 2 = Female (请根据你的实际数据确认)
res_male <- run_gender_analysis(1, "Male")
res_female <- run_gender_analysis(2, "Female")

# 合并数据
final_df <- rbind(res_male, res_female)
final_df$Gender <- factor(final_df$Gender, levels = c("Female", "Male")) # 让女性排前面方便对比

# ==============================================================================
# ==============================================================================
# 3. 修正后的辅助信息计算：基于“最大连续显著块”与“稳健峰值”
# ==============================================================================
library(dplyr)

anno_data <- final_df %>%
  group_by(Gender) %>%
  do({
    d <- .
    # --- 1. 寻找最大的连续显著区间 (Upper_Pct < 0) ---
    is_sig <- d$Upper_Pct < 0
    runs <- rle(is_sig)
    
    if(any(runs$values)) {
      # 提取所有显著片段的起止位置
      sig_indices <- which(runs$values == TRUE)
      ends <- cumsum(runs$lengths)
      starts <- ends - runs$lengths + 1
      
      # 策略：取长度最长的那一段连续显著区间（防止抓取末端的小抖动）
      max_run_idx <- sig_indices[which.max(runs$lengths[sig_indices])]
      
      w_start <- d$Concentration[starts[max_run_idx]]
      w_end   <- d$Concentration[ends[max_run_idx]]
      
      # 过滤：如果显著区间太窄（比如只有 1-2 个单位），视为噪声，不标注
      has_w <- (w_end - w_start) >= 3 
    } else {
      has_w <- FALSE
    }
    
    # --- 2. 寻找最稳健获益点 (Peak) ---
    if(has_w) {
      # 【核心标准】：在显著窗口内，寻找 Upper CI 的最低点
      sub_d <- d[d$Concentration >= w_start & d$Concentration <= w_end, ]
      best_idx_in_sub <- which.min(sub_d$Upper_Pct) # 找上限最低的点
      
      b_conc <- sub_d$Concentration[best_idx_in_sub]
      b_val  <- sub_d$Pct[best_idx_in_sub] # 标点位置依然对应均线 Pct
    } else {
      w_start <- NA; w_end <- NA; b_conc <- NA; b_val <- NA
    }
    
    data.frame(
      Gender = unique(d$Gender),
      has_window = has_w,
      win_start = w_start,
      win_end = w_end,
      best_conc = b_conc,
      best_val = b_val,
      label_peak = ifelse(has_w, paste0("Peak: ", round(b_val, 1), "%"), ""),
      label_win  = ifelse(has_w, paste0(round(w_start,0), "-", round(w_end,0)), "")
    )
  })

print(anno_data)

# ==============================================================================
# 4. 高级绘图 (分面展示)
# ==============================================================================

p_facet <- ggplot(final_df, aes(x = Concentration, y = Pct)) +
  # --- 1. 显著窗口背景 (动态，只在有窗口的性别显示) ---
  geom_rect(data = subset(anno_data, has_window), 
            aes(xmin = win_start, xmax = win_end, ymin = -Inf, ymax = Inf),
            fill = "#238B45", alpha = 0.08, inherit.aes = FALSE) +
  
  # --- 2. 线条与置信区间 ---
  geom_ribbon(aes(ymin = Lower_Pct, ymax = Upper_Pct, fill = Gender), alpha = 0.2) +
  geom_line(aes(color = Gender), linewidth = 1.2) +
  
  # --- 3. 参考线 ---
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_vline(xintercept = 80, linetype = "dotted", color = "grey40") +
  
  # --- 4. 标注峰值点 (Peak Benefit) ---
  geom_point(data = anno_data, aes(x = best_conc, y = best_val, color = Gender), size = 3) +
  
  # --- 5. 标注峰值文字 ---
  geom_label(data = anno_data, aes(x = best_conc, y = best_val - 15, label = label_peak, fill = Gender),
             color = "white", fontface = "bold", size = 3, alpha = 0.8, show.legend = FALSE) +
  
  # --- 6. 标注窗口文字 (如果有) ---
  geom_segment(data = subset(anno_data, has_window),
               aes(x = win_start, xend = win_end, y = 85, yend = 85, color = Gender),
               arrow = arrow(length = unit(0.2, "cm"), ends = "both"), size = 0.8, show.legend = FALSE) +
  geom_text(data = subset(anno_data, has_window),
            aes(x = (win_start + win_end)/2, y = 95, label = label_win, color = Gender),
            fontface = "bold.italic", size = 3.5, show.legend = FALSE) +
  
  # --- 7. 美化设置 ---
  scale_fill_manual(values = c("Female" = "#E41A1C", "Male" = "#377EB8")) + # 红女蓝男
  scale_color_manual(values = c("Female" = "#E41A1C", "Male" = "#377EB8")) +
  scale_y_continuous(breaks = seq(-100, 100, 20)) +
  coord_cartesian(ylim = c(-100, 100)) + 
  
  # 分面显示
  facet_wrap(~Gender, ncol = 2) +
  
  labs(
    #title = "Gender-Stratified Cumulative Impact of Ozone (14-Year Lag)",
    #subtitle = "Reference: 80 μg/m³. Adjusted for PM2.5, BMI, Age, Temp, UV.",
    x = bquote("Sustained Ozone Concentration (" * mu * "g/m"^3 * ")"),
    y = "Total Cumulative Change in Odds (%)"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none" # 不需要图例，标题已经说明了
  )

print(p_facet)

# 保存
ggsave(file.path(figure_dir, "Figure1C_sex_stratified_cumulative.pdf"), width = 10, height = 6, device = cairo_pdf)

# ------------------------------------------------------------------------------
# Component: Figure1合并3图.R
# ------------------------------------------------------------------------------
library(ggplot2)
library(patchwork)

# ==============================================================================
# 1. 修正 p_overall 的 Y 轴标签
# ==============================================================================
#关键点：face = "plain" (不加粗)
p_overall_fixed <- p_ER + 
  labs(y = "Percent change in odds (%) (Ref: Peak Risk)") + 
  theme(
    # 针对 B 图单独设置：标题降到 9号，常规体
    axis.title.y = element_text(size = 12, face = "plain", color = "black"),
    # 刻度文字降到 7.5号，给绘图区腾位置
    axis.text = element_text(size = 7.5, face = "plain", color = "black")
  )

# 顺便检查一下 p_lag (A图) 的标题是否也需要换行？
# 如果 A 图也觉得挤，可以把下面这行取消注释运行：
#p_lag <- p_lag + labs(y = "Percent change in odds (%)\n(Ref: Median)")

# ==============================================================================
# 2. 重新拼图 (上二下一布局)
# ==============================================================================
# 重新运行 patchwork 代码

figure3_layout <- (p_lag | p_overall_fixed) / p_facet + 
  plot_layout(heights = c(1, 1)) + # 让下面 C 图稍微再高一点
  plot_annotation(tag_levels = 'A') & 
  theme(
    plot.tag = element_text(size = 18, face = "bold"),
    # 统一调整所有子图的文字大小，防止不协调
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

# ==============================================================================
# 3. 预览与保存
# ==============================================================================
print(figure3_layout)

# 保存 (使用宽一点的尺寸，让 A 和 B 不会挤在一起)
ggsave(file.path(figure_dir, "Figure1_main.pdf"), figure3_layout, width = 13, height = 12, device = cairo_pdf)
ggsave(file.path(figure_dir, "Figure1_main.tiff"), figure3_layout, width = 13, height = 12, dpi = 300, compression = "lzw")

cat("✅ B 图 Y 轴已修复 (自动换行)！\n图片已保存为 'Figure3_Final_Fixed_Yaxis.pdf'")
