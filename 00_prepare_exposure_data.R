# ==============================================================================
# COPS exposure and lag-data preparation
# Generated from: Figure1-2026 calculation workflow
# Original files are preserved in Desktop\NC\code and its backup directory.
# ==============================================================================

analysis_dir <- Sys.getenv("COPS_ANALYSIS_DIR", unset = getwd())
if (!dir.exists(analysis_dir)) {
  stop("COPS_ANALYSIS_DIR does not exist: ", analysis_dir)
}
setwd(analysis_dir)

required_objects <- c(
  "resultdata", "data", "final_merged", "dt3", "exp.lag.m", "mean.lag"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects) > 0) {
  stop(
    "Missing required input objects: ",
    paste(missing_objects, collapse = ", "),
    ". Load the restricted COPS preparation workspace before running this script."
  )
}
address<-resultdata[,-c(2,4)]
#1.先把data中唯一日期和地点的变量筛出来
#data<-data1
names(address)[2]<-"id"
data$ad<- address$id[match(data$address, address$A)]##完成数字编码


###2.
data$combined <- paste(data$IND, data$ad, sep = "#")

#把data中address替换成address表中的序号，
library(data.table)
dt4 <- data.table(com = unique(data$combined))#

library(tidyr)

dt4[,date:=substr(com, 1, 10)]
dt4[,ad:=substr(com, 12, nchar(com))]
dt4$date <- as.Date(dt4$date)  # ??? date 列转换为日期格式

###处理exp数据，先导入

#apmc.data<-combined_data
#names(apmc.data)[1]<-"ad"
#names(apmc.data)[3]<-"O3"
#names(apmc.data)[2]<-"lag"
#library(weathermetrics)
#apmc.data$bodytmp<-heat.index(t=apmc.data$tmp,rh = apmc.data$rh,round=2)

apmc.data<-final_merged
dt3<-dt3[,c(1:3)]

library(data.table)
library(lubridate)

# 1. 初始化设置
setDT(apmc.data)
setDT(dt3)
target_vars <- c("O3", "PM10", "PM2.5", "BC", "Cl", "NH4", "NO3", "SO4", "dpt", "tmp", "uv")

# 2. 构造轻量级窗口表 (只保留索引，不带大变量)
lags <- 1:17
dt_lag <- dt3[, .(id_idx = .I, ad, date)] # .I 记录原始行号以便精准合并
dt_lag <- dt_lag[rep(1:.N, each = 17)]
dt_lag[, lag_year := rep(1:17, times = nrow(dt3))]
dt_lag[, `:=`(
  start_date = date %m-% years(lag_year),
  end_date   = date %m-% years(lag_year - 1)
)]

# 预设结果表，先复制 dt3
dt3_final <- copy(dt3)

# 3. 循环处理每一个变量 (降低单次操作的内存峰值)
for (v in target_vars) {
  message("正在处理变量: ", v)
  
  # 执行区间 Join 并计算当前变量的均值
  # 只取 ad, lag 和 当前变量 v，节约内存
  tmp_res <- apmc.data[, .(ad, lag, val = get(v))][
    dt_lag,
    on = .(ad == ad, lag > start_date, lag <= end_date),
    .(v_mean = mean(val, na.rm = TRUE)),
    by = .EACHI
  ]
  
  # 将结果还原回 17 年的列格式
  # 这里通过 dt_lag 的结构重新对应
  tmp_res[, `:=`(ad = dt_lag$ad, date = dt_lag$date, lag_year = dt_lag$lag_year)]
  
  # 转宽表
  tmp_wide <- dcast(tmp_res, ad + date ~ lag_year, value.var = "v_mean")
  
  # 修改列名，例如 O3_1, O3_2 ...
  setnames(tmp_wide, as.character(1:17), paste0(v, "_", 1:17))
  
  # 合并回总表
  dt3_final <- merge(dt3_final, tmp_wide, by = c("ad", "date"), all.x = TRUE)
  
  # 关键：显式清理临时对象和内存
  rm(tmp_res, tmp_wide)
  gc() 
}

# 4. 检查最终结果
print(dim(dt3_final))





##计算每个调查对象的暴露
library(dplyr)
library(data.table)
# 提取 dt3 的第4列到最后一列（保留 com 作为匹配键）
 dt4<-dt3_final
{dt4_subset <- dt4 %>%
  select(com, 4:ncol(dt4))


# 合并到 data 中
data_new <-data
data_new <- data_new %>%
  left_join(dt4_subset, by = c("combined" = "com"))}


#构造lag list
library(data.table)



############################################
# 确保原始数据是 data.table（如果还不是）
data_new1 <- as.data.table(data_new)

# 获取前19列列名
base_cols <- names(data_new1)[1:19]

# 拆分数据，去掉后缀，并增加 lag 变量
for (i in 1:17) {
  suffix <- paste0("_", i)
  
  # 找出所有带该后缀的列
  suffix_cols <- grep(paste0(suffix, "$"), names(data_new1), value = TRUE)
  
  # 去掉后缀形成统一变量名
  renamed_cols <- sub(paste0(suffix, "$"), "", suffix_cols)
  
  # 提取子数据集并转为 data.table
  selected_cols <- c(base_cols, suffix_cols)
  tmp_data <- as.data.table(data_new1[, selected_cols, with = FALSE])
  
  # 重命名后缀列
  setnames(tmp_data, old = suffix_cols, new = renamed_cols)
  
  # 添加 lag 变量
  tmp_data[, lag := i]
  
  # 保存为 data1 ~ data17
  assign(paste0("data", i), tmp_data)
}




####构造lag list 补充01的移动平均
#exp.lag <- list()
#for (i in 0:16) exp.lag[[as.character(i)]] <- get(paste0("data", i+1))
exp.lag<-exp.lag.m[1:17]


# ==============================================================================
# 修复方案：仅针对 O3 和 PM2.5 计算移动平均，并以 "0+i" 格式命名存入原列表
# ==============================================================================
# ==============================================================================
# 修复方案：针对 O3, PM2.5, tmp, uv 计算移动平均，并以 "0+i" 命名
# ==============================================================================
library(data.table)

# 1. 扩充需要计算均值的变量列表
target_vars <- c("O3", "PM2.5", "tmp", "uv")

# 2. 循环计算：从 0-1 年平均 到 0-16 年平均
for (i in 1:16) {
  
  # 确定窗口包含的原始滞后年份 (0 到 i)
  subset_names <- as.character(0:i)
  subset_list <- exp.lag.m[subset_names]
  
  # 窗口长度 (例如 0+13 包含 14 个年份)
  window_length <- length(subset_list)
  
  # 【核心计算】：对指定的 4 个变量进行跨表求和并求均值
  avg_results <- lapply(target_vars, function(var) {
    # 确保每个列表元素都是 data.table，提取列并求和
    Reduce(`+`, lapply(subset_list, `[[`, var)) / window_length
  })
  
  # 转换为带名称的 data.table
  avg_dt <- as.data.table(avg_results)
  setnames(avg_dt, target_vars)
  
  # 3. 组合数据：
  # 以 lag 0 为底表，排除掉这 4 个原始列，合并新算的移动平均列
  base_data <- exp.lag.m[["0"]][, !target_vars, with = FALSE]
  result <- cbind(base_data, avg_dt)
  
  # 4. 存入列表，命名为 "0+i" 格式
  new_name <- paste0("0", i)
  exp.lag.m[[new_name]] <- result
  
  # 打印日志确认
  cat(sprintf("已生成移动平均: %-5s | 变量: O3, PM2.5, tmp, uv | 样本量: %d\n", 
              new_name, nrow(result)))
}

# ==============================================================================
# 结果验证：检查 0+13 (14年平均) 的变量是否已更新
# ==============================================================================
# names(exp.lag.m[["0+13"]])
# summary(exp.lag.m[["0+13"]][, ..target_vars])

# ==============================================================================
# 5. 结果检查
# ==============================================================================
# 查看列表里现在有哪些数据框
# names(exp.lag.m)
# 应该包含原来的 "0", "1", ..., "16" 以及新生成的 "0+1", "0+2", ..., "0+16"
# 合并到 exp.lag
exp.lag <- c(exp.lag, mean.lag)
