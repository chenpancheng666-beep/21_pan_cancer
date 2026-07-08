library(dplyr)
library(readxl)
library(survival)
library(survminer)
library(tableone)
library(maxstat)
library(cowplot)
library(caret)
library(MatchIt)
library(tibble)
library(here)
library(tidyr)
library(stringr)       #用于字符串处理，包括str_length,str_sort, str_detect
library(ggplot2)	     #用于 ggplot2 作图
library(ggsignif)      #在ggplot2图中添加显著性标记
library(ggpubr)        #简化ggplot2图形创建
library(dplyr)         #数据框整理
library(scales)        #控制和格式化图形轴、颜色、标签
library(RColorBrewer)  #提供和生成调色板
library(data.table)    #处理数据集，比如merge
library(tibble)        #处理数据集
library(vegan)	       #用于计算 Shannon 熵指数、Simpson 指数、Chao1 指数、ACE 指数等，同时用于抽样
library(gridExtra)
library(flextable)
# Load libraries
library(ComplexHeatmap)
library(circlize)
library(forcats)
library(rstatix)
library(data.table)
library(janitor)

CANCER_TYPES_16 <- c(
  # 呼吸系统
  "Non-Small Cell Lung Cancer",
  #"Small Cell Lung Cancer",
  
  # 消化系统
  "Esophagogastric Cancer",
  "Colorectal Cancer",
  "Pancreatic Cancer",
  "Hepatobiliary Cancer",
  #"Gastric Cancer",
  
  # 泌尿系统
  "Renal Cell Carcinoma",
  "Bladder Cancer",
  
  # 男性生殖系统
  "Prostate Cancer",
  
  # 女性生殖系统
  "Breast Cancer",
  "Ovarian Cancer",
  "Endometrial Cancer",
  #"Cervical Cancer",
  
  # 神经系统
  "Glioma",
  
  # 皮肤系统
  "Melanoma",
  
  # 头颈部
  "Head and Neck Cancer",
  #"Nasopharyngeal Cancer",
  
  # 内分泌系统
  "Thyroid Cancer",
  #"Adrenal Cortical Carcinoma",
  
  # 血液系统
  #"Acute Myeloid Leukemia",
  #"Chronic Lymphocytic Leukemia",
  #"Multiple Myeloma",
  
  # 骨与软组织
  "Soft Tissue Sarcoma"
  #"Osteosarcoma"
)
CANCER_TYPES <- c(
  # 呼吸系统
  "Non-Small Cell Lung Cancer",
  "Small Cell Lung Cancer",
  
  # 消化系统
  "Esophagogastric Cancer",
  "Colorectal Cancer",
  "Pancreatic Cancer",
  "Hepatobiliary Cancer",
  "Gastric Cancer",
  
  # 泌尿系统
  "Renal Cell Carcinoma",
  "Bladder Cancer",
  
  # 男性生殖系统
  "Prostate Cancer",
  
  # 女性生殖系统
  "Breast Cancer",
  "Ovarian Cancer",
  "Endometrial Cancer",
  "Cervical Cancer",
  
  # 神经系统
  "Glioma",
  
  # 皮肤系统
  "Melanoma",
  
  # 头颈部
  "Head and Neck Cancer",
  "Nasopharyngeal Cancer",
  
  # 内分泌系统
  "Thyroid Cancer",
  "Adrenal Cortical Carcinoma",
  
  # 血液系统
  "Acute Myeloid Leukemia",
  "Chronic Lymphocytic Leukemia",
  "Multiple Myeloma",
  
  # 骨与软组织
  "Soft Tissue Sarcoma",
  "Osteosarcoma"
)

relative_abundance <- function(df, margin = c("col", "row")) {
  margin <- match.arg(margin)  # "col" 或 "row"
  # 只保留数值列
  num_df <- df[, sapply(df, is.numeric), drop = FALSE]
  if (margin == "col") {
    res <- apply(num_df, 2, function(x) x / sum(x, na.rm = TRUE))
  } else { # 按行
    res <- t(apply(num_df, 1, function(x) x / sum(x, na.rm = TRUE)))
  }
  as.data.frame(res, stringsAsFactors = FALSE)
}

change_name <- function(x){
  met_name <- read.csv('~/Research/13_daohan/data/raw/metname_review.csv')
  rownames(met_name) <- met_name$X
  names <- met_name[x,]$MS2Metabolite
  return(names)
}

# generate_plot_with_pairwise_pvals <- function(
#     fit, data, title, palette,
#     y_label = "Survival probability",
#     strata_label = "Group",
#     show_risktable = TRUE,
#     show_median = TRUE,
#     show_pairwise_p = TRUE,
#     base_size = 16
# ) {
#   
#   # 生存曲线绘图
#   plot <- ggsurvplot(
#     fit,
#     data = data,
#     pval = TRUE,                        # 全局 P 值
#     pval.method = show_pairwise_p,      # 显示 pairwise P 值方法
#     risk.table = show_risktable,        # 风险表
#     conf.int = TRUE,                    # 置信区间
#     surv.median.line = if (show_median) "hv" else "none", # 中位生存线
#     palette = palette,
#     xlab = "Time",
#     ylab = y_label,
#     title = title,
#     legend.title = strata_label,
#     ggtheme = theme_classic(base_size = base_size)
#   )
#   
#   # 调整风格
#   plot$plot <- plot$plot +
#     theme(
#       axis.text.x   = element_text(size = base_size - 2, angle = 0),
#       axis.text.y   = element_text(size = base_size - 2),
#       axis.title.x  = element_text(size = base_size),
#       axis.title.y  = element_text(size = base_size),
#       plot.title    = element_text(size = base_size + 4, face = "bold", hjust = 0.5),
#       legend.position = "top"
#     )
#   
#   # 如果要拼图
#   if (show_risktable) {
#     combined_plot <- plot_grid(
#       plot$plot,
#       plot$table + labs(y = strata_label),
#       ncol = 1,
#       rel_heights = c(3, 0) # 主图与风险表高度比例
#     )
#   } else {
#     combined_plot <- plot$plot
#   }
#   return(combined_plot)
# }

# 自定义主题函数
my_theme <- function(base_size = 12, base_family = "") {
  # 获取RColorBrewer Set1颜色
  set1_colors <- brewer.pal(9, "Set1")
  
  # 基于cowplot主题
  theme_cowplot(font_size = base_size, font_family = base_family) %+replace%
    theme(
      # 文本设置 - 适合5x5英寸图形
      text = element_text(size = base_size, family = base_family),
      plot.title = element_text(size = base_size * 1.4, 
                                face = "bold", 
                                hjust = 0.5,
                                margin = margin(b = base_size * 0.6)),
      plot.subtitle = element_text(size = base_size * 1.1, 
                                   hjust = 0.5,
                                   margin = margin(b = base_size * 0.5)),
      axis.title = element_text(size = base_size * 1.2),
      axis.text = element_text(size = base_size),
      legend.title = element_text(size = base_size * 1.1, face = "bold"),
      legend.text = element_text(size = base_size),
      strip.text = element_text(size = base_size * 1.1, face = "bold"),
      
      # 图例设置
      legend.key.size = unit(1.2 * base_size/12, "lines"),
      legend.spacing = unit(0.3, "cm"),
      legend.box.spacing = unit(0.3, "cm"),
      
      # 边距设置 - 适合5x5英寸
      plot.margin = margin(base_size * 0.8, base_size * 0.8, 
                           base_size * 0.8, base_size * 0.8),
      
      # 面板设置
      panel.spacing = unit(base_size * 0.5, "points"),
      
      # 完整继承theme_cowplot的其他设置
      complete = TRUE
    )
}
library(survival)
library(survminer)
library(dplyr)
library(tidyr)
library(ggplot2)

generate_plot_with_pairwise_pvals <- function(
    fit, 
    data, 
    title = "Kaplan-Meier Curve",
    palette = NULL,
    y_label = "Survival probability",
    strata_label = "Group",
    show_risktable = TRUE,
    show_median = TRUE,
    show_pairwise_p = TRUE,
    base_size = 16
) {
  
  # # 获取组别信息
  # if (is.null(fit$strata)) {
  #   stop("fit对象中未找到分层信息。请确保使用公式如 'Surv(time, status) ~ group' 进行拟合")
  # }
  
  strata_names <- names(fit$strata)
  n_strata <- length(fit$strata)
  
  # 检查是否是多组比较
  # if (n_strata < 2) {
  #   stop("需要至少2个组进行生存分析")
  # }
  
  # 提取组名
  group_names <- sapply(strata_names, function(x) {
    # 处理strata格式如 "group=High", "group=Medium" 等
    if (grepl("=", x)) {
      parts <- strsplit(x, "=")[[1]]
      return(parts[length(parts)])
    } else {
      return(x)
    }
  })
  
  # 创建基础生存曲线
  p <- ggsurvplot(
    fit,
    data = data,
    pval = FALSE,  # 我们不使用默认的全局p值
    pval.method = FALSE,
    conf.int = TRUE,
    risk.table = show_risktable,
    risk.table.height = 0.25,
    risk.table.y.text = FALSE,
    surv.median.line = if(show_median) "hv" else "none",
    title = title,
    xlab = "Time (days)",
    ylab = y_label,
    legend.title = strata_label,
    legend.labs = group_names,
    ggtheme = theme_classic(base_size = base_size),
    palette = if(is.null(palette)) "jco" else palette
  )
  
  # 添加中位生存时间标注
  if (show_median) {
    tryCatch({
      median_surv <- surv_median(fit)
      if (all(is.infinite(median_surv$median))) {
        warning("所有组的中位生存时间均未达到")
      } else {
        for (i in 1:nrow(median_surv)) {
          if (!is.infinite(median_surv$median[i])) {
            p$plot <- p$plot + 
              annotate("text",
                       x = median_surv$median[i] * 1.1,
                       y = 0.1 + (i-1)*0.1,
                       label = paste0(median_surv$strata[i], ": ", 
                                      round(median_surv$median[i], 1)),
                       size = base_size/4.5,
                       color = if(is.null(palette)) NULL else palette[i])
          }
        }
      }
    }, error = function(e) {
      warning("无法计算中位生存时间: ", e$message)
    })
  }
  
  # 获取生存模型的变量信息
  formula_call <- fit$call$formula
  if (is.call(formula_call)) {
    formula_str <- deparse(formula_call)
  } else {
    formula_str <- as.character(formula_call)
  }
  
  # 提取变量名
  formula_parts <- strsplit(formula_str, "~")[[1]]
  survival_part <- trimws(formula_parts[1])
  strata_part <- trimws(formula_parts[2])
  
  # 从Surv()中提取时间和事件变量
  time_event_match <- regmatches(survival_part, 
                                 gregexpr("Surv\\(([^)]+)\\)", survival_part))[[1]]
  if (length(time_event_match) > 0) {
    inside_surv <- gsub("Surv\\(|\\)", "", time_event_match)
    vars <- strsplit(inside_surv, "\\s*,\\s*")[[1]]
    time_var <- vars[1]
    event_var <- if (length(vars) > 1) vars[2] else NULL
  } else {
    stop("无法从公式中提取时间和事件变量")
  }
  
  # 尝试确定分组变量名
  if (grepl("strata\\(", strata_part, ignore.case = TRUE)) {
    strata_var <- gsub("strata\\(|\\)", "", strata_part, ignore.case = TRUE)
  } else {
    strata_var <- strata_part
  }
  
  # 清理变量名
  strata_var <- gsub("\\s+", "", strata_var)
  
  # 执行两两比较（当组数>2时）
  if (show_pairwise_p && n_strata > 2) {
    
    # 生成所有两两组合
    pairwise_comparisons <- combn(unique(group_names), 2, simplify = FALSE)
    
    # 计算每对比较的p值
    pairwise_pvals <- sapply(pairwise_comparisons, function(pair) {
      tryCatch({
        # 筛选数据
        subset_data <- data[data[[strata_var]] %in% pair, ]
        
        if (nrow(subset_data) == 0) {
          warning(paste("没有找到组别:", paste(pair, collapse = ", "), "的数据"))
          return(NA)
        }
        
        # 确保因子水平正确
        subset_data[[strata_var]] <- factor(subset_data[[strata_var]], levels = pair)
        
        # 创建公式
        if (!is.null(event_var)) {
          formula_text <- paste0("Surv(", time_var, ", ", event_var, ") ~ ", strata_var)
        } else {
          formula_text <- paste0("Surv(", time_var, ") ~ ", strata_var)
        }
        
        formula_obj <- as.formula(formula_text)
        
        # 重新拟合生存曲线
        fit_pair <- surv_fit(formula_obj, data = subset_data)
        
        # 执行log-rank检验
        survdiff_result <- survdiff(formula_obj, data = subset_data)
        pval <- 1 - pchisq(survdiff_result$chisq, length(pair) - 1)
        
        return(pval)
      }, error = function(e) {
        warning(paste("计算", paste(pair, collapse = " vs "), "时出错:", e$message))
        return(NA)
      })
    })
    
    # 移除NA值
    valid_pvals <- !is.na(pairwise_pvals)
    pairwise_comparisons <- pairwise_comparisons[valid_pvals]
    pairwise_pvals <- pairwise_pvals[valid_pvals]
    
    if (length(pairwise_pvals) > 0) {
      # 调整p值（多重比较校正）
      adjusted_pvals <- p.adjust(pairwise_pvals, method = "BH")
      
      # 创建p值标签文本
      pval_labels <- character()
      y_start <- 0.15
      y_step <- 0.07
      
      for (i in seq_along(pairwise_comparisons)) {
        pair <- pairwise_comparisons[[i]]
        orig_p <- pairwise_pvals[i]
        adj_p <- adjusted_pvals[i]
        
        # 格式化p值
        format_pval <- function(p) {
          if (p < 0.001) {
            return("<0.001")
          } else {
            return(sprintf("%.3f", p))
          }
        }
        
        label <- paste0(pair[1], " vs ", pair[2], 
                        ": p = ", format_pval(orig_p))
        
        if (abs(adj_p - orig_p) > 0.0001) {
          label <- paste0(label, " (adj. p = ", format_pval(adj_p), ")")
        }
        
        pval_labels <- c(pval_labels, label)
        
        # 在图中添加每个p值
        p$plot <- p$plot + 
          annotate("text",
                   x = max(data[[time_var]], na.rm = TRUE) * 0.6,
                   y = y_start + (i-1)*y_step,
                   label = label,
                   hjust = 0,
                   vjust = 0,
                   size = base_size/5)
      }
    }
    
    # 添加全局log-rank p值
    tryCatch({
      global_p <- surv_pvalue(fit)$pval
      if (!is.na(global_p)) {
        global_p_text <- paste0("Global log-rank p = ", 
                                ifelse(global_p < 0.001, "<0.001", 
                                       sprintf("%.3f", global_p)))
        
        p$plot <- p$plot + 
          annotate("text",
                   x = max(data[[time_var]], na.rm = TRUE) * 0.6,
                   y = 0.05,
                   label = global_p_text,
                   hjust = 0,
                   vjust = 0,
                   size = base_size/4.5,
                   fontface = "bold")
      }
    }, error = function(e) {
      warning("无法计算全局p值: ", e$message)
    })
    
  } else if (n_strata == 2 && show_pairwise_p) {
    # 只有两组时，显示单个p值
    tryCatch({
      global_p <- surv_pvalue(fit)$pval
      if (!is.na(global_p)) {
        pval_text <- paste0("log-rank p = ", 
                            ifelse(global_p < 0.001, "<0.001", 
                                   sprintf("%.3f", global_p)))
        
        p$plot <- p$plot + 
          annotate("text",
                   x = max(data[[time_var]], na.rm = TRUE) * 0.6,
                   y = 0.1,
                   label = pval_text,
                   hjust = 0,
                   vjust = 0,
                   size = base_size/4.5,
                   fontface = "bold")
      }
    }, error = function(e) {
      warning("无法计算p值: ", e$message)
    })
  }
  
  # 添加自定义主题调整
  p$plot <- p$plot +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size),
      axis.title = element_text(size = base_size * 0.9),
      axis.text = element_text(size = base_size * 0.8),
      legend.title = element_text(size = base_size * 0.9),
      legend.text = element_text(size = base_size * 0.8),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = "black", size = 0.3)
    )
  
  # 调整风险表
  if (show_risktable) {
    p$table <- p$table +
      theme(
        plot.title = element_text(size = base_size/1.2),
        axis.title = element_text(size = base_size/1.5),
        axis.text = element_text(size = base_size/1.8)
      )
  }
  
  return(p)
}
# 设置默认的离散颜色为Set1
scale_color_custom <- function(...) {
  scale_color_manual(..., values = brewer.pal(9, "Set1")[1:9])
}

# 设置默认的填充颜色为Set1
scale_fill_custom <- function(...) {
  scale_fill_manual(..., values = brewer.pal(9, "Set1")[1:9])
}

# 设置连续颜色梯度（基于Set1的第一个颜色）
scale_color_gradient_custom <- function(low = "#E41A1C", high = "#4D4D4D", ...) {
  scale_color_gradient(low = low, high = high, ...)
}

scale_fill_gradient_custom <- function(low = "#E41A1C", high = "#4D4D4D", ...) {
  scale_fill_gradient(low = low, high = high, ...)
}
