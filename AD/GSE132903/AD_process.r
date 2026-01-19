# ========== 加载包 ==========
library(GEOquery)
library(limma)
library(dplyr)

# ========== 读取数据 ==========
rawdata <- read.table("GSE132903_Non-normalized_data.txt", header = TRUE, sep = "\t")
gse <- getGEO(filename = "GSE132903_series_matrix.txt")
pdata <- pData(gse)
save(pdata, file = 'pdata.rda')

# ========== 准备表达矩阵 ==========
expr_matrix <- as.matrix(rawdata[, -1])
rownames(expr_matrix) <- rawdata[, 1]

# 设置分组
group <- factor(c(rep('WT',81), rep('AD',80), rep('WT',4), rep('AD',10), 
                  'WT', rep('AD',7), rep('WT',12)))

# 检查样本数是否匹配
if(ncol(expr_matrix) != length(group)) {
  stop("样本数不匹配！请检查 group 长度和 expr_matrix 列数")
}

# ========== log2 转换 + 标准化 ==========
cat("原始数据范围:", range(expr_matrix, na.rm = TRUE), "\n")

# 处理负值和零值
expr_matrix[expr_matrix <= 0] <- 1

# log2 转换
expr_log <- log2(expr_matrix)

# 分位数标准化
expr_norm <- normalizeBetweenArrays(expr_log, method = "quantile")

cat("log2 转换后范围:", range(expr_norm, na.rm = TRUE), "\n")

# ========== 获取探针注释（先做这步）==========
gpl <- getGEO("GPL10558")
gpl_table <- Table(gpl)

# 用 Array_Address_Id 匹配
probe_map <- data.frame(
  ArrayID = as.character(gpl_table$Array_Address_Id),
  Symbol = as.character(gpl_table$Symbol),
  stringsAsFactors = FALSE
)

# ========== 先更新 expr_norm 行名 ==========
probe_ids_expr <- as.character(rownames(expr_norm))
idx_expr <- match(probe_ids_expr, probe_map$ArrayID)
gene_symbols_expr <- probe_map$Symbol[idx_expr]
gene_symbols_expr[is.na(gene_symbols_expr) | gene_symbols_expr == ""] <- probe_ids_expr[is.na(gene_symbols_expr) | gene_symbols_expr == ""]
gene_symbols_expr <- make.unique(gene_symbols_expr)
rownames(expr_norm) <- gene_symbols_expr

cat("expr_norm 行名示例:", head(rownames(expr_norm)), "\n")

# ========== limma 差异分析 ==========
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

fit <- lmFit(expr_norm, design)
contrast <- makeContrasts(AD - WT, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

# 提取结果（此时行名已经是基因名）
de_results <- topTable(fit2, n = Inf, adjust.method = "BH")

cat("logFC 范围:", range(de_results$logFC), "\n")
cat("de_results 行名示例:", head(rownames(de_results)), "\n")

# ========== 仅保留三列 ==========
de_results <- de_results[, c("logFC", "P.Value", "adj.P.Val")]
colnames(de_results) <- c("logFC", "PValue", "FDR")

save(de_results, file = 'de_results.rda')

# ========== 筛选上调基因 ==========
up_top <- de_results %>%
  filter(FDR < 0.05, logFC > 0) %>%
  arrange(desc(logFC))

cat("显著上调基因数:", nrow(up_top), "\n")

# 去除仅为数字的探针 ID
new_table <- up_top[!grepl("^\\d+$", rownames(up_top)), ]
save(new_table, file = "AD_up_top.rda")

up_top1000 <- slice_head(new_table, n = 1000)
save(up_top1000, file = "AD_up_top1000.rda")

cat("up_top1000 行数:", nrow(up_top1000), "\n")

# ========== 表达矩阵处理 ==========
log_expr_matrix <- expr_norm
save(log_expr_matrix, file = "AD_log_expr_matrix.rda")

# 转置（行变列，基因名变成列名）
trans_log_expr_matrix <- t(log_expr_matrix)

# 筛选在 de_results 中的基因
trans_log_expr_matrix <- trans_log_expr_matrix[, which(colnames(trans_log_expr_matrix) %in% rownames(de_results))]

# 创建 data.frame，check.names = FALSE 保留原始列名
expr_df <- data.frame(Y = group, trans_log_expr_matrix, check.names = FALSE)

# 筛选上调基因的表达矩阵
up_genes <- rownames(de_results[de_results$logFC > 0, ])
cols_to_keep <- c("Y", intersect(colnames(expr_df), up_genes))
log_cpm <- expr_df[, cols_to_keep]

save(log_cpm, file = "AD_log_cpm.rda")
