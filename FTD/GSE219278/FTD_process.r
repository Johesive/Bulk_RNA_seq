library(GEOquery)
rawdata <- read.table("GSE219278_counts.tsv",header = T)

library(dplyr)
rawdata <- rawdata %>% dplyr::select(-("C9ALS_A1_FrontalCortex_Neurons":"C9ALS_A6_MotorCortex_OtherGlia"))
rownames(rawdata) <- make.unique(rawdata$gene_name)
rawdata$symbol <- NULL

gse <- getGEO(filename = "GSE219278_series_matrix.txt")
pdata <- pData(gse)
#删除title中包含ALS的部分
pdata <- pdata[!grepl("ALS", pdata$title), ]
save(pdata,file = 'pdata.rda')
group <- c(rep('FTD',42),rep('WT',36))

library(DESeq2)
library(edgeR)
dge <- DGEList(counts = rawdata, group = factor(group))

dge <- calcNormFactors(dge, method = "TMM")
keep <- filterByExpr(dge)  
dge <- dge[keep, , keep.lib.sizes = FALSE] 
design <- model.matrix(~0 + group)
colnames(design) <- levels(factor(group))
dge <- estimateDisp(dge, design, robust = TRUE)

save(dge,file = 'dge.rda')
fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, contrast = c(1,-1))
library(dplyr)
de_results <- topTags(qlf, n = Inf, adjust.method = "BH") %>%
  as.data.frame()

up_top <- de_results %>%
  filter(FDR < 0.05, logFC > 0) %>%
  arrange(desc(logFC)) 
new_table <- up_top[c("logFC", "PValue", "FDR")]
save(up_top, file = "FTD_up_top.rda")
up_top1000 <- slice_head(up_top, n = 1000)
save(up_top1000, file = "FTD_up_top1000.rda")

cpm_matrix <- cpm(dge)
log_cpm_matrix <- cpm(dge,log=T, prior.count = 1)
trans_log_cpm_matrix <- t(log_cpm_matrix)
trans_log_cpm_matrix <- trans_log_cpm_matrix[,which(colnames(trans_log_cpm_matrix) %in% rownames(de_results))]
expr_matrix <- data.frame(Y=group, 
                          trans_log_cpm_matrix)

up_genes <- rownames(de_results[de_results$logFC > 0, ])
cols_to_keep <- c("Y", intersect(colnames(expr_matrix), up_genes))
log_cpm <- expr_matrix[, cols_to_keep]
save(log_cpm, file = "FTD_log_cpm.rda")