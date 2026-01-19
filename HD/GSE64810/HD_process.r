library(GEOquery)
rawdata <- read.table("GSE64810_mlhd_DESeq2_norm_counts_adjust.txt",header = T)
gse <- getGEO(filename = "GSE64810_series_matrix.txt")
pdata <- pData(gse)
save(pdata,file = 'pdata.rda')

group <- c(rep('HD',49),rep('WT',20))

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

# ENSEMBL版本号ID处理
library(clusterProfiler)
library(org.Hs.eg.db)
ensemble_new <- gsub("\\..*", "", rownames(de_results))
gene_map <- bitr(ensemble_new, 
                 fromType = "ENSEMBL", 
                 toType = "SYMBOL", 
                 OrgDb = org.Hs.eg.db)
gene_map <- gene_map[!duplicated(gene_map$ENSEMBL), ]
idx <- match(ensemble_new, gene_map$ENSEMBL)
new_rownames <- gene_map$SYMBOL[idx]
new_rownames[is.na(new_rownames)] <- rownames(de_results)[is.na(new_rownames)]
new_rownames <- make.unique(new_rownames)
rownames(de_results) <- new_rownames

cpm_matrix <- cpm(dge)
log_cpm_matrix <- cpm(dge, log = TRUE, prior.count = 1)
ensemble_cpm <- gsub("\\..*", "", rownames(log_cpm_matrix))
idx_cpm <- match(ensemble_cpm, gene_map$ENSEMBL)
new_rownames_cpm <- gene_map$SYMBOL[idx_cpm]
new_rownames_cpm[is.na(new_rownames_cpm)] <- rownames(log_cpm_matrix)[is.na(new_rownames_cpm)]
new_rownames_cpm <- make.unique(new_rownames_cpm)
rownames(log_cpm_matrix) <- new_rownames_cpm

up_top <- de_results %>%
  filter(FDR < 0.05, logFC > 0) %>%
  arrange(desc(logFC)) 
new_table <- up_top[!grepl("^ENSG", rownames(up_top)), c("logFC", "PValue", "FDR")]
save(new_table, file = "HD_up_top.rda")
up_top1000 <- slice_head(new_table, n = 1000)
save(up_top1000, file = "HD_up_top1000.rda")

#not_converted <- sum(grepl("^ENSG", rownames(up_top)))
#converted <- nrow(up_top) - not_converted
#converted

trans_log_cpm_matrix <- t(log_cpm_matrix)
trans_log_cpm_matrix <- trans_log_cpm_matrix[,which(colnames(trans_log_cpm_matrix) %in% rownames(de_results))]
expr_matrix <- data.frame(Y=group, 
                          trans_log_cpm_matrix)

up_genes <- rownames(de_results[de_results$logFC > 0, ])
cols_to_keep <- c("Y", intersect(colnames(expr_matrix), up_genes))
log_cpm <- expr_matrix[, cols_to_keep]
save(log_cpm, file = "HD_log_cpm.rda")