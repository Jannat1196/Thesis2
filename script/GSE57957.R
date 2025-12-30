if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
rm(list = ls())
BiocManager::install("org.Hs.eg.db")

library(GEOquery)
library(limma)
library(edgeR)
library(org.Hs.eg.db)
library(AnnotationDbi)
gset <- getGEO("GSE57957", GSEMatrix = TRUE, AnnotGPL = TRUE)
gset <- gset[[1]]
expr <- exprs(gset)        # expression matrix
pdata <- pData(gset)       # sample metadata
head(expr)
dim(expr)
head(pdata)
colnames(pdata)

group <- factor(ifelse(
  grepl("hepatocellular carcinoma tumor", pdata$characteristics_ch1.1, ignore.case = TRUE),
  "hepatocellular carcinoma tumor", "adjacent non-tumorous"
))

group <- factor(group,
                levels = c("adjacent non-tumorous", "hepatocellular carcinoma tumor"),
                labels = c("normal", "tumor"))

table(group)

design <- model.matrix(~ group)
colnames(design)

fit <- lmFit(expr, design)
fit <- eBayes(fit)
deg <- topTable(
  fit,
  coef = "grouptumor",
  number = Inf,
  adjust.method = "BH"
)

head(deg)
deg$logFC_tumor_vs_Normal <- -deg$logFC

deg_sig <- subset(
  deg,
  adj.P.Val < 0.05 & abs(logFC_tumor_vs_Normal) > 1
)

upregulated <- subset(deg_sig, logFC_tumor_vs_Normal > 1)
downregulated <- subset(deg_sig,logFC_tumor_vs_Normal < -1)

cat("Total DEGs:", nrow(deg_sig), "\n")
cat("Upregulated in cancer:", nrow(upregulated), "\n")
cat("Downregulated in cancer:", nrow(downregulated), "\n")

annotation(gset)
BiocManager::install("illuminaHumanv4.db")
library(illuminaHumanv4.db)

head(rownames(deg_sig))

deg_sig$GeneSymbol <- mapIds(
  illuminaHumanv4.db,
  keys = rownames(deg_sig),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)
deg_sig$GeneName <- mapIds(
  illuminaHumanv4.db,
  keys = rownames(deg_sig),
  column = "GENENAME",
  keytype = "PROBEID",
  multiVals = "first"
)

deg_sig$ENTREZID <- mapIds(
  illuminaHumanv4.db,
  keys = rownames(deg_sig),
  column = "ENTREZID",
  keytype = "PROBEID",
  multiVals = "first"
)
colnames(deg_sig)

# Keep only the desired columns
deg_final <- deg_sig[, c("GeneSymbol","logFC", "AveExpr"  ,"t","P.Value", "adj.P.Val","logFC_tumor_vs_Normal",  "B" , "GeneName")]
sum(is.na(deg_final$GeneSymbol))
deg_final11 <- deg_final[!is.na(deg_final$GeneSymbol), ]
sum(is.na(deg_final11$GeneSymbol))

upregulated <- subset(deg_final11, logFC_tumor_vs_Normal > 1)
downregulated <- subset(deg_final11, logFC_tumor_vs_Normal < -1)

nrow(deg_final11)
nrow(upregulated)
nrow(downregulated)

# Check
head(deg_final11)

# Export to CSV
write.csv(
  deg_final11,
  file = "F:/DATA_RNASeq/Thesis2/Thesis2/Data/GSE57957/DEG_Cancer_vs_Normal_57.csv",
  row.names = TRUE
)
write.csv(
  upregulated, 
  file = "F:/DATA_RNASeq/Thesis2/Thesis2/Data/GSE57957/Up_DEG_Cancer_vs_Normal_57.csv", 
  row.names = TRUE
)
write.csv(
  downregulated, 
  file= "F:/DATA_RNASeq/Thesis2/Thesis2/Data/GSE57957/Down_DEG_Cancer_vs_Normal_57.csv", 
  row.names = TRUE
)

top100_deg <- deg_final11[order(deg_final11$adj.P.Val), ][1:100, ]

top100_up <- deg_final11[
  deg_final11$logFC > 1,
][order(deg_final11$adj.P.Val[deg_final11$logFC > 1]), ][1:100, ]

write.csv(top100_deg,  "F:/DATA_RNASeq/Thesis2/Thesis2/Data/GSE57957/Top100_DEGs_57.csv")
write.csv(top100_up,   "F:/DATA_RNASeq/Thesis2/Thesis2/Data/GSE57957/Top100_Upregulated_57.csv")


#file.info("script/GSE54129.R")$size

