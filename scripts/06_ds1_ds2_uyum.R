# Set 1 - Set 2 oligodendrosit uyum analizi (Spearman, işaret uyumu)
# Kaynak: RStudio komut geçmişi (satır 17-54). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

r_ds1_oli <- readRDS(file.choose())    # deseq_results_oligo_v3_neuroadj.rds
stopifnot(inherits(r_ds1_oli, "DESeqResults"))
de2 <- readRDS(file.choose())          # GSE147528_SFG_DESeq2_Braak6_vs_Braak2.rds
r2o <- de2$Oli$r2
common <- intersect(rownames(r_ds1_oli), rownames(r2o))
a <- as.data.frame(r_ds1_oli[common, ]); b <- as.data.frame(r2o[common, ])
ok <- !is.na(a$stat) & !is.na(b$stat) & a$baseMean >= 10 & b$baseMean >= 10
cat("общих генов:", sum(ok), "\n")
cat("Spearman по Wald-статистике:", round(cor(a$stat[ok], b$stat[ok], method = "spearman"), 3), "\n")
cat("общих названий генов:", length(common), "\n")
print(head(rownames(r_ds1_oli), 5)); print(head(rownames(r2o), 5))
cat("ds1: строк", nrow(r_ds1_oli), "| NA в stat:", sum(is.na(r_ds1_oli$stat)), "| baseMean>=10:", sum(r_ds1_oli$baseMean >= 10, na.rm = TRUE), "\n")
cat("ds2: строк", nrow(r2o), "| NA в stat:", sum(is.na(r2o$stat)), "| baseMean>=10:", sum(r2o$baseMean >= 10, na.rm = TRUE), "\n")
print(head(as.data.frame(r_ds1_oli), 3))
print(mcols(r_ds1_oli)$description[2])
print(names(de2))
print(names(de2[[1]]))
f2 <- "C:/Users/Home/Desktop/ad_project/GSE147528_SFG_DESeq2_Braak6_vs_Braak2.rds"
cat("файл существует:", file.exists(f2), "\n")
de2 <- readRDS(f2)
print(names(de2))               # должно быть: "Ast" "Oli"
r2o <- de2$Oli$r2
common <- intersect(rownames(r_ds1_oli), rownames(r2o))
a <- as.data.frame(r_ds1_oli[common, ]); b <- as.data.frame(r2o[common, ])
ok <- !is.na(a$stat) & !is.na(b$stat) & a$baseMean >= 10 & b$baseMean >= 10
cat("общих генов:", sum(ok), "\n")
cat("Spearman по Wald-статистике:", round(cor(a$stat[ok], b$stat[ok], method = "spearman"), 3), "\n")
sig2 <- ok & !is.na(b$padj) & b$padj < 0.05
cat("значимых во втором наборе:", sum(sig2), "\n")
cat("из них с тем же знаком в первом:", sum(sign(a$log2FoldChange[sig2]) == sign(b$log2FoldChange[sig2])), "\n")
cat("из них с p < 0.05 в первом:", sum(a$pvalue[sig2] < 0.05, na.rm = TRUE), "\n")
df <- data.frame(gene = common[sig2], lfc1 = round(a$log2FoldChange[sig2], 2),
p1 = signif(a$pvalue[sig2], 2), lfc2 = round(b$log2FoldChange[sig2], 2))
print(head(df[order(df$p1), ], 15), row.names = FALSE)
conc_oli <- data.frame(gene = common[ok], stat1 = a$stat[ok], stat2 = b$stat[ok],
lfc1 = a$log2FoldChange[ok], lfc2 = b$log2FoldChange[ok],
p1 = a$pvalue[ok], padj2 = b$padj[ok])
saveRDS(conc_oli, "C:/Users/Home/Desktop/ad_project/concordance_ds1_ds2_oligo.rds")
