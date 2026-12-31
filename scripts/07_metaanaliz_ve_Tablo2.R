# metafor: KNHA, Wald, nöronal düzeltmeli sabit etki; Tablo 2 ve Şekil 4
# Kaynak: RStudio komut geçmişi (satır 55-170). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

get_res <- function(x) {
if (inherits(x, "DESeqResults")) return(x)
if (is.list(x) && !is.null(x$ad_vs_pathaging)) return(x$ad_vs_pathaging)
stop("неизвестная структура: ", paste(names(x), collapse = ", "))
}
r1_ast <- get_res(readRDS(file.choose()))   # deseq_results_astro.rds
r1_oli <- get_res(readRDS(file.choose()))   # deseq_results_oligo_v2.rds
de2 <- readRDS("C:/Users/Home/Desktop/ad_project/GSE147528_SFG_DESeq2_Braak6_vs_Braak2.rds")
de3 <- readRDS("C:/Users/Home/Desktop/ad_project/GSE138852_DESeq2_AD_vs_ct.rds")
res_list <- list(
ast = list(ds1 = r1_ast, ds2 = de2$Ast$r1, ds3 = de3$Ast$r1),
oli = list(ds1 = r1_oli, ds2 = de2$Oli$r1, ds3 = de3$Oli$r1))
for (ct in names(res_list)) for (ds in names(res_list[[ct]])) {
r <- res_list[[ct]][[ds]]
cat(ct, ds, "| строк:", nrow(r), "| baseMean>=10:", sum(r$baseMean >= 10, na.rm = TRUE),
"| контраст:", mcols(r)$description[2], "\n")
}
if (!requireNamespace("metafor", quietly = TRUE)) install.packages("metafor")
library(metafor)
meta_ct <- function(rl) {
tabs <- lapply(rl, function(r) {
d <- as.data.frame(r); d$gene <- rownames(d)
d[!is.na(d$log2FoldChange) & !is.na(d$lfcSE) & d$baseMean >= 10, c("gene", "log2FoldChange", "lfcSE")]
})
genes <- Reduce(base::intersect, lapply(tabs, function(t) t$gene))
yi <- sapply(tabs, function(t) t$log2FoldChange[match(genes, t$gene)])
se <- sapply(tabs, function(t) t$lfcSE[match(genes, t$gene)])
rownames(yi) <- rownames(se) <- genes
res <- t(sapply(seq_along(genes), function(i) {
m <- tryCatch(suppressWarnings(rma(yi[i, ], sei = se[i, ], method = "REML", test = "knha")),
error = function(e) tryCatch(suppressWarnings(rma(yi[i, ], sei = se[i, ], method = "DL")),
error = function(e) NULL))
if (is.null(m)) return(c(est = NA, se = NA, p = NA, I2 = NA, tau2 = NA))
c(est = m$beta[1], se = m$se, p = m$pval, I2 = m$I2, tau2 = m$tau2)
}))
out <- data.frame(gene = genes, res, yi, row.names = NULL)
colnames(out)[(ncol(out) - 2):ncol(out)] <- c("lfc_ds1", "lfc_ds2", "lfc_ds3")
out$padj <- p.adjust(out$p, method = "BH")
out$same_sign <- apply(yi, 1, function(v) length(unique(sign(v))) == 1)
out[order(out$p), ]
}
meta_ast <- meta_ct(res_list$ast)
meta_oli <- meta_ct(res_list$oli)
for (nm in c("ast", "oli")) {
m <- get(paste0("meta_", nm))
cat("\n=====", nm, "=====\n")
cat("генов в метаанализе:", nrow(m), "\n")
cat("значимых (padj < 0.05):", sum(m$padj < 0.05, na.rm = TRUE), "\n")
cat("значимых и с одним знаком во всех трёх наборах:", sum(m$padj < 0.05 & m$same_sign, na.rm = TRUE), "\n")
cat("медиана I2 (%):", round(median(m$I2, na.rm = TRUE), 1), "\n")
print(head(m[, c("gene", "est", "p", "padj", "I2", "lfc_ds1", "lfc_ds2", "lfc_ds3")], 15), digits = 3, row.names = FALSE)
}
saveRDS(list(ast = meta_ast, oli = meta_oli), "C:/Users/Home/Desktop/ad_project/metafor_unadjusted_3datasets.rds")
meta_ct_z <- function(rl) {
tabs <- lapply(rl, function(r) {
d <- as.data.frame(r); d$gene <- rownames(d)
d[!is.na(d$log2FoldChange) & !is.na(d$lfcSE) & d$baseMean >= 10, c("gene", "log2FoldChange", "lfcSE")]
})
genes <- Reduce(base::intersect, lapply(tabs, function(t) t$gene))
yi <- sapply(tabs, function(t) t$log2FoldChange[match(genes, t$gene)])
se <- sapply(tabs, function(t) t$lfcSE[match(genes, t$gene)])
rownames(yi) <- rownames(se) <- genes
res <- t(sapply(seq_along(genes), function(i) {
m <- tryCatch(suppressWarnings(rma(yi[i, ], sei = se[i, ], method = "REML", test = "z")),
error = function(e) NULL)
if (is.null(m)) return(c(est = NA, se = NA, p = NA, I2 = NA))
c(est = m$beta[1], se = m$se, p = m$pval, I2 = m$I2)
}))
out <- data.frame(gene = genes, res, yi, row.names = NULL)
colnames(out)[(ncol(out) - 2):ncol(out)] <- c("lfc_ds1", "lfc_ds2", "lfc_ds3")
out$padj <- p.adjust(out$p, method = "BH")
out$same_sign <- apply(yi, 1, function(v) length(unique(sign(v))) == 1)
out[order(out$p), ]
}
mz_ast <- meta_ct_z(res_list$ast)
mz_oli <- meta_ct_z(res_list$oli)
for (nm in c("ast", "oli")) {
m <- get(paste0("mz_", nm))
cat("\n=====", nm, "(тест Вальда) =====\n")
cat("генов:", nrow(m), "| значимых (padj < 0.05):", sum(m$padj < 0.05, na.rm = TRUE),
"| из них с одним знаком во всех наборах:", sum(m$padj < 0.05 & m$same_sign, na.rm = TRUE), "\n")
print(head(m[, c("gene", "est", "p", "padj", "I2", "lfc_ds1", "lfc_ds2", "lfc_ds3")], 15), digits = 3, row.names = FALSE)
}
saveRDS(list(ast = mz_ast, oli = mz_oli), "C:/Users/Home/Desktop/ad_project/metafor_wald_3datasets.rds")
r1a_ast <- readRDS(file.choose())   # deseq_results_astro_neuroadj.rds
adj <- list(
ast = list(ds1 = r1a_ast,    ds2 = de2$Ast$r2),
oli = list(ds1 = r_ds1_oli,  ds2 = de2$Oli$r2))
meta_fe <- function(rl) {
tabs <- lapply(rl, function(r) {
d <- as.data.frame(r); d$gene <- rownames(d)
d[!is.na(d$log2FoldChange) & !is.na(d$lfcSE) & d$baseMean >= 10, c("gene", "log2FoldChange", "lfcSE")]
})
genes <- Reduce(base::intersect, lapply(tabs, function(t) t$gene))
yi <- sapply(tabs, function(t) t$log2FoldChange[match(genes, t$gene)])
se <- sapply(tabs, function(t) t$lfcSE[match(genes, t$gene)])
rownames(yi) <- rownames(se) <- genes
res <- t(sapply(seq_along(genes), function(i) {
m <- tryCatch(suppressWarnings(rma(yi[i, ], sei = se[i, ], method = "FE")), error = function(e) NULL)
if (is.null(m)) return(c(est = NA, p = NA))
c(est = m$beta[1], p = m$pval)
}))
out <- data.frame(gene = genes, res, yi, row.names = NULL)
out$padj <- p.adjust(out$p, method = "BH")
out[order(out$p), ]
}
ma_ast <- meta_fe(adj$ast); ma_oli <- meta_fe(adj$oli)
for (nm in c("ast", "oli")) {
m <- get(paste0("ma_", nm)); mz <- get(paste0("mz_", nm))
cat("\n=====", nm, ": с поправкой на нейрональный скор (наборы 1 и 2) =====\n")
cat("генов:", nrow(m), "| значимых (padj < 0.05):", sum(m$padj < 0.05, na.rm = TRUE), "\n")
sig_unadj <- mz$gene[mz$padj < 0.05]
cat("гены, значимые без поправки (3 набора), и что с ними после поправки:\n")
print(m[m$gene %in% sig_unadj, c("gene", "est", "p", "padj")], digits = 3, row.names = FALSE)
}
saveRDS(list(ast = ma_ast, oli = ma_oli), "C:/Users/Home/Desktop/ad_project/metafor_neuroadj_ds1ds2.rds")
for (f in c("metafor_wald_3datasets.rds", "metafor_neuroadj_ds1ds2.rds")) {
x <- readRDS(paste0(d2, f))
cat("\n====", f, "| класс:", class(x), "\n")
if (is.list(x) && !is.data.frame(x)) {
cat("элементы:", names(x), "\n")
y <- x[[1]]
} else y <- x
print(dim(y)); print(colnames(y)); print(head(y, 2))
}
w  <- readRDS(paste0(d2, "metafor_wald_3datasets.rds"))
na <- readRDS(paste0(d2, "metafor_neuroadj_ds1ds2.rds"))
cat("\n--- БЕЗ поправки, 3 набора (astro) ---\n")
print(w$ast[w$ast$gene %in% c("SLC1A2","GFAP","HSPB1"), ])
cat("\n--- БЕЗ поправки, 3 набора (oligo) ---\n")
print(w$oli[w$oli$gene %in% c("CEND1","SNAP25"), ])
cat("\n--- С поправкой на нейрон. сигнал, наборы 1+2 (astro) ---\n")
print(na$ast[na$ast$gene %in% c("SLC1A2","GFAP","HSPB1"), ])
cat("\n--- С поправкой, наборы 1+2 (oligo) ---\n")
print(na$oli[na$oli$gene %in% c("CEND1","SNAP25"), ])
cat("\nМесто SLC1A2 среди", nrow(w$ast), "генов по p (без поправки):",
which(w$ast$gene[order(w$ast$p)] == "SLC1A2"), "\n")
library(ggplot2)
sel <- list(ast = c("SLC1A2","GFAP","HSPB1"), oli = c("CEND1","SNAP25"))
tr  <- c(ast = "Astrosit", oli = "Oligodendrosit")
tab <- do.call(rbind, lapply(names(sel), function(k) {
a <- w[[k]]; a <- a[match(sel[[k]], a$gene), ]
b <- na[[k]][match(a$gene, na[[k]]$gene), ]
data.frame(Hucre = tr[k], Gen = a$gene,
Set1 = round(a$lfc_ds1, 2), Set2 = round(a$lfc_ds2, 2), Set3 = round(a$lfc_ds3, 2),
Birlesik = round(a$est, 2), padj = signif(a$padj, 2),
Birlesik_noron_duzeltmeli = round(b$est, 2), padj_noron_duzeltmeli = signif(b$padj, 2))
}))
print(tab)
write.csv(tab, paste0(d2, "Tablo2_gen_ozeti.csv"), row.names = FALSE)
long <- rbind(
data.frame(Hucre = tab$Hucre, Gen = tab$Gen, Kaynak = "Set 1", lfc = tab$Set1),
data.frame(Hucre = tab$Hucre, Gen = tab$Gen, Kaynak = "Set 2", lfc = tab$Set2),
data.frame(Hucre = tab$Hucre, Gen = tab$Gen, Kaynak = "Set 3", lfc = tab$Set3),
data.frame(Hucre = tab$Hucre, Gen = tab$Gen, Kaynak = "Birleşik", lfc = tab$Birlesik))
long$Gen <- factor(long$Gen, levels = rev(c("SLC1A2","GFAP","HSPB1","CEND1","SNAP25")))
p4 <- ggplot(long, aes(lfc, Gen, shape = Kaynak == "Birleşik", colour = Kaynak)) +
geom_vline(xintercept = 0, linetype = 2) +
geom_point(size = 3, position = position_dodge(width = 0.5)) +
scale_shape_manual(values = c(16, 18), guide = "none") +
facet_grid(Hucre ~ ., scales = "free_y", space = "free_y") +
labs(x = "log2 kat değişimi (geç evre / erken evre)", y = NULL, colour = NULL) +
theme_bw()
print(p4)
ggsave(paste0(d2, "Fig_uc_set_ozet.png"), p4, width = 7, height = 5, dpi = 300)
