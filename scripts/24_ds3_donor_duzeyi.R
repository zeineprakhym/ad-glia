# 24_ds3_donor_duzeyi.R
# Ucuncu veri seti (GSE138852) icin DONOR duzeyi pseudobulk + DESeq2 + metaanaliz.
# Neden: yazarlarin metadata dosyasinda (Zenodo 17302976, adsn_metadata.txt) her cekirdek icin
# 'patient' (AD1-AD6, Ct1-Ct6) var; GEO matrisinde yok. Boylece birim kutuphane degil donor olur (6 AD, 6 kontrol).
# Gerekenler: GSE138852_covariates_clean.rds, GSE138852_counts_sparse.rds, adsn_metadata.txt,
#             results_ds123/deseq_tum_sonuclar.rds (script 20 uretir: ds1 ve ds2 sonuclari)
# Cikti: ad_project/results_ds123/ds3_donor/*.csv ve OZET_ds3_donor.txt
suppressPackageStartupMessages({ library(Matrix); library(DESeq2); library(metafor) })
d2   <- "C:/Users/Home/Desktop/ad_project/"
meta_file <- "C:/Users/Home/Downloads/adsn_metadata.txt"      # <- gerekirse degistir
outd <- file.path(d2, "results_ds123", "ds3_donor"); dir.create(outd, recursive = TRUE, showWarnings = FALSE)
min_nuc <- 30
sink(file.path(outd, "OZET_ds3_donor.txt"), split = TRUE)

# ---- 1) veriler ve barkod eslestirme ----
cov3 <- readRDS(paste0(d2, "GSE138852_covariates_clean.rds"))
mat3 <- readRDS(paste0(d2, "GSE138852_counts_sparse.rds"))
colnames(mat3) <- gsub('"', '', colnames(mat3))
cov3 <- cov3[match(colnames(mat3), cov3$barcode), ]
au <- read.delim(meta_file, stringsAsFactors = FALSE)
cov3$key <- paste(substr(cov3$barcode, 1, 16), cov3$library, sep = "_")
au$key   <- paste(substr(au$cell, 1, 16), au$batch, sep = "_")
cat("anahtar benzersiz mi: cov3", !anyDuplicated(cov3$key), "| yazar", !anyDuplicated(au$key), "\n")
cov3$patient  <- au$patient[match(cov3$key, au$key)]
cov3$celltype_au <- au$cellType[match(cov3$key, au$key)]
cat("eslesen cekirdek:", sum(!is.na(cov3$patient)), "/", nrow(cov3), "\n")
cat("hucre tipi uyumu (cov3 vs yazar metadata):", mean(cov3$celltype == cov3$celltype_au, na.rm = TRUE), "\n")
cat("\ndonor x tani:\n"); print(table(cov3$patient, cov3$diagnosis))
stopifnot(sum(!is.na(cov3$patient)) == nrow(cov3))

# ---- 2) donor duzeyi pseudobulk ----
ok <- !grepl("-un$", cov3$patient)
cat("\ndonoru belirsiz (-un) cekirdek:", sum(!ok), "(", round(100 * mean(!ok), 1), "% )\n")
pb3d <- function(pattern) {
  idx <- which(ok & grepl(pattern, cov3$celltype, ignore.case = TRUE))
  don <- cov3$patient[idx]; m <- mat3[, idx]
  cn <- sapply(split(seq_along(don), don), function(i) Matrix::rowSums(m[, i, drop = FALSE]))
  mm <- data.frame(donor = colnames(cn), diagnosis = cov3$diagnosis[match(colnames(cn), cov3$patient)],
                   n_nuclei = as.integer(table(don)[colnames(cn)]), row.names = colnames(cn))
  list(counts = cn, meta = mm)
}
PB <- list(Ast = pb3d("^astro"), Oli = pb3d("^oligo"), Mic = pb3d("^mg|micro"))
saveRDS(PB, paste0(d2, "pseudobulk_ds3_donor.rds"))
for (ct in names(PB)) { cat("\n", ct, ": cekirdek / donor\n"); print(PB[[ct]]$meta) }

# ---- 3) DESeq2 (donor duzeyi, ~ tani) ----
fit <- function(cn, cd) {
  dds <- DESeq(DESeqDataSetFromMatrix(round(cn), cd, design = ~ grp), quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c("grp", "AD", "ct"))); r$gene <- rownames(r)
  r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]; r$padj <- p.adjust(r$pvalue, "BH"); r
}
RD <- list()
for (ct in names(PB)) {
  m <- PB[[ct]]$meta; keep <- m$n_nuclei >= min_nuc
  cd <- data.frame(row.names = rownames(m)[keep], grp = factor(m$diagnosis[keep], levels = c("ct", "AD")), n = m$n_nuclei[keep])
  cat(sprintf("\n%s: analize giren donor %d (AD %d, kontrol %d; en az %d cekirdek)\n", ct, nrow(cd), sum(cd$grp == "AD"), sum(cd$grp == "ct"), min_nuc))
  if (min(table(cd$grp)) < 3) { cat("  her grupta en az 3 donor yok: atlandi\n"); next }
  r <- fit(PB[[ct]]$counts[, rownames(cd)], cd); RD[[ct]] <- r
  cat(sprintf("  test edilen gen %d | padj<0.05: %d\n", nrow(r), sum(r$padj < 0.05)))
  write.csv(r, file.path(outd, paste0("deseq_ds3_donor_", ct, ".csv")), row.names = FALSE)
}

# ---- 4) kutuphane duzeyi ile karsilastirma ----
R <- readRDS(file.path(d2, "results_ds123", "deseq_tum_sonuclar.rds"))
cat("\n===== KUTUPHANE DUZEYI (eski) ve DONOR DUZEYI (yeni) =====\n")
for (ct in names(RD)) { o <- R[[paste0("ds3_", ct)]]$unadj; n <- RD[[ct]]; k <- intersect(o$gene, n$gene)
  cat(sprintf("%s: padj<0.05 kutuphane %d -> donor %d | ortak gen %d | cor(log2FC) = %.2f\n", ct,
      sum(o$padj < 0.05), sum(n$padj < 0.05), length(k), cor(o$log2FoldChange[match(k, o$gene)], n$log2FoldChange[match(k, n$gene)]))) }
for (g in c("SLC1A2", "HSPB1", "CEND1")) for (ct in c("Ast", "Oli")) if (!is.null(RD[[ct]]) && g %in% RD[[ct]]$gene) {
  x <- RD[[ct]][RD[[ct]]$gene == g, ]; y <- R[[paste0("ds3_", ct)]]$unadj; y <- y[y$gene == g, ]
  cat(sprintf("%s (%s): donor log2FC %.2f p %.4f | kutuphane log2FC %.2f p %.4f\n", g, ct, x$log2FoldChange, x$pvalue,
      if (nrow(y)) y$log2FoldChange else NA, if (nrow(y)) y$pvalue else NA)) }

# ---- 5) metaanaliz: ds1 + ds2 + ds3 (donor duzeyi) ----
meta <- function(L) {
  g <- Reduce(intersect, lapply(L, function(x) x$gene))
  M <- do.call(rbind, lapply(g, function(gn) {
    y <- sapply(L, function(x) x$log2FoldChange[match(gn, x$gene)]); s <- sapply(L, function(x) x$lfcSE[match(gn, x$gene)])
    f <- tryCatch(rma(y, sei = s, method = "REML", test = "z"), error = function(e) NULL); if (is.null(f)) return(NULL)
    kh <- tryCatch(rma(y, sei = s, method = "REML", test = "knha"), error = function(e) NULL)
    data.frame(gene = gn, est = as.numeric(f$beta), se = f$se, p = f$pval, I2 = f$I2, p_knha = if (is.null(kh)) NA else kh$pval,
               t(setNames(y, paste0("lfc_", names(L)))))
  }))
  M$padj <- p.adjust(M$p, "BH"); M$padj_knha <- p.adjust(M$p_knha, "BH"); M
}
cat("\n===== METAANALIZ (ds1 + ds2 + ds3 DONOR duzeyi) =====\n")
for (ct in c("Ast", "Oli")) if (!is.null(RD[[ct]])) {
  L <- list(ds1 = R[[paste0("ds1_", ct)]]$unadj, ds2 = R[[paste0("ds2_", ct)]]$unadj, ds3 = RD[[ct]])
  M <- meta(L); write.csv(M, file.path(outd, paste0("meta_", ct, "_3set_ds3donor.csv")), row.names = FALSE)
  cat(sprintf("%s: ortak gen %d | padj<0.05 (Wald) %d | Knapp-Hartung padj<0.05 %d\n", ct, nrow(M), sum(M$padj < 0.05), sum(M$padj_knha < 0.05, na.rm = TRUE)))
  if (ct == "Ast") { x <- M[M$gene == "SLC1A2", ]
    cat(sprintf("SLC1A2: birlesik log2FC %.2f, padj %.3f, Knapp-Hartung padj %.3f (siralama %d/%d) | ds1 %.2f ds2 %.2f ds3 %.2f | I2 %.0f%%\n",
        x$est, x$padj, x$padj_knha, rank(M$p)[M$gene == "SLC1A2"], nrow(M), x$lfc_ds1, x$lfc_ds2, x$lfc_ds3, x$I2)) }
}
cat("\n===== EN KUCUK SAPTANABILIR DEGISIM, ds3 donor duzeyi =====\n")
for (ct in c("Ast", "Oli")) if (!is.null(RD[[ct]])) { s <- median(RD[[ct]]$lfcSE)
  cat(sprintf("%s: medyan SE %.2f | p<0.05: %.1f kat | genom olcegi: %.1f kat\n", ct, s, 2^(2.80 * s), 2^(4.73 * s))) }
sink()
cat("\nBitti. Sonuclar:", outd, "\n")
