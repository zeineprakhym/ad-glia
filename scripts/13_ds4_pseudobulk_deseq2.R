# 13_ds4_pseudobulk_deseq2.R
# GSE157827: donor duzeyinde pseudobulk + DESeq2, onceden belirlenen uc gen icin sinama.
# Plan: Analiz_Plani_Dorduncu_Veri_Seti.md (31.10.2026). Plan degistirilmeden uygulanir.

suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(DESeq2) })

pp  <- "C:/Users/Home/Desktop/ad_project/GSE157827"
out <- file.path(pp, "processed")
neuro_genes <- c("SNAP25", "RBFOX3", "SYT1", "NEFL", "MAP2", "SNCB", "VSNL1", "GNG3")
min_nuc <- 30                                        # donor basina en az cekirdek

# plan: aday gen, hucre tipi, beklenen yon (AD / kontrol)
cand <- data.frame(gene = c("SLC1A2", "HSPB1", "CEND1"),
                   ct   = c("astro", "astro", "oligo"),
                   expected = c("down", "up", "down"))
alpha_cand <- 0.05 / 3

fl <- list.files(out, pattern = "_glia_counts\\.rds$", full.names = TRUE)
L  <- lapply(fl, readRDS)

run_celltype <- function(ct) {
  message("\n##### ", ct, " #####")
  mats <- lapply(L, function(x) x[[ct]])
  names(mats) <- sub("^GSM[0-9]+_", "", sapply(L, function(x) x$sample))   # AD1, NC3 ...
  n_nuc <- sapply(mats, ncol)
  keep  <- n_nuc >= min_nuc
  cat("Donor basina cekirdek:\n"); print(n_nuc)
  cat("Analize giren donor:", sum(keep), " (AD:", sum(grepl("^AD", names(mats)[keep])),
      ", NC:", sum(grepl("^NC", names(mats)[keep])), ")\n")
  mats <- mats[keep]

  # orneklerin gen listeleri farkli (script 12'de min.cells=3 ornek basina uygulandi) -> ortak gen listesine hizala
  genes_all <- Reduce(union, lapply(mats, rownames))
  align <- function(m) {
    s <- summary(m)
    sparseMatrix(i = match(rownames(m), genes_all)[s$i], j = s$j, x = s$x,
                 dims = c(length(genes_all), ncol(m)),
                 dimnames = list(genes_all, colnames(m)))
  }
  mats <- lapply(mats, align); gc()

  # tum cekirdekleri birlestir -> nöronal skor
  cnt <- do.call(cbind, mats)
  donor_of <- rep(names(mats), sapply(mats, ncol))
  obj <- CreateSeuratObject(cnt, min.cells = 3)
  obj <- NormalizeData(obj, verbose = FALSE)
  ng  <- intersect(neuro_genes, rownames(obj))
  cat("Noronal skor genleri:", paste(ng, collapse = ", "), "\n")
  obj <- AddModuleScore(obj, features = list(ng), name = "neuro", seed = 1)
  neuro_don <- tapply(obj$neuro1, donor_of, mean)
  rm(obj); gc()

  # pseudobulk (donor basina toplam sayim)
  pb <- sapply(names(mats), function(d) Matrix::rowSums(mats[[d]]))
  rm(mats, cnt); gc()
  pb <- pb[rowSums(pb) > 0, , drop = FALSE]

  cd <- data.frame(donor = colnames(pb),
                   dx = factor(ifelse(grepl("^AD", colnames(pb)), "AD", "NC"), levels = c("NC", "AD")),
                   neuro = as.numeric(scale(neuro_don[colnames(pb)])))
  rownames(cd) <- cd$donor

  fit <- function(design) {
    dds <- DESeqDataSetFromMatrix(round(pb), cd, design = design)
    dds <- DESeq(dds, quiet = TRUE)
    r <- as.data.frame(results(dds, contrast = c("dx", "AD", "NC")))
    r$gene <- rownames(r)
    r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]
    r$padj <- p.adjust(r$pvalue, "BH")
    r
  }
  list(unadj = fit(~ dx), adj = fit(~ neuro + dx), coldata = cd, pb = pb)
}

res <- list(astro = run_celltype("astro"), oligo = run_celltype("oligo"))
saveRDS(res, file.path(out, "ds4_DESeq2_sonuclar.rds"))

# --- rapor ---
cat("\n\n================ GENOM OLCEGI ================\n")
for (ct in names(res)) {
  cat(ct, ": anlamli gen (padj<0.05)  duzeltmesiz =", sum(res[[ct]]$unadj$padj < 0.05, na.rm = TRUE),
      " | noronal duzeltmeli =", sum(res[[ct]]$adj$padj < 0.05, na.rm = TRUE), "\n")
}

cat("\n================ ONCEDEN BELIRLENEN GENLER ================\n")
tab <- do.call(rbind, lapply(seq_len(nrow(cand)), function(i) {
  g <- cand$gene[i]; ct <- cand$ct[i]
  do.call(rbind, lapply(c("unadj", "adj"), function(m) {
    r <- res[[ct]][[m]]; x <- r[r$gene == g, ]
    if (nrow(x) == 0) return(data.frame(gen = g, hucre = ct, model = m, log2FC = NA, lfcSE = NA,
                                         p = NA, yon = NA, karar = "gen testte yok (dusuk ifade)"))
    yon <- ifelse(x$log2FoldChange < 0, "down", "up")
    karar <- ifelse(yon != cand$expected[i], "dogrulanmadi (ters yon)",
              ifelse(x$pvalue < alpha_cand, "dogrulandi", "yon tutarli, anlamli degil"))
    data.frame(gen = g, hucre = ct, model = m, log2FC = round(x$log2FoldChange, 2),
               lfcSE = round(x$lfcSE, 2), p = signif(x$pvalue, 3), yon = yon, karar = karar)
  }))
}))
print(tab, row.names = FALSE)
write.csv(tab, file.path(out, "ds4_aday_gen_sonuclari.csv"), row.names = FALSE)
cat("\nEsik (Bonferroni, 3 gen):", round(alpha_cand, 4), "\n")
