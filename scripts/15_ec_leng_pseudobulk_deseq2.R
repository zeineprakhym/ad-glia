# 15_ec_leng_pseudobulk_deseq2.R
# EC1-EC10: Braak 6 ile Braak 2, donor duzeyi DESeq2, onceden belirlenen uc gen.
# Plan: Analiz_Plani_EC_Leng.md (31.10.2026). Plan degistirilmeden uygulanir.
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(DESeq2) })

dest <- "C:/Users/Home/Desktop/ad_project/GSE147528_EC"
out  <- file.path(dest, "processed")
tab  <- readRDS(file.path(dest, "EC_sample_table.rds"))
neuro_genes <- c("SNAP25", "RBFOX3", "SYT1", "NEFL", "MAP2", "SNCB", "VSNL1", "GNG3")
min_nuc <- 30
cand <- data.frame(gene = c("SLC1A2", "HSPB1", "CEND1"), ct = c("astro", "astro", "oligo"),
                   expected = c("down", "up", "down"))
alpha_cand <- 0.05 / 3

fl <- list.files(out, pattern = "_glia_counts\\.rds$", full.names = TRUE)
L <- lapply(fl, readRDS); names(L) <- sapply(L, function(x) x$sample)
keep_s <- tab$sample[tab$braak %in% c(2, 6)]
L <- L[intersect(names(L), keep_s)]
stage_of <- setNames(ifelse(tab$braak == 6, "Braak6", "Braak2"), tab$sample)

run_celltype <- function(ct) {
  message("\n##### ", ct, " #####")
  mats <- lapply(L, function(x) x[[ct]]); n_nuc <- sapply(mats, ncol)
  cat("Donor basina cekirdek:\n"); print(n_nuc)
  mats <- mats[n_nuc >= min_nuc]
  cat("Analize giren donor:", length(mats), " (Braak6:", sum(stage_of[names(mats)] == "Braak6"),
      ", Braak2:", sum(stage_of[names(mats)] == "Braak2"), ")\n")
  mats <- Map(function(m, nm) { colnames(m) <- paste0(nm, "_", colnames(m)); m }, mats, names(mats))   # barkodlar orneklerde tekrar eder
  genes_all <- Reduce(union, lapply(mats, rownames))
  align <- function(m) { s <- summary(m)
    sparseMatrix(i = match(rownames(m), genes_all)[s$i], j = s$j, x = s$x,
                 dims = c(length(genes_all), ncol(m)), dimnames = list(genes_all, colnames(m))) }
  mats <- lapply(mats, align); gc()
  cnt <- do.call(cbind, mats); donor_of <- rep(names(mats), sapply(mats, ncol))
  obj <- NormalizeData(CreateSeuratObject(cnt, min.cells = 3), verbose = FALSE)
  ng <- intersect(neuro_genes, rownames(obj)); cat("Noronal skor genleri:", paste(ng, collapse = ", "), "\n")
  obj <- AddModuleScore(obj, features = list(ng), name = "neuro", seed = 1)
  neuro_don <- tapply(obj$neuro1, donor_of, mean); rm(obj); gc()
  pb <- sapply(names(mats), function(d) Matrix::rowSums(mats[[d]])); rm(mats, cnt); gc()
  pb <- pb[rowSums(pb) > 0, , drop = FALSE]
  cd <- data.frame(donor = colnames(pb), stage = factor(stage_of[colnames(pb)], levels = c("Braak2", "Braak6")),
                   neuro = as.numeric(scale(neuro_don[colnames(pb)])), row.names = colnames(pb))
  fit <- function(design) {
    dds <- DESeq(DESeqDataSetFromMatrix(round(pb), cd, design = design), quiet = TRUE)
    r <- as.data.frame(results(dds, contrast = c("stage", "Braak6", "Braak2"))); r$gene <- rownames(r)
    r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]; r$padj <- p.adjust(r$pvalue, "BH"); r }
  list(unadj = fit(~ stage), adj = fit(~ neuro + stage), coldata = cd, pb = pb)
}
res <- list(astro = run_celltype("astro"), oligo = run_celltype("oligo"))
saveRDS(res, file.path(out, "ec_DESeq2_sonuclar.rds"))

cat("\n\n================ GENOM OLCEGI ================\n")
for (ct in names(res)) cat(ct, ": padj<0.05  duzeltmesiz =", sum(res[[ct]]$unadj$padj < 0.05, na.rm = TRUE),
                           " | noronal duzeltmeli =", sum(res[[ct]]$adj$padj < 0.05, na.rm = TRUE), "\n")
cat("\n================ ONCEDEN BELIRLENEN GENLER ================\n")
tb <- do.call(rbind, lapply(seq_len(nrow(cand)), function(i) do.call(rbind, lapply(c("unadj", "adj"), function(m) {
  r <- res[[cand$ct[i]]][[m]]; x <- r[r$gene == cand$gene[i], ]
  if (nrow(x) == 0) return(data.frame(gen = cand$gene[i], hucre = cand$ct[i], model = m, log2FC = NA, lfcSE = NA, p = NA, yon = NA, karar = "testte yok"))
  yon <- ifelse(x$log2FoldChange < 0, "down", "up")
  karar <- ifelse(yon != cand$expected[i], "ters yon / beklenen yonde degil",
           ifelse(x$pvalue < alpha_cand, "dogrulandi", "yon tutarli, anlamli degil"))
  data.frame(gen = cand$gene[i], hucre = cand$ct[i], model = m, log2FC = round(x$log2FoldChange, 2),
             lfcSE = round(x$lfcSE, 2), p = signif(x$pvalue, 3), yon = yon, karar = karar) }))))
print(tb, row.names = FALSE); write.csv(tb, file.path(out, "ec_aday_gen_sonuclari.csv"), row.names = FALSE)
cat("\nEsik:", round(alpha_cand, 4), "\n")
