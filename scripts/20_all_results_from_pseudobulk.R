# 20_all_results_from_pseudobulk.R
# pseudobulk_ds1/2/3.rds dosyalarindan tum donor duzeyi sonuclari TEK yerden uretir:
#  A) donor duzeyi DESeq2 (ds1, ds2, ds3; Ast/Oli/Mic; noronal duzeltmesiz ve duzeltmeli)
#  B) metaanaliz (3 set; REML Wald ve Knapp-Hartung) ve noronal duzeltmeli (ds1+ds2, sabit etki)
#  C) aday gen tablosu (SLC1A2, HSPB1, CEND1) + eski metafor dosyasi ile karsilastirma
#  D) SLC1A2 icin bir donor cikarma (ds1, ds2)
#  E) guc (medyan SE'den en kucuk saptanabilir degisim)
# Cikti: ad_project/results_ds123/*.csv ve OZET.txt
suppressPackageStartupMessages({ library(DESeq2); library(metafor) })
base <- "C:/Users/Home/Desktop/ad_project"
outd <- file.path(base, "results_ds123"); dir.create(outd, showWarnings = FALSE)
P <- list(ds1 = readRDS(file.path(base, "pseudobulk_ds1.rds")),
          ds2 = readRDS(file.path(base, "pseudobulk_ds2.rds")),
          ds3 = readRDS(file.path(base, "pseudobulk_ds3.rds")))
amb <- readRDS(file.path(base, "ambient_vs_glia_neuro_score_GSE147528.rds"))   # ds2 noronal skor
min_nuc <- 30
sink(file.path(outd, "OZET.txt"), split = TRUE)

# ---------- hazirlik: her set/hucre tipi icin sayim + coldata ----------
prep <- function(ds, ct) {
  cn <- P[[ds]][[ct]]$counts; m <- P[[ds]][[ct]]$meta
  if (ds == "ds1") {
    m <- m[match(colnames(cn), m$col_name), ]
    cd <- data.frame(row.names = m$col_name, apoe = factor(m$apoe),
                     grp = factor(m$atscore, levels = c("PathAging", setdiff(unique(m$atscore), "PathAging"))),
                     neuro_raw = if ("neuro_score" %in% names(m)) m$neuro_score else NA, n = m$n_cells)
    contrast <- c("grp", "AD", "PathAging"); des0 <- ~ apoe + grp
  } else if (ds == "ds2") {
    rownames(m) <- m$sample; m <- m[colnames(cn), ]
    keep <- m$stage %in% c("Braak2", "Braak6") & m$n_nuclei >= min_nuc
    a <- amb[amb$celltype == ct, ]; nr <- a$score[match(rownames(m), a$sample)]
    cd <- data.frame(row.names = rownames(m), grp = factor(m$stage, levels = c("Braak2", "Braak6")),
                     neuro_raw = nr, n = m$n_nuclei)[keep, ]
    cn <- cn[, rownames(cd), drop = FALSE]
    contrast <- c("grp", "Braak6", "Braak2"); des0 <- ~ grp
  } else {
    rownames(m) <- m$library; m <- m[colnames(cn), ]
    cd <- data.frame(row.names = rownames(m), grp = factor(m$diagnosis, levels = c("ct", "AD")), neuro_raw = NA, n = m$n_nuclei)
    contrast <- c("grp", "AD", "ct"); des0 <- ~ grp
  }
  list(cn = cn, cd = cd, contrast = contrast, des0 = des0)
}
fit <- function(cn, cd, des, contrast) {
  dds <- DESeq(DESeqDataSetFromMatrix(round(cn), cd, design = des), quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = contrast)); r$gene <- rownames(r)
  r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]; r$padj <- p.adjust(r$pvalue, "BH"); r
}

R <- list()
for (ds in names(P)) for (ct in c("Ast", "Oli", "Mic")) {
  z <- prep(ds, ct); cd <- z$cd
  r0 <- fit(z$cn, cd, z$des0, z$contrast)
  has_neuro <- ds != "ds3" && !all(is.na(cd$neuro_raw))
  r1 <- NULL
  if (has_neuro) { cd$neuro <- as.numeric(scale(cd$neuro_raw))
    des1 <- if (ds == "ds1") ~ apoe + neuro + grp else ~ neuro + grp
    r1 <- fit(z$cn, cd, des1, z$contrast) }
  R[[paste(ds, ct, sep = "_")]] <- list(unadj = r0, adj = r1, cd = cd)
  cat(sprintf("%s %s | donor %d | test edilen gen %d | padj<0.05: duzeltmesiz %d | noronal duzeltmeli %s\n",
              ds, ct, nrow(cd), nrow(r0), sum(r0$padj < 0.05), if (is.null(r1)) "-" else sum(r1$padj < 0.05)))
  write.csv(r0, file.path(outd, paste0("deseq_", ds, "_", ct, "_unadj.csv")), row.names = FALSE)
  if (!is.null(r1)) write.csv(r1, file.path(outd, paste0("deseq_", ds, "_", ct, "_adj.csv")), row.names = FALSE)
}
saveRDS(R, file.path(outd, "deseq_tum_sonuclar.rds"))

# ---------- B) metaanaliz ----------
meta <- function(L, fixed = FALSE) {
  g <- Reduce(intersect, lapply(L, function(x) x$gene))
  M <- do.call(rbind, lapply(g, function(gn) {
    y <- sapply(L, function(x) x$log2FoldChange[match(gn, x$gene)]); s <- sapply(L, function(x) x$lfcSE[match(gn, x$gene)])
    f <- tryCatch(rma(y, sei = s, method = if (fixed) "FE" else "REML", test = "z"), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    kh <- if (!fixed) tryCatch(rma(y, sei = s, method = "REML", test = "knha"), error = function(e) NULL) else NULL
    data.frame(gene = gn, est = as.numeric(f$beta), se = f$se, p = f$pval, I2 = if (fixed) NA else f$I2,
               p_knha = if (is.null(kh)) NA else kh$pval, t(setNames(y, paste0("lfc_", names(L)))))
  }))
  M$padj <- p.adjust(M$p, "BH"); M$padj_knha <- p.adjust(M$p_knha, "BH"); M
}
cat("\n===== METAANALIZ =====\n")
MT <- list()
for (ct in c("Ast", "Oli")) {
  L <- lapply(c("ds1", "ds2", "ds3"), function(d) R[[paste(d, ct, sep = "_")]]$unadj); names(L) <- c("ds1", "ds2", "ds3")
  MT[[ct]] <- meta(L)
  La <- lapply(c("ds1", "ds2"), function(d) R[[paste(d, ct, sep = "_")]]$adj); names(La) <- c("ds1", "ds2")
  MT[[paste0(ct, "_adj")]] <- meta(La, fixed = TRUE)
  cat(sprintf("%s: ortak gen %d | padj<0.05 (Wald) %d | Knapp-Hartung padj<0.05 %d | noronal duzeltmeli (ds1+ds2) padj<0.05 %d\n",
              ct, nrow(MT[[ct]]), sum(MT[[ct]]$padj < 0.05), sum(MT[[ct]]$padj_knha < 0.05, na.rm = TRUE), sum(MT[[paste0(ct, "_adj")]]$padj < 0.05)))
  write.csv(MT[[ct]], file.path(outd, paste0("meta_", ct, "_3set.csv")), row.names = FALSE)
  write.csv(MT[[paste0(ct, "_adj")]], file.path(outd, paste0("meta_", ct, "_adj_ds1ds2.csv")), row.names = FALSE)
}
saveRDS(MT, file.path(outd, "meta_sonuclar.rds"))

# ---------- C) aday genler + eski dosya ile karsilastirma ----------
cat("\n===== ADAY GENLER =====\n")
cand <- list(c("SLC1A2", "Ast"), c("HSPB1", "Ast"), c("CEND1", "Oli"))
for (cg in cand) { g <- cg[1]; ct <- cg[2]; mt <- MT[[ct]]; ma <- MT[[paste0(ct, "_adj")]]
  x <- mt[mt$gene == g, ]; xa <- ma[ma$gene == g, ]
  cat(sprintf("%s (%s): birlesik log2FC %.2f, padj %.3f (siralama %d/%d) | ds1 %.2f ds2 %.2f ds3 %.2f | I2 %.0f%% | noronal duzeltmeli %.2f padj %.3f\n",
              g, ct, x$est, x$padj, rank(mt$p)[mt$gene == g], nrow(mt), x$lfc_ds1, x$lfc_ds2, x$lfc_ds3, x$I2, xa$est, xa$padj)) }
old <- readRDS(file.path(base, "metafor_wald_3datasets.rds"))
cat("\n--- eski metafor dosyasi ile karsilastirma (est korelasyonu, ortak gen) ---\n")
for (ct in c("Ast", "Oli")) { o <- old[[tolower(substr(ct, 1, 3))]]; n <- MT[[ct]]; k <- intersect(o$gene, n$gene)
  cat(ct, ": eski", nrow(o), "gen, yeni", nrow(n), "gen, ortak", length(k), "| cor(est) =", round(cor(o$est[match(k, o$gene)], n$est[match(k, n$gene)]), 3), "\n") }

# ---------- D) SLC1A2: bir donor cikarma ----------
cat("\n===== SLC1A2: BIR DONOR CIKARMA =====\n")
loo <- list()
for (ds in c("ds1", "ds2")) {
  z <- prep(ds, "Ast"); cd <- z$cd; cn <- z$cn[rowSums(z$cn) >= 10, , drop = FALSE]
  for (d in rownames(cd)) {
    cd2 <- cd[rownames(cd) != d, ]; if (nlevels(droplevels(cd2$grp)) < 2) next
    cd2$grp <- droplevels(cd2$grp)
    if (ds == "ds1") cd2$apoe <- droplevels(cd2$apoe)
    r <- tryCatch(fit(cn[, rownames(cd2)], cd2, z$des0, z$contrast), error = function(e) NULL)
    if (is.null(r) || !"SLC1A2" %in% r$gene) next
    x <- r[r$gene == "SLC1A2", ]
    loo[[paste(ds, d)]] <- data.frame(ds = ds, cikarilan = d, log2FC = x$log2FoldChange, p = x$pvalue) }
}
LOO <- do.call(rbind, loo); print(LOO, row.names = FALSE)
write.csv(LOO, file.path(outd, "SLC1A2_bir_donor_cikarma.csv"), row.names = FALSE)

# ---------- E) guc ----------
cat("\n===== EN KUCUK SAPTANABILIR DEGISIM (kat) =====\n")
for (ct in c("Ast", "Oli")) for (ds in c("ds1", "ds2", "ds3")) {
  s <- median(R[[paste(ds, ct, sep = "_")]]$unadj$lfcSE)
  cat(sprintf("%s %s: medyan SE %.2f | p<0.05: %.1f kat | genom olcegi: %.1f kat\n", ct, ds, s, 2^(2.80 * s), 2^(4.73 * s))) }
sink()
cat("\nBitti. Sonuclar:", outd, "\n")
