# 16_ds1_recompute_donor_level.R
# Birinci veri seti: pseudobulk_ds1.rds uzerinden donor duzeyi DESeq2'yi tek yerden yeniden hesaplar.
# Karsilastirma: Alzheimer hastaligi (AD) ve patolojik yaslanma (PathAging). Model ~ apoe + atscore (+ noronal skor).
suppressPackageStartupMessages(library(DESeq2))
base <- "C:/Users/Home/Desktop/ad_project"
p <- readRDS(file.path(base, "pseudobulk_ds1.rds"))

for (ct in names(p)) { cat("\n#####", ct, "#####\n"); print(colnames(p[[ct]]$meta)); print(head(p[[ct]]$meta, 3)) }

pick <- function(meta, pat) { h <- grep(pat, colnames(meta), ignore.case = TRUE, value = TRUE); if (length(h)) h[1] else NA }
run <- function(ct) {
  cn <- p[[ct]]$counts; m <- p[[ct]]$meta
  idc <- pick(m, "^col_name$")
  if (!is.na(idc)) rownames(m) <- as.character(m[[idc]])
  if (!all(colnames(cn) %in% rownames(m))) stop(ct, ": sayim sutunlari ile meta satirlari eslesmiyor; yukaridaki ciktiyi gonder")
  m <- m[colnames(cn), , drop = FALSE]
  ac <- pick(m, "^atscore$"); ap <- pick(m, "^apoe$"); nc <- pick(m, "neuro")
  stopifnot(!is.na(ac), !is.na(ap))
  lv <- unique(as.character(m[[ac]])); print(lv)
  stopifnot(all(c("AD", "PathAging") %in% lv))
  m$atscore <- factor(m[[ac]], levels = c("PathAging", setdiff(lv, "PathAging"))); m$apoe <- factor(m[[ap]])
  cat("\n", ct, " donor:", ncol(cn), " | noronal skor sutunu:", nc, "\n"); print(table(m$atscore))
  one <- function(des, md) {
    dds <- DESeq(DESeqDataSetFromMatrix(round(cn), md, design = des), quiet = TRUE)
    r <- as.data.frame(results(dds, contrast = c("atscore", "AD", "PathAging"))); r$gene <- rownames(r)
    r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]; r$padj <- p.adjust(r$pvalue, "BH"); r }
  r1 <- one(~ apoe + atscore, m)
  r2 <- NULL
  if (!is.na(nc)) { m$neuro <- as.numeric(scale(m[[nc]])); r2 <- one(~ apoe + neuro + atscore, m) }
  cat(ct, ": test edilen gen", nrow(r1), " | padj<0.05 duzeltmesiz:", sum(r1$padj < 0.05),
      if (!is.null(r2)) paste0(" | noronal duzeltmeli: ", sum(r2$padj < 0.05)) else " | noronal skor yok", "\n")
  list(unadj = r1, adj = r2)
}
res <- lapply(setNames(names(p), names(p)), function(ct) tryCatch(run(ct), error = function(e) { message(conditionMessage(e)); NULL }))
saveRDS(res, file.path(base, "ds1_donor_level_yeniden_hesap.rds"))
