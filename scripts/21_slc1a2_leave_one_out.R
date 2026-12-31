# 21_slc1a2_leave_one_out.R
# SLC1A2 (astrosit): her seferinde bir donor cikarilarak (ds1, ds2) hem noronal duzeltmesiz hem duzeltmeli model.
suppressPackageStartupMessages(library(DESeq2))
base <- "C:/Users/Home/Desktop/ad_project"
outd <- file.path(base, "results_ds123"); dir.create(outd, showWarnings = FALSE)
P1 <- readRDS(file.path(base, "pseudobulk_ds1.rds"))$Ast
P2 <- readRDS(file.path(base, "pseudobulk_ds2.rds"))$Ast
amb <- readRDS(file.path(base, "ambient_vs_glia_neuro_score_GSE147528.rds")); amb <- amb[amb$celltype == "Ast", ]

# ds1
m1 <- P1$meta[match(colnames(P1$counts), P1$meta$col_name), ]
cd1 <- data.frame(row.names = m1$col_name, apoe = factor(m1$apoe),
                  grp = factor(m1$atscore, levels = c("PathAging", setdiff(unique(m1$atscore), "PathAging"))),
                  neuro_raw = m1$neuro_score)
# ds2
m2 <- P2$meta; rownames(m2) <- m2$sample; m2 <- m2[colnames(P2$counts), ]
k2 <- m2$stage %in% c("Braak2", "Braak6") & m2$n_nuclei >= 30
cd2 <- data.frame(row.names = rownames(m2), grp = factor(m2$stage, levels = c("Braak2", "Braak6")),
                  neuro_raw = amb$score[match(rownames(m2), amb$sample)])[k2, ]
cn2 <- P2$counts[, rownames(cd2), drop = FALSE]

run1 <- function(cn, cd, adj, ds, contrast) {
  cd <- droplevels(cd)
  if (nlevels(cd$grp) < 2) return(NULL)
  if (ds == "ds1" && nlevels(cd$apoe) < 2) cd$apoe <- NULL
  cd$neuro <- as.numeric(scale(cd$neuro_raw))
  terms <- c(if (!is.null(cd$apoe)) "apoe", if (adj) "neuro", "grp")
  dds <- DESeq(DESeqDataSetFromMatrix(round(cn), cd, design = as.formula(paste("~", paste(terms, collapse = " + ")))), quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = contrast)); r$gene <- rownames(r)
  r <- r[!is.na(r$pvalue) & r$baseMean >= 10, ]
  x <- r[r$gene == "SLC1A2", ]; if (!nrow(x)) return(NULL)
  c(log2FC = x$log2FoldChange, p = x$pvalue)
}
out <- list()
for (spec in list(list("ds1", P1$counts[rowSums(P1$counts) >= 10, rownames(cd1)], cd1, c("grp", "AD", "PathAging")),
                  list("ds2", cn2[rowSums(cn2) >= 10, ], cd2, c("grp", "Braak6", "Braak2")))) {
  ds <- spec[[1]]; cn <- spec[[2]]; cd <- spec[[3]]; ct <- spec[[4]]
  for (adj in c(FALSE, TRUE)) {
    full <- run1(cn, cd, adj, ds, ct)
    out[[paste(ds, adj, "hepsi")]] <- data.frame(ds = ds, model = if (adj) "noronal duzeltmeli" else "duzeltmesiz", cikarilan = "(hepsi)", t(full))
    for (d in rownames(cd)) {
      r <- tryCatch(run1(cn[, rownames(cd) != d, drop = FALSE], cd[rownames(cd) != d, ], adj, ds, ct), error = function(e) NULL)
      if (!is.null(r)) out[[paste(ds, adj, d)]] <- data.frame(ds = ds, model = if (adj) "noronal duzeltmeli" else "duzeltmesiz", cikarilan = d, t(r))
    }
  }
}
O <- do.call(rbind, out); rownames(O) <- NULL
O$log2FC <- round(O$log2FC, 2); O$p <- signif(O$p, 3)
print(O, row.names = FALSE)
cat("\nOZET (en kucuk ve en buyuk log2FC, en buyuk p):\n")
print(aggregate(cbind(log2FC, p) ~ ds + model, data = O[O$cikarilan != "(hepsi)", ], FUN = function(v) c(min = min(v), max = max(v))))
write.csv(O, file.path(outd, "SLC1A2_bir_donor_cikarma_ikili.csv"), row.names = FALSE)
