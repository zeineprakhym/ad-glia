# 12_ds4_per_sample_annotation.R
# GSE157827 (Lau ve ark., 2020): her ornek ayri ayri islenir (bellek icin),
# kumeler belirteclere gore adlandirilir, astrosit ve oligodendrosit cekirdeklerinin
# ham sayimlari kaydedilir. Plan: Analiz_Plani_Dorduncu_Veri_Seti.md (31.10.2026)

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

pp  <- "C:/Users/Home/Desktop/ad_project/GSE157827"
out <- file.path(pp, "processed"); dir.create(out, showWarnings = FALSE)

# --- ornekleri bul ---
mtx <- list.files(pp, pattern = "_matrix\\.mtx\\.gz$", full.names = TRUE)
samples <- sub("_matrix\\.mtx\\.gz$", "", basename(mtx))   # GSM4775561_AD1
stopifnot(length(samples) == 21)

# --- belirtec setleri (SLC1A2 ve CEND1 KULLANILMAZ) ---
marker_sets <- list(
  astro  = c("AQP4", "GFAP", "ALDH1L1", "GJA1"),
  oligo  = c("MBP", "PLP1", "MOBP", "MOG"),
  micro  = c("CSF1R", "P2RY12", "CX3CR1", "DOCK8"),
  opc    = c("PDGFRA", "VCAN", "CSPG4"),
  excit  = c("SLC17A7", "CAMK2A", "SATB2", "RBFOX3"),
  inhib  = c("GAD1", "GAD2", "SLC6A1"),
  vascul = c("CLDN5", "FLT1", "VWF")
)

read_sample <- function(s) {
  m  <- readMM(gzfile(file.path(pp, paste0(s, "_matrix.mtx.gz"))))
  ft <- read.delim(gzfile(file.path(pp, paste0(s, "_features.tsv.gz"))), header = FALSE)
  bc <- read.delim(gzfile(file.path(pp, paste0(s, "_barcodes.tsv.gz"))), header = FALSE)
  rownames(m) <- make.unique(ft$V2)
  colnames(m) <- paste0(s, "_", bc$V1)
  as(m, "CsparseMatrix")
}

for (s in samples) {
  fn <- file.path(out, paste0(s, "_glia_counts.rds"))
  if (file.exists(fn)) { message("atlandi (var): ", s); next }
  message("\n=== ", s, " ===")
  m <- read_sample(s)

  obj <- CreateSeuratObject(m, min.cells = 3, min.features = 0)
  rm(m); gc()
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  n0 <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent.mt < 5)
  n1 <- ncol(obj)
  message("QC: ", n0, " -> ", n1)

  if (n1 < 300) { message("cok az cekirdek, atlandi"); next }

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 20, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:15, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, random.seed = 1, verbose = FALSE)

  # belirtec skorlari (mevcut genlerle)
  for (nm in names(marker_sets)) {
    g <- intersect(marker_sets[[nm]], rownames(obj))
    obj <- AddModuleScore(obj, features = list(g), name = paste0("sc_", nm), seed = 1)
  }
  sc_cols <- paste0("sc_", names(marker_sets), "1")
  md <- obj@meta.data
  cl_score <- aggregate(md[, sc_cols], by = list(cluster = md$seurat_clusters), FUN = mean)
  colnames(cl_score)[-1] <- names(marker_sets)

  # kume adi: en yuksek skor; ikinciyle fark >= 0.1 ve skor > 0.1 degilse "belirsiz"
  lab <- apply(cl_score[, -1, drop = FALSE], 1, function(x) {
    o <- order(x, decreasing = TRUE)
    if (x[o[1]] > 0.1 && (x[o[1]] - x[o[2]]) >= 0.1) names(x)[o[1]] else "belirsiz"
  })
  cl_score$etiket <- lab
  map <- setNames(lab, as.character(cl_score$cluster))
  obj$celltype <- unname(map[as.character(obj$seurat_clusters)])
  print(table(obj$celltype))

  cnt <- GetAssayData(obj, layer = "counts")
  keep_a <- colnames(obj)[obj$celltype == "astro"]
  keep_o <- colnames(obj)[obj$celltype == "oligo"]

  saveRDS(list(sample = s,
               astro = cnt[, keep_a, drop = FALSE],
               oligo = cnt[, keep_o, drop = FALSE],
               n_qc = n1,
               cluster_scores = cl_score,
               celltype_table = table(obj$celltype)),
          fn)
  rm(obj, cnt, md); gc()
}

# ozet: kaydedilmis tum ornekler uzerinden
fl <- list.files(out, pattern = "_glia_counts\\.rds$", full.names = TRUE)
summ <- do.call(rbind, lapply(fl, function(f) {
  x <- readRDS(f)
  data.frame(sample = x$sample, n_qc = x$n_qc,
             astro = ncol(x$astro), oligo = ncol(x$oligo))
}))
print(summ)
write.csv(summ, file.path(out, "ds4_ozet_ornek_basina.csv"), row.names = FALSE)
