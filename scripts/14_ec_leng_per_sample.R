# 14_ec_leng_per_sample.R
# GSE147528 entorinal korteks (EC1-EC10): arsivden cikar, her ornegi ayri isle, astrosit/oligodendrosit sayimlarini kaydet.
# Plan: Analiz_Plani_EC_Leng.md (31.10.2026)
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

base <- "C:/Users/Home/Desktop/ad_project"
cand_tar <- c(file.path(base, "GSE147528_RAW.tar"),
              "C:/Users/Home/Downloads/GSE147528_RAW.tar",
              "C:/Users/Home/Documents/ad_project/GSE147528_RAW.tar")
tar_file <- cand_tar[file.exists(cand_tar)][1]
cat("Arsiv:", tar_file, "\n")
dest <- file.path(base, "GSE147528_EC"); dir.create(dest, showWarnings = FALSE)
out  <- file.path(dest, "processed"); dir.create(out, showWarnings = FALSE)

# 1) EC dosyalari: klasorde yoksa arsivden cikar (arsiv varsa)
if (length(list.files(dest, pattern = "_EC[0-9]+_.*h5$")) < 10) {
  stopifnot(file.exists(tar_file))
  tl <- untar(tar_file, list = TRUE)
  ec <- grep("_EC[0-9]+_", tl, value = TRUE)
  stopifnot(length(ec) == 10)
  untar(tar_file, files = ec, exdir = dest)
}

files <- list.files(dest, pattern = "_EC[0-9]+_.*h5$", full.names = TRUE)
names(files) <- sub(".*_(EC[0-9]+)_raw.*", "\\1", basename(files))
files <- files[order(as.integer(sub("EC", "", names(files))))]

# 2) Braak evresi ve yas: series matrix (GSM numarasi ile eslestir)
cand_sm <- c(file.path(base, "GSE147528_series_matrix.txt.gz"),
             "C:/Users/Home/Documents/ad_project/GSE147528_series_matrix.txt.gz",
             "C:/Users/Home/Downloads/GSE147528_series_matrix.txt.gz")
sm_file <- cand_sm[file.exists(cand_sm)][1]
stopifnot(!is.na(sm_file)); cat("Series matrix:", sm_file, "\n")
sm <- readLines(gzfile(sm_file), warn = FALSE)
getrow <- function(p) gsub('"', "", strsplit(sm[grep(p, sm)[1]], "\t")[[1]][-1])
acc   <- getrow("^!Sample_geo_accession")
braak <- as.integer(sub(".*: ", "", getrow("braak stage")))
age   <- as.integer(sub(".*: ", "", getrow("age \\(years\\)")))
tab <- data.frame(acc = acc, braak = braak, age = age)
tab$sample <- sub(".*_(EC[0-9]+|SFG[0-9]+)_raw.*", "\\1",
                  sapply(acc, function(a) { f <- list.files(dest, pattern = a); if (length(f)) f[1] else NA }))
tab$sample[is.na(tab$sample)] <- NA
tab <- tab[grepl("^EC", tab$sample), ]
tab <- tab[order(as.integer(sub("EC", "", tab$sample))), ]
print(tab)
saveRDS(tab, file.path(dest, "EC_sample_table.rds"))

marker_sets <- list(
  astro  = c("AQP4", "GFAP", "ALDH1L1", "GJA1"),
  oligo  = c("MBP", "PLP1", "MOBP", "MOG"),
  micro  = c("CSF1R", "P2RY12", "CX3CR1", "DOCK8"),
  opc    = c("PDGFRA", "VCAN", "CSPG4"),
  excit  = c("SLC17A7", "CAMK2A", "SATB2", "RBFOX3"),
  inhib  = c("GAD1", "GAD2", "SLC6A1"),
  vascul = c("CLDN5", "FLT1", "VWF"))

for (s in names(files)) {
  fn <- file.path(out, paste0(s, "_glia_counts.rds"))
  if (file.exists(fn)) { message("atlandi (var): ", s); next }
  message("\n=== ", s, " ===")
  x <- Read10X_h5(files[[s]])
  if (is.list(x)) x <- x[[1]]
  umi <- Matrix::colSums(x)
  x <- x[, umi >= 500, drop = FALSE]
  obj <- CreateSeuratObject(x, project = s, min.cells = 3, min.features = 200)
  rm(x); gc()
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  n0 <- ncol(obj)
  obj <- subset(obj, subset = percent.mt < 5)
  n1 <- ncol(obj); message("QC: ", n0, " -> ", n1)
  if (n1 < 300) { message("cok az cekirdek, atlandi"); next }

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:15, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, random.seed = 1, verbose = FALSE)

  for (nm in names(marker_sets)) {
    g <- intersect(marker_sets[[nm]], rownames(obj))
    obj <- AddModuleScore(obj, features = list(g), name = paste0("sc_", nm), seed = 1)
  }
  sc_cols <- paste0("sc_", names(marker_sets), "1")
  md <- obj@meta.data
  cl <- aggregate(md[, sc_cols], by = list(cluster = md$seurat_clusters), FUN = mean)
  colnames(cl)[-1] <- names(marker_sets)
  lab <- apply(cl[, -1, drop = FALSE], 1, function(v) {
    o <- order(v, decreasing = TRUE)
    if (v[o[1]] > 0.1 && (v[o[1]] - v[o[2]]) >= 0.1) names(v)[o[1]] else "belirsiz"
  })
  obj$celltype <- unname(setNames(lab, as.character(cl$cluster))[as.character(obj$seurat_clusters)])
  print(table(obj$celltype))

  cnt <- GetAssayData(obj, layer = "counts")
  saveRDS(list(sample = s, n_qc = n1,
               astro = cnt[, colnames(obj)[obj$celltype == "astro"], drop = FALSE],
               oligo = cnt[, colnames(obj)[obj$celltype == "oligo"], drop = FALSE],
               celltype_table = table(obj$celltype)), fn)
  rm(obj, cnt, md); gc()
}
fl <- list.files(out, pattern = "_glia_counts\\.rds$", full.names = TRUE)
print(do.call(rbind, lapply(fl, function(f) { z <- readRDS(f)
  data.frame(sample = z$sample, n_qc = z$n_qc, astro = ncol(z$astro), oligo = ncol(z$oligo)) })))
