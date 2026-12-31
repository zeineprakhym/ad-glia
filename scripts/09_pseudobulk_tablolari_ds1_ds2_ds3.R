# Üç veri seti için donör/kütüphane düzeyinde pseudobulk tabloları
# Kaynak: RStudio komut geçmişi (satır 364-400). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

library(DESeq2)
d2 <- "C:/Users/Home/Desktop/ad_project/"
message("Выбери: dds_astro_neuroadj.rds");     dds_a <- readRDS(file.choose())
message("Выбери: dds_oligo_v3_neuroadj.rds");  dds_o <- readRDS(file.choose())
message("Выбери: dds2_microglia.rds");         dds_m <- readRDS(file.choose())
get_pb <- function(dds) {
list(counts = as.matrix(counts(dds)), meta = as.data.frame(colData(dds)))
}
pb_ds1 <- list(Ast = get_pb(dds_a), Oli = get_pb(dds_o), Mic = get_pb(dds_m))
print(sapply(pb_ds1, function(x) dim(x$counts)))
print(lapply(pb_ds1, function(x) colnames(x$meta)))
saveRDS(pb_ds1, paste0(d2, "pseudobulk_ds1.rds"))
cov3 <- readRDS(paste0(d2, "GSE138852_covariates_clean.rds"))
cat("Класс:", class(cov3), "\n")
print(dim(cov3))
print(head(cov3, 3))
print(sapply(cov3, class))
library(Matrix)
mat3 <- readRDS(paste0(d2, "GSE138852_counts_sparse.rds"))
colnames(mat3) <- gsub('"', '', colnames(mat3))
cov3 <- cov3[match(colnames(mat3), cov3$barcode), ]   # порядок как в матрице
cat("Совпало баркодов:", sum(!is.na(cov3$barcode)), "из", ncol(mat3), "\n")
print(table(cov3$celltype))
pb3 <- function(pattern) {
idx <- which(grepl(pattern, cov3$celltype, ignore.case = TRUE))
lib <- cov3$library[idx]
m <- mat3[, idx]
cn <- sapply(split(seq_along(lib), lib), function(i) Matrix::rowSums(m[, i, drop = FALSE]))
mm <- data.frame(library = colnames(cn),
diagnosis = cov3$diagnosis[match(colnames(cn), cov3$library)],
n_nuclei = as.integer(table(lib)[colnames(cn)]))
list(counts = cn, meta = mm)
}
pb_ds3 <- list(Ast = pb3("^astro"), Oli = pb3("^oligo"), Mic = pb3("^mg|micro"))
print(sapply(pb_ds3, function(x) dim(x$counts)))
print(pb_ds3$Ast$meta); print(pb_ds3$Mic$meta)
saveRDS(pb_ds3, paste0(d2, "pseudobulk_ds3.rds"))
