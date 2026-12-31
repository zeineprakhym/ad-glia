# GSE243292 (Set 1): h5ad okuma, Seurat nesnesi, QC, mikroglia kümeleme, pseudobulk DESeq2
# Kaynak: RStudio komut geçmişi (satır 36-202). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

install.packages("reticulate")
library(reticulate)
conda_list()
use_condaenv("AD_project", required = TRUE)
py_module_available("anndata")
library(reticulate)
use_condaenv("AD_project", required = TRUE)
anndata <- import("anndata")
ad <- anndata$read_h5ad("C:/Users/Home/Documents/ad_project/GSE243292_ADsnRNAseq_GEO.h5ad")
ad
table(ad$obs$atscore)
atscore_vals <- py_to_r(ad$obs$atscore$astype("str")$values)
anndata <- import("anndata", convert = FALSE)
ad <- anndata$read_h5ad("C:/Users/Home/Documents/ad_project/GSE243292_ADsnRNAseq_GEO.h5ad")
obs_py <- ad$obs
atscore_vals <- py_to_r(obs_py["atscore"]$astype("str")$values)
table(atscore_vals)
celltype_vals <- py_to_r(obs_py["final_celltype"]$astype("str")$values)
table(celltype_vals)
sample_vals <- py_to_r(obs_py["sampleID"]$astype("str")$values)
table(sample_vals)
apoe_vals <- py_to_r(obs_py["apoe"]$astype("str")$values)
table(apoe_vals)
trem2_vals <- py_to_r(obs_py["trem2"]$astype("str")$values)
table(trem2_vals)
counts_matrix <- py_to_r(ad$X$T)
gene_names <- py_to_r(ad$var_names$values)
cell_names <- py_to_r(ad$obs_names$values)
rownames(counts_matrix) <- gene_names
colnames(counts_matrix) <- cell_names
library(Seurat)
seurat_obj <- CreateSeuratObject(counts = counts_matrix)
dim(counts_matrix)
length(gene_names)
length(cell_names)
length(gene_names)
length(unique(gene_names))
class(counts_matrix)
rownames(counts_matrix)[1:5]
anyDuplicated(rownames(counts_matrix))
class(counts_matrix)
str(counts_matrix, list.len = 3)
length(cell_names)
length(unique(cell_names))
options(Seurat.object.assay.version = "v3")
seurat_obj <- CreateSeuratObject(counts = counts_matrix)
seurat_obj
seurat_obj$final_celltype <- celltype_vals
seurat_obj$atscore <- atscore_vals
seurat_obj$apoe <- apoe_vals
seurat_obj$trem2 <- trem2_vals
seurat_obj$sampleID <- sample_vals
saveRDS(seurat_obj, "seurat_GSE243292_raw.rds")
list.files(pattern = "\\.rds$")
seurat_obj <- readRDS("seurat_GSE243292_raw.rds")
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
summary(seurat_obj$nFeature_RNA)
summary(seurat_obj$nCount_RNA)
summary(seurat_obj$percent.mt)
seurat_obj_filtered <- subset(seurat_obj, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent.mt < 5)
rm(ad, anndata, obs_py, counts_matrix, gene_names, cell_names)
gc()
gc()
seurat_obj_filtered <- subset(seurat_obj, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent.mt < 5)
seurat_obj_filtered
saveRDS(seurat_obj_filtered, "seurat_GSE243292_filtered.rds")
rm(seurat_obj)
gc()
seurat_obj_filtered <- NormalizeData(seurat_obj_filtered)
saveRDS(seurat_obj_filtered, "seurat_GSE243292_normalized.rds")\
saveRDS(seurat_obj_filtered, "seurat_GSE243292_normalized.rds")
seurat_obj_filtered <- FindVariableFeatures(seurat_obj_filtered, selection.method = "vst", nfeatures = 2000)
library(Seurat)
seurat_obj_filtered <- readRDS("seurat_GSE243292_normalized.rds")
gc()
table(seurat_obj_filtered$final_celltype)
microglia_obj <- subset(seurat_obj_filtered, subset = final_celltype == "Mic")
microglia_obj
saveRDS(microglia_obj, "microglia_normalized.rds")
microglia_obj <- FindVariableFeatures(microglia_obj, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(microglia_obj), 10)
top10
microglia_obj <- ScaleData(microglia_obj)
microglia_obj <- RunPCA(microglia_obj, npcs = 30)
ElbowPlot(microglia_obj)
saveRDS(microglia_obj, "microglia_after_pca.rds")
list.files(pattern = "\\.rds$")
library(Seurat)
microglia_obj <- readRDS("microglia_after_pca.rds")
microglia_obj
microglia_obj <- FindNeighbors(microglia_obj, dims = 1:15)
microglia_obj <- FindClusters(microglia_obj, resolution = 0.5)
microglia_obj <- RunUMAP(microglia_obj, dims = 1:15)
DimPlot(microglia_obj, reduction = "umap", label = TRUE)
markers <- FindAllMarkers(microglia_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
library(dplyr)
top5 <- markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 5)
print(top5, n = 50)
table(Idents(microglia_obj))
microglia_clean <- subset(microglia_obj, idents = c(3, 4, 7), invert = TRUE)
table(Idents(microglia_clean))
saveRDS(microglia_clean, "microglia_clean.rds")
table(microglia_clean$atscore, Idents(microglia_clean))
table(microglia_clean$apoe, Idents(microglia_clean))
table(microglia_clean$trem2, Idents(microglia_clean))
table(microglia_clean$sampleID, Idents(microglia_clean))
microglia_clean2 <- subset(microglia_clean, idents = 6, invert = TRUE)
table(Idents(microglia_clean2))
saveRDS(microglia_clean2, "microglia_clean_final.rds")
pseudobulk <- AggregateExpression(microglia_clean2, group.by = "sampleID", assays = "RNA", slot = "counts")
pseudobulk_matrix <- pseudobulk$RNA
dim(pseudobulk_matrix)
sample_meta
library(dplyr)
sample_meta <- microglia_clean2@meta.data %>%
group_by(sampleID) %>%
summarise(atscore = first(atscore), apoe = first(apoe), trem2 = first(trem2), n_cells = n())
sample_meta
colnames(pseudobulk_matrix)
sample_meta$col_name <- paste0("g", sample_meta$sampleID)
sample_meta_matched <- sample_meta[match(colnames(pseudobulk_matrix), sample_meta$col_name), ]
all(sample_meta_matched$col_name == colnames(pseudobulk_matrix))
sample_meta_matched
BiocManager::install("DESeq2")
library(DESeq2)
sample_meta_matched$atscore <- factor(sample_meta_matched$atscore, levels = c("A-T-", "A+T-", "A+T+"))
dds <- DESeqDataSetFromMatrix(
countData = round(pseudobulk_matrix),
colData = sample_meta_matched,
design = ~ atscore
)
sample_meta_matched$atscore <- factor(sample_meta_matched$atscore,
levels = c("A-T-", "A+T-", "A+T+"),
labels = c("Normal", "PathAging", "AD"))
sample_meta_matched$atscore
dds <- DESeqDataSetFromMatrix(
countData = round(pseudobulk_matrix),
colData = sample_meta_matched,
design = ~ atscore
)
dds <- DESeq(dds)
res_pathaging_vs_normal <- results(dds, contrast = c("atscore", "PathAging", "Normal"))
res_ad_vs_pathaging <- results(dds, contrast = c("atscore", "AD", "PathAging"))
res_ad_vs_normal <- results(dds, contrast = c("atscore", "AD", "Normal"))
summary(res_pathaging_vs_normal)
summary(res_ad_vs_pathaging)
summary(res_ad_vs_normal)
hist(res_ad_vs_pathaging$pvalue, breaks = 50, main = "AD vs Pathological Aging", xlab = "p-value")
res_ad_vs_pathaging[c("CD163", "HAMP", "TMEM163"), ]
dds2 <- DESeqDataSetFromMatrix(
countData = round(pseudobulk_matrix),
colData = sample_meta_matched,
design = ~ apoe + atscore
)
dds2 <- DESeq(dds2)
summary(results(dds2, contrast = c("atscore", "AD", "PathAging")))
save.image("microglia_session.RData")
dds2 <- DESeqDataSetFromMatrix(
countData = round(pseudobulk_matrix),
colData = sample_meta_matched,
design = ~ apoe + atscore
)
dds2 <- DESeq(dds2)
summary(results(dds2, contrast = c("atscore", "AD", "PathAging")))
