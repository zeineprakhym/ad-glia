# Set 1 astrosit: küme 3 çıkarma, pseudobulk DESeq2, nöronal skor, GO, ki-kare
# Kaynak: RStudio komut geçmişi (satır 203-310). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

library(Seurat)
microglia <- readRDS("microglia_clean_final.rds")
microglia
ad <- readRDS("seurat_GSE243292_normalized.rds")
ad
setwd("C:/Users/Home/Desktop/Диплом_AD_scRNAseq/AD_bioinformatics_projectdata")
head(microglia@meta.data)
list.files(pattern = "\\.rds$")
library(Seurat)
library(dplyr)
seurat_astro_filtered <- readRDS("seurat_astro_clustered.rds")
markers_astro <- readRDS("astro_markers_all_clusters.rds")
top5_astro <- markers_astro %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 5)
print(top5_astro, n = 60)
table(seurat_astro_filtered$astrocyte_subpopulation, Idents(seurat_astro_filtered))
table(seurat_astro_filtered$sampleID, Idents(seurat_astro_filtered))[, "3"]
seurat_astro_clean <- subset(seurat_astro_filtered, idents = 3, invert = TRUE)
table(Idents(seurat_astro_clean))
saveRDS(seurat_astro_clean, "seurat_astro_clean_final.rds")
library(dplyr)
pseudobulk_astro <- AggregateExpression(seurat_astro_clean, group.by = "sampleID", assays = "RNA", slot = "counts")
pseudobulk_astro_matrix <- pseudobulk_astro$RNA
dim(pseudobulk_astro_matrix)
sample_meta_astro <- seurat_astro_clean@meta.data %>%
group_by(sampleID) %>%
summarise(atscore = first(atscore), apoe = first(apoe), trem2 = first(trem2), n_cells = n())
sample_meta_astro$col_name <- paste0("g", sample_meta_astro$sampleID)
sample_meta_astro_matched <- sample_meta_astro[match(colnames(pseudobulk_astro_matrix), sample_meta_astro$col_name), ]
all(sample_meta_astro_matched$col_name == colnames(pseudobulk_astro_matrix))
sample_meta_astro_matched
keep_samples <- colnames(pseudobulk_astro_matrix) != "g3"
pseudobulk_astro_matrix_final <- pseudobulk_astro_matrix[, keep_samples]
sample_meta_astro_final <- sample_meta_astro_matched[keep_samples, ]
all(sample_meta_astro_final$col_name == colnames(pseudobulk_astro_matrix_final))
dim(pseudobulk_astro_matrix_final)
library(DESeq2)
sample_meta_astro_final$atscore <- factor(sample_meta_astro_final$atscore,
levels = c("A-T-", "A+T-", "A+T+"),
labels = c("Normal", "PathAging", "AD"))
dds_astro <- DESeqDataSetFromMatrix(
countData = round(pseudobulk_astro_matrix_final),
colData = sample_meta_astro_final,
design = ~ apoe + atscore
)
dds_astro <- DESeq(dds_astro)
res_astro_ad_vs_pathaging <- results(dds_astro, contrast = c("atscore", "AD", "PathAging"))
res_astro_ad_vs_normal <- results(dds_astro, contrast = c("atscore", "AD", "Normal"))
res_astro_pathaging_vs_normal <- results(dds_astro, contrast = c("atscore", "PathAging", "Normal"))
summary(res_astro_ad_vs_pathaging)
saveRDS(dds_astro, "dds_astro.rds")
saveRDS(list(ad_vs_pathaging = res_astro_ad_vs_pathaging,
ad_vs_normal = res_astro_ad_vs_normal,
pathaging_vs_normal = res_astro_pathaging_vs_normal),
"deseq_results_astro.rds")
library(dplyr)
res_astro_df <- as.data.frame(res_astro_ad_vs_pathaging)
res_astro_df$gene <- rownames(res_astro_df)
significant_astro <- res_astro_df %>%
filter(padj < 0.1) %>%
arrange(padj)
significant_astro
neuronal_markers <- c("SNAP25", "RBFOX3", "SYT1", "NEFL", "MAP2")
seurat_astro_clean <- AddModuleScore(seurat_astro_clean, features = list(neuronal_markers), name = "NeuronalContamination")
VlnPlot(seurat_astro_clean, features = "NeuronalContamination1", group.by = "atscore")
neuronal_genes_to_exclude <- c("SNCB", "VSNL1", "RAB3A", "GNG3", "SNAP25", "NEFL", "PCSK1N",
"CEND1", "NRGN", "THY1", "NECAB1", "PCP4", "TAGLN3", "BEX1", "CALM3")
significant_astro_clean <- significant_astro %>% filter(!gene %in% neuronal_genes_to_exclude)
significant_astro_clean
saveRDS(list(astrocyte_specific = significant_astro_clean,
neuronal_associated = significant_astro %>% filter(gene %in% neuronal_genes_to_exclude)),
"astro_DEG_two_tracks.rds")
seurat_astro_clean@meta.data %>%
group_by(atscore) %>%
summarise(mean_pt = mean(pseudotime, na.rm = TRUE),
median_pt = median(pseudotime, na.rm = TRUE),
n = sum(!is.na(pseudotime)))
VlnPlot(seurat_astro_clean, features = "pseudotime", group.by = "atscore")
kruskal.test(pseudotime ~ atscore, data = seurat_astro_clean@meta.data)
kruskal_result <- kruskal.test(pseudotime ~ atscore, data = seurat_astro_clean@meta.data)
saveRDS(list(summary_table = seurat_astro_clean@meta.data %>%
group_by(atscore) %>%
summarise(mean_pt = mean(pseudotime, na.rm = TRUE),
median_pt = median(pseudotime, na.rm = TRUE),
n = sum(!is.na(pseudotime))),
kruskal = kruskal_result),
"astro_pseudotime_by_stage.rds")
library(clusterProfiler)
library(org.Hs.eg.db)
astro_genes_clean <- significant_astro_clean$gene
go_astro <- enrichGO(gene = astro_genes_clean,
OrgDb = org.Hs.eg.db,
keyType = "SYMBOL",
ont = "BP",
pvalueCutoff = 0.05)
saveRDS(go_astro, "GO_astro_clean.rds")
as.data.frame(go_astro)
saveRDS(go_astro, "GO_astro_clean.rds")
list.files(pattern = "GO_astro")
seurat_astro_clean$seurat_clusters <- droplevels(seurat_astro_clean$seurat_clusters)
cluster_table_astro <- table(seurat_astro_clean$atscore, seurat_astro_clean$seurat_clusters)
cluster_table_astro
chisq_astro <- chisq.test(cluster_table_astro)
chisq_astro
fisher_astro <- fisher.test(cluster_table_astro, simulate.p.value = TRUE, B = 10000)
fisher_astro
saveRDS(list(table = cluster_table_astro, chisq = chisq_astro, fisher = fisher_astro),
"chisq_fisher_astro_stage.rds")
list.files(pattern = "\\.rds$")
