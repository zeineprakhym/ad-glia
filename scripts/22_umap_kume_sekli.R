# 22_umap_kume_sekli.R
# Amaç: İkinci veri seti (GSE147528, superior frontal girus) için UMAP kümeleme şekli.
# Girdi : seurat_GSE147528_SFG_clustered.rds  (UMAP içeren Seurat nesnesi)
#         GSE147528_SFG_meta_celltypes.rds    (hücre tipi etiketleri; sütun: celltype)
# Çıktı : Fig_UMAP_hucre_tipleri.png ve Fig_UMAP_evreler.png
# Yolu kendi klasörünüze göre değiştirin.

library(Seurat)
library(ggplot2)
library(ggrepel)

d2 <- "C:/Users/Home/Desktop/ad_project/"   # <- kendi klasörünüz

obj  <- readRDS(paste0(d2, "seurat_GSE147528_SFG_clustered.rds"))
meta <- readRDS(paste0(d2, "GSE147528_SFG_meta_celltypes.rds"))

# UMAP koordinatları + etiketler tek tabloda
um <- as.data.frame(Embeddings(obj, "umap"))
colnames(um) <- c("UMAP1", "UMAP2")
um$celltype <- meta$celltype[match(rownames(um), rownames(meta))]
um$stage    <- meta$stage[match(rownames(um), rownames(meta))]

# Hücre tiplerinin Türkçe adları (legend'de kısaltma kalmasın)
ad <- c(Ast = "Astrosit", Mic = "Mikroglia", Oli = "Oligodendrosit",
        Opc = "Oligodendrosit öncül hücresi", Vasc = "Damar hücresi",
        Neuron = "Nöron", Doublet = "Çift çekirdek")
um$celltype <- factor(ifelse(um$celltype %in% names(ad), ad[as.character(um$celltype)],
                             as.character(um$celltype)))

# Glia: canlı renkler (Okabe-Ito); analiz dışı hücreler (nöron, çift çekirdek): gri
pal <- c("Astrosit" = "#E69F00", "Mikroglia" = "#009E73", "Oligodendrosit" = "#0072B2",
         "Oligodendrosit öncül hücresi" = "#D55E00", "Damar hücresi" = "#CC79A7",
         "Nöron" = "#BDBDBD", "Çift çekirdek" = "#6E6E6E")
pal <- pal[names(pal) %in% levels(um$celltype)]

# Küme merkezleri (etiket yazmak için)
cen <- aggregate(cbind(UMAP1, UMAP2) ~ celltype, data = um, FUN = median)

# Noktaları karıştır: aksi halde son çizilen küme diğerlerini örter
set.seed(1)
um <- um[sample(nrow(um)), ]

tema <- theme_classic(base_size = 13) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_line(linewidth = 0.4),
        legend.position = "right")

# 1) Hücre tiplerine göre renkli UMAP
p1 <- ggplot(um, aes(UMAP1, UMAP2, colour = celltype)) +
  geom_point(size = 0.25, alpha = 0.6, stroke = 0) +
  geom_label_repel(data = cen, aes(label = celltype), colour = "black",
                   fill = alpha("white", 0.8), size = 4, label.size = 0.2,
                   box.padding = 0.4, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = pal, name = "Hücre tipi") +
  guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  labs(x = "UMAP 1", y = "UMAP 2") + tema
print(p1)
ggsave(paste0(d2, "Fig_UMAP_hucre_tipleri.png"), p1, width = 8, height = 6, dpi = 300)

# 2) Aynı UMAP, evreye göre (Braak 0 / 2 / 6) paneller
p2 <- ggplot(um, aes(UMAP1, UMAP2, colour = celltype)) +
  geom_point(size = 0.2, alpha = 0.6, stroke = 0) +
  facet_wrap(~ stage) +
  scale_colour_manual(values = pal, name = "Hücre tipi") +
  guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  labs(x = "UMAP 1", y = "UMAP 2") + tema +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
print(p2)
ggsave(paste0(d2, "Fig_UMAP_evreler.png"), p2, width = 11, height = 4.5, dpi = 300)

cat("\nKaydedildi:\n", paste0(d2, "Fig_UMAP_hucre_tipleri.png"), "\n",
    paste0(d2, "Fig_UMAP_evreler.png"), "\n")
