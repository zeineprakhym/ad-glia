# 23_umap_neon_poster.R
# Amaç: İkinci veri seti (GSE147528) UMAP'inden "gece gökyüzü" tarzı görsel poster.
# Her nokta bir çekirdektir; yakın noktalar benzer gen ifadesi taşır.
# Girdi: seurat_GSE147528_SFG_clustered.rds + GSE147528_SFG_meta_celltypes.rds
# Çıktı: Poster_UMAP_neon.png

library(Seurat)
library(ggplot2)

d2 <- "C:/Users/Home/Desktop/ad_project/"   # <- kendi klasörünüz

obj  <- readRDS(paste0(d2, "seurat_GSE147528_SFG_clustered.rds"))
meta <- readRDS(paste0(d2, "GSE147528_SFG_meta_celltypes.rds"))

um <- as.data.frame(Embeddings(obj, "umap")); colnames(um) <- c("x", "y")
um$tip <- meta$celltype[match(rownames(um), rownames(meta))]
rm(obj); invisible(gc())

# Neon renkler; nöronlar ve çift çekirdekler soluk mavi "bulutsu"
renk <- c(Ast = "#FFB000", Mic = "#00F5A0", Oli = "#2D9CFF",
          Opc = "#FF5A36", Vasc = "#FF4DB8",
          Neuron = "#6C7FD0", Doublet = "#4A5590")
um$tip <- factor(um$tip, levels = names(renk))

set.seed(7); um <- um[sample(nrow(um)), ]
arka <- um[um$tip %in% c("Neuron", "Doublet"), ]
glia <- um[!um$tip %in% c("Neuron", "Doublet"), ]

p <- ggplot() +
  geom_point(data = arka, aes(x, y, colour = tip), size = 0.2, alpha = 0.22, stroke = 0) +
  # parlama: seyrek katmanlar; yoğun yerlerde üst üste binip daha parlak görünür
  geom_point(data = glia, aes(x, y, colour = tip), size = 4, alpha = 0.02, stroke = 0) +
  geom_point(data = glia, aes(x, y, colour = tip), size = 1.4, alpha = 0.06, stroke = 0) +
  geom_point(data = glia, aes(x, y, colour = tip), size = 0.25, alpha = 0.22,  stroke = 0) +
  scale_colour_manual(values = renk) +
  coord_fixed() +
  theme_void() +
  theme(legend.position = "none",
        plot.background  = element_rect(fill = "#050812", colour = NA),
        panel.background = element_rect(fill = "#050812", colour = NA),
        plot.margin = margin(20, 20, 20, 20))
print(p)
ggsave(paste0(d2, "Poster_UMAP_neon.png"), p, width = 10, height = 8, dpi = 300, bg = "#050812")
cat("\nKaydedildi:", paste0(d2, "Poster_UMAP_neon.png"), "\n")
