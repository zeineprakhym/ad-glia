# 25_yeni_sekiller.R
# Hocaya gosterilecek 3 yeni sekil (Turkce, ayni stil). Girdiler: script 20 ciktilari + ds4 csv.
#  A) SLC1A2: set 1-3, birlesik, set 4 (log2FC ve %95 guven araligi)
#  B) Birinci set: noronal duzeltme oncesi / sonrasi Wald istatistikleri
#  C) Cekirdek duzeyi ve donor duzeyi: anlamli gen sayilari (gercek ve rastgele gruplar)
# Cikti: ad_project/Fig_SLC1A2_orman.png, Fig_noron_duzeltme_ds1_yeni.png, Fig_cekirdek_vs_donor.png
library(ggplot2); library(ggrepel)
d2 <- "C:/Users/Home/Desktop/ad_project/"
R  <- readRDS(paste0(d2, "results_ds123/deseq_tum_sonuclar.rds"))
MT <- read.csv(paste0(d2, "results_ds123/meta_Ast_3set.csv"))
message("Sec: ds4_aday_gen_sonuclari.csv (processed klasorunde)")
ds4 <- read.csv(file.choose())
pal <- c(set = "#0072B2", birlesik = "#D55E00", dogrulama = "#009E73")

# ---------- A) SLC1A2 orman grafigi ----------
g <- "SLC1A2"
one <- function(r) { x <- r[r$gene == g, ]; c(x$log2FoldChange, x$lfcSE) }
m  <- MT[MT$gene == g, ]
x4 <- ds4[ds4$gen == g & ds4$model == "unadj", ]
A <- data.frame(
  etiket = c("Set 1 (AD / patolojik yaşlanma)", "Set 2 (Braak 6 / Braak 2)", "Set 3 (AD / kontrol; kütüphane)",
             "Üç set birleşik (meta-analiz)", "Set 4 (doğrulama; AD / kontrol)"),
  est = c(one(R$ds1_Ast$unadj)[1], one(R$ds2_Ast$unadj)[1], one(R$ds3_Ast$unadj)[1], m$est, x4$log2FC),
  se  = c(one(R$ds1_Ast$unadj)[2], one(R$ds2_Ast$unadj)[2], one(R$ds3_Ast$unadj)[2], m$se,  x4$lfcSE),
  tur = c("set", "set", "set", "birlesik", "dogrulama"))
A$lo <- A$est - 1.96 * A$se; A$hi <- A$est + 1.96 * A$se
A$etiket <- factor(A$etiket, levels = rev(A$etiket))
print(A)
pA <- ggplot(A, aes(x = est, y = etiket, colour = tur, shape = tur)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8, linewidth = 0.9) +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(set = 16, birlesik = 18, dogrulama = 17)) +
  labs(x = "SLC1A2 log2 kat değişimi (nokta) ve %95 güven aralığı", y = NULL, title = "SLC1A2, astrositler") +
  theme_bw(base_size = 13) + theme(legend.position = "none", panel.grid.minor = element_blank())
ggsave(paste0(d2, "Fig_SLC1A2_orman.png"), pA, width = 8, height = 4, dpi = 300)

# ---------- B) noronal duzeltme oncesi / sonrasi (set 1) ----------
neuro_list <- c("SNAP25", "RBFOX3", "SYT1", "NEFL", "MAP2", "SNCB", "VSNL1", "GNG3",
                "NRGN", "CALM3", "RAB3A", "PCSK1N", "BEX1", "CEND1", "TAGLN3")
mk <- function(ct, ad) { a <- R[[paste0("ds1_", ct)]]
  m <- merge(a$unadj[, c("gene", "stat")], a$adj[, c("gene", "stat")], by = "gene", suffixes = c("_once", "_sonra"))
  m$hucre <- ad; m }
B <- rbind(mk("Ast", "Astrosit"), mk("Oli", "Oligodendrosit"))
B$grup <- ifelse(B$gene %in% neuro_list, "nöronal gen", ifelse(B$gene == "SLC1A2", "SLC1A2", "diğer"))
pB <- ggplot(B, aes(stat_once, stat_sonra)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(data = B[B$grup == "diğer", ], colour = "grey70", size = 0.8) +
  geom_point(data = B[B$grup != "diğer", ], aes(colour = grup), size = 2) +
  geom_text_repel(data = B[B$grup != "diğer", ], aes(label = gene), size = 3, max.overlaps = 30) +
  scale_colour_manual(values = c("nöronal gen" = "#B22222", "SLC1A2" = "#0072B2"), name = NULL) +
  facet_wrap(~hucre) +
  labs(x = "Wald istatistiği: düzeltme öncesi", y = "Wald istatistiği: nöronal skora göre düzeltilmiş",
       title = "Birinci veri seti") +
  theme_bw(base_size = 13) + theme(legend.position = "bottom")
ggsave(paste0(d2, "Fig_noron_duzeltme_ds1_yeni.png"), pB, width = 10, height = 5.5, dpi = 300)

# ---------- C) cekirdek duzeyi / donor duzeyi ----------
# Sayilar Rakamlar_Ozeti.md'den (ikinci set, astrositler; 6 rastgele grup denemesi)
C <- data.frame(duzey = c("Çekirdek düzeyi", "Donör düzeyi"),
                gercek = c(2180, 41), rast_min = c(1815, 0), rast_max = c(4575, 3))
C$duzey <- factor(C$duzey, levels = C$duzey)
pC <- ggplot(C, aes(x = duzey)) +
  geom_col(aes(y = gercek, fill = "Gerçek gruplar (Braak 6 / Braak 2)"), width = 0.45, position = position_nudge(x = -0.25)) +
  geom_linerange(aes(ymin = rast_min, ymax = rast_max, colour = "Rastgele gruplar (aralık)"),
                 linewidth = 3, position = position_nudge(x = 0.25)) +
  geom_point(data = data.frame(duzey = factor("Donör düzeyi", levels = C$duzey), y = 195), aes(y = y),
             colour = "#B22222", size = 3, position = position_nudge(x = 0.25)) +
  annotate("text", x = 2.25, y = 195, label = "  tek deneme: 195 (SFG4 çıkarılınca 12)", hjust = 0, size = 3.4) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(0, 3, 10, 41, 100, 1000, 4575)) +
  scale_fill_manual(values = c("Gerçek gruplar (Braak 6 / Braak 2)" = "#0072B2"), name = NULL) +
  scale_colour_manual(values = c("Rastgele gruplar (aralık)" = "#E69F00"), name = NULL) +
  labs(x = NULL, y = "Anlamlı gen sayısı (padj < 0,05), logaritmik ölçek",
       title = "Astrositler, ikinci veri seti: gruplar rastgele atandığında") +
  coord_cartesian(clip = "off") + theme_bw(base_size = 13) +
  theme(legend.position = "bottom", plot.margin = margin(5, 120, 5, 5))
ggsave(paste0(d2, "Fig_cekirdek_vs_donor.png"), pC, width = 8.5, height = 5, dpi = 300)
message("Bitti: Fig_SLC1A2_orman.png, Fig_noron_duzeltme_ds1_yeni.png, Fig_cekirdek_vs_donor.png -> ", d2)
