# Set 2: boş damla profili, nöronal gen payı, glial nöronal skor ile ilişki, Şekil 3
# Kaynak: RStudio komut geçmişi (satır 256-343). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

library(Seurat); library(Matrix)
d2 <- "C:/Users/Home/Desktop/ad_project/"
f <- list.files(paste0(d2, "GSE147528_SFG"), pattern = "h5$", full.names = TRUE)
print(basename(f))
print(readRDS(paste0(d2, "GSE147528_sample_table.rds")))
x <- Read10X_h5(f[1])
if (is.list(x)) x <- x[[1]]
u <- Matrix::colSums(x)
cat("баркодов:", ncol(x), "| генов:", nrow(x), "\n")
print(table(cut(u, c(0, 1, 5, 10, 20, 50, 100, 200, 500, Inf), right = TRUE)))
rm(x); invisible(gc())
tab <- readRDS(paste0(d2, "GSE147528_sample_table.rds"))
neuro_g <- c("SNAP25","RBFOX3","SYT1","NEFL","MAP2","SNCB","VSNL1","GNG3")
ambA <- ambB <- list(); nbar <- list()
for (i in seq_len(nrow(tab))) {
s <- tab$sample[i]
cat("читаю", s, "...\n")
x <- Read10X_h5(tab$file[i])
if (is.list(x)) x <- x[[1]]
u <- Matrix::colSums(x)
iA <- which(u > 10 & u <= 100); iB <- which(u > 100 & u <= 200)
ambA[[s]] <- Matrix::rowSums(x[, iA, drop = FALSE])
ambB[[s]] <- Matrix::rowSums(x[, iB, drop = FALSE])
nbar[[s]] <- c(nA = length(iA), nB = length(iB))
rm(x, u); invisible(gc())
}
ambA <- do.call(cbind, ambA); ambB <- do.call(cbind, ambB)
saveRDS(list(ambA = ambA, ambB = ambB, nbar = nbar),
paste0(d2, "ambient_profiles_GSE147528.rds"))
frac <- function(m) round(1e4 * colSums(m[intersect(neuro_g, rownames(m)), , drop = FALSE]) / colSums(m), 1)
print(data.frame(sample = tab$sample, braak = tab$braak, batch = tab$batch,
neuro_per10k_A = frac(ambA)[tab$sample], neuro_per10k_B = frac(ambB)[tab$sample],
n_barcodes_A = sapply(nbar, "[", "nA")[tab$sample]), row.names = FALSE)
dl <- readRDS(paste0(d2, "GSE147528_SFG_donor_level_results.rds"))
print(names(dl)); print(head(dl$res_neuro, 3)); print(head(dl$neuron_share, 3))
amb <- data.frame(sample = tab$sample, A = frac(ambA)[tab$sample], B = frac(ambB)[tab$sample])
rn <- merge(dl$res_neuro, amb, by = "sample")
print(rn[order(rn$celltype, rn$sample), ], row.names = FALSE)
for (ct in unique(rn$celltype)) {
d <- rn[rn$celltype == ct, ]
cat(ct, "| n =", nrow(d),
"| rho (A) =", round(cor(d$score, d$A, method = "spearman"), 2),
"| rho (B) =", round(cor(d$score, d$B, method = "spearman"), 2), "\n")
}
saveRDS(rn, paste0(d2, "ambient_vs_glia_neuro_score_GSE147528.rds"))
rn30 <- rn[rn$n_cells >= 30, ]
for (ct in unique(rn30$celltype)) {
d <- rn30[rn30$celltype == ct, ]
cat(ct, "(>=30 ядер) | n =", nrow(d),
"| rho (A) =", round(cor(d$score, d$A, method = "spearman"), 2),
"| rho (B) =", round(cor(d$score, d$B, method = "spearman"), 2), "\n")
}
ns <- merge(dl$neuron_share, amb, by = "sample")
cat("доля нейронов vs фон | n =", nrow(ns),
"| rho (A) =", round(cor(ns$neuron_share, ns$A, method = "spearman"), 2),
"| rho (B) =", round(cor(ns$neuron_share, ns$B, method = "spearman"), 2), "\n")
library(ggplot2)
rn30$celltype <- factor(rn30$celltype, levels = c("Ast", "Oli", "Mic"),
labels = c("Astrosit", "Oligodendrosit", "Mikroglia"))
p_amb <- ggplot(rn30, aes(A, score)) +
geom_point(size = 2) + geom_text(aes(label = sample), vjust = -0.8, size = 3) +
facet_wrap(~ celltype, scales = "free_y") +
labs(x = "Ortam RNA'sında nöronal gen payı (10 000 UMI başına)", y = "Glial nöronal skor") +
theme_bw()
print(p_amb)
ggsave(paste0(d2, "Fig_ambient_vs_glia_score.png"), p_amb, width = 10, height = 4, dpi = 300)
library(ggplot2); library(tidyr)
rl <- tidyr::pivot_longer(rn30, c(A, B), names_to = "variant", values_to = "ambient")
rl$variant <- factor(rl$variant, levels = c("A", "B"),
labels = c("Boş damlalar: 11–100 UMI", "Boş damlalar: 101–200 UMI"))
p_amb2 <- ggplot(rl, aes(ambient, score)) +
geom_point(size = 2) + geom_text(aes(label = sample), vjust = -0.8, size = 2.8) +
scale_x_continuous(expand = expansion(mult = 0.12)) +
facet_grid(variant ~ celltype, scales = "free") +
labs(x = "Ortam RNA'sında nöronal gen payı (10 000 UMI başına)", y = "Glial nöronal skor") +
theme_bw()
print(p_amb2)
ggsave(paste0(d2, "Fig_ambient_vs_glia_score_v2.png"), p_amb2, width = 10, height = 6, dpi = 300)
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
p_amb3 <- ggplot(rl, aes(ambient, score)) +
geom_point(size = 2) + ggrepel::geom_text_repel(aes(label = sample), size = 2.8, max.overlaps = Inf) +
scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
facet_grid(variant ~ celltype, scales = "free") +
labs(x = "Ortam RNA'sında nöronal gen payı (10 000 UMI başına)", y = "Glial nöronal skor") +
theme_bw()
print(p_amb3)
ggsave(paste0(d2, "Fig_ambient_vs_glia_score_v3.png"), p_amb3, width = 10, height = 6, dpi = 300)
