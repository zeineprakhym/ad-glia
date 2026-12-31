# Seçili genlerin donör düzeyinde ifadesi (log2 CPM)
# Kaynak: RStudio komut geçmişi (satır 401-452). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

library(ggplot2); library(dplyr)
d2 <- "C:/Users/Home/Desktop/ad_project/"
p1 <- readRDS(paste0(d2, "pseudobulk_ds1.rds"))
p2 <- readRDS(paste0(d2, "pseudobulk_ds2.rds"))
p3 <- readRDS(paste0(d2, "pseudobulk_ds3.rds"))
genes <- list(Ast = c("SLC1A2","GFAP","HSPB1"),
Oli = c("CEND1","SNAP25"),
Mic = c("APOE","CD163","TREM2"))
ct_tr <- c(Ast="Astrosit", Oli="Oligodendrosit", Mic="Mikroglia")
one <- function(cnt, id, grp, n, dsname, ct) {
cpm <- t(t(cnt) / colSums(cnt)) * 1e6
g <- intersect(genes[[ct]], rownames(cnt))
if (!length(g)) return(NULL)
do.call(rbind, lapply(g, function(x)
data.frame(dataset = dsname, celltype = ct_tr[ct], gene = x,
donor = id, group = grp, n_nuclei = n,
expr = log2(cpm[x, ] + 1))))
}
out <- list()
for (ct in c("Ast","Oli","Mic")) {
a <- p1[[ct]]
g1 <- unname(c("A-T-"="Kontrol","A+T-"="Ara","A+T+"="AD")[as.character(a$meta$atscore)])
g1[is.na(g1)] <- unname(c(Normal="Kontrol", PathAging="Ara", AD="AD")[as.character(a$meta$atscore)][is.na(g1)])
out[[paste0("1",ct)]] <- one(a$counts, a$meta$sampleID, g1, a$meta$n_cells, "Set 1 (DLPFC)", ct)
b <- p2[[ct]]; keep <- b$meta$stage %in% c("Braak2","Braak6","Braak 2","Braak 6", "2","6") | TRUE
g2 <- b$meta$stage
out[[paste0("2",ct)]] <- one(b$counts, b$meta$sample, g2, b$meta$n_nuclei, "Set 2 (SFG)", ct)
c3 <- p3[[ct]]
out[[paste0("3",ct)]] <- one(c3$counts, c3$meta$library, c3$meta$diagnosis, c3$meta$n_nuclei, "Set 3 (EC)", ct)
}
long <- do.call(rbind, out)
print(table(long$dataset, long$group))
saveRDS(long, paste0(d2, "expr_long_selected_genes.rds"))
library(ggplot2)
long <- readRDS(paste0(d2, "expr_long_selected_genes.rds"))
lab <- c(Kontrol="Kontrol", Ara="Ara", AD="AD", ct="Kontrol",
Braak0="Braak 0", Braak2="Braak 2", Braak6="Braak 6")
long$grp <- lab[long$group]
long$grp[long$dataset == "Set 1 (DLPFC)"] <- c(Kontrol="A-T-", Ara="A+T-", AD="A+T+")[long$group[long$dataset == "Set 1 (DLPFC)"]]
long$grp <- factor(long$grp, levels = c("A-T-","A+T-","A+T+","Kontrol","AD","Braak 0","Braak 2","Braak 6"))
long$dataset <- factor(long$dataset, levels = c("Set 1 (DLPFC)","Set 2 (SFG)","Set 3 (EC)"))
for (ct in unique(long$celltype)) {
d <- droplevels(subset(long, celltype == ct))
p <- ggplot(d, aes(grp, expr)) +
geom_jitter(width = 0.12, height = 0, size = 2, alpha = 0.8) +
stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3) +
facet_grid(gene ~ dataset, scales = "free", space = "free_x") +
labs(x = NULL, y = "log2(CPM + 1), donör düzeyinde", title = ct) +
theme_bw()
print(p)
ggsave(paste0(d2, "Fig_genes_", ct, ".png"), p, width = 9, height = 2.2 * length(unique(d$gene)) + 1, dpi = 300)
}
