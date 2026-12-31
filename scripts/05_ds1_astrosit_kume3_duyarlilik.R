# Set 1 astrosit: küme 3 dahil/hariç duyarlılık (run_de_ast fonksiyonunun başı kayıtta eksik)
# Kaynak: RStudio komut geçmişi (satır 1-16). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

print(summary(r, alpha = 0.05))
print(as.data.frame(r[intersect(genes_chk, rownames(r)), c("log2FoldChange", "padj")]))
r
}
rA <- run_de_ast(colnames(ast_all)[ast_all$seurat_clusters != 3], "A: без кластера 3")
library(Seurat)
rA <- run_de_ast(colnames(ast_all)[ast_all$seurat_clusters != 3], "A: без кластера 3")
print(table(ast_all$atscore, useNA = "ifany"))
ast_all$atscore <- c("A-T-" = "Normal", "A+T-" = "PathAging", "A+T+" = "AD")[as.character(ast_all$atscore)]
ast_all$atscore <- unname(c("A-T-" = "Normal", "A+T-" = "PathAging", "A+T+" = "AD")[as.character(ast_all$atscore)])
print(table(ast_all$atscore, useNA = "ifany"))   # проверка: три группы, без NA
rA <- run_de_ast(colnames(ast_all)[ast_all$seurat_clusters != 3], "A: без кластера 3")
rB <- run_de_ast(colnames(ast_all), "Б: с кластером 3")
sigA <- rownames(rA)[which(rA$padj < 0.05)]; sigB <- rownames(rB)[which(rB$padj < 0.05)]
cat("значимых без кл.3:", length(sigA), "| с кл.3:", length(sigB), "| общих:", length(intersect(sigA, sigB)), "\n")
saveRDS(list(A = rA, B = rB), "C:/Users/Home/Desktop/ad_project/astro_sensitivity_cluster3.rds")
