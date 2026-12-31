# sessionInfo
# Kaynak: RStudio komut geçmişi (satır 502-506). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

d2 <- "C:/Users/Home/Desktop/ad_project/"
writeLines(capture.output(sessionInfo()), paste0(d2, "sessionInfo.txt"))
cat(readLines(paste0(d2, "sessionInfo.txt")), sep = "\n")
f <- list.files(d2, pattern = "\\.(png|csv|txt|R|rds)$", ignore.case = TRUE)
cat("\nФайлов:", length(f), "\n"); print(f)
