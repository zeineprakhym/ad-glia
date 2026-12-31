# GSE147528 (Set 2): indirme, SFG örneklerinin ayıklanması, Seurat nesnesi
# Kaynak: RStudio komut geçmişi (satır 358-460). HAM taslak: denemeler/hatalar içerebilir; son sürümde temizlenecek.

dir <- "C:/Users/Home/Documents/ad_project"
options(timeout = 1800)
# 1. описание образцов (маленький файл)
sm_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147528/matrix/GSE147528_series_matrix.txt.gz"
sm_file <- file.path(dir, "GSE147528_series_matrix.txt.gz")
download.file(sm_url, sm_file, mode = "wb")
lines <- readLines(gzfile(sm_file))
keep <- grep("^!Sample_title|^!Sample_geo_accession|^!Sample_characteristics_ch1|^!Sample_supplementary_file_1",
lines, value = TRUE)
cat(keep, sep = "\n")
# 2. архив с матрицами (539 МБ)
tar_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147528/suppl/GSE147528_RAW.tar"
tar_file <- file.path(dir, "GSE147528_RAW.tar")
download.file(tar_url, tar_file, mode = "wb")
f <- "C:/Users/Home/Documents/ad_project/GSE147528_RAW.tar"
file.exists(f)      # TRUE, если файл есть
file.remove(f)      # TRUE, если удалился
file.exists(f)      # теперь должно быть FALSE
f <- "C:/Users/Home/Documents/ad_project/GSE147528_RAW.tar"
file.exists(f)      # TRUE, если файл есть
file.remove(f)      # TRUE, если удалился
file.exists(f)      # теперь должно быть FALSE
list.files("C:/Users/Home/Documents/ad_project/GSE147528_SFG")
# 1. существует ли папка
dir.exists("C:/Users/Home/Documents/ad_project/GSE147528_SFG")
# 2. что лежит в ad_project
list.files("C:/Users/Home/Documents/ad_project")
# 3. что лежит в Загрузках (ищем файлы этого набора)
list.files("C:/Users/Home/Downloads", pattern = "GSE147528|GSM44|SFG|\\.tar$|\\.h5$", ignore.case = TRUE)
f <- file.choose()
f
dirname(f)
list.files(dirname(f))
tar_file <- "C:/Users/Home/Desktop/ad_project/GSE147528_RAW.tar"
# 1. размер: целый файл должен весить 565186560 байт
file.size(tar_file)
# 2. что внутри
tar_list <- untar(tar_file, list = TRUE)
tar_list
# 3. только SFG
sfg <- grep("SFG", tar_list, value = TRUE)
sfg
length(sfg)
# 4. распаковываем только их
dest <- "C:/Users/Home/Desktop/ad_project/GSE147528_SFG"
dir.create(dest, showWarnings = FALSE)
untar(tar_file, files = sfg, exdir = dest)
list.files(dest)
file.size(file.path(dest, list.files(dest)))
sm_file <- "C:/Users/Home/Documents/ad_project/GSE147528_series_matrix.txt.gz"
lines <- readLines(gzfile(sm_file))
keep <- grep("^!Sample_title|^!Sample_geo_accession|^!Sample_characteristics_ch1",
lines, value = TRUE)
cat(keep, sep = "\n")
library(Seurat); library(Matrix)
# пакет hdf5r нужен для чтения .h5; если спросит про обновления, отвечай n
if (!requireNamespace("hdf5r", quietly = TRUE)) install.packages("hdf5r")
dest <- "C:/Users/Home/Desktop/ad_project/GSE147528_SFG"
files <- list.files(dest, pattern = "\\.h5$", full.names = TRUE)
names(files) <- sub(".*_(SFG[0-9]+)_raw.*", "\\1", basename(files))
names(files)
# таблица образцов (из описания GEO)
samples <- data.frame(
sample = c("SFG1","SFG2","SFG3","SFG4","SFG5","SFG6","SFG7","SFG8","SFG9","SFG10"),
braak  = c(0,0,0,2,2,2,2,6,6,6),
batch  = c("C","C","C","C","A","D","D","B","A","D"),
age    = c(50,60,71,72,77,87,91,72,82,82),
stringsAsFactors = FALSE
)
samples$file <- files[samples$sample]
print(samples[, c("sample","braak","batch","age")])
saveRDS(samples, "C:/Users/Home/Desktop/ad_project/GSE147528_sample_table.rds")
# пробная загрузка самого маленького файла (SFG7)
x <- Read10X_h5(files["SFG7"])
class(x)
dim(x)
umi <- Matrix::colSums(x)
summary(umi)
c(umi_ge_500 = sum(umi >= 500), umi_ge_1000 = sum(umi >= 1000))
library(Seurat); library(Matrix)
options(Seurat.object.assay.version = "v3")
samples <- readRDS("C:/Users/Home/Desktop/ad_project/GSE147528_sample_table.rds")
obj_list <- list()
for (i in seq_len(nrow(samples))) {
s <- samples$sample[i]
x <- Read10X_h5(samples$file[i])
umi <- Matrix::colSums(x)
x <- x[, umi >= 500, drop = FALSE]
colnames(x) <- paste0(s, "_", colnames(x))
obj_list[[s]] <- CreateSeuratObject(x, project = s, min.features = 200)
obj_list[[s]]$sample <- s
message(s, ": ", ncol(obj_list[[s]]), " ядер")
rm(x, umi); gc(verbose = FALSE)
}
obj <- merge(obj_list[[1]], y = obj_list[-1])
rm(obj_list); gc(verbose = FALSE)
# метаданные образцов
idx <- match(obj$sample, samples$sample)
obj$braak <- samples$braak[idx]
obj$batch <- samples$batch[idx]
obj$age   <- samples$age[idx]
obj$stage <- factor(paste0("Braak", obj$braak), levels = c("Braak0","Braak2","Braak6"))
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
