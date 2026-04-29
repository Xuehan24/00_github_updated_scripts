# PLOT DENSITY
# Set the directory====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("/mnt/home/lixuehan/Cleaned_toolkit/PLOT_UMAP_TSNE/")
current_directory <- getwd()
print(current_directory)


# Load the example seurat object 
sce.example <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/ANALYSIS/03_Macrophages/sce_macrophages_subcelltype_annotated.rds")
sce <- sce.example

library(Nebulosa)

# 绘制一个基因PTPRC
p1 <- plot_density(sce, c("Ptprc"),size = 0.3)
p1


# 同时绘制多个基因
p3 <- plot_density(sce, c("CDKN2A","CDKN2B"),size = 0.3)
p3