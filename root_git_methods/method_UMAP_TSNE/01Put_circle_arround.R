# Prettier dimension plot ===================
# Put circle around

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

# Get the same Reduction using seed
pc.nums = 30
sce <- RunUMAP(sce, reduction="harmony", dims=1:pc.nums, seed.use = 42)
sce <- RunTSNE(sce, reduction="harmony", dims=1:pc.nums, seed.use = 42)

#Download====
## 使用西湖大学的 Bioconductor镜像
# options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
# options("repos"=c(CRAN="https://mirrors.westlake.edu.cn/CRAN/"))
# 安装
# remotes::install_github("alserglab/mascarade")

#Load Libraries====
library(Seurat)
library(SeuratData)
library(mascarade)
library(tidyverse)
library(Seurat)
library(data.table)

# Your color palette====
cluster_colors <- c(
  "C1qa_TAM" = "#89c8e8",              # Blue
  "Il1b_TAM" = "#03c04a",              # Green
  "Sema3a_TAM" = "#caa2f4",            # Purple
  "Isg15_TAM" = "#98d3b8",             # Mint Green
  "Proliferating_Cells" = "#ffc1cc",   # Pink
  "S100a8_TAM" = "#8acc72",            # Light Green
  "SMC" = "#E98DA9"                    # Dark Pink
)

# Change the UMAP info into dataframe 
table(sce$cell_type)
table(Idents(sce))

# Change the cell_type to the column have your aimed cell type ====
df <- FetchData(object=sce, vars=c("umap_1","umap_2","seurat_clusters","cell_type"))
head(df)
str(df)
dim(df)

maskTable <- generateMask( dims=df[,1:2], cluster=df$cell_type, minDensity = 1.5,smoothSigma = 0.05 )
class(maskTable)
dim(maskTable)
head(maskTable)


# linewidth=0.3：控制加的线粗细
# linetype = 2：控制加的线类型，虚线、实线等，2为虚线
p <- ggplot(df, aes(x=umap_1, y=umap_2)) + 
  geom_point(aes(color=cell_type), size = 0.05) + 
  geom_path(data=maskTable, aes(group=group), linewidth=0.3, linetype = 2) +
  scale_color_manual(values = cluster_colors) +  # Add this line for custom colors
  coord_fixed() + 
  theme_classic()

p

# 再优化一下，加上细胞亚群 cluster 标签：
## 文章中的
head(maskTable)

p1 <- DimPlot(sce, reduction = "umap", group.by = "cell_type", label = T) + 
  scale_color_manual(values = cluster_colors) +  # Add custom colors to Seurat plot
  ggtitle("cell_type")
p1

table(sce$cell_type)
# C1qa_TAM            Il1b_TAM          Sema3a_TAM           Isg15_TAM Proliferating_Cells 
# 18068               12994                2982                1240                 708 
# S100a8_TAM 
# 278


p1 <- DimPlot(sce, reduction = "umap", group.by = "cell_type", label = T) + 
  scale_color_manual(values = cluster_colors) +  # Add custom colors to Seurat plot
  ggtitle("Cell Type")  # Change title to "Cell Type"
p1

#all clusters Annotate====
plots <- lapply(p1, `+`,
                list(
                  geom_path(data=maskTable,  # Remove the subsetting to include ALL clusters
                            aes(x=umap_1, y=umap_2, group=group), linewidth=0.3, linetype = 2),
                  # so that borders aren't cropped:
                  scale_x_continuous(expand = expansion(mult = 0.05)),
                  scale_y_continuous(expand = expansion(mult = 0.05)),
                  scale_color_manual(values = cluster_colors)  # Ensure colors are applied
                ) 
)

patchwork::wrap_plots(plots)

# selected clusters Annotate====
plots <- lapply(p1, `+`,
                list(
                  geom_path(data=maskTable[cluster=="Isg15_TAM" | cluster=="C1qa_TAM"| cluster=="Sema3a_TAM"], 
                            aes(x=umap_1, y=umap_2, group=group), linewidth=0.3, linetype = 2),
                  # so that borders aren't cropped:
                  scale_x_continuous(expand = expansion(mult = 0.05)),
                  scale_y_continuous(expand = expansion(mult = 0.05)),
                  scale_color_manual(values = cluster_colors)  # Ensure colors are applied
                ) 
)

patchwork::wrap_plots(plots)
