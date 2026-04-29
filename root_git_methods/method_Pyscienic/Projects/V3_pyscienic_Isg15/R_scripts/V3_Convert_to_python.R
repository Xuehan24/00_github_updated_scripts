# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("/mnt/home/lixuehan/Pyscienic/Projects/V3_pyscienic_Isg15/")
current_directory <- getwd()
print(current_directory)

sce.isg15 <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/04_Macro/sce.isg15.rds")

# Convert the seurat into csv file ======
library(SeuratData)
# Write the count matrix from your Seurat object for pySCENIC

# For Seurat v5 with Assay5, use 'layers' instead of 'counts'
# Define output path
output_path <- "/mnt/home/lixuehan/Pyscienic/Projects/V3_pyscienic_Isg15/"

# Write the count matrix from your Seurat object for pySCENIC
write.csv(t(as.matrix(sce.isg15[["RNA"]]$counts)), file = paste0(output_path, "for.scenic.data.csv"))

# Check if file exists
file.exists(paste0(output_path, "for.scenic.data.csv"))

# List files in the directory to confirm
list.files(output_path)

library(SCopeLoomR) 
# Read the data matrix
data_matrix <- read.csv(file.path(output_path, "for.scenic.data.csv"), row.names = 1)

count_matrix <- t(as.matrix(data_matrix))

# Build loom file in the output path
build_loom(file.path(output_path, "sample_correct.loom"),
           dgem = count_matrix,
           title = "SCENIC_analysis",
           genome = "mm10")


loom_file <- file.path(output_path, "sample_correct.loom")

# Check if file exists and get file info
file.exists(loom_file)
file.info(loom_file)
