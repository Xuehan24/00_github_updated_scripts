# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("/mnt/home/lixuehan/Pyscienic/Projects/Isg15_pysceinic_V2/")
current_directory <- getwd()
print(current_directory)


sce.macro <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V2_Analysis/05_Macrophages/macrophage_subtype_annotated.rds")
table(sce.macro$cell_type, sce.macro$type)


# Subset all Isg15_Macrophages cells
isg15_cells <- subset(sce.macro, cell_type == "Isg15_Macrophages")

# Check the result
cat("Isg15_Macrophages subset:\n")
print(isg15_cells)
cat("\nCell count by type:\n")
print(table(isg15_cells$type))

saveRDS(isg15_cells, file = "isg15_macrophages_subset.rds")


# Convert the seurat into csv file ======
library(SeuratData)
# Write the count matrix from your Seurat object for pySCENIC

# For Seurat v5 with Assay5, use 'layers' instead of 'counts'
# Define output path
output_path <- "/mnt/home/lixuehan/Pyscienic/Projects/Isg15_pysceinic_V2/"

# Write the count matrix from your Seurat object for pySCENIC
write.csv(t(as.matrix(isg15_cells[["RNA"]]$counts)), file = paste0(output_path, "for.scenic.data.csv"))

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
