# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("/mnt/home/lixuehan/Pyscienic/Projects/V3_pysceinic_tumor/")
current_directory <- getwd()
print(current_directory)



# Subset only tumor cells  -------------------------------------------------


sce.celltype <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/03_Cell_type/sce_celltype_annotated.rds")
table(sce.celltype$cell_type)

# Subset only Tumor cells
sce.tumor <- subset(sce.celltype, subset = cell_type == "Tumor cells")

# Check the result
cat("Original dataset:\n")
print(table(sce.celltype$cell_type))

cat("\nTumor subset:\n")
cat("Tumor cells:", ncol(sce.tumor), "\n")
cat("Other cell types removed:", ncol(sce.celltype) - ncol(sce.tumor), "\n")

# Verify
cat("\nCell types in subset:\n")
print(table(sce.tumor$cell_type))
# Tumor cells
# 68144



# ...Sample cell number to 7000 -------------------------------------------
source("/mnt/home/lixuehan/Functions/subset_seurat_proportional.R")

cat("Creating proportional subset with all clusters...\n")
sce.subset <- subset_seurat_proportional(seurat_obj = sce.tumor,
                                         target_cells = 7000)

# Save the subset to current directory
saveRDS(sce.subset, "subset_tumor_7000.rds")
cat("Saved tumor subset to: subset_tumor_7000.rds\n")
cat("File size:", file.size("subset_tumor_7000.rds"), "bytes\n")





# Convert the seurat into csv file ======
library(SeuratData)
# Write the count matrix from your Seurat object for pySCENIC

# For Seurat v5 with Assay5, use 'layers' instead of 'counts'
# Define output path
output_path <- "/mnt/home/lixuehan/Pyscienic/Projects/V3_pysceinic_tumor/"

# Write the count matrix from your Seurat object for pySCENIC
write.csv(t(as.matrix(sce.subset[["RNA"]]$counts)), file = paste0(output_path, "for.scenic.data.csv"))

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
