# ----------------------------------------------------------# 
# Step 1: Check PySCENIC output==============
# ----------------------------------------------------------# 
cat("=== STEP 1: Checking PySCENIC output ===\n")

# Set working directory
setwd("/mnt/home/lixuehan/Pyscienic/Projects/V3_pyscienic_Isg15/")
output_dir <- "pyscenic_full_output"

cat("Output directory:", output_dir, "\n")
cat("Files available:\n")
print(list.files(output_dir))

# Check file sizes
cat("\nFile sizes:\n")
for(file in list.files(output_dir, full.names = TRUE)) {
  size <- file.info(file)$size
  cat(sprintf("%-30s: %s\n", basename(file), 
              format(size, big.mark = ",", scientific = FALSE)))
}

# Load required libraries
cat("\nLoading required libraries...\n")
library(hdf5r)
library(Seurat)
library(ggplot2)

# First, let's check the regulon file
cat("\n--- Checking regulon file (reg_full.csv) ---\n")
reg_file <- file.path(output_dir, "reg_full.csv")
if(file.exists(reg_file)) {
  # Read first few lines to understand structure
  reg_lines <- readLines(reg_file, n = 15)
  cat("First 15 lines of regulon file:\n")
  for(i in 1:length(reg_lines)) {
    cat(sprintf("Line %2d: %s\n", i, substr(reg_lines[i], 1, 80)))
  }
  
  # Count number of regulons
  total_lines <- length(readLines(reg_file))
  cat("\nTotal lines in file:", total_lines, "\n")
  # First 3 lines are headers, so regulons start from line 4
  num_regulons <- total_lines - 3
  cat("Estimated number of regulons:", num_regulons, "\n")
}


#Now we have:

# 1368 regulons identified (much better than just 1!)
# AUC matrix in out_SCENIC_full.loom
# Regulon information in reg_full.csv

# ----------------------------------------------------------# 
# Step 2: Load your Seurat object===========
# ----------------------------------------------------------# 
# Step 2: Load your Seurat object
cat("\n=== STEP 2: Loading Seurat object ===\n")

# Load the Seurat object (using the path you provided)
seurat_path <- "/mnt/home/lixuehan/Pyscienic/Projects/Isg15_pysceinic_V2/isg15_macrophages_subset.rds"

cat("Loading Seurat object from:", seurat_path, "\n")

tryCatch({
  sce <- readRDS(seurat_path)
  
  cat("\nSeurat object loaded successfully!\n")
  cat("  Cells:", ncol(sce), "\n")
  cat("  Genes:", nrow(sce), "\n")
  
  # Check metadata columns
  cat("\nMetadata columns:\n")
  print(colnames(sce@meta.data))
  
  # Check for treatment/type information
  if("type" %in% colnames(sce@meta.data)) {
    cat("\nTreatment types:\n")
    print(table(sce$type))
  } else {
    cat("\n'type' column not found. Looking for treatment information...\n")
    # Check for other possible column names
    possible_cols <- c("treatment", "Treatment", "group", "Group", "condition", "Condition")
    found <- FALSE
    for(col in possible_cols) {
      if(col %in% colnames(sce@meta.data)) {
        cat(paste("Found column:", col, "\n"))
        cat("Values:", paste(unique(sce@meta.data[, col])[1:5], collapse = ", "), "...\n")
        found <- TRUE
        break
      }
    }
    if(!found) {
      cat("No treatment/type column found in metadata.\n")
    }
  }
  
  # Check for cell type annotations
  cat("\nLooking for cell type annotations...\n")
  possible_celltype_cols <- c("celltype", "CellType", "cluster", "Cluster", "annotation", "Annotation", "subcelltype")
  for(col in possible_celltype_cols) {
    if(col %in% colnames(sce@meta.data)) {
      cat(paste("Found cell type column:", col, "\n"))
      cat("Number of unique values:", length(unique(sce@meta.data[, col])), "\n")
      cat("First few values:", paste(head(unique(sce@meta.data[, col]), 5), collapse = ", "), "\n")
      break
    }
  }
  
}, error = function(e) {
  cat("Error loading Seurat object:", e$message, "\n")
})


# 4 treatment groups: NC, Bi_PD1, RT_PD1, RT_Bi_PD1
# 
# Total cells: 222 + 477 + 225 + 102 = 1026 cells (matches PySCENIC output!)

# ----------------------------------------------------------# 
# Step 3: Read AUC matrix from loom file==============
# ----------------------------------------------------------# 
# Step 3: Read AUC matrix from loom file
cat("\n=== STEP 3: Reading AUC matrix from loom file ===\n")

library(hdf5r)

loom_file <- file.path(output_dir, "out_SCENIC_full.loom")


tryCatch({
  # Open the loom file
  h5file <- H5File$new(loom_file, mode = "r")
  cat("Successfully opened:", loom_file, "\n")
  
  # Check what's available
  cat("\nChecking file structure...\n")
  
  # Check for RegulonsAUC in column attributes
  if(h5file$exists("/col_attrs/RegulonsAUC")) {
    cat("Found /col_attrs/RegulonsAUC\n")
    
    # Read the RegulonsAUC dataset
    regulons_auc <- h5file[["/col_attrs/RegulonsAUC"]]
    cat("RegulonsAUC dimensions:", paste(regulons_auc$dims, collapse = " × "), "\n")
    
    # Read the data
    auc_data <- regulons_auc$read()
    cat("Data type:", class(auc_data), "\n")
    
    # Check if it's a data frame or matrix
    if(inherits(auc_data, "data.frame")) {
      cat("Data frame with", ncol(auc_data), "columns (regulons) and", nrow(auc_data), "rows (cells)\n")
      
      # Get cell names
      if(h5file$exists("/col_attrs/CellID")) {
        cell_names <- h5file[["/col_attrs/CellID"]]$read()
        cat("Cell names found:", length(cell_names), "\n")
        rownames(auc_data) <- cell_names
      }
      
      # Create AUC matrix (regulons × cells)
      auc_matrix <- t(as.matrix(auc_data))
      cat("AUC matrix created:", nrow(auc_matrix), "regulons ×", ncol(auc_matrix), "cells\n")
      
      # Get regulon names from column names
      regulon_names <- colnames(auc_data)
      cat("Number of regulons:", length(regulon_names), "\n")
      cat("First 5 regulons:", head(regulon_names, 5), "\n")
      
      rownames(auc_matrix) <- regulon_names
      colnames(auc_matrix) <- cell_names
      
      # Save for later use
      saveRDS(auc_matrix, file = file.path(output_dir, "auc_matrix.Rds"))
      cat("\nSaved AUC matrix as:", file.path(output_dir, "auc_matrix.Rds"), "\n")
      
    } else {
      cat("Unexpected data type. Structure:\n")
      print(str(auc_data))
    }
    
  } else {
    cat("/col_attrs/RegulonsAUC not found. Available datasets:\n")
    
    # List all datasets
    list_all <- function(name, obj) {
      if(inherits(obj, "H5D")) {
        cat(paste("  ", name, " [", paste(obj$dims, collapse = " × "), "]\n", sep = ""))
      }
    }
    h5file$visit(list_all)
  }
  
  h5file$close_all()
  cat("\nFile closed.\n")
  
}, error = function(e) {
  cat("Error:", e$message, "\n")
})
 
# ----------------------------------------------------------# 
# Step 4: Match cells between datasets==============
# ----------------------------------------------------------# 
# Step 4: Match cells between datasets
cat("\n=== STEP 4: Matching cells between datasets ===\n")

# Load the saved AUC matrix
auc_matrix_path <- file.path(output_dir, "auc_matrix.Rds")
auc_matrix <- readRDS(auc_matrix_path)

cat("AUC matrix dimensions:", dim(auc_matrix), "\n")
cat("First 5 regulons:", rownames(auc_matrix)[1:5], "\n")
cat("First 5 cells from AUC matrix:\n")
print(head(colnames(auc_matrix), 5))

cat("\nFirst 5 cells from Seurat object:\n")
print(head(colnames(sce), 5))

# Find common cells
common_cells <- intersect(colnames(auc_matrix), colnames(sce))
cat("\nCommon cells found:", length(common_cells), "\n")

if(length(common_cells) == 0) {
  cat("No common cells found! Checking cell name formats...\n")
  
  # Clean cell names (remove special characters)
  clean_auc_cells <- gsub("[^A-Za-z0-9_-]", "", colnames(auc_matrix))
  clean_seurat_cells <- gsub("[^A-Za-z0-9_-]", "", colnames(sce))
  
  common_clean <- intersect(clean_auc_cells, clean_seurat_cells)
  cat("Common cells after cleaning:", length(common_clean), "\n")
  
  if(length(common_clean) > 0) {
    # Update cell names
    colnames(auc_matrix) <- clean_auc_cells
    colnames(sce) <- clean_seurat_cells
    common_cells <- common_clean
  }
}

if(length(common_cells) > 0) {
  cat("\n✓ Successfully matched", length(common_cells), "cells\n")
  
  # Subset both objects to common cells
  auc_subset <- auc_matrix[, common_cells, drop = FALSE]
  sce_subset <- sce[, common_cells]
  
  cat("\nAfter subsetting:\n")
  cat("  AUC matrix:", dim(auc_subset), "\n")
  cat("  Seurat object:", dim(sce_subset), "\n")
  
  # Verify treatment information
  cat("\nTreatment distribution in matched cells:\n")
  print(table(sce_subset$type))
  
  # Save the matched datasets
  saveRDS(auc_subset, file = file.path(output_dir, "auc_matrix_matched.Rds"))
  saveRDS(sce_subset, file = file.path(output_dir, "seurat_matched.Rds"))
  
  cat("\nSaved matched datasets:\n")
  cat("  AUC matrix:", file.path(output_dir, "auc_matrix_matched.Rds"), "\n")
  cat("  Seurat object:", file.path(output_dir, "seurat_matched.Rds"), "\n")
  
} else {
  cat("\n✗ ERROR: Cannot match cells. Please check cell name formats.\n")
  cat("Sample AUC cell names:", head(colnames(auc_matrix), 3), "\n")
  cat("Sample Seurat cell names:", head(colnames(sce), 3), "\n")
}

# ----------------------------------------------------------# 
# Step 5: Calculate average regulon activity==============
# ----------------------------------------------------------# 
# Step 5: Calculate average regulon activity
cat("\n=== STEP 5: Calculating average regulon activity by treatment ===\n")

# Load matched datasets (if needed)
auc_matrix <- readRDS(file.path(output_dir, "auc_matrix_matched.Rds"))
sce <- readRDS(file.path(output_dir, "seurat_matched.Rds"))

# Get treatment information
treatments <- sce$type
treatment_levels <- unique(treatments)
cat("Treatment groups:", paste(treatment_levels, collapse = ", "), "\n")

# Calculate average activity for each regulon in each treatment
cat("\nCalculating average regulon activity...\n")

avg_activity <- matrix(NA, 
                       nrow = nrow(auc_matrix),
                       ncol = length(treatment_levels),
                       dimnames = list(rownames(auc_matrix), treatment_levels))

for(treatment in treatment_levels) {
  treatment_cells <- colnames(auc_matrix)[treatments == treatment]
  if(length(treatment_cells) > 0) {
    avg_activity[, treatment] <- rowMeans(auc_matrix[, treatment_cells, drop = FALSE], na.rm = TRUE)
  }
}

cat("\nAverage activity matrix dimensions:", dim(avg_activity), "\n")
cat("\nFirst 5 regulons × all treatments:\n")
print(avg_activity[1:5, ])

# Find most variable regulons across treatments
cat("\nFinding most variable regulons across treatments...\n")
regulon_variance <- apply(avg_activity, 1, sd, na.rm = TRUE)
top_variable <- names(sort(regulon_variance, decreasing = TRUE))[1:20]

cat("Top 20 most variable regulons:\n")
for(i in 1:length(top_variable)) {
  cat(sprintf("%2d. %-20s (SD: %.4f)\n", 
              i, top_variable[i], regulon_variance[top_variable[i]]))
}

# Save results
saveRDS(avg_activity, file = file.path(output_dir, "avg_regulon_activity.Rds"))
saveRDS(regulon_variance, file = file.path(output_dir, "regulon_variance.Rds"))

cat("\nSaved results:\n")
cat("  Average activity:", file.path(output_dir, "avg_regulon_activity.Rds"), "\n")
cat("  Regulon variance:", file.path(output_dir, "regulon_variance.Rds"), "\n")

# ----------------------------------------------------------# 
# Step 6: Heatmap with correct order and top 10=============
# ----------------------------------------------------------# 

cat("\n=== STEP 6: Creating heatmap (correct order, top 10) ===\n")

# Load libraries
library(ComplexHeatmap)
library(circlize)

# Create output folder
heatmap_dir <- file.path(output_dir, "heatmap_top10_correct_order")
dir.create(heatmap_dir, showWarnings = FALSE)
cat("Output folder:", heatmap_dir, "\n")

# Load data
avg_activity <- readRDS(file.path(output_dir, "avg_regulon_activity.Rds"))
regulon_variance <- readRDS(file.path(output_dir, "regulon_variance.Rds"))

# 1. Fix the column order
treatment_order <- c("NC", "Bi_PD1", "RT_PD1", "RT_Bi_PD1")
avg_activity_ordered <- avg_activity[, treatment_order, drop = FALSE]

# 2. Select top 10 regulons
top_n <- 10
top_regulons <- names(sort(regulon_variance, decreasing = TRUE))[1:top_n]
heatmap_data <- avg_activity_ordered[top_regulons, , drop = FALSE]

cat("\nTreatment order:", paste(colnames(heatmap_data), collapse = " → "), "\n")
cat("Top", top_n, "most variable regulons:\n")
for(i in 1:top_n) {
  cat(sprintf("%2d. %s\n", i, top_regulons[i]))
}

# 3. Save regulon list
gene_file <- file.path(heatmap_dir, "top10_regulons.txt")
write.table(top_regulons, gene_file, sep = "\t", quote = FALSE, 
            row.names = FALSE, col.names = FALSE)
cat("\nRegulon list saved:", basename(gene_file), "\n")

# 4. Create heatmap PDF
pdf_file <- file.path(heatmap_dir, "heatmap_top10.pdf")
pdf(pdf_file, width = 6, height = 7)

Heatmap(heatmap_data,
        name = "Activity",
        col = colorRamp2(c(min(heatmap_data), mean(range(heatmap_data)), max(heatmap_data)),
                         c("blue", "white", "red")),
        column_title = "Regulon Activity\nTop 10 Most Variable",
        column_order = treatment_order,  # Force column order
        row_title = "Regulons",
        show_row_names = TRUE,
        row_names_gp = gpar(fontsize = 9),
        column_names_gp = gpar(fontsize = 10),
        cluster_columns = FALSE,  # Don't cluster columns
        cluster_rows = TRUE)      # Cluster rows only

dev.off()

cat("\nHeatmap saved:", basename(pdf_file), "\n")
cat("Column order: NC → Bi_PD1 → RT_PD1 → RT_Bi_PD1\n")
cat("\nDone. Check folder:", heatmap_dir, "\n")



# ----------------------------------------------------------# 
# Step 7: Create heatmap with top 5 regulons only==============
# ----------------------------------------------------------# 
cat("\n=== STEP 7: Creating heatmap with top 5 regulons ===\n")

# Load libraries
library(ComplexHeatmap)
library(circlize)

# Create output folder
top5_dir <- file.path(output_dir, "top5_regulons")
dir.create(top5_dir, showWarnings = FALSE)
cat("Output folder:", top5_dir, "\n")

# Load data
avg_activity <- readRDS(file.path(output_dir, "avg_regulon_activity.Rds"))
regulon_variance <- readRDS(file.path(output_dir, "regulon_variance.Rds"))

# Select top 5 regulons only
top_n <- 5
top_regulons <- names(sort(regulon_variance, decreasing = TRUE))[1:top_n]
heatmap_data <- avg_activity[top_regulons, , drop = FALSE]

cat("\nTop 5 most variable regulons:\n")
for(i in 1:top_n) {
  cat(sprintf("%d. %s (variance: %.4f)\n", i, top_regulons[i], regulon_variance[top_regulons[i]]))
}

# 1. Save top 5 regulon list with details
gene_file <- file.path(top5_dir, "top5_regulons_details.txt")
gene_df <- data.frame(
  Rank = 1:top_n,
  Regulon = top_regulons,
  TF_Name = gsub("\\(\\+\\)", "", top_regulons),
  Variance = regulon_variance[top_regulons],
  NC = heatmap_data[, "NC"],
  Bi_PD1 = heatmap_data[, "Bi_PD1"],
  RT_PD1 = heatmap_data[, "RT_PD1"],
  RT_Bi_PD1 = heatmap_data[, "RT_Bi_PD1"]
)

write.table(gene_df, gene_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nRegulon details saved:", basename(gene_file), "\n")

# 2. Create heatmap PDF with top 5
pdf_file <- file.path(top5_dir, "heatmap_top5_regulons.pdf")
pdf(pdf_file, width = 6, height = 5)

Heatmap(heatmap_data,
        name = "Activity",
        col = colorRamp2(c(min(heatmap_data), mean(range(heatmap_data)), max(heatmap_data)),
                         c("blue", "white", "red")),
        column_title = "Top 5 Variable Regulons\n(4 Treatments)",
        row_title = "Regulons",
        show_row_names = TRUE,
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        cluster_columns = FALSE,
        cluster_rows = FALSE)

dev.off()

cat("Heatmap saved:", basename(pdf_file), "\n")
cat("\nDone. Check folder:", top5_dir, "\n")

# ----------------------------------------------------------# 
# Step 8: Compare RT_PD1 vs RT_Bi_PD1 only==============
# ----------------------------------------------------------# 

cat("\n=== STEP 8: Comparing RT_PD1 vs RT_Bi_PD1 ===\n")

# Create output folder
rt_comparison_dir <- file.path(output_dir, "RT_PD1_vs_RT_Bi_PD1")
dir.create(rt_comparison_dir, showWarnings = FALSE)
cat("Output folder:", rt_comparison_dir, "\n")

# Load data
avg_activity <- readRDS(file.path(output_dir, "avg_regulon_activity.Rds"))

# Extract only the two treatments
comparison_data <- avg_activity[, c("RT_PD1", "RT_Bi_PD1")]

# Calculate log2 fold change
log2_fc <- log2(comparison_data[, "RT_Bi_PD1"] / comparison_data[, "RT_PD1"])

# Find top 20 most differential regulons
top_n <- 20
top_regulons <- names(sort(abs(log2_fc), decreasing = TRUE))[1:top_n]
heatmap_data <- comparison_data[top_regulons, ]

cat("\nTop 10 differential regulons:\n")
for(i in 1:10) {
  tf <- gsub("\\(\\+\\)", "", top_regulons[i])
  cat(sprintf("%2d. %-15s Log2FC: %6.3f\n", i, tf, log2_fc[top_regulons[i]]))
}

# Save data
write.table(data.frame(
  Regulon = top_regulons,
  Log2FC = log2_fc[top_regulons],
  RT_PD1 = heatmap_data[, "RT_PD1"],
  RT_Bi_PD1 = heatmap_data[, "RT_Bi_PD1"]
), file.path(rt_comparison_dir, "RT_differential_regulons.txt"), 
sep = "\t", row.names = FALSE)

# Create PDF using pheatmap (simpler)
library(pheatmap)

pdf(file.path(rt_comparison_dir, "RT_comparison_heatmap.pdf"), width = 5, height = 7)

pheatmap(heatmap_data,
         main = "RT_PD1 vs RT_Bi_PD1\nRegulon Activity",
         color = colorRampPalette(c("blue", "white", "red"))(50),
         cluster_cols = FALSE,
         show_rownames = TRUE,
         fontsize_row = 8,
         fontsize_col = 10)

dev.off()

cat("\n✓ Heatmap created: RT_comparison_heatmap.pdf\n")
cat("✓ Data saved: RT_differential_regulons.txt\n")
cat("✓ Folder:", rt_comparison_dir, "\n")



# ----------------------------------------------------------# 
# Step 9: Simple RSS plot generation=============
# ----------------------------------------------------------# 

cat("\n=== STEP 9: Creating simple RSS plot ===\n")

# Create folder
rss_simple_dir <- file.path(output_dir, "RSS_simple")
dir.create(rss_simple_dir, showWarnings = FALSE)
cat("Output folder:", rss_simple_dir, "\n")

# Load packages
library(SCENIC)

# Load data
auc_matrix <- readRDS(file.path(output_dir, "auc_matrix_matched.Rds"))
sce <- readRDS(file.path(output_dir, "seurat_matched.Rds"))

# Create cellTypes
cellTypes <- data.frame(
  row.names = colnames(sce),
  celltype = sce$type
)

# Calculate RSS
rss <- calcRSS(AUC = auc_matrix, 
               cellAnnotation = cellTypes[colnames(auc_matrix), "celltype"])

rss <- na.omit(rss)

# Reorder treatments
treatment_order <- c("NC", "Bi_PD1", "RT_PD1", "RT_Bi_PD1")
rss_ordered <- rss[, treatment_order]

# Save regulon list
regulon_file <- file.path(rss_simple_dir, "rss_regulons.txt")
write.table(rownames(rss_ordered), regulon_file, sep = "\t", row.names = FALSE, col.names = FALSE)
cat("Regulon list saved:", basename(regulon_file), "\n")

# Create RSS plot
pdf(file.path(rss_simple_dir, "rss_plot.pdf"), width = 10, height = 8)
rssPlot <- plotRSS(rss_ordered)
print(rssPlot$plot)
dev.off()

cat("RSS plot saved:", file.path(rss_simple_dir, "rss_plot.pdf"), "\n")
cat("Done. Check folder:", rss_simple_dir, "\n")



# ----------------------------------------------------------# 
# Step 10: Combined violin plot with p-values=============
# ----------------------------------------------------------# 

cat("\n=== STEP 10: Creating combined violin plot ===\n")

# Load libraries
library(ggplot2)
library(ggpubr)
library(dplyr)

# Create folder
violin_dir <- file.path(output_dir, "violin_plots_final")
dir.create(violin_dir, showWarnings = FALSE)
cat("Output folder:", violin_dir, "\n")

# Load data
auc_matrix <- readRDS(file.path(output_dir, "auc_matrix_matched.Rds"))
sce <- readRDS(file.path(output_dir, "seurat_matched.Rds"))

# Regulons to plot
regulons <- c("Creb5(+)", "Atf3(+)", "Klf6(+)", "Maf(+)")
available_regulons <- regulons[regulons %in% rownames(auc_matrix)]
cat("Plotting regulons:", paste(available_regulons, collapse = ", "), "\n")

if(length(available_regulons) > 0) {
  # Prepare data
  plot_data <- data.frame()
  for(reg in available_regulons) {
    temp <- data.frame(
      Regulon = reg,
      Activity = auc_matrix[reg, ],
      Treatment = sce$type
    )
    plot_data <- rbind(plot_data, temp)
  }
  
  # Clean regulon names for display
  plot_data$Regulon_clean <- gsub("\\(\\+\\)", "", plot_data$Regulon)
  
  # Define comparisons (without NC vs RT_Bi_PD1)
  comparisons <- list(
    c("NC", "Bi_PD1"),
    c("Bi_PD1", "RT_PD1"),
    c("RT_PD1", "RT_Bi_PD1")
  )
  
  # Create combined plot with p-values
  cat("\nCreating combined plot with p-values...\n")
  
  p <- ggplot(plot_data, aes(x = Treatment, y = Activity, fill = Treatment)) +
    geom_violin(alpha = 0.7, trim = TRUE, width = 0.8) +
    geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
    facet_wrap(~ Regulon_clean, scales = "free_y", ncol = 2) +
    scale_fill_brewer(palette = "Set2") +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "none"
    ) +
    labs(
      title = "Regulon Activity Across Treatments",
      x = "Treatment Group",
      y = "AUC Score"
    ) +
    stat_compare_means(
      comparisons = comparisons,
      method = "wilcox.test",
      label = "p.format",
      size = 3,
      tip.length = 0.02
    )
  
  # Save PDF
  pdf(file.path(violin_dir, "violin_combined_with_pvalues.pdf"), width = 10, height = 8)
  print(p)
  dev.off()
  
  cat("✓ Combined plot saved: violin_combined_with_pvalues.pdf\n")
  
  # Also save individual plots
  for(reg in available_regulons) {
    reg_clean <- gsub("\\(\\+\\)", "", reg)
    reg_data <- plot_data[plot_data$Regulon == reg, ]
    
    p_ind <- ggplot(reg_data, aes(x = Treatment, y = Activity, fill = Treatment)) +
      geom_violin(alpha = 0.7, trim = TRUE) +
      geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
      scale_fill_brewer(palette = "Set2") +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(
        title = paste("Regulon:", reg_clean),
        x = "Treatment",
        y = "AUC Score"
      ) +
      stat_compare_means(
        comparisons = comparisons,
        method = "wilcox.test",
        label = "p.format"
      )
    
    pdf(file.path(violin_dir, paste0("violin_", reg_clean, ".pdf")), width = 6, height = 5)
    print(p_ind)
    dev.off()
  }
  
  cat("✓ Individual plots saved\n")
  
  # Save statistics
  stats <- plot_data %>%
    group_by(Regulon_clean, Treatment) %>%
    summarize(
      Mean = mean(Activity),
      SD = sd(Activity),
      N = n(),
      .groups = 'drop'
    )
  
  write.table(stats, file.path(violin_dir, "statistics.txt"), sep = "\t", row.names = FALSE)
  cat("✓ Statistics saved: statistics.txt\n")
  
} else {
  cat("Error: Regulons not found.\n")
}

cat("\nDone. Folder:", violin_dir, "\n")


# ----------------------------------------------------------# 
# Step 11: Find genes regulated by Creb5(+)=============
# ----------------------------------------------------------# 

cat("\n=== STEP 11: Finding genes regulated by Creb5(+) ===\n")

# Create output folder
creb5_dir <- file.path(output_dir, "Creb5_analysis")
dir.create(creb5_dir, showWarnings = FALSE)
cat("Output folder:", creb5_dir, "\n")

# 1. Check regulon database
cat("\n1. Searching for Creb5 in regulon database...\n")
reg_file <- file.path(output_dir, "reg_full.csv")

if(file.exists(reg_file)) {
  # Read regulon data
  reg_data <- read.csv(reg_file, stringsAsFactors = FALSE)
  
  # Find Creb5 regulon(s)
  creb5_rows <- reg_data[grepl("Creb5", reg_data$X, ignore.case = TRUE), ]
  
  if(nrow(creb5_rows) > 0) {
    cat("Found", nrow(creb5_rows), "Creb5 regulon(s)\n\n")
    
    # Show Creb5 regulon information
    for(i in 1:nrow(creb5_rows)) {
      cat(sprintf("Creb5 regulon %d:\n", i))
      cat("  TF:", creb5_rows$X[i], "\n")
      cat("  Motif ID:", creb5_rows$X.1[i], "\n")
      cat("  AUC:", creb5_rows$Enrichment[i], "\n")
      cat("  NES:", creb5_rows$Enrichment.1[i], "\n")
      cat("  Target Genes column:", substr(creb5_rows$Enrichment.6[i], 1, 100), "...\n\n")
    }
    
    # 2. Extract target genes from the first Creb5 regulon
    cat("2. Extracting target genes...\n")
    
    # The target genes are in column "Enrichment.6" (TargetGenes)
    target_genes_str <- creb5_rows$Enrichment.6[1]
    
    if(!is.na(target_genes_str) && target_genes_str != "") {
      # Parse the Python-style list of tuples
      # Format: [('gene1', score), ('gene2', score), ...]
      
      # Clean the string
      clean_str <- gsub("\\[|\\]", "", target_genes_str)
      clean_str <- gsub("\\'", "", clean_str)
      
      # Split into gene-score pairs
      pairs <- strsplit(clean_str, "\\), \\(")[[1]]
      
      # Parse each pair
      genes <- c()
      scores <- c()
      
      for(pair in pairs) {
        pair <- gsub("\\(|\\)", "", pair)
        parts <- strsplit(pair, ", ")[[1]]
        if(length(parts) >= 2) {
          genes <- c(genes, parts[1])
          scores <- c(scores, as.numeric(parts[2]))
        }
      }
      
      cat("Found", length(genes), "target genes regulated by Creb5\n")
      
      # Create data frame
      creb5_targets <- data.frame(
        Gene = genes,
        Score = scores,
        Regulon = "Creb5(+)",
        stringsAsFactors = FALSE
      )
      
      # Sort by score (highest first)
      creb5_targets <- creb5_targets[order(creb5_targets$Score, decreasing = TRUE), ]
      
      # Save target genes
      write.table(creb5_targets, 
                  file.path(creb5_dir, "Creb5_target_genes.txt"), 
                  sep = "\t", row.names = FALSE)
      
      write.csv(creb5_targets, 
                file.path(creb5_dir, "Creb5_target_genes.csv"), 
                row.names = FALSE)
      
      cat("\n✓ Target genes saved\n")
      cat("Top 10 target genes (by score):\n")
      print(head(creb5_targets, 10))
      
    } else {
      cat("No target genes found for Creb5\n")
    }
    
  } else {
    cat("Creb5 not found in regulon database\n")
    cat("Available TFs (first 20):", paste(unique(reg_data$X[4:24]), collapse = ", "), "\n")
  }
  
} else {
  cat("Regulon file not found:", reg_file, "\n")
}

# 3. Also check adjacency matrix for Creb5 targets
cat("\n3. Checking adjacency matrix for Creb5 relationships...\n")
adj_file <- file.path(output_dir, "adj_full.tsv")

if(file.exists(adj_file)) {
  # Read first 1000 lines to check
  adj_sample <- read.delim(adj_file, nrows = 1000)
  
  creb5_edges <- adj_sample[grepl("Creb5", adj_sample$TF, ignore.case = TRUE), ]
  
  if(nrow(creb5_edges) > 0) {
    cat("Found", nrow(creb5_edges), "Creb5-target relationships in adjacency matrix\n")
    
    # Save these relationships
    write.table(creb5_edges, 
                file.path(creb5_dir, "Creb5_adjacency_relationships.txt"), 
                sep = "\t", row.names = FALSE)
    
    cat("Top Creb5 targets (by importance):\n")
    creb5_edges_sorted <- creb5_edges[order(creb5_edges$importance, decreasing = TRUE), ]
    print(head(creb5_edges_sorted, 10))
    
  } else {
    cat("No Creb5 relationships found in adjacency matrix sample\n")
  }
} else {
  cat("Adjacency matrix file not found\n")
}

cat("\n✓ Creb5 analysis complete\n")
cat("✓ Check folder:", creb5_dir, "\n")










