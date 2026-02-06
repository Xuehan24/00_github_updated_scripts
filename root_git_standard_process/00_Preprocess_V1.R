#Aim: Find out where is the macrophages been filted
#     Preprocess again


# Note this is mice data so the genes used is mice version

#----------------------------------------------------------#
# 0. Configuration and Setup
#----------------------------------------------------------#
cat("=== SINGLE-CELL RNA-SEQ PREPROCESSING PIPELINE ===\n")

# Set up error handling and warnings
options(warn = 1) # Show warnings immediately
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 20000 * 1024^2)


# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("Sce_Project/GJ24541/V3_Analysis/01_Preprocess/")
current_directory <- getwd()
print(current_directory)


# Load Packages===========
library(scRNAseq)
library(Seurat)
library(dplyr)
library(ggplot2)
library(magrittr)
library(gtools)
library(stringr)
library(Matrix)
library(tidyverse)
library(patchwork)
library(data.table)
library(RColorBrewer)
library(ggpubr)
library(ggsci)
library(data.table)
library(harmony)
library(DoubletFinder)  #只能估计异源双细胞，需先校正
library(clustree)


# Load Seurat object ===========
sce.ori <- readRDS(file = '/mnt/home/lixuehan/Sce_Project/GJ24541/ANALYSIS/old_all/01_Preprocess/scRNA.rds')
sce <- sce.ori

# ============================================================#
# Step1. Initial Quality Metrics (per cell)==============
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 1: INITIAL QUALITY METRICS CALCULATION\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

# ============================================================#
# 1. JOIN LAYERS
# ============================================================#

cat("1. Joining layers...\n")
sce <- JoinLayers(sce)
cat("   ✓ Layers joined\n")

# ============================================================#
# 2. MITOCHONDRIAL GENES
# ============================================================#

cat("2. Calculating mitochondrial gene percentage...\n")
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern="^mt-")
cat("   ✓ Mitochondrial percentage calculated\n")

# ============================================================#
# 3. RIBOSOMAL GENES
# ============================================================#

cat("3. Calculating ribosomal gene percentage...\n")
sce[["percent.Ribo"]] <- PercentageFeatureSet(sce, pattern="^Rp[sl]")
cat("   ✓ Ribosomal percentage calculated\n")

# ============================================================#
# 4. CELL COUNT STATISTICS
# ============================================================#

cat("\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
cat("CELL COUNT SUMMARY\n")
cat(paste(rep("-", 40), collapse = ""), "\n")

raw_cell <- sce@meta.data
raw_count <- table(raw_cell$orig.ident)

for (sample in names(raw_count)) {
  cat(sprintf("  %-15s: %6d cells\n", sample, raw_count[sample]))
}

total_cells <- sum(raw_count)
cat(sprintf("\n  %-15s: %6d cells\n", "TOTAL", total_cells))

# ============================================================#
# 5. QC METRICS SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
cat("QC METRICS DISTRIBUTION SUMMARY\n")
cat(paste(rep("-", 40), collapse = ""), "\n")

qc_metrics <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo")
for (metric in qc_metrics) {
  values <- sce[[metric]][,1]

  q1 <- quantile(values, 0.25)
  median_val <- median(values)
  q3 <- quantile(values, 0.75)
  q95 <- quantile(values, 0.95)
  q99 <- quantile(values, 0.99)

  cat(sprintf("\n%-15s:\n", metric))
  cat(sprintf("  Range:      %.1f - %.1f\n", min(values), max(values)))
  cat(sprintf("  Median:     %.1f\n", median_val))
  cat(sprintf("  IQR:        %.1f - %.1f\n", q1, q3))
  cat(sprintf("  95th %%ile:  %.1f\n", q95))
  cat(sprintf("  99th %%ile:  %.1f\n", q99))
}

# ============================================================#
# 6. GENERATE INITIAL PLOTS (NO LIMITS) - ORIGINAL FORMAT
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("GENERATING INITIAL PLOTS - DEFAULT VIEW\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Creating plots with DEFAULT axis limits...\n")
cat("Review these plots to decide appropriate viewing limits.\n")

# Create folder for Step 1 plots
step1_plot_folder <- "01_Initial_QC_Plots"
if (!dir.exists(step1_plot_folder)) {
  dir.create(step1_plot_folder, recursive = TRUE)
}

# VIOLIN PLOTS with default limits - ORIGINAL FORMAT
vln_plot_default <- VlnPlot(sce,
                            features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo"),
                            group.by = "orig.ident",
                            pt.size = 0,
                            ncol = 2) +
  plot_annotation(title = "QC METRICS - DEFAULT VIEW (No limits)",
                  subtitle = paste("Total cells:", total_cells, "| Review to set viewing limits"))

# Save default violin plot
pdf(file.path(step1_plot_folder, "01_QC_ViolinPlots_Default.pdf"),
    width = 12, height = 10)
print(vln_plot_default)
dev.off()
cat("✓ Default violin plot saved\n")

# SCATTER PLOTS with default limits
p1_default <- FeatureScatter(sce,
                             feature1 = "nCount_RNA",
                             feature2 = "percent.mt",
                             group.by = "orig.ident",
                             raster = FALSE) +
  labs(title = "DEFAULT - Sequencing Depth vs Mitochondrial %")

p2_default <- FeatureScatter(sce,
                             feature1 = "nCount_RNA",
                             feature2 = "nFeature_RNA",
                             group.by = "orig.ident",
                             raster = FALSE) +
  labs(title = "DEFAULT - Sequencing Depth vs Genes Detected")

p3_default <- FeatureScatter(sce,
                             feature1 = "percent.mt",
                             feature2 = "nFeature_RNA",
                             group.by = "orig.ident",
                             raster = FALSE) +
  labs(title = "DEFAULT - Mitochondrial % vs Genes Detected")

p4_default <- FeatureScatter(sce,
                             feature1 = "percent.Ribo",
                             feature2 = "nFeature_RNA",
                             group.by = "orig.ident",
                             raster = FALSE) +
  labs(title = "DEFAULT - Ribosomal % vs Genes Detected")

# Combine default scatter plots
scatter_plot_default <- (p1_default + p2_default) / (p3_default + p4_default) +
  plot_annotation(title = "QC SCATTER PLOTS - DEFAULT VIEW (No limits)")

# Save default scatter plot
pdf(file.path(step1_plot_folder, "02_QC_ScatterPlots_Default.pdf"),
    width = 16, height = 12)
print(scatter_plot_default)
dev.off()
cat("✓ Default scatter plot saved\n")

# ============================================================#
# 7. DISPLAY DEFAULT PLOTS FOR MANUAL REVIEW
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("MANUAL REVIEW - DEFAULT PLOTS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Default plots are now displayed.\n")
cat("Please review and note appropriate viewing limits:\n\n")

cat("QUESTIONS TO CONSIDER:\n")
cat("1. What is a reasonable maximum for nFeature_RNA to view?\n")
cat("2. What is a reasonable maximum for nCount_RNA to view?\n")
cat("3. What is a reasonable maximum for percent.mt to view?\n")
cat("4. What is a reasonable maximum for percent.Ribo to view?\n\n")

cat("After reviewing, you will set viewing limits in the next step.\n")

# Display default plots
print(vln_plot_default)
print(scatter_plot_default)

# ============================================================#
# 8. MANUALLY SET VIEWING LIMITS
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("MANUALLY SET VIEWING LIMITS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Based on your review of the default plots, enter viewing limits:\n\n")

# DEFAULT SUGGESTIONS (modify these based on what you see)
viewing_limits <- list(
  nFeature_RNA = c(0, 8000),    # ← MODIFY based on plots
  nCount_RNA = c(0, 80000),     # ← MODIFY based on plots
  percent_mt = c(0, 20),        # ← MODIFY based on plots
  percent_Ribo = c(0, 50)       # ← MODIFY based on plots
)

cat("CURRENT VIEWING LIMITS (modify in code if needed):\n")
cat("nFeature_RNA:  0 -", viewing_limits$nFeature_RNA[2], "\n")
cat("nCount_RNA:    0 -", viewing_limits$nCount_RNA[2], "\n")
cat("percent.mt:    0 -", viewing_limits$percent_mt[2], "%\n")
cat("percent.Ribo:  0 -", viewing_limits$percent_Ribo[2], "%\n\n")

cat("TO MODIFY: Edit the 'viewing_limits' list above, then continue.\n")

# ============================================================#
# 9. GENERATE PLOTS WITH MANUAL VIEWING LIMITS - FIXED FORMAT
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("GENERATING PLOTS WITH MANUAL VIEWING LIMITS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Creating plots with your manual viewing limits...\n")
cat("nFeature_RNA: 0 -", viewing_limits$nFeature_RNA[2], "\n")
cat("nCount_RNA:   0 -", viewing_limits$nCount_RNA[2], "\n")
cat("percent.mt:   0 -", viewing_limits$percent_mt[2], "%\n")
cat("percent.Ribo: 0 -", viewing_limits$percent_Ribo[2], "%\n\n")

# FIXED: Create violin plots with manual limits using the SAME format as original
# Create a custom function to apply y-limits while preserving VlnPlot styling
create_vln_with_limits <- function(object, features, group.by, limits_list, ncol = 2) {
  # Get the original VlnPlot
  vln_original <- VlnPlot(object,
                          features = features,
                          group.by = group.by,
                          pt.size = 0,
                          ncol = ncol)

  # Apply y-limits to each plot
  plots <- list()
  for (i in seq_along(features)) {
    feat <- features[i]

    # Get individual plot
    if (i == 1) {
      p <- vln_original[[1]]
    } else if (i == 2) {
      p <- vln_original[[2]]
    } else if (i == 3) {
      p <- vln_original[[3]]
    } else if (i == 4) {
      p <- vln_original[[4]]
    }

    # Apply y-limit if specified
    if (feat %in% names(limits_list)) {
      p <- p + ylim(limits_list[[feat]][1], limits_list[[feat]][2])
    }

    plots[[i]] <- p
  }

  # Combine plots using patchwork
  if (length(plots) == 4) {
    combined <- (plots[[1]] + plots[[2]]) / (plots[[3]] + plots[[4]])
  } else if (length(plots) == 2) {
    combined <- plots[[1]] + plots[[2]]
  } else {
    combined <- wrap_plots(plots, ncol = ncol)
  }

  return(combined)
}

# Create proper limits list for the function
limits_list <- list(
  "nFeature_RNA" = viewing_limits$nFeature_RNA,
  "nCount_RNA" = viewing_limits$nCount_RNA,
  "percent.mt" = viewing_limits$percent_mt,
  "percent.Ribo" = viewing_limits$percent_Ribo
)

# Generate violin plot with limits - USING ORIGINAL FORMAT
vln_plot_manual <- create_vln_with_limits(sce,
                                          c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo"),
                                          "orig.ident",
                                          limits_list,
                                          ncol = 2) +
  plot_annotation(title = "QC METRICS WITH MANUAL VIEWING LIMITS",
                  subtitle = paste("nFeature: 0-", viewing_limits$nFeature_RNA[2],
                                   " | nCount: 0-", viewing_limits$nCount_RNA[2],
                                   " | MT%: 0-", viewing_limits$percent_mt[2], "%",
                                   " | Ribo%: 0-", viewing_limits$percent_Ribo[2], "%"))

# Save manual violin plot
pdf(file.path(step1_plot_folder, "03_QC_ViolinPlots_ManualLimits.pdf"),
    width = 12, height = 10)
print(vln_plot_manual)
dev.off()
cat("✓ Manual violin plot saved (original format)\n")

# SCATTER PLOTS with manual limits - SIMPLIFIED
cat("\nGenerating scatter plots with manual limits...\n")

# Create scatter plots with manual limits
scatter_plot_manual <- FeatureScatter(sce,
                                      feature1 = "nCount_RNA",
                                      feature2 = "percent.mt",
                                      group.by = "orig.ident",
                                      raster = FALSE) +
  ylim(0, viewing_limits$percent_mt[2]) +
  labs(title = "Sequencing Depth vs Mitochondrial %") +

  FeatureScatter(sce,
                 feature1 = "nCount_RNA",
                 feature2 = "nFeature_RNA",
                 group.by = "orig.ident",
                 raster = FALSE) +
  ylim(0, viewing_limits$nFeature_RNA[2]) +
  labs(title = "Sequencing Depth vs Genes Detected") +

  FeatureScatter(sce,
                 feature1 = "percent.mt",
                 feature2 = "nFeature_RNA",
                 group.by = "orig.ident",
                 raster = FALSE) +
  xlim(0, viewing_limits$percent_mt[2]) +
  ylim(0, viewing_limits$nFeature_RNA[2]) +
  labs(title = "Mitochondrial % vs Genes Detected") +

  FeatureScatter(sce,
                 feature1 = "percent.Ribo",
                 feature2 = "nFeature_RNA",
                 group.by = "orig.ident",
                 raster = FALSE) +
  xlim(0, viewing_limits$percent_Ribo[2]) +
  ylim(0, viewing_limits$nFeature_RNA[2]) +
  labs(title = "Ribosomal % vs Genes Detected") +

  plot_layout(ncol = 2) +
  plot_annotation(title = "QC SCATTER PLOTS WITH MANUAL VIEWING LIMITS")

# Save manual scatter plot
pdf(file.path(step1_plot_folder, "04_QC_ScatterPlots_ManualLimits.pdf"),
    width = 16, height = 12)
print(scatter_plot_manual)
dev.off()
cat("✓ Manual scatter plot saved\n")

# ============================================================#
# 10. DISPLAY MANUAL LIMIT PLOTS
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("DISPLAYING PLOTS WITH MANUAL VIEWING LIMITS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Plots displayed with your manual viewing limits.\n")
cat("Use these to decide filtering thresholds in Step 2.\n\n")

cat("YOUR VIEWING LIMITS:\n")
cat("  nFeature_RNA: 0 -", viewing_limits$nFeature_RNA[2], "\n")
cat("  nCount_RNA:   0 -", viewing_limits$nCount_RNA[2], "\n")
cat("  percent.mt:   0 -", viewing_limits$percent_mt[2], "%\n")
cat("  percent.Ribo: 0 -", viewing_limits$percent_Ribo[2], "%\n\n")

# Display manual limit plots
print(vln_plot_manual)
print(scatter_plot_manual)

# ============================================================#
# 11. SAVE VIEWING LIMITS
# ============================================================#

cat("\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
cat("SAVING VIEWING LIMITS\n")
cat(paste(rep("-", 40), collapse = ""), "\n")

# Save viewing limits
saveRDS(viewing_limits, file.path(step1_plot_folder, "viewing_limits.rds"))
cat("✓ Viewing limits saved\n")

# ============================================================#
# 12. FINAL STEP 1 SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 1 COMPLETE\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

cat("\n✓ QC METRICS CALCULATED:\n")
cat("  - percent.mt   : Mitochondrial gene percentage\n")
cat("  - percent.Ribo : Ribosomal gene percentage\n")

cat("\n✓ PLOTS GENERATED:\n")
cat("  Folder:", step1_plot_folder, "\n")
cat("  1. Default plots (no limits)\n")
cat("  2. Manual limit plots (your viewing preferences)\n")

cat("\n✓ YOUR VIEWING LIMITS SET:\n")
cat("  nFeature_RNA: 0 -", viewing_limits$nFeature_RNA[2], "\n")
cat("  nCount_RNA:   0 -", viewing_limits$nCount_RNA[2], "\n")
cat("  percent.mt:   0 -", viewing_limits$percent_mt[2], "%\n")
cat("  percent.Ribo: 0 -", viewing_limits$percent_Ribo[2], "%\n")

cat("\n✓ READY FOR STEP 2:\n")
cat("  - Object 'sce' has QC metrics\n")
cat("  - Review the manual limit plots above\n")
cat("  - In Step 2, you will set ACTUAL filtering thresholds\n\n")

cat("NEXT: Examine the plots with your viewing limits,\n")
cat("      then proceed to Step 2 to set filtering thresholds.\n")



# ============================================================#
# Step2. MAD-Based Outlier Removal (mt/ribo)===================
# ============================================================#
# Description: This step applies manual filtering thresholds to remove
#              low-quality cells based on QC metrics. Cells outside the
#              specified ranges for nCount_RNA, nFeature_RNA, percent.mt,
#              and percent.Ribo will be filtered out.
# ============================================================#

library(RColorBrewer)
library(patchwork)
library(dplyr)
library(tibble)

# ============================================================#
# 1. SET FILTERING THRESHOLDS (YOUR SPECIFIC VALUES)
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 2: APPLYING FILTERING THRESHOLDS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Applying manual filtering with these specific thresholds:\n")
cat("• nFeature_RNA: 500 - 8,000 genes\n")
cat("• nCount_RNA: 1,000 - 50,000 UMIs\n")
cat("• percent.mt: ≤ 12%\n")
cat("• percent.Ribo: ≤ 45%\n\n")

# YOUR SPECIFIC FILTERING THRESHOLDS
manual_thresholds <- list(
  nCount_RNA_min = 1000,      # Minimum UMI count
  nCount_RNA_max = 50000,     # MAXIMUM UMI count = 60,000
  nFeature_RNA_min = 500,     # Minimum genes detected
  nFeature_RNA_max = 8000,    # MAXIMUM genes detected = 8,000
  percent_mt_max = 12,        # MAXIMUM mitochondrial % = 12%
  percent_ribo_max = 45       # MAXIMUM ribosomal % = 45%
)

cat("FILTER THRESHOLDS SET:\n")
cat("nCount_RNA range:    ", manual_thresholds$nCount_RNA_min, "-", manual_thresholds$nCount_RNA_max, "\n")
cat("nFeature_RNA range:  ", manual_thresholds$nFeature_RNA_min, "-", manual_thresholds$nFeature_RNA_max, "\n")
cat("percent.mt max:      ", manual_thresholds$percent_mt_max, "%\n")
cat("percent.Ribo max:    ", manual_thresholds$percent_ribo_max, "%\n\n")

# ============================================================#
# 2. CREATE OUTPUT FOLDER WITH DESCRIPTIVE NAME
# ============================================================#

cat("\n")
cat(paste(rep("-", 60), collapse = ""), "\n")
cat("CREATING OUTPUT FOLDER\n")
cat(paste(rep("-", 60), collapse = ""), "\n")

timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
folder_name <- sprintf("02_MAD_filter_nCount_%d-%d_nFeature_%d-%d_mt%d_ribo%d_%s",
                       manual_thresholds$nCount_RNA_min,
                       manual_thresholds$nCount_RNA_max,
                       manual_thresholds$nFeature_RNA_min,
                       manual_thresholds$nFeature_RNA_max,
                       manual_thresholds$percent_mt_max,
                       manual_thresholds$percent_ribo_max,
                       timestamp)

if (!dir.exists(folder_name)) {
  dir.create(folder_name, recursive = TRUE)
  cat("Created output folder:", folder_name, "\n")
}

# ============================================================#
# 3. APPLY FILTERING
# ============================================================#

cat("\n")
cat(paste(rep("-", 60), collapse = ""), "\n")
cat("APPLYING FILTERING\n")
cat(paste(rep("-", 60), collapse = ""), "\n")

cells_before <- ncol(sce)

cat("Initial cell count: ", format(cells_before, big.mark = ","), "cells\n")
cat("Applying filtering criteria...\n")

# Apply filtering
cells_filtered <- sce@meta.data %>%
  rownames_to_column(var = "cell_id") %>%
  filter(
    nCount_RNA >= manual_thresholds$nCount_RNA_min &
      nCount_RNA <= manual_thresholds$nCount_RNA_max,
    nFeature_RNA >= manual_thresholds$nFeature_RNA_min &
      nFeature_RNA <= manual_thresholds$nFeature_RNA_max,
    percent.mt <= manual_thresholds$percent_mt_max,
    percent.Ribo <= manual_thresholds$percent_ribo_max
  ) %>%
  pull(cell_id)

sce_filtered <- subset(sce, cells = cells_filtered)
cells_after <- ncol(sce_filtered)
cells_removed <- cells_before - cells_after
removal_percentage <- round(100 * cells_removed / cells_before, 1)

cat("\nFILTERING RESULTS:\n")
cat("Before filtering: ", format(cells_before, big.mark = ","), "cells\n")
cat("After filtering:  ", format(cells_after, big.mark = ","), "cells\n")
cat("Cells removed:    ", format(cells_removed, big.mark = ","),
    "cells (", removal_percentage, "%)\n")

# ============================================================#
# 4. GENERATE AFTER FILTERING PLOTS
# ============================================================#

cat("\n")
cat(paste(rep("-", 60), collapse = ""), "\n")
cat("GENERATING AFTER FILTERING PLOTS\n")
cat(paste(rep("-", 60), collapse = ""), "\n")

cat("Creating plots to visualize filtered data...\n")

# AFTER QC VIOLIN PLOTS
vln_plot_after <- VlnPlot(sce_filtered,
                          features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo"),
                          group.by = "orig.ident",
                          pt.size = 0,
                          ncol = 2) +
  plot_annotation(title = "AFTER FILTERING - QC Metrics Distribution",
                  subtitle = paste("Remaining cells:", format(cells_after, big.mark = ","),
                                   "| Removed:", removal_percentage, "% of cells"))

# Save AFTER violin plot
pdf(file.path(folder_name, "01_AFTER_FILTERING_QC_ViolinPlots.pdf"),
    width = 12, height = 10)
print(vln_plot_after)
dev.off()
cat("✓ AFTER filtering violin plot saved\n")

# AFTER QC SCATTER PLOTS
p1_after <- FeatureScatter(sce_filtered,
                           feature1 = "nCount_RNA",
                           feature2 = "percent.mt",
                           group.by = "orig.ident",
                           raster = FALSE) +
  labs(title = "AFTER - Sequencing Depth vs Mitochondrial %",
       subtitle = paste("Threshold: MT% ≤", manual_thresholds$percent_mt_max, "%"))

p2_after <- FeatureScatter(sce_filtered,
                           feature1 = "nCount_RNA",
                           feature2 = "nFeature_RNA",
                           group.by = "orig.ident",
                           raster = FALSE) +
  labs(title = "AFTER - Sequencing Depth vs Genes Detected",
       subtitle = paste("Thresholds: nCount ≤", manual_thresholds$nCount_RNA_max,
                        ", nFeature ≤", manual_thresholds$nFeature_RNA_max))

p3_after <- FeatureScatter(sce_filtered,
                           feature1 = "percent.mt",
                           feature2 = "nFeature_RNA",
                           group.by = "orig.ident",
                           raster = FALSE) +
  labs(title = "AFTER - Mitochondrial % vs Genes Detected",
       subtitle = paste("Threshold: MT% ≤", manual_thresholds$percent_mt_max, "%"))

p4_after <- FeatureScatter(sce_filtered,
                           feature1 = "percent.Ribo",
                           feature2 = "nFeature_RNA",
                           group.by = "orig.ident",
                           raster = FALSE) +
  labs(title = "AFTER - Ribosomal % vs Genes Detected",
       subtitle = paste("Threshold: Ribo% ≤", manual_thresholds$percent_ribo_max, "%"))

# Combine AFTER scatter plots
scatter_plot_after <- (p1_after + p2_after) / (p3_after + p4_after) +
  plot_annotation(title = "AFTER FILTERING - QC Metric Relationships",
                  subtitle = paste("All cells now within specified thresholds"))

# Save AFTER scatter plot
pdf(file.path(folder_name, "02_AFTER_FILTERING_QC_ScatterPanel.pdf"),
    width = 16, height = 12)
print(scatter_plot_after)
dev.off()
cat("✓ AFTER filtering scatter panel saved\n")

# ============================================================#
# 5. DISPLAY AFTER FILTERING PLOTS
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("DISPLAYING AFTER FILTERING PLOTS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Plots showing filtered data are now displayed.\n")
cat("Verify that all cells are within the specified thresholds.\n\n")

# Display AFTER plots
print(vln_plot_after)
print(scatter_plot_after)

# ============================================================#
# 6. SAVE FILTERING SUMMARY AND PARAMETERS
# ============================================================#

cat("\n")
cat(paste(rep("-", 60), collapse = ""), "\n")
cat("SAVING FILTERING SUMMARY\n")
cat(paste(rep("-", 60), collapse = ""), "\n")

# Save thresholds to a text file
thresholds_file <- file.path(folder_name, "filtering_parameters.txt")
writeLines(c(
  paste("MAD-Based Outlier Removal Parameters"),
  paste("Generated:", Sys.time()),
  paste(""),
  paste("FILTER THRESHOLDS APPLIED:"),
  paste("  nCount_RNA range:    ", manual_thresholds$nCount_RNA_min, "-", manual_thresholds$nCount_RNA_max),
  paste("  nFeature_RNA range:  ", manual_thresholds$nFeature_RNA_min, "-", manual_thresholds$nFeature_RNA_max),
  paste("  percent.mt max:      ", manual_thresholds$percent_mt_max, "%"),
  paste("  percent.Ribo max:    ", manual_thresholds$percent_ribo_max, "%"),
  paste(""),
  paste("FILTERING RESULTS:"),
  paste("  Before filtering: ", format(cells_before, big.mark = ","), "cells"),
  paste("  After filtering:  ", format(cells_after, big.mark = ","), "cells"),
  paste("  Cells removed:    ", format(cells_removed, big.mark = ","),
        "cells (", removal_percentage, "%)"),
  paste(""),
  paste("OUTPUT FILES IN FOLDER:", folder_name),
  paste("  1. 01_AFTER_FILTERING_QC_ViolinPlots.pdf"),
  paste("  2. 02_AFTER_FILTERING_QC_ScatterPanel.pdf"),
  paste("  3. filtering_parameters.txt (this file)"),
  paste(""),
  paste("NOTE: 'BEFORE' filtering plots were generated in Step 1."),
  paste("      Compare with plots in: 01_Initial_QC_Plots/"),
  paste(""),
  paste("NEXT STEP: Use 'sce_filtered' object for Step 3 (doublet removal)")
), thresholds_file)

cat("✓ Filtering parameters saved to:", thresholds_file, "\n")

# Save filtered object
saveRDS(sce_filtered, file.path(folder_name, "sce_filtered.rds"))
cat("✓ Filtered Seurat object saved as: sce_filtered.rds\n")

# ============================================================#
# 7. FINAL SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 2 COMPLETE: FILTERING APPLIED\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

cat("\nSUMMARY:\n")
cat("Output folder:      ", folder_name, "\n")
cat("Initial cells:      ", format(cells_before, big.mark = ","), "\n")
cat("Final cells:        ", format(cells_after, big.mark = ","), "\n")
cat("Cells removed:      ", format(cells_removed, big.mark = ","),
    " (", removal_percentage, "%)\n")

cat("\nFILTERING THRESHOLDS APPLIED:\n")
cat("  nCount_RNA:    1,000 - 60,000\n")
cat("  nFeature_RNA:    500 - 8,000\n")
cat("  percent.mt:        ≤ 15%\n")
cat("  percent.Ribo:      ≤ 50%\n")

cat("\n✓ Filtering complete\n")
cat("✓ After-filtering plots saved\n")
cat("✓ Use 'sce_filtered' object for subsequent analysis steps\n\n")

cat("NEXT: Proceed to Step 3 (doublet removal)\n")
cat("      Object name: 'sce_filtered'\n")


# sce_filtered <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/01_Preprocess/02_MAD_filter_nCount_1000-60000_nFeature_500-8000_mt15_ribo50_20251203_1530/sce_filtered.rds")
sce <- sce_filtered

# ============================================================#
# Step3. Batch Effect Removal (Harmony Integration)===========
# ============================================================#
# Description: This step removes batch effects between samples using Harmony
#              integration, performs clustering, and generates visualization
#              plots for the integrated dataset.
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 3: BATCH EFFECT REMOVAL WITH HARMONY\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

# Load required libraries
library(Seurat)
library(harmony)
library(clustree)
library(patchwork)
library(RColorBrewer)

# ============================================================#
# 1. SETUP AND CREATE OUTPUT FOLDER
# ============================================================#

cat("1. Setting up analysis...\n")

# Create descriptive folder name
timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
folder_name <- sprintf("03_Harmony_integration_%s", timestamp)

if (!dir.exists(folder_name)) {
  dir.create(folder_name, recursive = TRUE)
  cat("   Created output folder:", folder_name, "\n")
}

# Assign the filtered object from Step 2
cat("   Using filtered object from Step 2...\n")
sce <- sce_filtered
cat("   Cells in filtered dataset:", format(ncol(sce), big.mark = ","), "\n")

# ============================================================#
# 2. NORMALIZATION AND VARIABLE FEATURES
# ============================================================#

cat("\n2. Data preprocessing...\n")

cat("   Normalizing data...\n")
scRNA_harmony <- NormalizeData(sce)

cat("   Finding variable features...\n")
scRNA_harmony <- FindVariableFeatures(scRNA_harmony)

# Plot variable features
plot_variable <- VariableFeaturePlot(scRNA_harmony)
plot_variable_labeled <- LabelPoints(plot = plot_variable,
                                     points = head(VariableFeatures(scRNA_harmony), 10),
                                     repel = TRUE,
                                     size = 2.5)

pdf(file.path(folder_name, "01_VariableFeatures.pdf"), width = 6, height = 6)
print(plot_variable_labeled)
dev.off()
cat("   ✓ Variable features plot saved\n")

# ============================================================#
# 3. SCALING AND PCA
# ============================================================#

cat("\n3. Scaling and PCA...\n")

cat("   Scaling data...\n")
scRNA_harmony <- ScaleData(scRNA_harmony)

cat("   Running PCA...\n")
scRNA_harmony <- RunPCA(scRNA_harmony, verbose = FALSE)

# PCA plot before integration
pca_before <- DimPlot(scRNA_harmony, reduction = "pca", group.by = "orig.ident") +
  ggtitle("PCA - Before Integration")

pdf(file.path(folder_name, "02_PCA_BeforeIntegration.pdf"), width = 8, height = 6)
print(pca_before)
dev.off()
cat("   ✓ PCA plot (before integration) saved\n")

# Elbow plot for determining PCs
cat("   Generating elbow plot...\n")
elbow_plot <- ElbowPlot(scRNA_harmony, ndims = 50)

pdf(file.path(folder_name, "03_ElbowPlot.pdf"), width = 6, height = 6)
print(elbow_plot)
dev.off()
cat("   ✓ Elbow plot saved\n")

# ============================================================#
# 4. DIMENSIONALITY SELECTION
# ============================================================#

cat("\n4. Determining optimal PCA dimensions...\n")

# Set PCA dimensions (adjust based on elbow plot)
pc.nums <- 30
cat("   Using", pc.nums, "PCs for downstream analysis\n")

# Optional: JackStraw analysis for statistical significance
cat("   Performing JackStraw analysis...\n")
scRNA_harmony <- JackStraw(scRNA_harmony, num.replicate = 100, dims = pc.nums)
scRNA_harmony <- ScoreJackStraw(scRNA_harmony, dims = 1:pc.nums)

jackstraw_plot <- JackStrawPlot(scRNA_harmony, dims = 1:pc.nums)

pdf(file.path(folder_name, "04_JackStrawPlot.pdf"), width = 6, height = 6)
print(jackstraw_plot)
dev.off()
cat("   ✓ JackStraw plot saved\n")

# ============================================================#
# 5. HARMONY INTEGRATION
# ============================================================#

cat("\n5. Harmony integration...\n")

cat("   Running Harmony to remove batch effects...\n")
start_time <- Sys.time()
scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")
end_time <- Sys.time()

cat("   Harmony completed in", round(difftime(end_time, start_time, units = "secs"), 1), "seconds\n")

# PCA plot after integration
pca_after <- DimPlot(scRNA_harmony, reduction = "harmony", group.by = "orig.ident") +
  ggtitle("Harmony - After Integration")

pdf(file.path(folder_name, "05_Harmony_AfterIntegration.pdf"), width = 8, height = 6)
print(pca_after)
dev.off()
cat("   ✓ Harmony integration plot saved\n")

# ============================================================#
# 6. CLUSTERING ANALYSIS
# ============================================================#

cat("\n6. Clustering analysis...\n")

cat("   Finding nearest neighbors...\n")
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:pc.nums)

cat("   Testing multiple clustering resolutions...\n")
scRNA_harmony <- FindClusters(
  object = scRNA_harmony,
  resolution = c(seq(0.1, 1, 0.1))
)

# Clustree plot for resolution selection
cat("   Generating clustree plot...\n")
clustree_plot <- clustree(scRNA_harmony@meta.data, prefix = "RNA_snn_res.")

pdf(file.path(folder_name, "06_ClustreePlot.pdf"), width = 12, height = 10)
print(clustree_plot)
dev.off()
cat("   ✓ Clustree plot saved\n")

# ============================================================#
# 7. SELECT FINAL CLUSTERING RESOLUTION
# ============================================================#

cat("\n7. Selecting final clustering resolution...\n")

# Default resolution (adjust based on clustree plot)
final_resolution <- 0.3
cat("   Applying resolution:", final_resolution, "\n")

scRNA_harmony <- FindClusters(scRNA_harmony, resolution = final_resolution)

# Count cells per cluster
cluster_counts <- table(scRNA_harmony@active.ident)
cat("\n   Cluster sizes (resolution", final_resolution, "):\n")
for (i in seq_along(cluster_counts)) {
  cat(sprintf("     Cluster %2d: %6d cells\n",
              as.numeric(names(cluster_counts)[i]) - 1,
              cluster_counts[i]))
}

# ============================================================#
# 8. DIMENSIONAL REDUCTION VISUALIZATION
# ============================================================#

cat("\n8. Dimensional reduction visualization...\n")

# Use fewer PCs for visualization
vis_pc_nums <- 20

cat("   Running t-SNE...\n")
scRNA_harmony <- RunTSNE(scRNA_harmony, reduction = "harmony", dims = 1:vis_pc_nums)

cat("   Running UMAP...\n")
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:vis_pc_nums)

# UMAP plots
cat("   Generating UMAP plots...\n")
umap_sample <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident") +
  ggtitle("UMAP by Sample")

umap_cluster <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE) +
  ggtitle(paste("UMAP by Cluster (res", final_resolution, ")"))

umap_combined <- umap_sample | umap_cluster

pdf(file.path(folder_name, "07_UMAP_Plots.pdf"), width = 12, height = 6)
print(umap_combined)
dev.off()
cat("   ✓ UMAP plots saved\n")

# t-SNE plots
cat("   Generating t-SNE plots...\n")
tsne_sample <- DimPlot(scRNA_harmony, reduction = "tsne", group.by = "orig.ident") +
  ggtitle("t-SNE by Sample")

tsne_cluster <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE) +
  ggtitle(paste("t-SNE by Cluster (res", final_resolution, ")"))

tsne_combined <- tsne_sample | tsne_cluster

pdf(file.path(folder_name, "08_tSNE_Plots.pdf"), width = 12, height = 6)
print(tsne_combined)
dev.off()
cat("   ✓ t-SNE plots saved\n")

# ============================================================#
# 9. QC METRICS BY CLUSTER
# ============================================================#

cat("\n9. QC metrics by cluster...\n")

# Create violin plots split by clusters
vln_cluster <- VlnPlot(scRNA_harmony,
                       features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo"),
                       group.by = "seurat_clusters",
                       pt.size = 0,
                       ncol = 2) +
  plot_annotation(title = paste("QC Metrics Distribution by Seurat Clusters (res", final_resolution, ")"),
                  subtitle = paste("Total cells:", format(ncol(scRNA_harmony), big.mark = ","))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf(file.path(folder_name, "09_QC_ViolinPlots_by_Cluster.pdf"), width = 12, height = 10)
print(vln_cluster)
dev.off()
cat("   ✓ QC violin plots by cluster saved\n")

# ============================================================#
# 10. SAVE RESULTS
# ============================================================#

cat("\n10. Saving results...\n")

# Save integrated object
saveRDS(scRNA_harmony, file.path(folder_name, "sce_harmony_integrated.rds"))
cat("   ✓ Integrated object saved: sce_harmony_integrated.rds\n")

# Save cluster information
cluster_info <- data.frame(
  Cell = colnames(scRNA_harmony),
  Cluster = scRNA_harmony$seurat_clusters,
  Sample = scRNA_harmony$orig.ident,
  nFeature_RNA = scRNA_harmony$nFeature_RNA,
  nCount_RNA = scRNA_harmony$nCount_RNA,
  percent_mt = scRNA_harmony$percent.mt,
  percent_Ribo = scRNA_harmony$percent.Ribo
)

write.csv(cluster_info,
          file.path(folder_name, "cluster_assignment.csv"),
          row.names = FALSE)
cat("   ✓ Cluster assignment table saved\n")

# ============================================================#
# 11. FINAL SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 3 COMPLETE: HARMONY INTEGRATION\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

cat("\nSUMMARY:\n")
cat("Output folder:      ", folder_name, "\n")
cat("Input cells:        ", format(ncol(sce), big.mark = ","), "\n")
cat("Integrated cells:   ", format(ncol(scRNA_harmony), big.mark = ","), "\n")
cat("PCA dimensions:     ", pc.nums, "\n")
cat("Clustering res:     ", final_resolution, "\n")
cat("Clusters found:     ", length(unique(scRNA_harmony$seurat_clusters)), "\n\n")

cat("OUTPUT FILES GENERATED:\n")
cat("  1. 01_VariableFeatures.pdf\n")
cat("  2. 02_PCA_BeforeIntegration.pdf\n")
cat("  3. 03_ElbowPlot.pdf\n")
cat("  4. 04_JackStrawPlot.pdf\n")
cat("  5. 05_Harmony_AfterIntegration.pdf\n")
cat("  6. 06_ClustreePlot.pdf\n")
cat("  7. 07_UMAP_Plots.pdf\n")
cat("  8. 08_tSNE_Plots.pdf\n")
cat("  9. 09_QC_ViolinPlots_by_Cluster.pdf\n")
cat(" 10. sce_harmony_integrated.rds (main object)\n")
cat(" 11. cluster_assignment.csv\n\n")

cat("✓ Harmony integration complete\n")
cat("✓ Batch effects removed across samples\n")
cat("✓ Clustering performed\n")
cat("✓ All visualizations saved\n\n")

cat("NEXT STEPS:\n")
cat("1. Examine clustree plot to verify resolution choice\n")
cat("2. Check UMAP/t-SNE plots for integration quality\n")
cat("3. Use 'scRNA_harmony' object for marker identification\n")
cat("4. Proceed to Step 4 (differential expression analysis)\n")


# ============================================================#
# Step4. Doublet Detection and Removal======================
# ============================================================#
# Description: This step identifies and removes cell doublets (multiple cells
#              mistakenly captured together) using DoubletFinder algorithm.
#              Uses existing PCA dimensions and clustering from Step 3.
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 4: DOUBLET DETECTION AND REMOVAL\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

# Load required libraries
library(DoubletFinder)
library(tidyverse)
library(dplyr)
library(tibble)
library(patchwork)

# ============================================================#
# 1. SETUP AND CREATE OUTPUT FOLDER
# ============================================================#

cat("1. Setting up doublet detection...\n")

# Create descriptive folder name
timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
folder_name <- sprintf("04_Doublet_removal_%s", timestamp)

if (!dir.exists(folder_name)) {
  dir.create(folder_name, recursive = TRUE)
  cat("   Created output folder:", folder_name, "\n")
}

# Assign the Harmony-integrated object from Step 3
cat("   Using Harmony-integrated object from Step 3...\n")
sce <- scRNA_harmony
cat("   Cells in dataset:", format(ncol(sce), big.mark = ","), "\n")

# ============================================================#
# 2. USE EXISTING PARAMETERS FROM STEP 3
# ============================================================#

cat("\n2. Using existing parameters from Step 3...\n")

# Use the PCs from Step 3 (30 PCs were used)
pc.nums <- 30  # From your Step 3: pc.nums = 30
cat("   Using existing PCA dimensions:", pc.nums, "\n")

# Use existing clustering resolution from Step 3
cluster_resolution <- 0.3  # From your Step 3: resolution = 0.3
cat("   Using existing clustering resolution:", cluster_resolution, "\n")

# Check if clusters exist
if (!"seurat_clusters" %in% colnames(sce@meta.data)) {
  cat("   WARNING: seurat_clusters not found. Creating clusters with resolution", cluster_resolution, "\n")
  sce <- FindNeighbors(sce, reduction = "harmony", dims = 1:pc.nums)
  sce <- FindClusters(sce, resolution = cluster_resolution)
} else {
  cat("   ✓ Using existing seurat_clusters from Step 3\n")
}

# ============================================================#
# 3. DOUBLETFINDER SETUP AND PARAMETER ESTIMATION
# ============================================================#

cat("\n3. DoubletFinder parameter estimation...\n")

# Check if SampleID exists
if ("SampleID" %in% colnames(sce@meta.data)) {
  cat("   Sample detected:", unique(sce[['SampleID']]), "\n")
} else {
  cat("   Treating entire dataset as one sample\n")
}

# Calculate multiplet rate based on cell recovery
cat("   Estimating multiplet rate...\n")
multiplet_rates_10x <- data.frame(
  'Multiplet_rate' = c(0.004, 0.008, 0.0160, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076),
  'Loaded_cells' = c(800, 1600, 3200, 4800, 6400, 8000, 9600, 11200, 12800, 14400, 16000),
  'Recovered_cells' = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000)
)

multiplet_rate <- multiplet_rates_10x %>%
  dplyr::filter(Recovered_cells < nrow(sce@meta.data)) %>%
  dplyr::slice(which.max(Recovered_cells)) %>%
  dplyr::select(Multiplet_rate) %>%
  as.numeric()

cat("   Multiplet rate set to:", multiplet_rate, "\n")

# ============================================================#
# 4. PREPARE OBJECT FOR DOUBLETFINDER
# ============================================================#

cat("\n4. Preparing object for DoubletFinder...\n")

# Use existing PCA and clustering from Step 3
# No need to rerun PCA, UMAP, or clustering
cat("   Using existing PCA, UMAP, and clustering from Step 3\n")

# Check that we have the necessary reductions
if (!"pca" %in% names(sce@reductions)) {
  cat("   WARNING: PCA reduction not found. Running PCA...\n")
  sce <- RunPCA(sce, npcs = pc.nums, verbose = FALSE)
} else {
  cat("   ✓ Existing PCA reduction found\n")
}

if (!"umap" %in% names(sce@reductions)) {
  cat("   WARNING: UMAP reduction not found. Running UMAP...\n")
  sce <- RunUMAP(sce, reduction = "harmony", dims = 1:pc.nums)
} else {
  cat("   ✓ Existing UMAP reduction found\n")
}

# Create a copy for DoubletFinder (preserving original object)
cat("   Creating copy for DoubletFinder analysis...\n")
sample_for_doublet <- sce

# ============================================================#
# 5. PARAMETER SWEEP AND OPTIMAL PK IDENTIFICATION
# ============================================================#

cat("\n5. Finding optimal DoubletFinder parameters...\n")

cat("   Joining layers for parameter sweep...\n")
sample_joined <- JoinLayers(sample_for_doublet)

cat("   Performing parameter sweep...\n")
sweep_list <- paramSweep(sample_joined, PCs = 1:pc.nums, sct = FALSE)
sweep_stats <- summarizeSweep(sweep_list)
bcmvn <- find.pK(sweep_stats)

# Find optimal pK
optimal.pk <- bcmvn %>%
  dplyr::filter(BCmetric == max(BCmetric)) %>%
  dplyr::select(pK)
optimal.pk <- as.numeric(as.character(optimal.pk[[1]]))

cat("   Optimal pK value:", optimal.pk, "\n")

# Calculate homotypic doublet proportion
cat("   Calculating homotypic doublet proportion...\n")
annotations <- sample_for_doublet@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
cat("   Homotypic proportion:", homotypic.prop, "\n")

# Calculate expected doublets
nExp.poi <- round(multiplet_rate * nrow(sample_for_doublet@meta.data))
nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))

cat("   Expected doublets:", nExp.poi, "\n")
cat("   Adjusted expected doublets:", nExp.poi.adj, "\n")

# ============================================================#
# 6. RUN DOUBLETFINDER WITH EXISTING PARAMETERS
# ============================================================#

cat("\n6. Running DoubletFinder with existing parameters...\n")

sample_joined <- doubletFinder(seu = sample_joined,
                               PCs = 1:pc.nums,  # Use existing PCs
                               pK = optimal.pk,
                               nExp = nExp.poi.adj)

# Rename metadata column
colnames(sample_joined@meta.data)[grepl('DF.classifications.*', colnames(sample_joined@meta.data))] <- "doublet_finder"

# Extract results
double_finder_res <- sample_joined@meta.data['doublet_finder']
double_finder_res <- rownames_to_column(double_finder_res, "row_names")

cat("   DoubletFinder completed\n")

# ============================================================#
# 7. ADD DOUBLET RESULTS TO ORIGINAL OBJECT
# ============================================================#

cat("\n7. Adding doublet information to Seurat object...\n")

# Prepare metadata
sce_metadata <- sce@meta.data
sce_metadata <- data.frame(bind_rows(double_finder_res))
rownames(sce_metadata) <- sce_metadata$row_names
sce_metadata$row_names <- NULL

# Add to original Seurat object
sce <- AddMetaData(sce, sce_metadata, col.name = 'doublet_finder')

# Check doublet statistics
doublet_stats <- table(sce$doublet_finder)
cat("\n   Doublet detection results:\n")
for (i in seq_along(doublet_stats)) {
  cat(sprintf("     %-10s: %6d cells (%.2f%%)\n",
              names(doublet_stats)[i],
              doublet_stats[i],
              100 * doublet_stats[i] / sum(doublet_stats)))
}

# ============================================================#
# 8. VISUALIZE DOUBLET RESULTS
# ============================================================#

cat("\n8. Visualizing doublet detection results...\n")

# Create violin plots comparing singlets vs doublets
doublet_vln_plot <- VlnPlot(sce, split.by = "doublet_finder",
                            features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribo"),
                            ncol = 2, pt.size = 0) +
  plot_annotation(title = "QC Metrics: Singlets vs Doublets",
                  subtitle = paste("Doublet rate:",
                                   round(100 * doublet_stats["Doublet"] / sum(doublet_stats), 2), "%",
                                   "| Using existing PCs:", pc.nums, "| Resolution:", cluster_resolution)) +
  theme(legend.position = 'right')

# Save violin plot
pdf(file.path(folder_name, "01_Doublet_QC_ViolinPlots.pdf"), width = 10, height = 8)
print(doublet_vln_plot)
dev.off()
cat("   ✓ Doublet QC violin plots saved\n")

# UMAP visualization of doublets using existing UMAP
cat("   Creating UMAP visualization using existing UMAP...\n")
umap_doublet <- DimPlot(sce,
                        reduction = "umap",  # Using existing UMAP from Step 3
                        group.by = "doublet_finder",
                        cols = c("Singlet" = "blue", "Doublet" = "red")) +
  ggtitle("UMAP: Singlets (blue) vs Doublets (red)") +
  labs(subtitle = paste("Using existing UMAP from Step 3"))

pdf(file.path(folder_name, "02_Doublet_UMAP_Visualization.pdf"), width = 8, height = 6)
print(umap_doublet)
dev.off()
cat("   ✓ Doublet UMAP visualization saved\n")

# ============================================================#
# 9. REMOVE DOUBLETS AND CREATE SINGLET OBJECT
# ============================================================#

cat("\n9. Removing doublets...\n")

# Create singlet-only object
sce_singlets <- subset(sce, doublet_finder == "Singlet")

cat("   Cells before doublet removal:", format(ncol(sce), big.mark = ","), "\n")
cat("   Cells after doublet removal: ", format(ncol(sce_singlets), big.mark = ","), "\n")
cat("   Doublets removed:           ", format(ncol(sce) - ncol(sce_singlets), big.mark = ","), "\n")
cat("   Doublet removal rate:       ",
    round(100 * (ncol(sce) - ncol(sce_singlets)) / ncol(sce), 2), "%\n")

# ============================================================#
# 10. UPDATE METADATA AND REORDER FACTORS
# ============================================================#

cat("\n10. Updating metadata...\n")

# Create ordered factor for treatment groups
if ("treatment" %in% colnames(sce_singlets@meta.data)) {
  cat("   Creating ordered 'type' factor from treatment...\n")
  sce_singlets$type <- factor(sce_singlets$treatment,
                              levels = c("NC", "Bi_PD1", "RT_PD1", "RT_Bi_PD1"))
  sce_singlets$treatment <- NULL
  cat("   ✓ Treatment groups reordered as: NC, Bi_PD1, RT_PD1, RT_Bi_PD1\n")
}

# Check final metadata
cat("\n   Final metadata columns:\n")
print(colnames(sce_singlets@meta.data))

# ============================================================#
# 11. SAVE RESULTS
# ============================================================#

cat("\n11. Saving results...\n")

# Save singlet-only object
saveRDS(sce_singlets, file.path(folder_name, "sce_singlets_only.rds"))
cat("   ✓ Singlet-only object saved: sce_singlets_only.rds\n")

# Save doublet statistics
doublet_summary <- data.frame(
  Stage = c("Before doublet removal", "After doublet removal", "Doublets removed"),
  Cell_Count = c(ncol(sce), ncol(sce_singlets), ncol(sce) - ncol(sce_singlets)),
  Percentage = c(100,
                 round(100 * ncol(sce_singlets) / ncol(sce), 2),
                 round(100 * (ncol(sce) - ncol(sce_singlets)) / ncol(sce), 2))
)

write.csv(doublet_summary,
          file.path(folder_name, "doublet_removal_summary.csv"),
          row.names = FALSE)
cat("   ✓ Doublet removal summary saved\n")

# Save parameters used
params_summary <- data.frame(
  Parameter = c("PCs_used", "Clustering_resolution", "Multiplet_rate",
                "Optimal_pK", "Homotypic_prop", "Expected_doublets", "Adjusted_doublets"),
  Value = c(pc.nums, cluster_resolution, multiplet_rate, optimal.pk,
            homotypic.prop, nExp.poi, nExp.poi.adj),
  Source = c("From Step 3", "From Step 3", "Calculated", "Calculated",
             "Calculated", "Calculated", "Calculated")
)

write.csv(params_summary,
          file.path(folder_name, "doubletfinder_parameters.csv"),
          row.names = FALSE)
cat("   ✓ DoubletFinder parameters saved\n")

# ============================================================#
# 12. FINAL SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 4 COMPLETE: DOUBLET REMOVAL\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

cat("\nSUMMARY:\n")
cat("Output folder:      ", folder_name, "\n")
cat("Input cells:        ", format(ncol(sce), big.mark = ","), "\n")
cat("Singlets kept:      ", format(ncol(sce_singlets), big.mark = ","), "\n")
cat("Doublets removed:   ", format(ncol(sce) - ncol(sce_singlets), big.mark = ","),
    " (", round(100 * (ncol(sce) - ncol(sce_singlets)) / ncol(sce), 2), "%)\n")

cat("\nPARAMETERS USED (from Step 3):\n")
cat("  PCA dimensions:        ", pc.nums, "\n")
cat("  Clustering resolution: ", cluster_resolution, "\n")

cat("\nDOUBLET DETECTION RESULTS:\n")
cat("  Multiplet rate:        ", multiplet_rate, "\n")
cat("  Optimal pK:            ", optimal.pk, "\n")
cat("  Homotypic proportion:  ", round(homotypic.prop, 3), "\n")

cat("\nOUTPUT FILES GENERATED:\n")
cat("  1. 01_Doublet_QC_ViolinPlots.pdf\n")
cat("  2. 02_Doublet_UMAP_Visualization.pdf\n")
cat("  3. sce_singlets_only.rds (main object)\n")
cat("  4. doublet_removal_summary.csv\n")
cat("  5. doubletfinder_parameters.csv\n\n")

cat("✓ Doublet detection complete\n")
cat("✓ Using existing PCA and clustering from Step 3\n")
cat("✓ Doublets identified and removed\n")
cat("✓ Clean singlet-only dataset ready for downstream analysis\n\n")



# ============================================================#
# Step5. Ambient RNA Removal (decontX)========================
# ============================================================#
# Description: This step removes ambient RNA contamination using decontX
#              and filters cells based on contamination levels.
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 5: AMBIENT RNA REMOVAL USING DECONTX\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

# Load required libraries
library(Seurat)
library(decontX)
library(ggplot2)
library(patchwork)

# ============================================================#
# 1. SETUP AND CREATE OUTPUT FOLDER
# ============================================================#

cat("1. Setting up decontX analysis...\n")

# Create descriptive folder name
timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
folder_name <- sprintf("05_decontX_contamination_%.1f_%s", 0.2, timestamp)

if (!dir.exists(folder_name)) {
  dir.create(folder_name, recursive = TRUE)
  cat("   Created output folder:", folder_name, "\n")
}

# Load the singlet-only object from Step 4
cat("   Loading singlet-only object from Step 4...\n")
sce_singlets <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/01_Preprocess/04_Doublet_removal_20251203_1727/sce_singlets_only.rds")
sce <- sce_singlets

cat("   Cells in dataset:", format(ncol(sce), big.mark = ","), "\n")
cat("   Genes in dataset:", format(nrow(sce), big.mark = ","), "\n")

# ============================================================#
# 2. RUN DECONTX FOR CONTAMINATION ESTIMATION
# ============================================================#

cat("\n2. Running decontX for contamination estimation...\n")

# Extract raw counts matrix
cat("   Extracting raw counts...\n")
if ("counts" %in% names(sce@assays$RNA@layers)) {
  counts <- LayerData(sce, assay = "RNA", layer = "counts")
} else if ("counts" %in% SlotNames(sce@assays$RNA)) {
  counts <- GetAssayData(sce, assay = "RNA", slot = "counts")
} else {
  counts <- GetAssayData(sce, assay = "RNA", slot = "data")
  cat("   ⚠️ Using normalized data (raw counts not found)\n")
}

cat("   Running decontX algorithm...\n")
start_time <- Sys.time()
decontX_results <- decontX(counts)
end_time <- Sys.time()

cat("   decontX completed in", round(difftime(end_time, start_time, units = "secs"), 1), "seconds\n")

# Add contamination scores to metadata
cat("   Adding contamination scores to metadata...\n")
sce$Contamination <- decontX_results$contamination

# Check contamination distribution
cat("\n   Contamination score summary:\n")
contamination_summary <- summary(sce$Contamination)
print(contamination_summary)

# Save contamination statistics
contamination_stats <- data.frame(
  Metric = c("Mean", "Median", "Min", "Max", "SD"),
  Value = c(mean(sce$Contamination),
            median(sce$Contamination),
            min(sce$Contamination),
            max(sce$Contamination),
            sd(sce$Contamination))
)

write.csv(contamination_stats,
          file.path(folder_name, "contamination_statistics.csv"),
          row.names = FALSE)
cat("   ✓ Contamination statistics saved\n")

# ============================================================#
# 3. VISUALIZE CONTAMINATION BEFORE FILTERING
# ============================================================#

cat("\n3. Visualizing contamination before filtering...\n")

# Feature plot of contamination
cat("   Creating contamination feature plot...\n")
p_contamination <- FeaturePlot(sce,
                               features = 'Contamination',
                               raster = FALSE,
                               reduction = "umap") +
  scale_color_viridis_c(option = "plasma") +
  ggtitle(paste('Contamination Scores -', format(ncol(sce), big.mark = ","), 'cells')) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())

pdf(file.path(folder_name, "01_Contamination_Scores_UMAP.pdf"), width = 8, height = 6)
print(p_contamination)
dev.off()
cat("   ✓ Contamination UMAP plot saved\n")

# Histogram of contamination scores
cat("   Creating contamination histogram...\n")
p_histogram <- ggplot(data.frame(Contamination = sce$Contamination),
                      aes(x = Contamination)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0.2, color = "red", linetype = "dashed", size = 1) +
  labs(x = "Contamination Score", y = "Number of Cells",
       title = "Distribution of Contamination Scores",
       subtitle = paste("Red line: Filter threshold at 0.2")) +
  theme_bw()

pdf(file.path(folder_name, "02_Contamination_Distribution.pdf"), width = 8, height = 6)
print(p_histogram)
dev.off()
cat("   ✓ Contamination distribution plot saved\n")


# ============================================================#
# 4. TEST MULTIPLE CONTAMINATION THRESHOLDS WITH UMAP COMPARISONS
# ============================================================#

cat("\n4. Testing multiple contamination thresholds with UMAP comparisons...\n")

# Define thresholds to test based on your statistics
thresholds_to_test <- c(
  0.05,   # Very strict (median + small buffer)
  0.09,   # Mean contamination level
  0.10,   # Recommended: mean contamination
  0.15,   # Moderate
  0.20,   # Your original
  0.25    # Lenient
)

cat("   Testing", length(thresholds_to_test), "thresholds:\n")
for (i in seq_along(thresholds_to_test)) {
  cat(sprintf("     %d. Contamination < %.3f\n", i, thresholds_to_test[i]))
}

# Get total cells before filtering
cells_before <- ncol(sce)
cat("   Total cells before filtering:", format(cells_before, big.mark = ","), "\n")

# Store filtered objects for each threshold
filtered_objects <- list()
threshold_results <- data.frame()

# Create a list to store UMAP plots
umap_plots_before <- list()
umap_plots_after <- list()

# 4.1. CREATE BEFORE FILTERING UMAP (BASELINE)
cat("\n   Creating baseline UMAP (before filtering)...\n")
p_before_base <- DimPlot(sce,
                         reduction = "umap",
                         raster = FALSE,
                         label = TRUE,
                         label.size = 4) +
  ggtitle("BEFORE FILTERING") +
  labs(subtitle = paste(format(cells_before, big.mark = ","), "cells")) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5))

# Add contamination feature plot
p_contam_base <- FeaturePlot(sce,
                             features = 'Contamination',
                             raster = FALSE,
                             reduction = "umap",
                             order = TRUE) +
  scale_color_viridis_c(option = "plasma") +
  ggtitle("Contamination Scores") +
  labs(subtitle = paste("Mean:", round(mean(sce$Contamination), 3))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 12),
        plot.subtitle = element_text(hjust = 0.5))

# Combine baseline plots
umap_plots_before[["Baseline"]] <- p_before_base | p_contam_base

# 4.2. TEST EACH THRESHOLD
cat("\n   Testing each threshold and creating UMAP comparisons...\n")

for (threshold in thresholds_to_test) {
  threshold_label <- sprintf("Threshold_%.3f", threshold)
  cat(sprintf("\n     Testing threshold: %.3f...\n", threshold))

  # Filter cells
  sce_filtered <- sce[, sce$Contamination < threshold]
  cells_kept <- ncol(sce_filtered)
  cells_removed <- cells_before - cells_kept
  removal_pct <- round(100 * cells_removed / cells_before, 1)

  # Store filtered object
  filtered_objects[[threshold_label]] <- sce_filtered

  # Calculate statistics
  high_contam_cells <- sce$Contamination[sce$Contamination >= threshold]
  if (length(high_contam_cells) > 0) {
    removed_contamination <- mean(high_contam_cells)
  } else {
    removed_contamination <- NA
  }

  # Store results
  threshold_results <- rbind(threshold_results, data.frame(
    Threshold = threshold,
    Cells_Kept = cells_kept,
    Cells_Removed = cells_removed,
    Percent_Kept = 100 - removal_pct,
    Percent_Removed = removal_pct,
    Mean_Contamination_Removed = ifelse(is.na(removed_contamination), 0, round(removed_contamination, 3)),
    Max_Contamination_Kept = max(sce_filtered$Contamination)
  ))

  # 4.3. CREATE UMAP PLOTS FOR THIS THRESHOLD
  cat("       Creating UMAP visualization...\n")

  # Create UMAP plot for filtered data
  p_umap_filtered <- DimPlot(sce_filtered,
                             reduction = "umap",
                             raster = FALSE,
                             label = TRUE,
                             label.size = 4) +
    ggtitle(sprintf("Threshold: < %.3f", threshold)) +
    labs(subtitle = paste(format(cells_kept, big.mark = ","),
                          "cells kept (", 100 - removal_pct, "%)")) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))

  # Create contamination plot for filtered data
  p_contam_filtered <- FeaturePlot(sce_filtered,
                                   features = 'Contamination',
                                   raster = FALSE,
                                   reduction = "umap",
                                   order = TRUE) +
    scale_color_viridis_c(option = "plasma", limits = c(0, max(sce$Contamination))) +
    ggtitle("Contamination Scores") +
    labs(subtitle = paste("Max:", round(max(sce_filtered$Contamination), 3))) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 12),
          plot.subtitle = element_text(hjust = 0.5))

  # Store plots
  umap_plots_after[[threshold_label]] <- p_umap_filtered | p_contam_filtered

  cat(sprintf("       Kept: %d cells (%.1f%%), Removed: %d cells (%.1f%%)\n",
              cells_kept, 100 - removal_pct, cells_removed, removal_pct))
}

# 4.4. PRINT AND SAVE THRESHOLD RESULTS
cat("\n   THRESHOLD TESTING RESULTS:\n")
cat("   ┌──────────┬────────────┬──────────────┬─────────┬────────────┬──────────────────────┐\n")
cat("   │ Threshold│ Cells Kept │Cells Removed │ % Kept  │ % Removed  │ Mean Contam Removed │\n")
cat("   ├──────────┼────────────┼──────────────┼─────────┼────────────┼──────────────────────┤\n")
for (i in 1:nrow(threshold_results)) {
  cat(sprintf("   │ %8.3f │ %10d │ %12d │ %7.1f │ %10.1f │ %18.3f │\n",
              threshold_results$Threshold[i],
              threshold_results$Cells_Kept[i],
              threshold_results$Cells_Removed[i],
              threshold_results$Percent_Kept[i],
              threshold_results$Percent_Removed[i],
              threshold_results$Mean_Contamination_Removed[i]))
}
cat("   └──────────┴────────────┴──────────────┴─────────┴────────────┴──────────────────────┘\n")

# Save threshold testing results
write.csv(threshold_results,
          file.path(folder_name, "threshold_testing_results.csv"),
          row.names = FALSE)
cat("   ✓ Threshold testing results saved\n")

# 4.5. SAVE ALL UMAP COMPARISON PLOTS
cat("\n   Saving UMAP comparison plots...\n")

# Save baseline plot
pdf(file.path(folder_name, "05a_Baseline_UMAP_Before_Filtering.pdf"), width = 14, height = 7)
print(umap_plots_before[["Baseline"]])
dev.off()

# Save individual threshold plots
for (i in seq_along(thresholds_to_test)) {
  threshold <- thresholds_to_test[i]
  threshold_label <- sprintf("Threshold_%.3f", threshold)

  pdf(file.path(folder_name,
                sprintf("05b_UMAP_Threshold_%.3f.pdf", threshold)),
      width = 14, height = 7)
  print(umap_plots_after[[threshold_label]])
  dev.off()

  # Also save the filtered object for this threshold
  saveRDS(filtered_objects[[threshold_label]],
          file.path(folder_name,
                    sprintf("sce_filtered_threshold_%.3f.rds", threshold)))
}
cat("   ✓ Individual threshold UMAP plots saved\n")

# 4.6. CREATE COMPREHENSIVE COMPARISON GRID
cat("   Creating comprehensive comparison grid...\n")

# Create a grid of all thresholds for easy comparison
all_plots <- list()

# Add baseline
all_plots[[1]] <- p_before_base +
  labs(subtitle = paste("BASELINE:", format(cells_before, big.mark = ","), "cells"))

# Add each threshold
for (i in seq_along(thresholds_to_test)) {
  threshold <- thresholds_to_test[i]
  threshold_label <- sprintf("Threshold_%.3f", threshold)
  sce_filtered <- filtered_objects[[threshold_label]]

  p <- DimPlot(sce_filtered,
               reduction = "umap",
               raster = FALSE,
               label = FALSE) +  # No labels for cleaner grid
    ggtitle(sprintf("< %.3f", threshold)) +
    labs(subtitle = paste(format(ncol(sce_filtered), big.mark = ","),
                          "cells (",
                          round(100 * ncol(sce_filtered) / cells_before, 1), "%)")) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 9))

  all_plots[[i + 1]] <- p
}

# Arrange in grid (2x3 for 6 thresholds + baseline = 7 plots)
# We'll do 2 rows: baseline + 3 thresholds per row
comparison_grid <- wrap_plots(
  all_plots[[1]], all_plots[[2]], all_plots[[3]], all_plots[[4]],
  all_plots[[5]], all_plots[[6]], all_plots[[7]],
  ncol = 4, nrow = 2
) + plot_annotation(
  title = "UMAP Comparison: Different Contamination Thresholds",
  subtitle = paste("Total cells before filtering:", format(cells_before, big.mark = ",")),
  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                plot.subtitle = element_text(hjust = 0.5, size = 12))
)

pdf(file.path(folder_name, "05c_All_Thresholds_UMAP_Grid.pdf"), width = 18, height = 10)
print(comparison_grid)
dev.off()
cat("   ✓ Comprehensive UMAP comparison grid saved\n")

# 4.7. CREATE CLUSTER COMPOSITION COMPARISON
cat("   Analyzing cluster composition changes...\n")

if ("seurat_clusters" %in% colnames(sce@meta.data)) {
  # Get baseline cluster counts
  baseline_clusters <- as.data.frame(table(sce$seurat_clusters))
  colnames(baseline_clusters) <- c("Cluster", "Baseline")

  # Add counts for each threshold
  cluster_comparison <- baseline_clusters

  for (threshold in thresholds_to_test) {
    threshold_label <- sprintf("Threshold_%.3f", threshold)
    sce_filtered <- filtered_objects[[threshold_label]]

    threshold_counts <- as.data.frame(table(sce_filtered$seurat_clusters))
    colnames(threshold_counts) <- c("Cluster", sprintf("Threshold_%.3f", threshold))

    cluster_comparison <- merge(cluster_comparison, threshold_counts,
                                by = "Cluster", all = TRUE)
  }

  # Replace NA with 0
  cluster_comparison[is.na(cluster_comparison)] <- 0

  # Calculate percentages
  for (col in colnames(cluster_comparison)[-1]) {
    percent_col <- paste0(col, "_Percent")
    cluster_comparison[[percent_col]] <- round(100 * cluster_comparison[[col]] / sum(cluster_comparison[[col]]), 1)
  }

  # Save cluster comparison
  write.csv(cluster_comparison,
            file.path(folder_name, "cluster_composition_comparison.csv"),
            row.names = FALSE)
  cat("   ✓ Cluster composition comparison saved\n")

  # Print summary of major changes
  cat("\n   CLUSTER SIZE CHANGES (from baseline to threshold 0.10):\n")
  if ("Threshold_0.100" %in% colnames(cluster_comparison)) {
    changes <- data.frame(
      Cluster = cluster_comparison$Cluster,
      Baseline = cluster_comparison$Baseline,
      Threshold_0.10 = cluster_comparison$Threshold_0.100,
      Change = cluster_comparison$Threshold_0.100 - cluster_comparison$Baseline,
      Percent_Change = round(100 * (cluster_comparison$Threshold_0.100 - cluster_comparison$Baseline) /
                               cluster_comparison$Baseline, 1)
    )

    # Print clusters with largest changes
    changes_sorted <- changes[order(abs(changes$Percent_Change), decreasing = TRUE), ]
    cat("   Top 5 clusters with largest percentage changes:\n")
    for (i in 1:min(5, nrow(changes_sorted))) {
      cat(sprintf("     Cluster %2s: %6d → %6d (%+6d, %+5.1f%%)\n",
                  changes_sorted$Cluster[i],
                  changes_sorted$Baseline[i],
                  changes_sorted$Threshold_0.10[i],
                  changes_sorted$Change[i],
                  changes_sorted$Percent_Change[i]))
    }
  }
}

# ============================================================#
# 5. APPLY SELECTED THRESHOLD (0.25)
# ============================================================#

cat("\n5. Applying selected contamination threshold: 0.25\n")

selected_threshold <- 0.25
cat("   Selected threshold: contamination <", selected_threshold, "\n")
cat("   (This is the most lenient threshold, keeping 97.2% of cells)\n\n")

# Get the pre-filtered object for this threshold
threshold_label <- sprintf("Threshold_%.3f", selected_threshold)
sce_filtered <- filtered_objects[[threshold_label]]

cells_after <- ncol(sce_filtered)
cells_removed <- cells_before - cells_after
removal_percentage <- round(100 * cells_removed / cells_before, 1)

# Get the specific row from threshold results
threshold_row <- threshold_results[threshold_results$Threshold == selected_threshold, ]

cat("   FILTERING RESULTS with threshold", selected_threshold, ":\n")
cat("   ┌──────────────────┬──────────────────────┐\n")
cat(sprintf("   │ %-16s │ %-20s │\n", "Metric", "Value"))
cat("   ├──────────────────┼──────────────────────┤\n")
cat(sprintf("   │ %-16s │ %-20s │\n", "Threshold", sprintf("%.3f", selected_threshold)))
cat(sprintf("   │ %-16s │ %-20s │\n", "Cells before", format(cells_before, big.mark = ",")))
cat(sprintf("   │ %-16s │ %-20s │\n", "Cells after", format(cells_after, big.mark = ",")))
cat(sprintf("   │ %-16s │ %-20s │\n", "Cells removed", format(cells_removed, big.mark = ",")))
cat(sprintf("   │ %-16s │ %-20s │\n", "% Kept", sprintf("%.1f%%", threshold_row$Percent_Kept)))
cat(sprintf("   │ %-16s │ %-20s │\n", "% Removed", sprintf("%.1f%%", threshold_row$Percent_Removed)))
cat(sprintf("   │ %-16s │ %-20s │\n", "Mean contam removed", sprintf("%.3f", threshold_row$Mean_Contamination_Removed)))
cat(sprintf("   │ %-16s │ %-20s │\n", "Max contam kept", sprintf("%.3f", threshold_row$Max_Contamination_Kept)))
cat("   └──────────────────┴──────────────────────┘\n\n")

# ============================================================#
# 6. CREATE FINAL COMPARISON PLOTS FOR SELECTED THRESHOLD
# ============================================================#

cat("\n6. Creating final comparison plots for threshold 0.25...\n")

# Create label for after filtering stage
after_label <- sprintf("After (contamination < %.2f)", selected_threshold)

# 6.1. Before/After UMAP comparison
cat("   Creating before/after UMAP comparison...\n")
final_before_umap <- DimPlot(sce,
                             reduction = "umap",
                             raster = FALSE,
                             label = FALSE) +
  ggtitle("BEFORE FILTERING") +
  labs(subtitle = paste(format(cells_before, big.mark = ","), "cells")) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5))

final_after_umap <- DimPlot(sce_filtered,
                            reduction = "umap",
                            raster = FALSE,
                            label = FALSE) +
  ggtitle(after_label) +
  labs(subtitle = paste(format(cells_after, big.mark = ","),
                        "cells (", threshold_row$Percent_Kept, "% kept)")) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5))

final_umap_comparison <- final_before_umap | final_after_umap

pdf(file.path(folder_name, "06_Final_Before_After_UMAP_Threshold_0.25.pdf"),
    width = 14, height = 7)
print(final_umap_comparison)
dev.off()
cat("   ✓ Final UMAP comparison saved\n")

# 6.2. Before/After contamination distribution
cat("   Creating contamination distribution comparison...\n")
contam_data <- data.frame(
  Contamination = c(sce$Contamination, sce_filtered$Contamination),
  Stage = rep(c("Before Filtering", after_label),
              c(cells_before, cells_after))
)

dist_plot <- ggplot(contam_data, aes(x = Contamination, fill = Stage)) +
  geom_density(alpha = 0.6) +
  geom_vline(xintercept = selected_threshold,
             linetype = "dashed",
             color = "red",
             size = 1) +
  labs(x = "Contamination Score",
       y = "Density",
       title = "Contamination Distribution: Before vs After Filtering",
       subtitle = sprintf("Threshold: %.2f | Removed: %.1f%% of cells",
                          selected_threshold, removal_percentage)) +
  scale_fill_manual(
    values = c("steelblue", "coral"),
    labels = c("Before Filtering", after_label),
    name = "Stage"
  ) +
  theme_bw() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

pdf(file.path(folder_name, "07_Contamination_Distribution_Comparison_0.25.pdf"),
    width = 10, height = 6)
print(dist_plot)
dev.off()
cat("   ✓ Contamination distribution comparison saved\n")

# 6.3. Cluster composition changes (detailed)
if ("seurat_clusters" %in% colnames(sce@meta.data)) {
  cat("   Creating cluster composition analysis...\n")

  # Get cluster counts
  clusters_before <- as.data.frame(table(sce$seurat_clusters))
  clusters_after <- as.data.frame(table(sce_filtered$seurat_clusters))

  # Merge and calculate changes
  cluster_changes <- merge(clusters_before, clusters_after,
                           by = "Var1", all = TRUE,
                           suffixes = c("_Before", "_After"))
  colnames(cluster_changes) <- c("Cluster", "Before", "After")

  # Replace NA with 0
  cluster_changes[is.na(cluster_changes)] <- 0

  # Calculate changes
  cluster_changes$Change <- cluster_changes$After - cluster_changes$Before
  cluster_changes$Percent_Change <- round(100 * cluster_changes$Change / cluster_changes$Before, 1)
  cluster_changes$Percent_of_Total_Before <- round(100 * cluster_changes$Before / sum(cluster_changes$Before), 1)
  cluster_changes$Percent_of_Total_After <- round(100 * cluster_changes$After / sum(cluster_changes$After), 1)

  # Save detailed cluster changes
  write.csv(cluster_changes,
            file.path(folder_name, "final_cluster_changes_threshold_0.25.csv"),
            row.names = FALSE)

  # Create cluster change visualization
  cluster_plot_data <- cluster_changes
  cluster_plot_data$Direction <- ifelse(cluster_plot_data$Change > 0, "Increased",
                                        ifelse(cluster_plot_data$Change < 0, "Decreased", "No Change"))

  cluster_change_plot <- ggplot(cluster_plot_data,
                                aes(x = reorder(Cluster, Percent_Change),
                                    y = Percent_Change,
                                    fill = Direction)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = sprintf("%+.1f%%", Percent_Change)),
              hjust = ifelse(cluster_plot_data$Percent_Change >= 0, -0.1, 1.1),
              size = 3) +
    coord_flip() +
    labs(x = "Cluster",
         y = "Percentage Change (%)",
         title = "Cluster Composition Changes After Filtering",
         subtitle = sprintf("Threshold: contamination < %.2f", selected_threshold)) +
    scale_fill_manual(values = c("Increased" = "steelblue",
                                 "Decreased" = "coral",
                                 "No Change" = "gray70")) +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5))

  pdf(file.path(folder_name, "08_Cluster_Changes_Threshold_0.25.pdf"),
      width = 10, height = max(6, nrow(cluster_changes) * 0.3))
  print(cluster_change_plot)
  dev.off()
  cat("   ✓ Cluster changes visualization saved\n")

  # Print cluster change summary
  cat("\n   CLUSTER COMPOSITION CHANGES:\n")
  cat("   Cluster |  Before  |   After   |  Change  | % Change | % of Total (Before → After)\n")
  cat("   --------+----------+-----------+----------+----------+----------------------------\n")
  for (i in 1:nrow(cluster_changes)) {
    cat(sprintf("   %7s | %8d | %9d | %8d | %8.1f | %5.1f%% → %5.1f%%\n",
                cluster_changes$Cluster[i],
                cluster_changes$Before[i],
                cluster_changes$After[i],
                cluster_changes$Change[i],
                cluster_changes$Percent_Change[i],
                cluster_changes$Percent_of_Total_Before[i],
                cluster_changes$Percent_of_Total_After[i]))
  }
}

# ============================================================#
# 7. SAVE FINAL FILTERED OBJECT
# ============================================================#

cat("\n7. Saving final filtered object...\n")

# Save final filtered object
saveRDS(sce_filtered, file.path(folder_name, "sce_decontX_filtered_threshold_0.25.rds"))
cat("   ✓ Final filtered object saved: sce_decontX_filtered_threshold_0.25.rds\n")

# Also save a simpler name for convenience
saveRDS(sce_filtered, file.path(folder_name, "sce_final_filtered.rds"))
cat("   ✓ Convenience copy saved: sce_final_filtered.rds\n")

# Save final filtering summary
final_summary <- data.frame(
  Parameter = c("Contamination_Threshold",
                "Cells_Before_Filtering",
                "Cells_After_Filtering",
                "Cells_Removed",
                "Percent_Kept",
                "Percent_Removed",
                "Mean_Contamination_Before",
                "Mean_Contamination_After",
                "Max_Contamination_Before",
                "Max_Contamination_After"),
  Value = c(selected_threshold,
            cells_before,
            cells_after,
            cells_removed,
            threshold_row$Percent_Kept,
            threshold_row$Percent_Removed,
            round(mean(sce$Contamination), 3),
            round(mean(sce_filtered$Contamination), 3),
            round(max(sce$Contamination), 3),
            round(max(sce_filtered$Contamination), 3))
)

write.csv(final_summary,
          file.path(folder_name, "final_filtering_summary_0.25.csv"),
          row.names = FALSE)
cat("   ✓ Final filtering summary saved\n")

# ============================================================#
# 8. FINAL SUMMARY
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 5 COMPLETE: DECONTX FILTERING (THRESHOLD = 0.25)\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

cat("\nSUMMARY:\n")
cat("Output folder:      ", folder_name, "\n")
cat("Selected threshold: contamination <", selected_threshold, "\n")
cat("Cells before:       ", format(cells_before, big.mark = ","), "\n")
cat("Cells after:        ", format(cells_after, big.mark = ","),
    " (", threshold_row$Percent_Kept, "% kept)\n", sep = "")
cat("Cells removed:      ", format(cells_removed, big.mark = ","),
    " (", threshold_row$Percent_Removed, "%)\n", sep = "")
cat("Mean contamination: ", round(mean(sce_filtered$Contamination), 3),
    " (was ", round(mean(sce$Contamination), 3), " before)\n", sep = "")

cat("\nOUTPUT FILES GENERATED:\n")
cat("  1. sce_decontX_filtered_threshold_0.25.rds (main object)\n")
cat("  2. sce_final_filtered.rds (convenience copy)\n")
cat("  3. 06_Final_Before_After_UMAP_Threshold_0.25.pdf\n")
cat("  4. 07_Contamination_Distribution_Comparison_0.25.pdf\n")
cat("  5. 08_Cluster_Changes_Threshold_0.25.pdf\n")
cat("  6. final_filtering_summary_0.25.csv\n")
cat("  7. final_cluster_changes_threshold_0.25.csv\n")
cat("  8. All individual threshold test files from Section 4\n\n")

cat("✓ decontX contamination filtering complete\n")
cat("✓ Threshold 0.25 applied (lenient filtering)\n")
cat("✓ Only ", removal_percentage, "% of cells removed\n", sep = "")
cat("✓ Final dataset ready for downstream analysis\n\n")

cat("NEXT STEPS:\n")
cat("1. Use 'sce_filtered' object for cell type annotation\n")
cat("2. Object has been cleaned of highly contaminated cells\n")
cat("3. All contamination scores are preserved in metadata\n")
cat("4. Proceed to Step 6: Cell type identification\n")

# Assign the final object for immediate use
cat("\nNote: The filtered object is available as 'sce_filtered'\n")
cat("      You can also load it from: ",
    file.path(folder_name, "sce_final_filtered.rds"), "\n\n")

# ============================================================#
# Step6: Remove clusters with less than 50 cells=====
# ============================================================#

cat("Step6: Removing clusters with less than 50 cells\n")

# Create subfolder for Step 6 results
step6_folder <- "06_Cluster_Cleaning"
if (!dir.exists(step6_folder)) {
  dir.create(step6_folder, recursive = TRUE)
}
cat("Results will be saved in:", step6_folder, "\n\n")

# Check current cluster distribution
sce.ambient <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/01_Preprocess/05_decontX_contamination_0.2_20251204_0917/sce_final_filtered.rds")

cluster_counts <- table(Idents(sce.ambient))
cat("Current cluster counts:\n")
print(cluster_counts)

# Identify clusters with < 50 cells
clusters_to_remove <- names(cluster_counts[cluster_counts < 50])
cat("\nClusters to remove (< 50 cells):", clusters_to_remove, "\n")

# Remove small clusters
sce.cleaned <- subset(sce.ambient, idents = clusters_to_remove, invert = TRUE)

cat("\nNew cluster counts after cleaning:\n")
new_counts <- table(Idents(sce.cleaned))
print(new_counts)

# Regenerate UMAP
sce.cleaned <- RunUMAP(sce.cleaned, reduction = "pca", dims = 1:30)

# Regenerate t-SNE
sce.cleaned <- RunTSNE(sce.cleaned, reduction = "pca", dims = 1:30)

# Generate UMAP plot
umap_plot <- DimPlot(sce.cleaned, reduction = "umap", label = TRUE)

# Generate t-SNE plot
tsne_plot <- DimPlot(sce.cleaned, reduction = "tsne", label = TRUE)

# Save UMAP separately
pdf(file.path(step6_folder, "cleaned_umap.pdf"), width = 8, height = 6)
print(umap_plot)
dev.off()

# Save t-SNE separately
pdf(file.path(step6_folder, "cleaned_tsne.pdf"), width = 8, height = 6)
print(tsne_plot)
dev.off()

cat("\nUMAP saved as:", file.path(step6_folder, "cleaned_umap.pdf"), "\n")
cat("t-SNE saved as:", file.path(step6_folder, "cleaned_tsne.pdf"), "\n")

# Save cleaned object
saveRDS(sce.cleaned, file.path(step6_folder, "sce_cleaned_clusters.rds"))
cat("Cleaned object saved as:", file.path(step6_folder, "sce_cleaned_clusters.rds"), "\n")

# Summary
cat("\nSUMMARY:\n")
cat("Cells before:", ncol(sce.ambient), "\n")
cat("Cells after:", ncol(sce.cleaned), "\n")
cat("Cells removed:", ncol(sce.ambient) - ncol(sce.cleaned), "\n")
cat("Removal percentage:", round(100 * (ncol(sce.ambient) - ncol(sce.cleaned)) / ncol(sce.ambient), 2), "%\n")

cat("Step 6 completed successfully!\n")

# ============================================================#
# Step7: Generate Final UMAP and t-SNE Visualizations=====
# ============================================================#

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("STEP 7: GENERATING FINAL VISUALIZATIONS\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

# Create subfolder for Step 7 results
step7_folder <- "07_Final_Visualizations"
if (!dir.exists(step7_folder)) {
  dir.create(step7_folder, recursive = TRUE)
}
cat("Results will be saved in:", step7_folder, "\n\n")

# Use the cleaned object (sce)
cat("Using cleaned object for visualizations\n")


sce.singlets <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V3_Analysis/01_Preprocess/04_Doublet_removal_20251203_1727/sce_singlets_only.rds")
sce <-sce.singlets

# Generate UMAP plot
cat("1. Generating UMAP plot...\n")
umap_plot <- DimPlot(sce,
                     reduction = "umap",
                     label = TRUE,
                     label.size = 4,
                     repel = TRUE) +
  ggtitle("Final UMAP") +
  labs(subtitle = paste("Cells:", ncol(sce),
                        "| Clusters:", length(unique(Idents(sce))))) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5))

# Generate t-SNE plot
cat("2. Generating t-SNE plot...\n")
tsne_plot <- DimPlot(sce,
                     reduction = "tsne",
                     label = TRUE,
                     label.size = 4,
                     repel = TRUE) +
  ggtitle("Final t-SNE") +
  labs(subtitle = paste("Cells:", ncol(sce),
                        "| Clusters:", length(unique(Idents(sce))))) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5))


# Generate comparison plots
cat("3. Generating comparison plots...\n")

# t-SNE comparison plots
tsne_plot1 <- DimPlot(sce, reduction = "tsne", group.by = "orig.ident") +
  ggtitle("t-SNE by Sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

tsne_plot2 <- DimPlot(sce, reduction = "tsne", label = TRUE) +
  ggtitle("t-SNE by Cluster") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# UMAP comparison plots
umap_plot1 <- DimPlot(sce, reduction = "umap", group.by = "orig.ident") +
  ggtitle("UMAP by Sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

umap_plot2 <- DimPlot(sce, reduction = "umap", label = TRUE) +
  ggtitle("UMAP by Cluster") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Save t-SNE comparison
ggsave(tsne_plot1 | tsne_plot2,
       file = file.path(step7_folder, "tsne_comparison.pdf"),
       width = 12, height = 6)
cat("  - t-SNE comparison saved: tsne_comparison.pdf\n")

# Save UMAP comparison
ggsave(umap_plot1 | umap_plot2,
       file = file.path(step7_folder, "umap_comparison.pdf"),
       width = 12, height = 6)
cat("  - UMAP comparison saved: umap_comparison.pdf\n")

# Save plots separately
ggsave(tsne_plot1, file = file.path(step7_folder, "tsne_by_sample.pdf"), width = 8, height = 6)
ggsave(tsne_plot2, file = file.path(step7_folder, "tsne_by_cluster.pdf"), width = 8, height = 6)
ggsave(umap_plot1, file = file.path(step7_folder, "umap_by_sample.pdf"), width = 8, height = 6)
ggsave(umap_plot2, file = file.path(step7_folder, "umap_by_cluster.pdf"), width = 8, height = 6)

cat("  - Individual plots saved separately\n")

# Save final object
saveRDS(sce, file.path(step7_folder, "sce_final.rds"))
cat("✓ Final object saved: sce_final.rds\n\n")

cat("SUMMARY:\n")
cat("Cells in final object:", ncol(sce), "\n")
cat("Clusters in final object:", length(unique(Idents(sce))), "\n")
cat("Analysis pipeline complete!\n")
