# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("/mnt/home/lixuehan/Pyscienic/Projects/6000tumorcells/")
current_directory <- getwd()
print(current_directory)
# Load required libraries
library(Seurat)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(patchwork)

#### 1. Load and transpose the AUCell matrix
cat("Loading and transposing AUCell matrix...\n")

# Read the AUCell matrix CSV
auc_matrix <- read.csv("pyscenic_6000cells_fullTF.aucell.csv", row.names = 1)
auc_matrix <- as.matrix(auc_matrix)

cat("Original AUC matrix dimensions:", dim(auc_matrix), "\n")
cat("  Rows (should be regulons):", nrow(auc_matrix), "\n")
cat("  Columns (should be cells):", ncol(auc_matrix), "\n")

# Check if we need to transpose
if(nrow(auc_matrix) > ncol(auc_matrix)) {
  cat("Matrix appears to be transposed. Transposing...\n")
  auc_matrix <- t(auc_matrix)
}

cat("Final AUC matrix dimensions:", dim(auc_matrix), "\n")
cat("Number of regulons (TFs):", nrow(auc_matrix), "\n")
cat("Number of cells:", ncol(auc_matrix), "\n")

# Show some regulon names
cat("First 10 regulons:", head(rownames(auc_matrix), 10), "\n")
cat("First 10 cells:", head(colnames(auc_matrix), 10), "\n")

#### 2. Load your Seurat object and match cells
cat("Loading Seurat object and matching cells...\n")
# Update this path to your actual 6000-cell Seurat object
sce.tumor.6000 <- readRDS("/mnt/home/lixuehan/Sce_Project/GJ24541/V2_Analysis/12_scienic/6000_tumor_TF/sce_tumor_6000.rds")

# Match cells between AUC matrix and Seurat object
common_cells <- intersect(colnames(auc_matrix), colnames(sce.tumor.6000))
cat("Common cells found:", length(common_cells), "\n")

# Check if we have enough common cells
if(length(common_cells) == 0) {
  cat("❌ ERROR: No common cells found between AUC matrix and Seurat object!\n")
  cat("AUC matrix cells (first 5):", head(colnames(auc_matrix), 5), "\n")
  cat("Seurat object cells (first 5):", head(colnames(sce.tumor.6000), 5), "\n")
  
  # Try to see if cell names just need reformatting
  cat("\nTrying to find matching cells with different formatting...\n")
  auc_cells_clean <- gsub("[^A-Za-z0-9_-]", "", colnames(auc_matrix))
  seurat_cells_clean <- gsub("[^A-Za-z0-9_-]", "", colnames(sce.tumor.6000))
  
  common_clean <- intersect(auc_cells_clean, seurat_cells_clean)
  cat("Common cells after cleaning special characters:", length(common_clean), "\n")
  
  if(length(common_clean) > 0) {
    cat("Found matches! Updating cell names...\n")
    # Update AUC matrix cell names
    colnames(auc_matrix) <- auc_cells_clean
    common_cells <- common_clean
  } else {
    stop("Cannot match cell names. Please check your data.")
  }
}

# Subset both objects to common cells
sub_regulonAUC <- auc_matrix[, common_cells]
sce.tumor.6000 <- sce.tumor.6000[, common_cells]

cat("Final analysis setup:\n")
cat("  RegulonAUC matrix:", dim(sub_regulonAUC), "\n")
cat("  Seurat object cells:", ncol(sce.tumor.6000), "\n")
cat("Treatment distribution:\n")
print(table(sce.tumor.6000$type))

#### 3. Continue with analysis...
treatment_types <- unique(sce.tumor.6000$type)
cat("Treatment types:", paste(treatment_types, collapse = ", "), "\n")

# Calculate average regulon activity per treatment
avg_activity <- matrix(0, nrow = nrow(sub_regulonAUC), 
                       ncol = length(treatment_types),
                       dimnames = list(rownames(sub_regulonAUC), treatment_types))

for(treatment in treatment_types) {
  treatment_cells <- colnames(sce.tumor.6000)[sce.tumor.6000$type == treatment]
  if(length(treatment_cells) > 0) {
    avg_activity[, treatment] <- rowMeans(sub_regulonAUC[, treatment_cells, drop = FALSE])
  }
}

#### 3. Treatment comparison heatmaps (CONTINUED)
cat("Calculating regulon activities by treatment...\n")

# 1. Main heatmap: Top variable regulons across treatments
regulon_variance <- apply(avg_activity, 1, sd)
top_variable_regulons <- names(sort(regulon_variance, decreasing = TRUE))[1:min(30, nrow(avg_activity))]

cat("Top 10 most variable TFs across treatments:\n")
print(head(top_variable_regulons, 10))

# First, let's check what the original TF names look like in your data
cat("Checking TF names in the original data...\n")
original_tf_names <- rownames(sub_regulonAUC)
cat("First 20 TF names:\n")
print(head(original_tf_names, 20))

# Check if names are truncated
truncated_names <- grepl("\\.\\.\\.$", original_tf_names)
cat("Number of TF names ending with '...':", sum(truncated_names), "\n")

# Let's try to clean the names by removing the trailing "..."
clean_tf_names <- gsub("\\.\\.\\.$", "", original_tf_names)

# Check for duplicates after cleaning
duplicates <- duplicated(clean_tf_names)
cat("Duplicate names after cleaning:", sum(duplicates), "\n")
if(sum(duplicates) > 0) {
  cat("Duplicate names:", clean_tf_names[duplicates], "\n")
}

# Update the row names with cleaned versions
rownames(sub_regulonAUC) <- clean_tf_names
rownames(avg_activity) <- clean_tf_names

# Now recalculate the top variable regulons with clean names
regulon_variance <- apply(avg_activity, 1, sd)
top_variable_regulons <- names(sort(regulon_variance, decreasing = TRUE))[1:min(30, nrow(avg_activity))]

cat("Top 10 most variable TFs (with clean names):\n")
print(head(top_variable_regulons, 10))

# 2. Focus on specific treatment comparisons
# NC (control) vs each treatment
if("NC" %in% treatment_types && length(treatment_types) > 1) {
  control_avg <- avg_activity[, "NC"]
  
  # Create fold change matrix
  other_treatments <- setdiff(treatment_types, "NC")
  fc_matrix <- matrix(0, nrow = nrow(avg_activity), ncol = length(other_treatments),
                      dimnames = list(rownames(avg_activity), other_treatments))
  
  for(treatment in other_treatments) {
    fc_matrix[, treatment] <- avg_activity[, treatment] / control_avg
  }
  
  # Filter for significant changes (fold change > 1.5 or < 0.67)
  significant_changes <- apply(fc_matrix, 1, function(x) any(abs(log2(x)) > 0.58))
  significant_tfs <- names(which(significant_changes))
  
  if(length(significant_tfs) > 1) {
    cat("TFs with significant changes (>1.5 fold):", length(significant_tfs), "\n")
    
    hm2 <- Heatmap(fc_matrix[significant_tfs, ],
                   name = "Fold Change\nvs Control",
                   col = colorRamp2(c(0.5, 1, 2), c("blue", "white", "red")),
                   column_title = "Fold Change vs Control (NC)",
                   row_title = "Differential TFs",
                   show_row_names = TRUE,
                   row_names_gp = gpar(fontsize = 7),
                   cluster_columns = FALSE,
                   cluster_rows = TRUE,
                   heatmap_legend_param = list(title = "Fold Change"))
    
    print(hm2)
  } else {
    cat("No significant TF changes found (>1.5 fold)\n")
  }
}


#-----------------------------#
# RT_PD1 vs RT_Bi_PD1 comparison with |Log2FC| > 0.5
if("RT_PD1" %in% treatment_types && "RT_Bi_PD1" %in% treatment_types) {
  rt_pd1_avg <- avg_activity[, "RT_PD1"]
  
  # Create fold change matrix for RT_Bi_PD1 vs RT_PD1
  comparison_treatments <- "RT_Bi_PD1"
  fc_matrix <- matrix(0, nrow = nrow(avg_activity), ncol = length(comparison_treatments),
                      dimnames = list(rownames(avg_activity), comparison_treatments))
  
  for(treatment in comparison_treatments) {
    fc_matrix[, treatment] <- avg_activity[, treatment] / rt_pd1_avg
  }
  
  # Calculate Log2FC
  log2fc_matrix <- log2(fc_matrix)
  
  # Filter for |Log2FC| > 0.5 (both up and down regulated)
  significant_changes <- apply(log2fc_matrix, 1, function(x) any(abs(x) > 0.5))
  significant_tfs <- names(which(significant_changes))
  
  if(length(significant_tfs) > 1) {
    cat("TFs with significant changes between RT_Bi_PD1 and RT_PD1 (|Log2FC| > 0.5):", length(significant_tfs), "\n")
    
    # Print detailed information about each significant TF
    cat("\n=== DETAILED TF CHANGES ===\n")
    for(tf in significant_tfs) {
      fc_value <- fc_matrix[tf, "RT_Bi_PD1"]
      log2fc_value <- log2fc_matrix[tf, "RT_Bi_PD1"]
      rt_pd1_val <- rt_pd1_avg[tf]
      rt_bi_val <- avg_activity[tf, "RT_Bi_PD1"]
      
      if(log2fc_value > 0) {
        change_type <- "UPREGULATED"
        direction <- "↑"
      } else {
        change_type <- "DOWNREGULATED"
        direction <- "↓"
      }
      
      cat(sprintf("%s: %s %s (FC = %.3f, Log2FC = %.3f) | RT_PD1: %.3f, RT_Bi_PD1: %.3f\n",
                  tf, direction, change_type, fc_value, log2fc_value, rt_pd1_val, rt_bi_val))
    }
    
    # Create the heatmap with Log2FC values and color ramp from -1 to 1
    hm_rt_comparison <- Heatmap(log2fc_matrix[significant_tfs, , drop = FALSE],
                                name = "Log2 Fold Change\nRT_Bi_PD1 / RT_PD1",
                                col = colorRamp2(c(-1, -0.5, 0, 0.5, 1), c("darkblue", "blue", "white", "red", "darkred")),
                                column_title = "Log2 Fold Change: RT_Bi_PD1 vs RT_PD1\n(|Log2FC| > 0.5)",
                                row_title = "Differential TFs",
                                show_row_names = TRUE,
                                row_names_gp = gpar(fontsize = 8),
                                cluster_columns = FALSE,
                                cluster_rows = TRUE,
                                heatmap_legend_param = list(title = "Log2FC"))
    
    print(hm_rt_comparison)
    
    # Create a summary table sorted by Log2FC
    cat("\n=== SUMMARY TABLE (Sorted by Log2FC) ===\n")
    summary_table <- data.frame(
      TF = significant_tfs,
      Fold_Change = fc_matrix[significant_tfs, "RT_Bi_PD1"],
      Log2FC = log2fc_matrix[significant_tfs, "RT_Bi_PD1"],
      RT_PD1_Activity = rt_pd1_avg[significant_tfs],
      RT_Bi_PD1_Activity = avg_activity[significant_tfs, "RT_Bi_PD1"],
      Change_Type = ifelse(log2fc_matrix[significant_tfs, "RT_Bi_PD1"] > 0, "Upregulated", "Downregulated")
    ) %>% arrange(desc(Log2FC))  # Sort from highest to lowest Log2FC
    
    print(summary_table)
    
  } else {
    cat("No significant TF changes found between RT_Bi_PD1 and RT_PD1 (|Log2FC| > 0.5)\n")
    
    # Show the closest changes anyway
    cat("Closest changes:\n")
    all_log2fc <- log2fc_matrix[, "RT_Bi_PD1"]
    closest_changes <- names(sort(abs(all_log2fc), decreasing = TRUE))[1:10]
    for(tf in closest_changes) {
      cat(sprintf("%s: FC = %.3f, Log2FC = %.3f\n", 
                  tf, fc_matrix[tf, "RT_Bi_PD1"], all_log2fc[tf]))
    }
  }
} else {
  cat("Required treatments (RT_PD1 and RT_Bi_PD1) not found for comparison.\n")
}


#-----------------------------#


#### 4. Add regulon activity to Seurat object for visualization
cat("Adding regulon activities to Seurat object...\n")

# Add top variable regulons as metadata
num_tfs_to_add <- min(6, length(top_variable_regulons))
for(tf in head(top_variable_regulons, num_tfs_to_add)) {
  sce.tumor.6000[[paste0("TF_", tf)]] <- sub_regulonAUC[tf, ]
}

# Create UMAP plots
if("umap" %in% names(sce.tumor.6000@reductions)) {
  p_umap_treatment <- DimPlot(sce.tumor.6000, group.by = "type", reduction = "umap") +
    ggtitle("Treatment Groups") +
    theme(legend.position = "bottom")
  
  # Feature plots for top TFs
  tf_plots <- list()
  for(i in 1:min(4, num_tfs_to_add)) {
    tf <- top_variable_regulons[i]
    tf_plots[[i]] <- FeaturePlot(sce.tumor.6000, 
                                 features = paste0("TF_", tf),
                                 reduction = "umap") +
      ggtitle(paste(tf, "Activity"))
  }
  
  # Combine UMAP plots
  combined_umap <- p_umap_treatment + tf_plots[[1]] + tf_plots[[2]] + tf_plots[[3]]
  print(combined_umap)
} else {
  cat("UMAP reduction not found in Seurat object\n")
}

#### 5. Violin plots for top TFs
cat("Creating violin plots...\n")

violin_data <- data.frame()
num_tfs_for_violin <- min(4, length(top_variable_regulons))
for(tf in head(top_variable_regulons, num_tfs_for_violin)) {
  temp_data <- data.frame(
    TF = tf,
    Activity = sub_regulonAUC[tf, ],
    Treatment = sce.tumor.6000$type
  )
  violin_data <- rbind(violin_data, temp_data)
}

if(nrow(violin_data) > 0) {
  p_violin <- ggplot(violin_data, aes(x = Treatment, y = Activity, fill = Treatment)) +
    geom_violin(scale = "width", alpha = 0.7) +
    geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
    facet_wrap(~ TF, scales = "free_y", ncol = 2) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    ggtitle("Top TF Activities by Treatment")
  
  print(p_violin)
}


# 转录因子对比图 for 6000-cell dataset=============
# Create cellTypes from your Seurat object
cellTypes <- data.frame(
  row.names = colnames(sce.tumor.6000),
  celltype = sce.tumor.6000$type
)
selectedResolution <- "celltype"

# Get the order from your type levels
treatment_order <- levels(sce.tumor.6000$type)
cat("Treatment order:", paste(treatment_order, collapse = ", "), "\n")

# Calculate RSS
rss <- calcRSS(AUC = sub_regulonAUC, 
               cellAnnotation = cellTypes[colnames(sub_regulonAUC), selectedResolution])

rss <- na.omit(rss)

# Fix the duplicate factor levels issue
rss_clean <- rss
if(any(duplicated(rownames(rss_clean)))) {
  rownames(rss_clean) <- make.unique(rownames(rss_clean))
}

# Reorder the RSS matrix columns to match your type levels
rss_ordered <- rss_clean[, treatment_order, drop = FALSE]

# Now plot RSS with correct order
rssPlot <- plotRSS(rss_ordered)
plotly::ggplotly(rssPlot$plot)




# -----------------------------------------------#
#### 6. Anti-tumor transcription factors analysis
# Define the specific anti-tumor TFs to analyze
anti_tumor_tfs_to_analyze <- c("Bach2", "Pou2f3", "Tbx21","Nfil3")

# Create violin plots comparing across all four treatment types
cat("Creating violin plots for anti-tumor TFs across all treatments...\n")

# Check which TFs are available in the data
available_tfs <- anti_tumor_tfs_to_analyze[anti_tumor_tfs_to_analyze %in% rownames(sub_regulonAUC)]
cat("Available TFs for analysis:", paste(available_tfs, collapse = ", "), "\n")

if(length(available_tfs) > 0) {
  # Create violin plot data for all four treatments
  violin_data <- data.frame()
  for(tf in available_tfs) {
    temp_data <- data.frame(
      TF = tf,
      Activity = sub_regulonAUC[tf, ],
      Treatment = sce.tumor.6000$type
    )
    violin_data <- rbind(violin_data, temp_data)
  }
  
  # Create SEPARATE plots for each TF with Wilcoxon tests
  for(tf in available_tfs) {
    individual_data <- violin_data[violin_data$TF == tf, ]
    
    # Calculate max activity for positioning
    max_activity <- max(individual_data$Activity)
    
    # Create position for each comparison (stacked vertically)
    comparisons_list <- list(
      c("NC", "Bi_PD1"), 
      c("Bi_PD1", "RT_PD1"),
      c("RT_PD1", "RT_Bi_PD1")
    )
    
    # Create different y positions for each comparison
    label_positions <- max_activity * c(1.15, 1.25, 1.35)  # Stack them vertically
    
    p_ind <- ggplot(individual_data, aes(x = Treatment, y = Activity, fill = Treatment)) +
      # Violin plot
      geom_violin(scale = "width", alpha = 0.8, trim = TRUE, width = 0.8) +
      # Small boxplot inside violin
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA, 
                   alpha = 0.9, color = "black", size = 0.4) +
      scale_fill_brewer(palette = "Set2") +
      theme_classic() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12),
        plot.title = element_text(size = 14, face = "bold"),
        legend.position = "none"
      ) +
      labs(
        title = paste("TF:", tf),
        x = "Treatment Group",
        y = "Regulon Activity (AUC)"
      ) +
      # Add Wilcoxon tests with manual positioning
      stat_compare_means(comparisons = comparisons_list,
                         method = "wilcox.test",
                         label = "p.format",
                         label.y = label_positions,  # Different y positions for each comparison
                         size = 4,
                         tip.length = 0.02,
                         vjust = 0.5) +
      # Expand y-axis to show the p-values
      scale_y_continuous(expand = expansion(mult = c(0.1, 0.4)))  # More space at top
    
    # Print each plot separately
    cat("Printing individual plot for:", tf, "\n")
    print(p_ind)
  }
  
  # Summary statistics
  cat("\n=== SUMMARY STATISTICS FOR ALL TREATMENTS ===\n")
  summary_stats <- violin_data %>%
    group_by(TF, Treatment) %>%
    summarize(
      Mean_Activity = mean(Activity),
      Median_Activity = median(Activity),
      SD_Activity = sd(Activity),
      Q1 = quantile(Activity, 0.25),
      Q3 = quantile(Activity, 0.75),
      N_Cells = n(),
      .groups = 'drop'
    )
  
  print(summary_stats)
  
} else {
  cat("None of the specified TFs found in the data\n")
}



#### 8. Save results
cat("\n=== ANALYSIS SUMMARY ===\n")
cat("Cells analyzed:", ncol(sce.tumor.6000), "\n")
cat("TFs analyzed:", nrow(sub_regulonAUC), "\n")
cat("Treatment groups:", paste(treatment_types, collapse = ", "), "\n")
cat("Top differential TFs:", paste(head(top_variable_regulons, 5), collapse = ", "), "\n")

# Save workspace
save(sub_regulonAUC, sce.tumor.6000, treatment_types, top_variable_regulons, 
     file = "scenic_analysis_results.RData")

cat("Analysis complete! Files saved:\n")
cat("- scenic_analysis_results.RData\n")
cat("- Using CSV file: pyscenic_6000cells_fullTF.aucell.csv\n")

