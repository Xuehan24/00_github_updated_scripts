# =============================================================================
# subset_seurat_proportional.R
#
# USAGE:
#   1. Load Seurat first: library(Seurat)
#   2. Source this file: source("subset_seurat_proportional.R")
#   3. Use the function:
#      result <- subset_seurat_proportional(seurat_obj = your_object, seed = 123)
#
# PARAMETERS:
#   - seurat_obj: Your Seurat object (REQUIRED)
#   - target_cells: Total cells in subset (default: 7000)
#   - min_cluster_size: Minimum cells per cluster (default: 300)
#   - seed: Random seed for reproducibility (default: 123)
#
# FUNCTION BEHAVIOR:
#   - Small clusters (< min_cluster_size) are FULLY KEPT
#   - Large clusters (≥ min_cluster_size) are sampled proportionally
#   - Each large cluster gets at least min_cluster_size cells
#
# REPRODUCIBILITY:
#   Set the seed parameter to get identical results each time
#
# EXAMPLE:
#   subset <- subset_seurat_proportional(
#     seurat_obj = sce,
#     target_cells = 10000,
#     min_cluster_size = 500,
#     seed = 123
#   )
# =============================================================================

#' Proportional Subset of Seurat Object
#'
#' Creates proportional subset while ensuring minimum cluster size.
#'
#' @param seurat_obj Seurat object with cluster identities
#' @param target_cells Total cells in final subset (default: 7000)
#' @param min_cluster_size Minimum cells per cluster (default: 300)
#' @param seed Random seed for reproducibility (default: 123)
#' @return Subsetted Seurat object
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' # Reproducible version
#' result <- subset_seurat_proportional(sce, target_cells = 5000, seed = 123)
#' table(Idents(result))
#' }
subset_seurat_proportional <- function(seurat_obj,
                                       target_cells = 7000,
                                       min_cluster_size = 300,
                                       seed = 123) {

  # Set random seed for reproducibility
  set.seed(seed)
  cat("Random seed set to:", seed, "for reproducibility\n")

  # Check Seurat is loaded
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Please load Seurat first: library(Seurat)")
  }

  cat("Minimum cluster size:", min_cluster_size, "\n")

  # Get cluster identities
  cell_identities <- Idents(seurat_obj)
  cluster_counts <- table(cell_identities)

  cat("\nOriginal cluster distribution:\n")
  print(cluster_counts)

  # Classify clusters
  clusters_to_sample <- names(cluster_counts[cluster_counts >= min_cluster_size])
  clusters_full_keep <- names(cluster_counts[cluster_counts < min_cluster_size])

  if (length(clusters_full_keep) > 0) {
    cat("\nSmall clusters (fully kept):\n")
    cat(paste(clusters_full_keep, " (", cluster_counts[clusters_full_keep], " cells)", sep = "", collapse = ", "), "\n")
  }

  if (length(clusters_to_sample) > 0) {
    cat("\nLarge clusters (subsampled):\n")
    cat(paste(clusters_to_sample, " (", cluster_counts[clusters_to_sample], " cells)", sep = "", collapse = ", "), "\n")
  }

  # Initialize cells to keep
  cells_to_keep <- c()

  # Step 1: Keep all small cluster cells
  for (cluster in clusters_full_keep) {
    cluster_cells <- names(cell_identities[cell_identities == cluster])
    cells_to_keep <- c(cells_to_keep, cluster_cells)
  }

  # Step 2: Take min_cluster_size from each large cluster
  for (cluster in clusters_to_sample) {
    cluster_cells <- names(cell_identities[cell_identities == cluster])
    n_to_sample <- min(min_cluster_size, length(cluster_cells))
    sampled_cells <- sample(cluster_cells, n_to_sample)
    cells_to_keep <- c(cells_to_keep, sampled_cells)
  }

  cat("\nAfter minimum sampling:", length(cells_to_keep), "cells\n")

  # If target already reached, reduce from large clusters
  if (length(cells_to_keep) >= target_cells) {
    if (length(cells_to_keep) > target_cells) {
      cat("\nReducing to target...\n")

      # Keep small clusters intact
      small_cluster_cells <- unlist(lapply(clusters_full_keep, function(cluster) {
        names(cell_identities[cell_identities == cluster])
      }))

      cells_to_reduce <- setdiff(cells_to_keep, small_cluster_cells)
      reduction_needed <- length(cells_to_keep) - target_cells

      if (reduction_needed > 0 && length(cells_to_reduce) > 0) {
        if (reduction_needed >= length(cells_to_reduce)) {
          cells_to_keep <- small_cluster_cells
        } else {
          cells_to_remove <- sample(cells_to_reduce, reduction_needed)
          cells_to_keep <- setdiff(cells_to_keep, cells_to_remove)
        }
      }
    }

    subset_seurat <- subset(seurat_obj, cells = cells_to_keep)
    cat("\nFinal cluster distribution:\n")
    print(table(Idents(subset_seurat)))
    return(subset_seurat)
  }

  # Step 3: Proportional allocation of remaining cells
  remaining_cells_needed <- target_cells - length(cells_to_keep)
  cat("\nAdditional cells needed:", remaining_cells_needed, "\n")

  # Calculate available cells in large clusters
  available_cells <- sapply(clusters_to_sample, function(cluster) {
    cluster_cells <- names(cell_identities[cell_identities == cluster])
    already_sampled <- sum(cells_to_keep %in% cluster_cells)
    return(length(cluster_cells) - already_sampled)
  })

  # Adjust if not enough cells
  if (sum(available_cells) < remaining_cells_needed) {
    cat("\nNot enough cells. Adjusting target...\n")
    remaining_cells_needed <- sum(available_cells)
  }

  # Proportional allocation
  large_cluster_counts <- cluster_counts[clusters_to_sample]
  large_cluster_props <- large_cluster_counts / sum(large_cluster_counts)
  cells_per_cluster <- floor(large_cluster_props * remaining_cells_needed)
  cells_per_cluster <- pmin(cells_per_cluster, available_cells)

  # Adjust to reach target
  total_allocated <- sum(cells_per_cluster)
  if (total_allocated < remaining_cells_needed) {
    diff <- remaining_cells_needed - total_allocated
    while (diff > 0) {
      for (i in seq_along(clusters_to_sample)) {
        if (available_cells[i] > cells_per_cluster[i]) {
          cells_per_cluster[i] <- cells_per_cluster[i] + 1
          diff <- diff - 1
          if (diff == 0) break
        }
      }
    }
  }

  # Sample additional cells
  for (i in seq_along(clusters_to_sample)) {
    if (cells_per_cluster[i] > 0) {
      cluster <- clusters_to_sample[i]
      cluster_cells <- names(cell_identities[cell_identities == cluster])
      already_sampled <- cluster_cells[cluster_cells %in% cells_to_keep]
      remaining_cells <- setdiff(cluster_cells, already_sampled)
      additional_cells <- sample(remaining_cells, cells_per_cluster[i])
      cells_to_keep <- c(cells_to_keep, additional_cells)
    }
  }

  # Create final subset
  subset_seurat <- subset(seurat_obj, cells = cells_to_keep)

  cat("FINAL RESULTS\n")
  cat("Total cells in subset:", ncol(subset_seurat), "\n")
  cat("Target cells:", target_cells, "\n")

  cat("\nFinal cluster distribution:\n")
  final_counts <- table(Idents(subset_seurat))
  print(final_counts)

  # Verify small clusters
  cat("\nSmall cluster verification:\n")
  for (cluster in clusters_full_keep) {
    if (final_counts[cluster] == cluster_counts[cluster]) {
      cat("✓ ", cluster, ": fully kept\n", sep = "")
    } else {
      cat("✗ ", cluster, ": not fully kept!\n", sep = "")
    }
  }

  return(subset_seurat)
}

# Quick usage reminder
cat("\nFunction loaded: subset_seurat_proportional\n")
cat("Usage: subset_seurat_proportional(seurat_obj, target_cells=7000, min_cluster_size=300, seed=123)\n")
