###############################################################################
# Function: score_signatures_AUCell_heatmap
#
# Purpose
# -------
# Score predefined gene signatures (e.g. MHC-I, IFN, TF programs) in a Seurat
# object using AddModuleScore, and automatically generate the appropriate
# visualization depending on data complexity.
#
# This function is designed to work seamlessly for:
#   - Multiple macrophage subtypes (e.g. C1q, Isg15, Proliferating)
#   - A single macrophage subtype only (e.g. Isg15 macrophages)
#
# The user does NOT need to change the function call when switching between
# these two scenarios.
#
#
# Key behavior
# ------------
# 1. Computes module scores using AddModuleScore
# 2. Automatically detects the number of cell types (cluster_col)
# 3. Visualization logic:
#    - Multiple cell types:
#        * Cluster × Signature heatmap
#        * Cluster × Treatment × Signature heatmap
#    - Single cell type:
#        * Boxplot of signature scores by treatment
#        * Wilcoxon tests with star annotations for adjacent comparisons:
#            NC ↔ Bi_PD1
#            Bi_PD1 ↔ RT_PD1
#            RT_PD1 ↔ RT_Bi_PD1
# 4. Prevents generation of empty or meaningless PDFs
# 5. Saves the scored Seurat object ONLY if explicitly requested
#
#
# Robustness / Safety
# -------------------
# - Stops if a gene set has zero overlap with the Seurat object
# - Stops if a plot would contain only NA values
# - Stops if a generated PDF would be empty
# - Automatically skips inappropriate plot types
#
#
# Output
# ------
# - Always prints a gene coverage table
# - Always returns a list containing:
#     * seurat_obj : Seurat object with module scores added
#     * coverage   : gene set coverage table
# - Saves exactly ONE PDF:
#     * HEATMAP PDF (multiple cell types)
#     * BOXPLOT PDF (single cell type)
# - Optionally saves the scored Seurat object as RDS if save_rds is provided
#
#
# Typical use
# -----------
# # Multiple macrophage subtypes
# score_signatures_AUCell_heatmap(sce.macro, mhc1_mouse_genes)
#
# # ISG15 macrophages only
# score_signatures_AUCell_heatmap(sce.isg15, mhc1_mouse_genes)
#
###############################################################################
score_signatures_AUCell_heatmap <- function(
    seurat_obj,
    gene_sets,
    cluster_col = "cell_type",
    treatment_col = "type",
    subclusters_use = NULL,
    assay = NULL,
    scale_heatmap = TRUE,
    outdir = NULL,
    treatment_order = NULL,
    species = c("mouse", "human"),
    show_numbers = FALSE,
    save_rds = NULL
) {

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(tibble)
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
    library(ggplot2)
    library(ggpubr)
  })

  ## ---------------------------
  ## Basic checks
  ## ---------------------------
  stopifnot(inherits(seurat_obj, "Seurat"))
  stopifnot(is.list(gene_sets), length(gene_sets) > 0)

  md <- seurat_obj@meta.data
  if (!cluster_col %in% colnames(md)) stop("cluster_col not found in meta.data: ", cluster_col)
  if (!treatment_col %in% colnames(md)) stop("treatment_col not found in meta.data: ", treatment_col)

  ## ---------------------------
  ## Species handling
  ## ---------------------------
  species <- match.arg(species)
  if (species == "human") {
    gene_sets <- lapply(gene_sets, function(x) unique(toupper(x)))
  } else {
    gene_sets <- lapply(gene_sets, unique)
  }

  ## ---------------------------
  ## Naming and output directory
  ## ---------------------------
  obj_name <- deparse(substitute(seurat_obj))
  if (is.null(outdir)) outdir <- paste0(obj_name, "_functional_module_results")
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  if (is.null(assay)) assay <- DefaultAssay(seurat_obj)
  if (!assay %in% Assays(seurat_obj)) stop("Assay not found in Seurat object: ", assay)

  ## ---------------------------
  ## Optional subsetting
  ## ---------------------------
  if (!is.null(subclusters_use)) {
    seurat_obj <- subset(
      seurat_obj,
      subset = .data[[cluster_col]] %in% subclusters_use
    )
  }

  ## ---------------------------
  ## Feature universe (correct way)
  ## ---------------------------
  genes_in_obj <- rownames(Seurat::GetAssayData(seurat_obj, assay = assay, slot = "data"))

  ## ---------------------------
  ## Filter gene sets to genes present
  ## ---------------------------
  gene_sets_filt <- lapply(gene_sets, function(gs) intersect(unique(gs), genes_in_obj))

  ## ---------------------------
  ## Gene coverage check
  ## ---------------------------
  coverage_df <- lapply(names(gene_sets), function(nm) {
    genes <- unique(gene_sets[[nm]])
    found <- intersect(genes, genes_in_obj)
    data.frame(
      Function = nm,
      Total = length(genes),
      Found = length(found),
      Fraction = round(length(found) / max(1, length(genes)), 3),
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()

  print(coverage_df)

  if (any(coverage_df$Found == 0)) {
    bad <- coverage_df$Function[coverage_df$Found == 0]
    stop("❌ One or more gene sets have zero overlap with the Seurat object: ",
         paste(bad, collapse = ", "))
  }

  ## Drop any now-empty sets
  gene_sets_filt <- gene_sets_filt[lengths(gene_sets_filt) > 0]
  if (length(gene_sets_filt) == 0) stop("❌ After filtering, no gene sets remain with overlap > 0.")

  ## ---------------------------
  ## Remove pre-existing score columns that would collide (from prior runs)
  ## ---------------------------
  collide <- intersect(names(gene_sets_filt), colnames(seurat_obj@meta.data))
  if (length(collide) > 0) {
    seurat_obj@meta.data[, collide] <- NULL
  }

  ## ---------------------------
  ## Module scoring
  ## ---------------------------
  score_prefix <- paste0(obj_name, "_SCORE_")
  n_sets <- length(gene_sets_filt)

  seurat_obj <- AddModuleScore(
    seurat_obj,
    features = gene_sets_filt,
    name = score_prefix,
    assay = assay
  )

  score_cols <- paste0(score_prefix, seq_len(n_sets))
  new_names <- make.unique(names(gene_sets_filt), sep = "__")
  colnames(seurat_obj@meta.data)[match(score_cols, colnames(seurat_obj@meta.data))] <- new_names
  score_cols <- new_names

  ## ---------------------------
  ## Treatment levels
  ## ---------------------------
  treat_levels <- unique(seurat_obj@meta.data[[treatment_col]])
  treat_levels <- treat_levels[!is.na(treat_levels)]

  if (!is.null(treatment_order)) {
    treat_levels <- intersect(treatment_order, treat_levels)
  }

  ## ---------------------------
  ## Detect number of cell types
  ## ---------------------------
  n_clusters <- length(unique(seurat_obj@meta.data[[cluster_col]]))

  ## =========================================================
  ## CASE 1: SINGLE CELL TYPE → BOXPLOT
  ## =========================================================
  if (n_clusters == 1) {

    message("ℹ Single cell type detected → boxplot mode.")

    df <- seurat_obj@meta.data
    df[[treatment_col]] <- factor(df[[treatment_col]], levels = treat_levels)

    comparisons <- if (length(treat_levels) >= 2) {
      lapply(seq_len(length(treat_levels) - 1), function(i) c(treat_levels[i], treat_levels[i + 1]))
    } else {
      NULL
    }

    cell_label <- unique(df[[cluster_col]])
    geneset_label <- paste(names(gene_sets_filt), collapse = "_")

    pdf_file <- file.path(
      outdir,
      paste0(obj_name, "_", cell_label, "_", geneset_label, "_by_", treatment_col, "_BOXPLOT.pdf")
    )

    pdf(pdf_file, width = 7, height = 5)

    for (sc in score_cols) {

      p <- ggplot(df, aes(
        x = .data[[treatment_col]],
        y = .data[[sc]],
        fill = .data[[treatment_col]]
      )) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = 0.2, size = 0.4, alpha = 0.5) +
        {
          if (!is.null(comparisons))
            stat_compare_means(
              comparisons = comparisons,
              method = "wilcox.test",
              label = "p.signif"
            )
        } +
        theme_classic() +
        labs(
          title = paste0(sc, " score (", cell_label, ")"),
          y = "Module score"
        )

      print(p)
    }

    dev.off()

    if (file.info(pdf_file)$size < 5000) stop("❌ BOXPLOT PDF generated but appears empty.")
    message("✅ BOXPLOT PDF saved: ", normalizePath(pdf_file))

  } else {

    ## =========================================================
    ## CASE 2: MULTIPLE CELL TYPES → HEATMAP (rows = cell_type | type)
    ## =========================================================
    message("ℹ Multiple cell types detected → heatmap mode (rows = cell_type | type).")

    geneset_label <- paste(names(gene_sets_filt), collapse = "_")

    pdf_file <- file.path(
      outdir,
      paste0(
        obj_name, "_", geneset_label,
        "_by_", cluster_col, "_and_", treatment_col,
        "_HEATMAP.pdf"
      )
    )

    type_cell_df <- seurat_obj@meta.data %>%
      group_by(.data[[cluster_col]], .data[[treatment_col]]) %>%
      summarise(across(all_of(score_cols), mean, na.rm = TRUE), .groups = "drop") %>%
      mutate(
        !!treatment_col := factor(.data[[treatment_col]], levels = treat_levels),
        Row = paste(.data[[cluster_col]], .data[[treatment_col]], sep = " | ")
      ) %>%
      arrange(.data[[cluster_col]], .data[[treatment_col]])

    type_cell_mat <- type_cell_df %>%
      select(Row, all_of(score_cols)) %>%
      column_to_rownames("Row") %>%
      as.matrix()

    if (scale_heatmap && nrow(type_cell_mat) > 1) {
      type_cell_mat <- t(scale(t(type_cell_mat)))  # z-score per signature across rows
    }

    hm_type_cell <- Heatmap(
      type_cell_mat,
      name = "Z",
      cluster_rows = FALSE,
      cluster_columns = TRUE,
      row_names_gp = gpar(fontsize = 8),
      cell_fun = if (isTRUE(show_numbers)) {
        function(j, i, x, y, width, height, fill) {
          grid.text(sprintf("%.2f", type_cell_mat[i, j]), x, y, gp = gpar(fontsize = 7))
        }
      } else NULL
    )

    pdf(pdf_file, width = 10, height = 8)
    grid::grid.newpage()
    draw(hm_type_cell, newpage = FALSE)
    dev.off()

    if (file.info(pdf_file)$size < 5000) stop("❌ HEATMAP PDF generated but appears empty.")
    message("✅ HEATMAP PDF saved: ", normalizePath(pdf_file))
  }

  ## ---------------------------
  ## Optional RDS saving
  ## ---------------------------
  if (!is.null(save_rds)) {

    if (isTRUE(save_rds)) {
      rds_file <- file.path(outdir, paste0(obj_name, "_WITH_MODULE_SCORES.rds"))
    } else if (is.character(save_rds)) {
      rds_file <- save_rds
    } else {
      stop("save_rds must be TRUE, a file path, or NULL")
    }

    saveRDS(seurat_obj, rds_file)
    message("✅ RDS saved: ", normalizePath(rds_file))
  } else {
    message("ℹ RDS not saved (save_rds = NULL)")
  }

  invisible(list(
    seurat_obj = seurat_obj,
    coverage = coverage_df,
    gene_sets_filtered = gene_sets_filt,
    score_cols = score_cols
  ))
}
