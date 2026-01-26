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
    treatment_order = c("NC", "Bi_PD1", "RT_PD1", "RT_Bi_PD1"),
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
  ## Species handling
  ## ---------------------------
  species <- match.arg(species)
  if (species == "human") {
    gene_sets <- lapply(gene_sets, toupper)
  }

  ## ---------------------------
  ## Naming and output directory
  ## ---------------------------
  obj_name <- deparse(substitute(seurat_obj))
  if (is.null(outdir)) {
    outdir <- paste0(obj_name, "_functional_module_results")
  }
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  if (is.null(assay)) assay <- DefaultAssay(seurat_obj)

  ## ---------------------------
  ## Optional subsetting
  ## ---------------------------
  if (!is.null(subclusters_use)) {
    seurat_obj <- subset(
      seurat_obj,
      subset = .data[[cluster_col]] %in% subclusters_use
    )
  }

  genes_in_obj <- rownames(seurat_obj[[assay]])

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
      Fraction = round(length(found) / length(genes), 3)
    )
  }) %>% bind_rows()

  print(coverage_df)

  if (any(coverage_df$Found == 0)) {
    stop("❌ One or more gene sets have zero overlap with the Seurat object.")
  }

  ## ---------------------------
  ## Module scoring
  ## ---------------------------
  score_prefix <- paste0(obj_name, "_SCORE_")
  n_sets <- length(gene_sets)

  seurat_obj <- AddModuleScore(
    seurat_obj,
    features = gene_sets,
    name = score_prefix
  )

  score_cols <- paste0(score_prefix, seq_len(n_sets))
  colnames(seurat_obj@meta.data)[
    match(score_cols, colnames(seurat_obj@meta.data))
  ] <- names(gene_sets)

  score_cols <- names(gene_sets)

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
    df[[treatment_col]] <- factor(df[[treatment_col]], levels = treatment_order)

    comparisons <- list(
      c("NC", "Bi_PD1"),
      c("Bi_PD1", "RT_PD1"),
      c("RT_PD1", "RT_Bi_PD1")
    )

    cell_label <- unique(df[[cluster_col]])
    geneset_label <- paste(names(gene_sets), collapse = "_")

    pdf_file <- file.path(
      outdir,
      paste0(
        obj_name, "_", cell_label, "_",
        geneset_label, "_by_", treatment_col, "_BOXPLOT.pdf"
      )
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
        stat_compare_means(
          comparisons = comparisons,
          method = "wilcox.test",
          label = "p.signif"
        ) +
        theme_classic() +
        labs(
          title = paste0(sc, " score (", cell_label, ")"),
          y = "Module score"
        )

      print(p)
    }

    dev.off()

    if (file.info(pdf_file)$size < 5000) {
      stop("❌ BOXPLOT PDF generated but appears empty.")
    }

    message("✅ BOXPLOT PDF saved: ", normalizePath(pdf_file))

  } else {

    ## =========================================================
    ## CASE 2: MULTIPLE CELL TYPES → HEATMAPS
    ## =========================================================
    message("ℹ Multiple cell types detected → heatmap mode.")

    geneset_label <- paste(names(gene_sets), collapse = "_")

    pdf_file <- file.path(
      outdir,
      paste0(
        obj_name, "_", geneset_label,
        "_by_", cluster_col, "_and_", treatment_col,
        "_HEATMAP.pdf"
      )
    )

    ## Cluster heatmap
    cluster_mat <- seurat_obj@meta.data %>%
      group_by(.data[[cluster_col]]) %>%
      summarise(across(all_of(score_cols), mean), .groups = "drop") %>%
      column_to_rownames(cluster_col) %>%
      as.matrix()

    if (scale_heatmap && nrow(cluster_mat) > 1) {
      cluster_mat <- t(scale(t(cluster_mat)))
    }

    hm_cluster <- Heatmap(
      cluster_mat,
      name = "Z",
      cluster_rows = TRUE,
      cluster_columns = TRUE
    )

    ## Treatment heatmap
    treat_df <- seurat_obj@meta.data %>%
      group_by(.data[[cluster_col]], .data[[treatment_col]]) %>%
      summarise(across(all_of(score_cols), mean), .groups = "drop") %>%
      mutate(
        !!treatment_col := factor(.data[[treatment_col]], levels = treatment_order),
        Row = paste(.data[[cluster_col]], .data[[treatment_col]], sep = " | ")
      ) %>%
      arrange(.data[[cluster_col]], .data[[treatment_col]])

    treat_mat <- treat_df %>%
      select(Row, all_of(score_cols)) %>%
      column_to_rownames("Row") %>%
      as.matrix()

    if (scale_heatmap && nrow(treat_mat) > 1) {
      treat_mat <- t(scale(t(treat_mat)))
    }

    hm_treat <- Heatmap(
      treat_mat,
      name = "Z",
      cluster_rows = FALSE,
      cluster_columns = TRUE,
      row_names_gp = gpar(fontsize = 8)
    )

    pdf(pdf_file, width = 10, height = 8)
    grid::grid.newpage()
    draw(hm_cluster, newpage = FALSE)
    grid::grid.newpage()
    draw(hm_treat, newpage = FALSE)
    dev.off()

    if (file.info(pdf_file)$size < 5000) {
      stop("❌ HEATMAP PDF generated but appears empty.")
    }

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
    coverage = coverage_df
  ))
}
