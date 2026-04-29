# 教程
# https://www.jianshu.com/p/e2e163f92238
# http://www.bio-info-trainee.com/9639.html


###############################################################################
# run_Tcell_AUCell_state_analysis()
#
# PURPOSE
# -------
# Perform AUCell-based functional state scoring for T cells using predefined
# gene signatures, and visualize state differences across cell types and
# experimental conditions.
#
# This function is designed to robustly characterize major T cell programs
# (e.g. quiescence, helper, cytotoxicity, exhaustion) in single-cell RNA-seq
# data stored in a Seurat object.
#
#
# KEY FEATURES
# ------------
# 1. AUCell scoring
#    - Ranks genes per cell and computes AUCell AUC scores for each signature
#    - Adds AUCell scores directly to Seurat object metadata
#
# 2. Biologically curated gene programs
#    - Includes quiescence, proliferation, regulation, cytotoxicity,
#      progenitor exhaustion, terminal exhaustion, senescence
#    - Helper T cell programs (Th1/2, Th17, Tfh) are combined into a single
#      robust "Helper" signature to improve stability and interpretability
#
# 3. Species-aware handling
#    - Automatically converts gene symbols to uppercase for human datasets
#
# 4. Visualization outputs
#    - Cell-type–level heatmap of median AUCell scores
#    - Violin plots comparing AUCell scores across experimental groups
#      within each cell type
#    - Wilcoxon rank-sum tests with significance star annotations
#
# 5. Flexible comparison logic
#    - If `compare_groups` is provided, only those groups are compared
#    - If `compare_groups` is NULL, all levels in `group_col` are used
#    - Requires at least two groups to perform statistical testing
#
#
# ROBUSTNESS / SAFETY
# -------------------
# - Automatically removes genes not present in the Seurat object
# - Stops execution if statistical comparison is not meaningful
# - Prevents silent failures due to missing comparison groups
#
#
# OUTPUT
# ------
# - Saves two PNG files:
#     1) <output_prefix>_Heatmap.png
#        • Heatmap of AUCell scores aggregated by cell type
#     2) <output_prefix>_Condition_Wilcox.png
#        • Violin plots with Wilcoxon test annotations
#
# - Returns:
#     • The input Seurat object with AUCell scores added as metadata columns
#
#
# INTENDED USE CASES
# ------------------
# - Functional state annotation of T cell subsets
# - Comparison of T cell activation or exhaustion across treatments
# - Robust visualization of AUCell-based gene program activity
#
#
# NOTES
# -----
# - This function is intended for visualization and descriptive analysis
# - AUCell scores are not statistical effect sizes
# - Gene sets can be modified upstream to customize biological focus
#
###############################################################################



# FUNCTION ----------------------------------------------------------------


library(AUCell)
library(Seurat)


run_Tcell_AUCell_state_analysis <- function(
    seurat_obj,
    group_col,
    celltype_col,
    compare_groups = NULL,        # if group_col has >2 levels, MUST be length-2 pair
    species = c("mouse", "human"),
    output_prefix = "TcellstateSI"
) {

  species <- match.arg(species)

  ## =========================
  ## Safety checks
  ## =========================
  if (!group_col %in% colnames(seurat_obj@meta.data)) {
    stop("❌ group_col not found in meta.data: ", group_col)
  }
  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop("❌ celltype_col not found in meta.data: ", celltype_col)
  }

  ## =========================
  ## Gene sets (mouse symbols)
  ## =========================
  gene_sets <- list(
    Quiescence = c("Btg2","Klf2","Foxp1","Runx1","Myc"),
    Regulating = c("Tnfrsf9","Tnfrsf18","Entpd1","Ikzf4","Lrrc32",
                   "Ikzf2","Stat5a","Foxp3","Cd4"),
    Proliferation = c("Mki67","Tyms","Ttk","Cks1b","Brip1","Gins2",
                      "Cks2","Anln","Cd4","Cd8a","Cd8b",
                      "Cd3g","Cd3d","Cd3e","Cd247"),
    Helper = c(
      "Lta","Tnf","Il2","Il18","Tbx21","Ltbr","Cxcr3","Ifng",
      "Klrd1","Havcr2","Dpp4","Tnfsf11","Ccr5","Ifngr1",
      "Stat1","Stat4","Ccr4","Ccr6","Gzmk","Parp8",
      "Pvrig","Slc4a10","Tgfb1","Stat3","Rora","Rorc",
      "Il22","Il21","Il17f","Il17a","Icos","Cxcr5",
      "Bcl6","Cxcl13","Pdcd1","Batf","Klrb1","Map4k1"
    ),
    Cytotoxicity = c("Gzmb","Gzmh","Gzmk","Gzma","Prf1"),
    Progenitor_exhaustion = c("Ctla4","Pdcd1","Tcf7","Il7r","Ccr7"),
    Terminal_exhaustion = c("Cxcl13","Entpd1","Gzmb","Pdcd1"),
    Senescence = c("Cd3e","Klrg1","Cdkn2a")
  )

  ## =========================
  ## Species capitalization
  ## =========================
  if (species == "human") {
    gene_sets <- lapply(gene_sets, toupper)
  }

  ## =========================
  ## AUCell scoring
  ## =========================
  expr_matrix <- Seurat::GetAssayData(seurat_obj, slot = "data")

  gene_sets_filt <- lapply(gene_sets, intersect, rownames(expr_matrix))
  gene_sets_filt <- gene_sets_filt[lengths(gene_sets_filt) > 0]

  rankings <- AUCell::AUCell_buildRankings(expr_matrix, plotStats = FALSE)
  auc <- AUCell::AUCell_calcAUC(gene_sets_filt, rankings)
  auc_matrix <- AUCell::getAUC(auc)

  for (gs in rownames(auc_matrix)) {
    seurat_obj[[gs]] <- auc_matrix[gs, ]
  }

  ## =========================
  ## Heatmap -> PDF
  ## =========================
  cluster_medians <- aggregate(
    t(auc_matrix),
    by = list(cell_type = seurat_obj@meta.data[[celltype_col]]),
    median
  )
  rownames(cluster_medians) <- cluster_medians$cell_type
  cluster_medians$cell_type <- NULL

  heatmap_file <- paste0(output_prefix, "_Heatmap.pdf")
  pdf(heatmap_file, width = 8, height = 6, useDingbats = FALSE)
  pheatmap::pheatmap(t(cluster_medians), scale = "row") |> print()
  dev.off()

  message("Saved plot: ", normalizePath(heatmap_file))

  ## =========================
  ## Long-format data
  ## =========================
  plot_data <- as.data.frame(t(auc_matrix))
  plot_data$CellType <- seurat_obj@meta.data[[celltype_col]]
  plot_data$Group    <- seurat_obj@meta.data[[group_col]]

  plot_long <- reshape2::melt(plot_data, id.vars = c("CellType", "Group"))
  colnames(plot_long) <- c("CellType", "Group", "GeneSet", "AUCScore")

  plot_long$Group <- as.factor(plot_long$Group)
  all_lvls <- levels(plot_long$Group)

  if (length(all_lvls) < 2) {
    stop("❌ Need at least two groups in `group_col`.")
  }

  ## =========================
  ## Predefined Wilcoxon pair logic
  ## =========================
  wilcox_pair <- compare_groups

  if (length(all_lvls) > 2) {
    if (is.null(wilcox_pair) || length(wilcox_pair) != 2) {
      stop("❌ `group_col` has >2 levels. Provide compare_groups = c(group1, group2) for Wilcoxon.")
    }
    if (!all(wilcox_pair %in% all_lvls)) {
      stop("❌ Some compare_groups not found in `group_col`: ",
           paste(setdiff(wilcox_pair, all_lvls), collapse = ", "))
    }
  } else {
    wilcox_pair <- all_lvls
  }

  ## =========================
  ## Wilcoxon stats ONLY on the predefined pair
  ## (plot still shows ALL groups)
  ## =========================
  stat_df <- plot_long |>
    dplyr::filter(Group %in% wilcox_pair) |>
    dplyr::group_by(CellType, GeneSet) |>
    dplyr::summarise(
      p = wilcox.test(AUCScore ~ Group)$p.value,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      group1 = wilcox_pair[1],   # <- REQUIRED by stat_pvalue_manual
      group2 = wilcox_pair[2],   # <- REQUIRED by stat_pvalue_manual
      p.signif = as.character(
        stats::symnum(
          p,
          cutpoints = c(0, 0.001, 0.01, 0.05, 1),
          symbols = c("***", "**", "*", "ns")
        )
      )
    ) |>
    dplyr::group_by(CellType, GeneSet) |>
    dplyr::mutate(
      y.position = max(
        plot_long$AUCScore[
          plot_long$CellType == CellType &
            plot_long$GeneSet == GeneSet
        ],
        na.rm = TRUE
      ) * 1.05
    ) |>
    dplyr::ungroup()

  ## =========================
  ## Violin -> PDF
  ## =========================
  violin_file <- paste0(output_prefix, "_Condition_Wilcox.pdf")

  pdf(violin_file, width = 20, height = 12, useDingbats = FALSE)

  p2 <- ggplot2::ggplot(
    plot_long,
    ggplot2::aes(x = CellType, y = AUCScore, fill = Group)
  ) +
    ggplot2::geom_violin(
      scale = "width",
      position = ggplot2::position_dodge(0.8)
    ) +
    ggplot2::stat_summary(
      fun = median,
      geom = "point",
      position = ggplot2::position_dodge(0.8),
      shape = 21,
      fill = "white",
      size = 2
    ) +
    ggpubr::stat_pvalue_manual(
      stat_df,
      label = "p.signif",
      x = "CellType",
      y.position = "y.position",
      tip.length = 0,
      size = 3,
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~GeneSet, scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)
    )

  print(p2)
  dev.off()

  message("Saved plot: ", normalizePath(violin_file))

  return(seurat_obj)
}
