run_AUCell_violin_analysis <- function(
    seurat_obj,
    gene_sets,
    group_col,
    celltype_col,
    compare_groups = NULL,
    species = c("mouse", "human"),
    output_prefix = "AUCell"
) {

  species <- match.arg(species)

  if (!group_col %in% colnames(seurat_obj@meta.data)) {
    stop("❌ group_col not found in meta.data: ", group_col)
  }
  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop("❌ celltype_col not found in meta.data: ", celltype_col)
  }
  stopifnot(is.list(gene_sets), length(gene_sets) > 0)

  if (species == "human") {
    gene_sets <- lapply(gene_sets, toupper)
  }

  expr_matrix <- Seurat::GetAssayData(seurat_obj, slot = "data")

  gene_sets_filt <- lapply(gene_sets, intersect, rownames(expr_matrix))
  gene_sets_filt <- gene_sets_filt[lengths(gene_sets_filt) > 0]

  if (length(gene_sets_filt) == 0) {
    stop("❌ No gene sets overlap with the Seurat object.")
  }

  rankings <- AUCell::AUCell_buildRankings(expr_matrix, plotStats = FALSE)
  auc <- AUCell::AUCell_calcAUC(gene_sets_filt, rankings)
  auc_matrix <- AUCell::getAUC(auc)

  for (gs in rownames(auc_matrix)) {
    seurat_obj[[gs]] <- auc_matrix[gs, ]
  }

  plot_data <- as.data.frame(t(auc_matrix))
  plot_data$CellType <- seurat_obj@meta.data[[celltype_col]]
  plot_data$Group <- seurat_obj@meta.data[[group_col]]

  plot_long <- reshape2::melt(plot_data, id.vars = c("CellType", "Group"))
  colnames(plot_long) <- c("CellType", "Group", "GeneSet", "AUCScore")

  plot_long$Group <- as.factor(plot_long$Group)
  all_lvls <- levels(plot_long$Group)

  if (length(all_lvls) < 2) {
    stop("❌ Need at least two groups in `group_col`.")
  }

  wilcox_pair <- compare_groups

  if (length(all_lvls) > 2) {
    if (is.null(wilcox_pair) || length(wilcox_pair) != 2) {
      stop("❌ `group_col` has >2 levels. Provide compare_groups = c(group1, group2).")
    }
    if (!all(wilcox_pair %in% all_lvls)) {
      stop("❌ Some compare_groups not found in `group_col`: ",
           paste(setdiff(wilcox_pair, all_lvls), collapse = ", "))
    }
  } else {
    wilcox_pair <- all_lvls
  }

  stat_df <- plot_long |>
    dplyr::filter(Group %in% wilcox_pair) |>
    dplyr::group_by(CellType, GeneSet) |>
    dplyr::summarise(
      p = wilcox.test(AUCScore ~ Group)$p.value,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      group1 = wilcox_pair[1],
      group2 = wilcox_pair[2],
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

  violin_file <- paste0(output_prefix, "_Condition_Wilcox.pdf")

  pdf(violin_file, width = 20, height = 12, useDingbats = FALSE)

  p <- ggplot2::ggplot(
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

  print(p)
  dev.off()

  message("Saved plot: ", normalizePath(violin_file))

  return(seurat_obj)
}
