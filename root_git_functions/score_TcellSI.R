# 教程
# https://www.jianshu.com/p/e2e163f92238
# http://www.bio-info-trainee.com/9639.html



library(AUCell)
library(Seurat)

run_Tcell_AUCell_state_analysis <- function(
    seurat_obj,
    group_col,
    celltype_col,
    compare_groups,
    species = c("mouse", "human"),
    output_prefix = "Tcell_State"
) {

  species <- match.arg(species)

  ## =========================
  ## Default gene sets (mouse symbols)
  ## =========================
  gene_sets <- list(
    Quiescence = c("Btg2","Klf2","Foxp1","Runx1","Myc"),
    Regulating = c("Tnfrsf9","Tnfrsf18","Entpd1","Ikzf4","Lrrc32",
                   "Ikzf2","Stat5a","Foxp3","Cd4"),
    Proliferation = c("Mki67","Tyms","Ttk","Cks1b","Brip1","Gins2",
                      "Cks2","Anln","Cd4","Cd8a","Cd8b",
                      "Cd3g","Cd3d","Cd3e","Cd247"),
    Helper1_2 = c("Lta","Tnf","Il2","Il18","Tbx21","Ltbr","Cxcr3",
                  "Ifng","Klrd1","Havcr2","Dpp4","Tnfsf11",
                  "Ccr5","Ifngr1","Stat1","Stat4","Ccr4",
                  "Ccr6","Gzmk","Parp8","Pvrig","Slc4a10"),
    Helper17 = c("Tgfb1","Stat3","Rora","Rorc","Il22","Il21",
                 "Il17f","Il17a","Ccr6","Gzmk"),
    Fhelper = c("Stat3","Icos","Cxcr5","Bcl6","Cxcl13","Pdcd1"),
    Cytotoxicity = c("Gzmb","Gzmh","Gzmk","Gzma","Prf1"),
    Progenitor_exhaustion = c("Ctla4","Pdcd1","Tcf7","Il7r","Ccr7"),
    Terminal_exhaustion = c("Cxcl13","Entpd1","Gzmb","Pdcd1"),
    Senescence = c("Cd3e","Klrg1","Cdkn2a")
  )

  ## =========================
  ## Species capitalization switch
  ## =========================
  if (species == "human") {
    gene_sets <- lapply(gene_sets, toupper)
  }

  ## =========================
  ## AUCell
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
  ## Heatmap (cell type)
  ## =========================
  cluster_medians <- aggregate(
    t(auc_matrix),
    by = list(cell_type = seurat_obj@meta.data[[celltype_col]]),
    median
  )
  rownames(cluster_medians) <- cluster_medians$cell_type
  cluster_medians$cell_type <- NULL

  png(paste0(output_prefix, "_Heatmap.png"),
      width = 8, height = 6, units = "in", res = 300)
  pheatmap::pheatmap(t(cluster_medians), scale = "row") |> print()
  dev.off()
  message("Saved plot: ", paste0(output_prefix, "_Heatmap.png"))

  ## =========================
  ## Long-format data
  ## =========================
  plot_data <- as.data.frame(t(auc_matrix))
  plot_data[[celltype_col]] <- seurat_obj@meta.data[[celltype_col]]
  plot_data[[group_col]] <- seurat_obj@meta.data[[group_col]]

  plot_long <- reshape2::melt(
    plot_data,
    id.vars = c(celltype_col, group_col),
    variable.name = "GeneSet",
    value.name = "AUCScore"
  )

  ## =========================
  ## Violin: condition WITHIN each cell type (Wilcoxon, robust)
  ## =========================

  # compute Wilcoxon tests explicitly
  stat_df <- plot_long |>
    dplyr::filter(.data[[group_col]] %in% compare_groups) |>
    dplyr::group_by(
      .data[[celltype_col]],
      GeneSet
    ) |>
    dplyr::summarise(
      p = wilcox.test(AUCScore ~ .data[[group_col]])$p.value,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      group1 = compare_groups[1],   # REQUIRED by stat_pvalue_manual
      group2 = compare_groups[2],   # REQUIRED by stat_pvalue_manual
      p.signif = as.character(
        stats::symnum(
          p,
          cutpoints = c(0, 0.001, 0.01, 0.05, 1),
          symbols = c("***", "**", "*", "ns")
        )
      ),
      y.position = max(plot_long$AUCScore, na.rm = TRUE) * 1.05
    )



  png(paste0(output_prefix, "_Condition_Wilcox.png"),
      width = 20, height = 12, units = "in", res = 300)

  p2 <- ggplot2::ggplot(
    plot_long,
    ggplot2::aes_string(
      x = celltype_col,
      y = "AUCScore",
      fill = group_col
    )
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
      x = celltype_col,
      y.position = "y.position",
      tip.length = 0,
      size = 3
    ) +
    ggplot2::facet_wrap(~GeneSet, scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)
    )

  print(p2)
  dev.off()
  message("Saved plot: ", paste0(output_prefix, "_Condition_Wilcox.png"))


  return(seurat_obj)
}
