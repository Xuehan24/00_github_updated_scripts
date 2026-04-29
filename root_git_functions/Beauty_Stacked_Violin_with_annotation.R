# ==============================================================================
# plot_stacked_violin_with_annotation()
#
# PURPOSE:
#   Generate a publication-quality stacked violin plot for a set of marker genes
#   from a Seurat object, with an aligned annotation bar indicating gene groups.
#
# OVERVIEW:
#   - Each gene is displayed as a violin plot
#   - Violin plots are stacked by cell identity (Idents)
#   - A horizontal annotation bar below the violins groups genes into
#     biologically meaningful panels
#
# FEATURES:
#   - Automatic filtering of genes not present in the Seurat object
#   - Consistent gene-level coloring across violins and annotation bar
#   - Clean, compact layout suitable for figures
#
# OUTPUT:
#   - Saves a single PDF file to `output_file`
#   - Prints the full save path upon successful completion
#
# NOTES:
#   - This function is for visualization only
#   - Expression values are taken from the RNA "data" layer
#   - Requires Seurat v4+ (v5 compatible)
#
# ==============================================================================

plot_stacked_violin_with_annotation <- function(
    sce,
    features,
    manual_width = 20,
    output_file = "combined_violin_annotation_plot.pdf"
) {

  ## ===============================
  ## Libraries (loaded locally)
  ## ===============================
  suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(cowplot)
    library(reshape2)
    library(grid)
  })

  ## ===============================
  ## 1. Collect available genes
  ## ===============================
  available_genes <- unlist(features)
  available_genes <- available_genes[available_genes %in% rownames(sce)]

  if (length(available_genes) == 0) {
    stop("❌ No marker genes found in Seurat object.")
  }

  ## ===============================
  ## 2. Fetch expression data (Seurat v5 compatible)
  ## ===============================
  expression_data <- FetchData(
    sce,
    vars  = available_genes,
    layer = "data"
  )

  expression_data$Cell   <- rownames(expression_data)
  expression_data$Idents <- Idents(sce)

  sce_long <- reshape2::melt(
    expression_data,
    id.vars = c("Cell", "Idents"),
    variable.name = "Feat",
    value.name = "Expr"
  )

  sce_long$Feat <- factor(sce_long$Feat, levels = available_genes)

  ## ===============================
  ## 3. Gene-level colors
  ## ===============================
  spring <- c(
    "#84dce0","#ff7d00","#bebada","#8dd3c6","#fe65b3","#a5da6b",
    "#ffd2d8","#ffc512","#e578d6","#90e4cd","#fb8072","#f6bcfd",
    "#ccebc5","#ffa300","#fccde5","#f8d90d","#b3de69","#ff6581"
  )

  gene_colors <- setNames(
    rep(spring, length.out = length(available_genes)),
    available_genes
  )

  ## ===============================
  ## 4. Main stacked violin plot
  ## ===============================
  p1 <- ggplot(sce_long, aes(Feat, Expr, fill = Feat, color = Feat)) +
    geom_violin(scale = "width", adjust = 1, trim = TRUE) +
    scale_y_continuous(
      expand = c(0, 0),
      position = "right",
      labels = function(x)
        c(rep("", length(x) - 2), x[length(x) - 1], "")
    ) +
    facet_grid(rows = vars(Idents), scales = "free", switch = "y") +
    scale_fill_manual(values = gene_colors) +
    scale_color_manual(values = gene_colors) +
    theme_cowplot(font_size = 12) +
    theme(
      legend.position = "none",
      panel.spacing = unit(0, "lines"),
      panel.background = element_rect(fill = NA, color = "black"),
      plot.margin = margin(6, 6, 0, 6, "pt"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      strip.text.y.left = element_text(angle = 0),
      axis.title.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank()
    ) +
    ylab("Expression level") +
    ggtitle("Marker Expression – Stacked Violin")

  ## ===============================
  ## 5. Annotation bar
  ## ===============================
  filtered_features <- lapply(features, function(x) x[x %in% available_genes])
  filtered_features <- filtered_features[sapply(filtered_features, length) > 0]

  available_genes_list <- unlist(filtered_features)
  group_names <- names(filtered_features)

  groups <- unlist(
    mapply(rep, group_names, sapply(filtered_features, length), SIMPLIFY = FALSE)
  )

  df <- data.frame(
    x = factor(available_genes_list, levels = available_genes),
    group = factor(groups, levels = group_names)
  )

  gene_lengths <- sapply(filtered_features, length)
  ends   <- cumsum(gene_lengths)
  starts <- c(1, head(ends, -1) + 1)

  label_pos <- data.frame(
    group = group_names,
    midpoint = (starts + ends) / 2
  )

  ## Group color = first gene color
  group_first_gene <- sapply(filtered_features, function(x) x[1])
  color <- gene_colors[group_first_gene]
  names(color) <- group_names

  p2 <- ggplot(df, aes(x = x, y = 1, fill = group)) +
    geom_tile() +
    geom_text(
      data = label_pos,
      aes(x = midpoint, y = 1, label = group),
      fontface = "bold",
      size = 4,
      color = "black",
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = color) +
    scale_y_continuous(expand = c(0, 0)) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      panel.spacing = unit(0, "lines"),
      panel.background = element_blank(),
      panel.border = element_blank(),
      plot.background = element_blank(),
      plot.margin = margin(0, 0, 7, 0, "pt"),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      axis.text.y = element_blank()
    ) +
    xlab("Feature")

  ## ===============================
  ## 6. Combine & save
  ## ===============================
  combined_plot <- plot_grid(
    p1, p2,
    ncol = 1,
    rel_heights = c(0.85, 0.15),
    align = "v",
    axis = "lr"
  )

  ggsave(
    filename = output_file,
    plot = combined_plot,
    device = "pdf",
    width = manual_width,
    height = 10,
    useDingbats = FALSE
  )

  message("✅ Stacked violin plot saved to: ",
          normalizePath(output_file, mustWork = FALSE))

  invisible(combined_plot)
}
