# ==============================================================================
# create_gene_expression_violins()
#
# PURPOSE:
#   Generate violin plots and summary statistics for gene expression from a
#   Seurat object across experimental groups, with flexible output modes.
#
# OUTPUT MODES (controlled by `genes_per_page`):
#   - "split":
#       * One PDF per gene (violin plot)
#       * One CSV per gene (median expression per group)
#   - "combined":
#       * One PDF containing all genes (faceted by gene)
#       * One CSV containing all genes × all groups
#
# OUTPUT STRUCTURE:
#   All results are saved into an automatically generated subfolder:
#     <output_dir>/<YYYY-MM-DD_HHMMSS>_<FirstGene>/
#
#   This guarantees:
#     - no file overwriting
#     - full run traceability
#     - reproducible downstream analysis
#
# STATISTICS:
#   Optional Wilcoxon rank-sum test annotations can be added to violin plots.
#
# ------------------------------------------------------------------------------


# Function


create_gene_expression_violins <- function(
    seurat_obj,
    gene_list,
    genes_per_page = "split",
    group_var = "type",
    subcluster_var = NULL,
    subcluster_levels = NULL,
    comparisons = NULL,
    treatment_colors = NULL,
    output_dir = "gene_expression_plots",
    pdf_width  = NULL,
    pdf_height = NULL,
    y_max = NULL,
    file_tag = NULL,
    add_wilcox = TRUE
) {

  ## ===============================
  ## Libraries
  ## ===============================
  library(Seurat)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(tidyr)

  ## ===============================
  ## Object name
  ## ===============================
  seurat_name <- gsub("[^A-Za-z0-9_]", "", deparse(substitute(seurat_obj)))
  message("▶ Processing Seurat object: ", seurat_name)

  file_suffix <- if (!is.null(file_tag) && nzchar(file_tag)) {
    paste0("_", gsub("[^A-Za-z0-9_]", "", file_tag))
  } else {
    ""
  }

  ## ===============================
  ## Subcluster handling
  ## ===============================
  if (genes_per_page == "combined") {
    subcluster_var <- NULL
  }

  if (!is.null(subcluster_var)) {
    stopifnot(subcluster_var %in% colnames(seurat_obj@meta.data))

    if (!is.null(subcluster_levels)) {
      seurat_obj <- subset(
        seurat_obj,
        cells = rownames(seurat_obj@meta.data)[
          seurat_obj@meta.data[[subcluster_var]] %in% subcluster_levels
        ]
      )
    }
  }

  ## ===============================
  ## Gene validation
  ## ===============================
  genes_present <- gene_list[gene_list %in% rownames(seurat_obj)]
  genes_missing <- setdiff(gene_list, genes_present)

  if (length(genes_missing) > 0) {
    message("⚠️ Skipped missing genes: ", paste(genes_missing, collapse = ", "))
  }

  if (length(genes_present) == 0) {
    stop("❌ None of the provided genes exist in the Seurat object.")
  }

  gene_list <- genes_present

  ## ===============================
  ## Output directory
  ## ===============================
  run_time   <- format(Sys.time(), "%Y-%m-%d_%H%M%S")
  first_gene <- gene_list[1]

  output_dir <- file.path(
    output_dir,
    paste0(run_time, "_", first_gene)
  )
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  ## ===============================
  ## Fetch expression data
  ## ===============================
  fetch_vars <- unique(c(gene_list, group_var, subcluster_var))
  df_all <- FetchData(seurat_obj, vars = fetch_vars)

  df_long <- pivot_longer(
    df_all,
    cols = all_of(gene_list),
    names_to = "Gene",
    values_to = "Expression"
  )

  df_long$Treatment <- factor(df_long[[group_var]])
  group_levels <- levels(df_long$Treatment)

  ## ===============================
  ## FLEXIBLE COLOR MAPPING
  ## ===============================
  default_colors <- c(
    "#84c3b7", "pink", "skyblue", "#f57c6e",
    "#b3de69", "#bebada"
  )

  if (is.null(treatment_colors)) {
    treatment_colors <- setNames(
      default_colors[seq_len(length(group_levels))],
      group_levels
    )
  } else if (!is.null(names(treatment_colors))) {
    missing <- setdiff(group_levels, names(treatment_colors))
    if (length(missing) > 0) {
      treatment_colors <- c(
        treatment_colors,
        setNames(default_colors[seq_len(length(missing))], missing)
      )
    }
    treatment_colors <- treatment_colors[group_levels]
  } else {
    treatment_colors <- setNames(
      treatment_colors[seq_len(length(group_levels))],
      group_levels
    )
  }

  ## ===============================
  ## DYNAMIC COMPARISONS (FIX)
  ## ===============================
  if (is.null(comparisons) && length(group_levels) >= 2) {
    comparisons <- lapply(
      seq_len(length(group_levels) - 1),
      function(i) c(group_levels[i], group_levels[i + 1])
    )
  }

  ## ===============================
  ## Violin plot helper
  ## ===============================
  plot_violin <- function(df, title) {

    p <- ggplot(df, aes(Treatment, Expression, fill = Treatment)) +
      geom_violin(trim = TRUE, alpha = 0.7) +
      geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
      scale_fill_manual(values = treatment_colors) +
      theme_classic() +
      labs(title = title, x = "Group", y = "Expression")

    if (add_wilcox && !is.null(comparisons)) {
      p <- p + stat_compare_means(
        comparisons = comparisons,
        method = "wilcox.test",
        label = "p.signif",
        method.args = list(exact = FALSE)
      )
    }

    if (!is.null(y_max)) {
      p <- p + coord_cartesian(ylim = c(0, y_max))
    }

    if (!is.null(subcluster_var)) {
      p <- p + facet_wrap(
        as.formula(paste("~", subcluster_var)),
        scales = "free_y"
      )
    }

    return(p)
  }

  ## ===============================
  ## CSV helper
  ## ===============================
  write_summary_csv <- function(df, filename) {

    summary_df <- df %>%
      group_by(Gene, Treatment) %>%
      summarise(
        Mean_Expression        = mean(Expression, na.rm = TRUE),
        Median_Expression      = median(Expression, na.rm = TRUE),
        Q25_Expression         = quantile(Expression, 0.25, na.rm = TRUE),
        Q75_Expression         = quantile(Expression, 0.75, na.rm = TRUE),
        Percent_Expressing_gt0 = mean(Expression > 0, na.rm = TRUE) * 100,
        .groups = "drop"
      )

    write.csv(
      summary_df,
      file = file.path(output_dir, filename),
      row.names = FALSE
    )
  }

  ## ===============================
  ## Plot + CSV generation
  ## ===============================
  if (genes_per_page == "combined") {

    p <- plot_violin(df_long, title = "Gene Expression Overview") +
      facet_wrap(~ Gene, scales = "free_y")

    pdf(
      file.path(
        output_dir,
        paste0("Vln_", seurat_name, "_CombinedGenes", file_suffix, ".pdf")
      ),
      width  = pdf_width  %||% max(12, 4 * length(gene_list)),
      height = pdf_height %||% 20
    )
    print(p)
    dev.off()

    write_summary_csv(
      df_long,
      paste0("ExpressionSummary_", seurat_name, file_suffix, ".csv")
    )

  } else {

    for (g in gene_list) {

      df_g <- df_long[df_long$Gene == g, ]

      p <- plot_violin(df_g, title = g)

      pdf(
        file.path(
          output_dir,
          paste0("Vln_", seurat_name, "_", g, file_suffix, ".pdf")
        ),
        width  = pdf_width  %||% 12,
        height = pdf_height %||% 20
      )
      print(p)
      dev.off()

      write_summary_csv(
        df_g,
        paste0("ExpressionSummary_", seurat_name, "_", g, file_suffix, ".csv")
      )
    }
  }

  message("✔ Outputs saved in: ", normalizePath(output_dir))
}
