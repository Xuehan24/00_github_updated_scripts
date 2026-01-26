# monocle2_branch_heatmap_analysis()
#
# Purpose:
#   Identify branch-dependent genes along Monocle2 trajectories using
#   BEAM (Branch Expression Analysis Modeling), and visualize their
#   expression dynamics across divergent pseudotime branches.
#
#   This analysis captures transcriptional programs that specifically
#   diverge at trajectory branch points, revealing lineage decisions
#   or fate bifurcations.
#
# Key behavior:
#   - Performs BEAM analysis for selected branch points
#   - Ranks genes by q-value to identify branch-specific genes
#   - Visualizes top branch-dependent genes using:
#       * Branched pseudotime heatmaps
#       * Branched pseudotime expression curves
#
# Robustness:
#   - Skips invalid branch indices
#   - Handles cases with fewer genes than requested
#   - Uses branch-specific output subfolders to avoid overwriting results
#
# Output:
#   For each branch:
#     Branch_<i>/
#       ├── Branch_<i>_BEAM_results.csv
#       ├── Branch_<i>_Heatmap_TopN_k<k>.pdf
#       └── Branch_<i>_TopGenes_Pseudotime_by_<color_by>.pdf
#
# Typical use:
#   - Identify fate-specific gene programs at trajectory bifurcations
#   - Select branch-specific genes for downstream functional analysis
#
# Example:
#   monocle2_branch_heatmap_analysis(
#     cds            = gbm_cds,
#     branches       = c(1, 2, 3),
#     num_clusters   = 4,
#     color_by       = "cell_type",
#     top_heatmap_n  = 50,
#     top_plot_n     = 3,
#     output_dir     = "Monocle2_Branch_Analysis"
#   )
#
monocle2_branch_heatmap_analysis <- function(
    cds,
    branches = 1,
    num_clusters = 4,
    color_by = "cell_type",
    top_heatmap_n = 50,
    top_plot_n = 3,
    cores = 4,
    output_dir = "Monocle2_Branch_Analysis"
) {

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  ## Detect branch points
  branch_num <- length(
    cds@auxOrderingData[[cds@dim_reduce_type]]$branch_points
  )

  if (branch_num == 0) {
    message("❌ No branch points detected — BEAM analysis skipped.")
    return(invisible(NULL))
  }

  for (i in branches) {

    if (i > branch_num) {
      warning("⚠ Branch ", i, " does not exist — skipped.")
      next
    }

    message(
      paste0(
        "▶ Processing branch ", i,
        " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")"
      )
    )

    ## Branch-specific folder
    branch_dir <- file.path(output_dir, paste0("Branch_", i))
    dir.create(branch_dir, showWarnings = FALSE, recursive = TRUE)

    ## Run BEAM
    BEAM_res <- BEAM(
      cds,
      branch_point = i,
      cores = cores,
      progenitor_method = "duplicate"
    )

    BEAM_res <- BEAM_res[order(BEAM_res$qval), ]
    BEAM_res <- BEAM_res[, c("gene_short_name", "pval", "qval")]

    write.csv(
      BEAM_res,
      file.path(branch_dir, paste0("Branch_", i, "_BEAM_results.csv")),
      row.names = TRUE
    )

    ## Select heatmap genes
    heatmap_genes <- rownames(BEAM_res)[
      seq_len(min(top_heatmap_n, nrow(BEAM_res)))
    ]

    ## Branched heatmap
    heat_res <- plot_genes_branched_heatmap(
      cds[heatmap_genes, ],
      branch_point = i,
      num_clusters = num_clusters,
      cores = cores,
      use_gene_short_name = TRUE,
      show_rownames = TRUE,
      return_heatmap = TRUE
    )

    pdf(
      file.path(
        branch_dir,
        paste0(
          "Branch_", i,
          "_Heatmap_Top", length(heatmap_genes),
          "_k", num_clusters, ".pdf"
        )
      ),
      width = 8,
      height = 8
    )
    grid::grid.newpage()
    grid::grid.draw(heat_res$ph_res$gtable)
    dev.off()

    ## Plot top genes along pseudotime
    branched_genes <- rownames(BEAM_res)[
      seq_len(min(top_plot_n, nrow(BEAM_res)))
    ]

    p <- plot_genes_branched_pseudotime(
      cds[branched_genes, ],
      branch_point = i,
      color_by = color_by,
      ncol = 1
    ) +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position = "right"
      )

    ggsave(
      filename = file.path(
        branch_dir,
        paste0(
          "Branch_", i,
          "_Top", length(branched_genes),
          "_Genes_Pseudotime_by_", color_by, ".pdf"
        )
      ),
      plot = p,
      width = 9,
      height = 8
    )
  }

  invisible(TRUE)
}
# monocle2_branch_heatmap_analysis()
#
# Purpose:
#   Identify branch-dependent genes along Monocle2 trajectories using
#   BEAM (Branch Expression Analysis Modeling), and visualize their
#   expression dynamics across divergent pseudotime branches.
#
#   This analysis captures transcriptional programs that specifically
#   diverge at trajectory branch points, revealing lineage decisions
#   or fate bifurcations.
#
# Key behavior:
#   - Performs BEAM analysis for selected branch points
#   - Ranks genes by q-value to identify branch-specific genes
#   - Visualizes top branch-dependent genes using:
#       * Branched pseudotime heatmaps
#       * Branched pseudotime expression curves
#
# Robustness:
#   - Skips invalid branch indices
#   - Handles cases with fewer genes than requested
#   - Uses branch-specific output subfolders to avoid overwriting results
#
# Output:
#   For each branch:
#     Branch_<i>/
#       ├── Branch_<i>_BEAM_results.csv
#       ├── Branch_<i>_Heatmap_TopN_k<k>.pdf
#       └── Branch_<i>_TopGenes_Pseudotime_by_<color_by>.pdf
#
# Typical use:
#   - Identify fate-specific gene programs at trajectory bifurcations
#   - Select branch-specific genes for downstream functional analysis
#
# Example:
#   monocle2_branch_heatmap_analysis(
#     cds            = gbm_cds,
#     branches       = c(1, 2, 3),
#     num_clusters   = 4,
#     color_by       = "cell_type",
#     top_heatmap_n  = 50,
#     top_plot_n     = 3,
#     output_dir     = "Monocle2_Branch_Analysis"
#   )
#
monocle2_branch_heatmap_analysis <- function(
    cds,
    branches = 1,
    num_clusters = 4,
    color_by = "cell_type",
    top_heatmap_n = 50,
    top_plot_n = 3,
    cores = 4,
    output_dir = "Monocle2_Branch_Analysis"
) {

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  ## Detect branch points
  branch_num <- length(
    cds@auxOrderingData[[cds@dim_reduce_type]]$branch_points
  )

  if (branch_num == 0) {
    message("❌ No branch points detected — BEAM analysis skipped.")
    return(invisible(NULL))
  }

  for (i in branches) {

    if (i > branch_num) {
      warning("⚠ Branch ", i, " does not exist — skipped.")
      next
    }

    message(
      paste0(
        "▶ Processing branch ", i,
        " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")"
      )
    )

    ## Branch-specific folder
    branch_dir <- file.path(output_dir, paste0("Branch_", i))
    dir.create(branch_dir, showWarnings = FALSE, recursive = TRUE)

    ## Run BEAM
    BEAM_res <- BEAM(
      cds,
      branch_point = i,
      cores = cores,
      progenitor_method = "duplicate"
    )

    BEAM_res <- BEAM_res[order(BEAM_res$qval), ]
    BEAM_res <- BEAM_res[, c("gene_short_name", "pval", "qval")]

    write.csv(
      BEAM_res,
      file.path(branch_dir, paste0("Branch_", i, "_BEAM_results.csv")),
      row.names = TRUE
    )

    ## Select heatmap genes
    heatmap_genes <- rownames(BEAM_res)[
      seq_len(min(top_heatmap_n, nrow(BEAM_res)))
    ]

    ## Branched heatmap
    heat_res <- plot_genes_branched_heatmap(
      cds[heatmap_genes, ],
      branch_point = i,
      num_clusters = num_clusters,
      cores = cores,
      use_gene_short_name = TRUE,
      show_rownames = TRUE,
      return_heatmap = TRUE
    )

    pdf(
      file.path(
        branch_dir,
        paste0(
          "Branch_", i,
          "_Heatmap_Top", length(heatmap_genes),
          "_k", num_clusters, ".pdf"
        )
      ),
      width = 8,
      height = 8
    )
    grid::grid.newpage()
    grid::grid.draw(heat_res$ph_res$gtable)
    dev.off()

    ## Plot top genes along pseudotime
    branched_genes <- rownames(BEAM_res)[
      seq_len(min(top_plot_n, nrow(BEAM_res)))
    ]

    p <- plot_genes_branched_pseudotime(
      cds[branched_genes, ],
      branch_point = i,
      color_by = color_by,
      ncol = 1
    ) +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position = "right"
      )

    ggsave(
      filename = file.path(
        branch_dir,
        paste0(
          "Branch_", i,
          "_Top", length(branched_genes),
          "_Genes_Pseudotime_by_", color_by, ".pdf"
        )
      ),
      plot = p,
      width = 9,
      height = 8
    )
  }

  invisible(TRUE)
}
