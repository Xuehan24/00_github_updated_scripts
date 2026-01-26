plot_tf_regulatory_network <- function(
    tf_name,
    seurat_obj,
    tf_targets_df,
    group_var = "type",
    cond_1 = "RT_PD1",
    cond_2 = "RT_Bi_PD1",
    assay = "RNA",
    slot = "data",
    outdir = "TF_network_results"
) {

  suppressPackageStartupMessages({
    library(Seurat)
    library(igraph)
    library(ggraph)
    library(ggplot2)
  })

  ## ----------------------------
  ## 0. Checks
  ## ----------------------------
  stopifnot(tf_name %in% unique(gsub("\\(\\+\\)", "", tf_targets_df$Regulon)))
  stopifnot(inherits(seurat_obj, "Seurat"))

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  DefaultAssay(seurat_obj) <- assay

  ## ----------------------------
  ## 1. Extract TF target genes
  ## ----------------------------
  tf_targets <- tf_targets_df %>%
    dplyr::filter(grepl(tf_name, Regulon)) %>%
    dplyr::distinct(Gene, .keep_all = TRUE)

  genes_use <- intersect(tf_targets$Gene, rownames(seurat_obj[[assay]]))

  if (length(genes_use) == 0) {
    stop("No TF target genes found in Seurat object.")
  }

  ## ----------------------------
  ## 2. Average expression
  ## ----------------------------
  avg_exp <- AverageExpression(
    seurat_obj,
    features = genes_use,
    group.by = group_var,
    assays = assay,
    slot = slot
  )[[assay]]

  if (!all(c(cond_1, cond_2) %in% colnames(avg_exp))) {
    stop("Conditions not found in AverageExpression output.")
  }

  ## ----------------------------
  ## 3. log2FC calculation
  ## ----------------------------
  log2fc <- log2(
    (avg_exp[, cond_2] + 1e-6) /
      (avg_exp[, cond_1] + 1e-6)
  )

  node_df <- data.frame(
    gene   = names(log2fc),
    log2FC = as.numeric(log2fc),
    stringsAsFactors = FALSE
  )

  ## Save CSV
  csv_file <- file.path(
    outdir,
    paste0(
      tf_name,
      "_targets_log2FC_",
      cond_2,
      "_vs_",
      cond_1,
      ".csv"
    )
  )

  write.csv(node_df, csv_file, row.names = FALSE)

  ## ----------------------------
  ## 4. Build network
  ## ----------------------------
  node_df2 <- rbind(
    data.frame(gene = tf_name, log2FC = NA_real_),
    node_df
  )

  edges <- data.frame(
    from = tf_name,
    to   = node_df$gene,
    stringsAsFactors = FALSE
  )

  g <- graph_from_data_frame(
    d = edges,
    vertices = node_df2,
    directed = TRUE
  )

  ## ----------------------------
  ## 5. Plot network
  ## ----------------------------
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(
      arrow = arrow(length = unit(3, "mm")),
      end_cap = circle(2, "mm"),
      alpha = 0.4,
      colour = "grey40"
    ) +
    geom_node_point(
      aes(color = log2FC),
      size = 6
    ) +
    geom_node_text(
      aes(label = name),
      repel = TRUE,
      size = 4
    ) +
    scale_color_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      na.value = "black",
      name = "log2FC"
    ) +
    theme_void() +
    ggtitle(
      paste0(
        toupper(tf_name),
        " regulatory network\n",
        gsub("_", "-", cond_2),
        " vs ",
        gsub("_", "-", cond_1)
      )
    )

  ## Save PDF
  pdf_file <- file.path(
    outdir,
    paste0(
      toupper(tf_name),
      "_regulatory_network_",
      cond_2,
      "_vs_",
      cond_1,
      ".pdf"
    )
  )

  pdf(pdf_file, width = 10, height = 8, useDingbats = FALSE)
  print(p)
  dev.off()

  message("✓ Network plot saved: ", pdf_file)
  message("✓ log2FC table saved: ", csv_file)

  ## ----------------------------
  ## 6. Return objects
  ## ----------------------------
  return(list(
    plot      = p,
    log2FC    = node_df,
    graph     = g,
    avg_expr  = avg_exp
  ))
}
