# generate_marker_heatmap()
#
# Purpose:
#   Draw a marker heatmap (genes × cells) from a Seurat object.
#
# Key behavior:
#   - Uses scaled expression (marker-style heatmap)
#   - Columns ordered by a metadata variable (e.g. seurat_clusters, cell_type)
#   - Rows grouped by marker gene categories
#
# Robustness:
#   - Checks marker gene existence
#   - Automatically scales marker genes if missing in scale.data
#   - Avoids subscript out-of-bounds errors
#
# Output:
#   - Saves heatmap to PDF (20 × 12)
#   - Filename includes grouping variable name
#
# Typical use:
#   - Visualize  cell markers
#   - Compare canonical markers across clusters or cell types

library(pheatmap)
generate_marker_heatmap <- function(
    marker_genes,
    seurat_obj,
    group.by = "seurat_clusters",
    color_bar_breaks = seq(-1.5, 2.5, length.out = 100),
    pdf.dir = ".",
    pdf.prefix = "marker_heatmap",
    object.name = NULL
) {

  ## ===============================
  ## 1. Build row annotation (markers)
  ## ===============================
  rowanno <- data.frame()
  for (grp in names(marker_genes)) {
    rowanno <- rbind(
      rowanno,
      data.frame(
        gene = marker_genes[[grp]],
        celltype = grp,
        stringsAsFactors = FALSE
      )
    )
  }

  ## Remove genes not in object (gene symbols)
  gene_exist <- rowanno$gene %in% rownames(seurat_obj)
  if (any(!gene_exist)) {
    cat("⚠️ Marker genes not found in Seurat object and removed:\n")
    cat(paste("  -", unique(rowanno$gene[!gene_exist])), sep = "\n")
    cat("\n")
  }
  rowanno <- rowanno[gene_exist, , drop = FALSE]

  if (nrow(rowanno) == 0) {
    stop("❌ No valid marker genes left after filtering.")
  }

  ## Order marker groups
  rowanno$celltype <- factor(rowanno$celltype, levels = names(marker_genes))
  rowanno <- rowanno[order(rowanno$celltype), , drop = FALSE]
  rownames(rowanno) <- rowanno$gene

  ## ===============================
  ## 2. Column annotation (GROUP VAR)
  ## ===============================
  if (!group.by %in% colnames(seurat_obj@meta.data)) {
    stop(paste0("❌ group.by not found in meta.data: ", group.by))
  }

  colanno <- seurat_obj@meta.data[colnames(seurat_obj), group.by, drop = FALSE]
  colnames(colanno) <- "group"
  colanno$group <- factor(colanno$group)
  colanno <- colanno[order(colanno$group), , drop = FALSE]

  ## ===============================
  ## 3. Ensure marker genes are scaled
  ## ===============================
  DefaultAssay(seurat_obj) <- "RNA"
  marker_features <- unique(rowanno$gene)

  if (!("scale.data" %in% Layers(seurat_obj[["RNA"]]))) {
    seurat_obj <- ScaleData(seurat_obj, features = marker_features, verbose = FALSE)
  } else {
    scaled_feats <- rownames(GetAssayData(seurat_obj, assay = "RNA", layer = "scale.data"))
    if (!all(marker_features %in% scaled_feats)) {
      seurat_obj <- ScaleData(seurat_obj, features = marker_features, verbose = FALSE)
    }
  }

  ## ===============================
  ## 4. Extract expression matrix
  ## ===============================
  mat <- GetAssayData(
    seurat_obj,
    assay = "RNA",
    layer = "scale.data"
  )

  ## Subset genes only (SAFE)
  mat <- mat[rowanno$gene, , drop = FALSE]

  ## Reorder columns by group variable
  mat <- mat[, rownames(colanno), drop = FALSE]

  ## ===============================
  ## 5. Clip values (unchanged)
  ## ===============================
  mat[mat > max(color_bar_breaks)] <- max(color_bar_breaks)
  mat[mat < min(color_bar_breaks)] <- min(color_bar_breaks)

  ## ===============================
  ## 6. Colors (UNCHANGED)
  ## ===============================
  spring <- c(
    "#f6bcfd","#8dd3c6","#ffc512","#ffa300","#ff7d00","#ff6581",
    "#f8d90d","#a5da6b","#e578d6","#ffd2d8","#90e4cd","#84dce0",
    "#fe65b3","#fb8072","#b3de69","#bebada","#fccde5","#ccebc5"
  )

  cluster_colors <- c(
    "#E98DA9","#E878A2","#F7856E","#E9543C","#F4D89F","#F9DA65","#EF9596",
    "#BBA6BD","#C390BA","#F1A0A1","#A3504F","#5A5859","#AFAF69","#4D3A5F",
    "#EFB2A9","#F39B74","#8B8FB1","#F1E2C9","#EFC1A7","#E7B962",
    "#f57c6e","#f2b56f","#fae69e","#84c3b7","#88d8db",
    "#71b7ed","#b8aeeb","#f2a7da"
  )

  annotation_colors <- list(
    celltype = setNames(
      spring[seq_len(length(levels(rowanno$celltype)))],
      levels(rowanno$celltype)
    ),
    group = setNames(
      cluster_colors[seq_len(length(levels(colanno$group)))],
      levels(colanno$group)
    )
  )

  ## ===============================
  ## 7. Save to PDF (20 × 12)
  ## ===============================

  pdf.file <- file.path(
    pdf.dir,
    paste0(
      pdf.prefix,
      if (!is.null(object.name)) paste0("_", object.name) else "",
      "_", group.by,
      ".pdf"
    )
  )

  # Convert to absolute path for printing
  pdf.file.abs <- normalizePath(pdf.file, mustWork = FALSE)

  pdf(pdf.file, width = 20, height = 12)

  pheatmap::pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    annotation_col = colanno["group"],
    annotation_row = rowanno["celltype"],
    gaps_row = cumsum(table(rowanno$celltype))[-length(table(rowanno$celltype))],
    gaps_col = cumsum(table(colanno$group))[-length(table(colanno$group))],
    main = paste("Marker expression by", group.by),
    breaks = color_bar_breaks,
    annotation_colors = annotation_colors
  )

  dev.off()

  # Print the full absolute path
  cat("✅ Marker heatmap saved to:", pdf.file.abs, "\n")
  invisible(pdf.file)
}
