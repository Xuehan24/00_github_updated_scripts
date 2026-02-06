
# ==============================================================================
# generate_marker_heatmap()
#
# PURPOSE:
#   Generate a publication-quality marker heatmap from a Seurat object to
#   visualize gene expression patterns across cell populations, either at
#   the single-cell level or as group-wise averaged (pseudo-bulk) expression.
#
# MODES (controlled by `mode`):
#   - "cells":
#       * Columns represent individual cells
#       * Cells are ordered by a grouping variable (e.g. cluster or cell type)
#       * Automatic proportional downsampling is applied when cell numbers
#         exceed a user-defined threshold to preserve visual readability
#
#   - "average":
#       * Columns represent group-wise average expression (one column per group)
#       * Uses Seurat::AverageExpression on scaled data
#       * Recommended for marker validation and final, publication-ready figures
#
# GROUPING AND ORDERING:
#   - Expression is grouped by a metadata variable specified by `group.by`
#     (e.g. seurat_clusters, cell_type)
#   - A biologically meaningful group order can be enforced using `group_order`
#   - If `group_order` is NULL, the default factor order is used
#
# MARKER ORGANIZATION:
#   - Marker genes are provided as a named list
#   - Each list element defines a marker panel (row annotation block)
#   - Rows are grouped and visually separated according to marker panels
#
# COLOR SCALE:
#   - Uses a sequential color scale (default: YlOrRd)
#   - Designed for non-negative, scaled expression values
#   - Expression values are clipped to the specified range
#     (`color_min` to `color_max`) for visual consistency
#
# LAYOUT AND READABILITY:
#   - A configurable left margin padding (`left_padding`) is applied to ensure
#     that row annotation labels are not clipped in the final output
#   - Column labels are rotated for readability
#
# ROBUSTNESS FEATURES:
#   - Automatically removes marker genes not present in the Seurat object
#   - Ensures required features are scaled before plotting
#   - Safely handles Seurat v5 grouping behavior
#   - Avoids subscript and factor-level mismatches
#
# OUTPUT:
#   - Saves a single PDF heatmap to `pdf.dir`
#   - Filename encodes grouping variable and plotting mode
#   - Figure size is controlled via `pdf_width` and `pdf_height`
#
# INTENDED USE CASES:
#   - Marker-based cluster or cell-type annotation
#   - Comparison of lineage, activation, and functional gene programs
#   - Generation of publication-ready heatmaps with minimal manual adjustment
#
# NOTES:
#   - This function is intended for visualization only
#   - Downsampling in "cells" mode does not affect the underlying analysis
#   - For statistical testing or pseudo-bulk differential expression,
#     dedicated analytical workflows should be used
#
# ==============================================================================


library(Seurat)
library(pheatmap)
library(RColorBrewer)
library(grid)

generate_marker_heatmap <- function(
    marker_genes,
    seurat_obj,
    group.by = "seurat_clusters",
    mode = c("cells", "average"),

    group_order = NULL,
    left_padding = 0.52,

    # ---- Color scale ----
    color_min = 0,
    color_max = 1,
    color_n = 100,
    color_palette = RColorBrewer::brewer.pal(9, "YlOrRd"),

    # ---- Output size hyperparameters ----
    pdf.dir = ".",
    pdf.prefix = "marker_heatmap",
    object.name = NULL,
    pdf_width = 20,      # 👈 width hyperparameter
    pdf_height = 12,     # 👈 height hyperparameter

    # ---- Cell-mode controls ----
    auto_downsample = TRUE,
    max_cells = 3000,
    downsample_ratio = NULL
) {

  mode <- match.arg(mode)

  ## ===============================
  ## 0. Downsampling ratio (cells)
  ## ===============================
  n_cells <- ncol(seurat_obj)

  if (!is.null(downsample_ratio)) {
    use_ratio <- downsample_ratio
  } else if (mode == "cells" && (auto_downsample || n_cells > max_cells)) {
    use_ratio <- min(1, max_cells / n_cells)
    message(sprintf(
      "ℹ️ Auto-downsampling: %d → ~%d cells (ratio %.3f)",
      n_cells, ceiling(n_cells * use_ratio), use_ratio
    ))
  } else {
    use_ratio <- 1
  }

  ## ===============================
  ## 1. Row annotation (genes)
  ## ===============================
  rowanno <- do.call(
    rbind,
    lapply(names(marker_genes), function(ct) {
      data.frame(
        gene = marker_genes[[ct]],
        celltype = ct,
        stringsAsFactors = FALSE
      )
    })
  )

  rowanno <- rowanno[rowanno$gene %in% rownames(seurat_obj), , drop = FALSE]
  if (nrow(rowanno) == 0)
    stop("❌ No marker genes found in object.")

  dup <- duplicated(rowanno$gene)
  if (any(dup)) {
    message("⚠️ Removed duplicated genes: ",
            paste(unique(rowanno$gene[dup]), collapse = ", "))
    rowanno <- rowanno[!dup, , drop = FALSE]
  }

  rowanno$celltype <- factor(rowanno$celltype, levels = names(marker_genes))
  rowanno <- rowanno[order(rowanno$celltype), , drop = FALSE]
  rownames(rowanno) <- rowanno$gene
  marker_features <- unique(rowanno$gene)

  ## ===============================
  ## 2. Column annotation
  ## ===============================
  DefaultAssay(seurat_obj) <- "RNA"

  if (mode == "cells") {

    colanno <- seurat_obj@meta.data[colnames(seurat_obj), group.by, drop = FALSE]
    colnames(colanno) <- "group"
    colanno$group <- factor(colanno$group)
    colanno <- colanno[order(colanno$group), , drop = FALSE]

    if (use_ratio < 1) {
      set.seed(1)
      cells_by_group <- split(rownames(colanno), colanno$group)
      cells_use <- unlist(lapply(
        cells_by_group,
        function(x) sample(x, ceiling(length(x) * use_ratio))
      ))
      seurat_obj <- subset(seurat_obj, cells = cells_use)
      colanno <- colanno[cells_use, , drop = FALSE]
    }

  } else {

    colanno <- NULL
  }

  ## ===============================
  ## 3. Force scaling of marker genes
  ## ===============================
  seurat_obj <- ScaleData(
    seurat_obj,
    features = marker_features,
    verbose = FALSE
  )

  scaled_mat <- GetAssayData(
    seurat_obj,
    assay = "RNA",
    layer = "scale.data"
  )

  marker_features <- intersect(marker_features, rownames(scaled_mat))
  if (length(marker_features) == 0)
    stop("❌ Marker genes missing from scale.data.")

  ## ===============================
  ## 4. Expression matrix
  ## ===============================
  if (mode == "cells") {

    expr_tmp <- scaled_mat[marker_features, , drop = FALSE]
    score <- colMeans(expr_tmp, na.rm = TRUE)

    colanno$score <- score[rownames(colanno)]
    colanno <- colanno[order(colanno$group, colanno$score), , drop = FALSE]
    colanno$score <- NULL

    mat <- scaled_mat[marker_features, rownames(colanno), drop = FALSE]

  } else {

    mat <- AverageExpression(
      seurat_obj,
      assays = "RNA",
      features = marker_features,
      group.by = group.by,
      slot = "scale.data"
    )$RNA

    # ---- FIX: g1 g2 g3 → 1 2 3 ----
    group_ids <- gsub("[^0-9]", "", colnames(mat))
    colanno <- data.frame(
      group = factor(group_ids, levels = unique(group_ids))
    )
    rownames(colanno) <- colnames(mat)
  }

  ## ===============================
  ## 5. Color scale
  ## ===============================
  breaks <- seq(color_min, color_max, length.out = color_n)
  colors <- colorRampPalette(color_palette)(color_n)

  mat[mat > color_max] <- color_max
  mat[mat < color_min] <- color_min

  ## ===============================
  ## 6. Annotation colors
  ## ===============================
  spring <- c(
    "#f6bcfd","#8dd3c6","#ffc512","#ffa300",
    "#ff7d00","#ff6581","#f8d90d","#a5da6b"
  )

  cluster_colors <- c(
    "#E98DA9","#F7856E","#F4D89F","#EF9596",
    "#C390BA","#A3504F","#AFAF69","#4D3A5F"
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

  annotation_colors$group <-
    annotation_colors$group[levels(colanno$group)]

  ## ===============================
  ## 7. Grid lines
  ## ===============================
  row_gaps <- cumsum(table(rowanno$celltype))
  row_gaps <- row_gaps[-length(row_gaps)]

  if (mode == "cells") {
    col_gaps <- cumsum(table(colanno$group))
    col_gaps <- col_gaps[-length(col_gaps)]
  } else {
    col_gaps <- NULL
  }

  ## ===============================
  ## 8. Save PDF (uses width & height hyperparameters)
  ## ===============================
  pdf.file <- file.path(
    pdf.dir,
    paste0(
      pdf.prefix,
      if (!is.null(object.name)) paste0("_", object.name) else "",
      "_", group.by, "_", mode,
      ".pdf"
    )
  )

  pdf(pdf.file, width = pdf_width, height = pdf_height)

  ph <- pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,

    show_colnames = FALSE,              # bottom labels removed
    show_rownames = TRUE,

    annotation_col = colanno["group"],  # group color bar kept
    annotation_row = rowanno["celltype"],
    annotation_colors = annotation_colors,

    gaps_row = row_gaps,
    gaps_col = col_gaps,

    color = colors,
    breaks = breaks,
    border_color = NA,

    cellwidth = if (mode == "cells") 0.3 else NA,
    silent = TRUE,
    main = paste0("Marker expression (", mode, ")")
  )

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(x = left_padding, width = 0.95))
  grid::grid.draw(ph$gtable)

  dev.off()

  message("✅ Marker heatmap saved to: ", normalizePath(pdf.file, mustWork = FALSE))
  invisible(pdf.file)
}
