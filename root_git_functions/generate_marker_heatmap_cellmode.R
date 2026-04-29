# ==============================================================================
# generate_marker_heatmap_cells()
#
# PURPOSE:
#   Generate a publication-quality marker heatmap from a Seurat object to
#   visualize gene expression patterns at the single-cell level, grouped and
#   ordered by a metadata variable such as clusters or annotated cell types.
#
# MODE:
#   - "cells" only:
#       * Columns represent individual cells
#       * Cells are grouped by a metadata variable (`group.by`)
#       * Within each group, cells are ordered by average marker expression
#         to enhance visual coherence
#       * Optional proportional downsampling is applied when cell numbers
#         exceed a user-defined threshold to preserve visual readability
#
# GROUPING AND ORDERING:
#   - Cells are grouped by a metadata variable specified by `group.by`
#     (default: "seurat_clusters")
#   - A biologically meaningful group order can be enforced using `group_order`
#   - If `group_order` is NULL, the default factor order is used
#   - Downsampling (if enabled) is performed proportionally within groups
#     to avoid representation bias
#
# MARKER ORGANIZATION:
#   - Marker genes are provided as a named list
#   - Each list element defines a marker panel (row annotation block)
#   - Rows are grouped and visually separated according to marker panels
#   - Marker genes not present in the Seurat object are automatically removed
#
# COLOR SCALE:
#   - Uses a sequential color scale (default: YlOrRd)
#   - Designed for scaled expression values
#   - Expression values are clipped to a specified range
#     (`color_min` to `color_max`) for visual consistency
#
# ANNOTATIONS:
#   - Row annotations correspond to marker panels (e.g. cell types or programs)
#   - Column annotations correspond to cell groupings (e.g. clusters)
#   - Separate, user-defined color palettes are used for row and column
#     annotations to maintain visual distinction
#
# LAYOUT AND READABILITY:
#   - Rows and columns are not hierarchically clustered to preserve
#     biologically meaningful ordering
#   - Visual gaps are inserted between marker panels and cell groups
#     to improve interpretability
#   - Designed for direct use in figures without manual post-processing
#
# ROBUSTNESS FEATURES:
#   - Ensures all marker genes are scaled prior to plotting
#   - Safely handles large cell numbers via deterministic downsampling
#   - Compatible with pheatmap and ComplexHeatmap backends
#   - Ensures annotation alignment to prevent silent annotation loss
#   - Uses a robust PDF device to avoid corrupted output files
#
# OUTPUT:
#   - Saves a single PDF heatmap to `pdf.dir`
#   - Filename encodes the grouping variable used
#   - Figure dimensions are controlled via `pdf_width` and `pdf_height`
#
# INTENDED USE CASES:
#   - Marker-based cluster or cell-type annotation
#   - Visual validation of lineage, activation, or functional gene programs
#   - Exploration of within-cluster heterogeneity at single-cell resolution
#   - Generation of publication-ready single-cell heatmaps
#
# NOTES:
#   - This function is intended for visualization only
#   - Downsampling does not affect the underlying analysis
#   - For pseudo-bulk summaries or statistical testing,
#     dedicated analytical workflows should be used
#
# ==============================================================================


generate_marker_heatmap_cells <- function(
    marker_genes,
    seurat_obj,
    group.by = "seurat_clusters",

    group_order = NULL,

    # ---- Prefix control ----
    file_prefix = NULL,

    # ---- Color scale ----
    color_min = 0,
    color_max = 1,
    color_n = 100,
    color_palette = RColorBrewer::brewer.pal(9, "YlOrRd"),

    # ---- Output ----
    pdf.dir = ".",
    pdf.prefix = "marker_heatmap_cells",
    object.name = NULL,
    pdf_width = 20,
    pdf_height = 12,

    # ---- Downsampling ----
    auto_downsample = TRUE,
    max_cells = 3000,
    downsample_ratio = NULL
) {

  ## ===============================
  ## 0. Human-readable title prefix
  ## ===============================
  prefix_title <- NULL
  if (!is.null(file_prefix)) {
    parts <- unlist(strsplit(file_prefix, "_"))
    if (length(parts) >= 2) {
      prefix_title <- paste(parts[1:2], collapse = " ")
    } else {
      prefix_title <- parts[1]
    }
  }

  ## ===============================
  ## 1. Downsampling
  ## ===============================
  n_cells <- ncol(seurat_obj)

  if (!is.null(downsample_ratio)) {
    use_ratio <- downsample_ratio
  } else if (auto_downsample && n_cells > max_cells) {
    use_ratio <- max_cells / n_cells
  } else {
    use_ratio <- 1
  }

  ## ===============================
  ## 2. Row annotation (marker panels)
  ## ===============================
  rowanno <- do.call(
    rbind,
    lapply(names(marker_genes), function(ct) {
      data.frame(gene = marker_genes[[ct]], celltype = ct)
    })
  )

  rowanno <- rowanno[rowanno$gene %in% rownames(seurat_obj), , drop = FALSE]
  if (nrow(rowanno) == 0)
    stop("❌ No marker genes found in object.")

  rowanno <- rowanno[!duplicated(rowanno$gene), , drop = FALSE]
  rowanno$celltype <- factor(rowanno$celltype, levels = names(marker_genes))
  rowanno <- rowanno[order(rowanno$celltype), , drop = FALSE]
  rownames(rowanno) <- rowanno$gene
  features <- rownames(rowanno)

  ## ===============================
  ## 3. Column annotation (cells)
  ## ===============================
  DefaultAssay(seurat_obj) <- "RNA"

  group_vec <- factor(seurat_obj@meta.data[[group.by]])
  if (!is.null(group_order))
    group_vec <- factor(group_vec, levels = group_order)

  colanno <- data.frame(group = group_vec)
  rownames(colanno) <- colnames(seurat_obj)
  colanno <- colanno[order(colanno$group), , drop = FALSE]

  if (use_ratio < 1) {
    set.seed(1)
    keep <- unlist(lapply(
      split(rownames(colanno), colanno$group),
      function(x) sample(x, ceiling(length(x) * use_ratio))
    ))
    seurat_obj <- subset(seurat_obj, cells = keep)
    colanno <- colanno[keep, , drop = FALSE]
  }

  ## ===============================
  ## 4. Scale + matrix
  ## ===============================
  seurat_obj <- ScaleData(seurat_obj, features = features, verbose = FALSE)

  mat <- GetAssayData(
    seurat_obj,
    assay = "RNA",
    layer = "scale.data"
  )[features, rownames(colanno), drop = FALSE]

  score <- colMeans(mat)
  ord <- order(colanno$group, score)
  mat <- mat[, ord]
  colanno <- colanno[ord, , drop = FALSE]

  ## ===============================
  ## 5. Color scale
  ## ===============================
  breaks <- seq(color_min, color_max, length.out = color_n)
  colors <- colorRampPalette(color_palette)(color_n)

  ## ===============================
  ## 6. Annotation palettes (UPDATED)
  ## ===============================
  spring <- c(
    "#84dce0",
    "#ff7d00",
    "#fe65b3",
    "#a5da6b",
    "#e578d6",
    "#fb8072",
    "#ffa300",
    "#b3de69",
    "#ff6581"
  )

  cluster_colors <- c(
    "#E878A2", "#4D3A5F", "#C390BA", "#8B8FB1", "#E98DA9",
    "#A3504F", "#F9DA65", "#EFC1A7", "#EF9596", "#BBA6BD",
    "#F39B74", "#EFB2A9", "#E9543C", "#F1A0A1",

    "#7C9EB2", "#D4A5A5", "#A3C4BC", "#CDB4DB", "#FFC8A2",
    "#B5EAD7", "#FFDAC1", "#C7CEEA", "#FFB7B2", "#B0E0E6",
    "#F6C1C7", "#A0CED9", "#D8A7B1", "#E2F0CB", "#B8BEDD",
    "#F7D6BF"
  )


  if (nlevels(rowanno$celltype) > length(spring))
    stop("❌ Not enough colors for celltype palette")

  if (nlevels(colanno$group) > length(cluster_colors))
    stop("❌ Not enough colors for group palette")

  annotation_colors <- list(
    celltype = setNames(
      spring[seq_len(nlevels(rowanno$celltype))],
      levels(rowanno$celltype)
    ),
    group = setNames(
      cluster_colors[seq_len(nlevels(colanno$group))],
      levels(colanno$group)
    )
  )

  annotation_row <- data.frame(celltype = rowanno$celltype)
  rownames(annotation_row) <- rownames(mat)

  row_gaps <- cumsum(table(rowanno$celltype))
  row_gaps <- row_gaps[-length(row_gaps)]
  col_gaps <- cumsum(table(colanno$group))
  col_gaps <- col_gaps[-length(col_gaps)]

  ## ===============================
  ## 7. Save PDF
  ## ===============================
  pdf.file <- file.path(
    pdf.dir,
    paste0(
      if (!is.null(file_prefix)) paste0(file_prefix, "_") else "",
      pdf.prefix,
      "_", group.by,
      ".pdf"
    )
  )

  dir.create(pdf.dir, showWarnings = FALSE, recursive = TRUE)
  grDevices::pdf(pdf.file, width = pdf_width, height = pdf_height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)

  title_text <- paste0(
    "Marker expression (",
    if (!is.null(prefix_title)) paste0(prefix_title, ", ") else "",
    "cells)"
  )

  pheatmap::pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    show_rownames = TRUE,

    annotation_row = annotation_row,
    annotation_col = colanno["group"],
    annotation_colors = annotation_colors,

    gaps_row = row_gaps,
    gaps_col = col_gaps,

    color = colors,
    breaks = breaks,
    border_color = NA,
    cellwidth = 0.3,
    main = title_text
  )

  message("✅ Marker heatmap saved to: ",
          normalizePath(pdf.file, mustWork = FALSE))

  invisible(pdf.file)
}
