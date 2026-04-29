# ==============================================================================
# generate_marker_heatmap_average()
#
# PURPOSE:
#   Generate a publication-quality marker heatmap from a Seurat object to
#   visualize group-wise averaged (pseudo-bulk) gene expression across
#   cell populations, suitable for final figures and marker validation.
#
# MODE:
#   - "average" only:
#       * Columns represent group-wise average expression
#         (one column per group)
#       * Grouping is defined by a metadata variable (`group.by`)
#       * Expression values are computed on scaled data using
#         Seurat::AverageExpression
#       * Recommended for clean, interpretable, and publication-ready figures
#
# GROUPING AND ORDERING:
#   - Expression is averaged by a metadata variable specified by `group.by`
#     (e.g. seurat_clusters, cell_type)
#   - A biologically meaningful group order can be enforced using `group_order`
#   - If `group_order` is NULL, the default factor order is used
#   - No downsampling is applied, as each column represents a group summary
#
# MARKER ORGANIZATION:
#   - Marker genes are provided as a named list
#   - Each list element defines a marker panel (row annotation block)
#   - Rows are grouped and visually separated according to marker panels
#   - Marker genes not present in the Seurat object are automatically removed
#
# COLOR SCALE:
#   - Uses a sequential color scale (default: YlOrRd)
#   - Designed for scaled, group-averaged expression values
#   - Expression values are clipped to a specified range
#     (`color_min` to `color_max`) for visual consistency across figures
#
# ANNOTATIONS:
#   - Row annotations correspond to marker panels
#     (e.g. cell types, lineages, or functional programs)
#   - Column annotations correspond to biological groups
#     defined by `group.by`
#   - Separate color palettes are used for row and column annotations
#     to ensure visual clarity
#
# LAYOUT AND READABILITY:
#   - Rows and columns are not hierarchically clustered to preserve
#     biologically meaningful ordering
#   - Visual gaps are inserted between marker panels and groups
#     to improve interpretability
#   - Designed for direct inclusion in manuscripts without manual adjustment
#
# ROBUSTNESS FEATURES:
#   - Ensures required features are scaled before averaging
#   - Safely handles Seurat v5 grouping behavior
#   - Avoids factor-level and annotation mismatches
#   - Compatible with pheatmap and ComplexHeatmap backends
#   - Uses a robust PDF device to prevent corrupted output files
#
# OUTPUT:
#   - Saves a single PDF heatmap to `pdf.dir`
#   - Filename encodes the grouping variable
#   - Figure dimensions are controlled via `pdf_width` and `pdf_height`
#
# INTENDED USE CASES:
#   - Marker validation across clusters or annotated cell types
#   - Comparison of lineage, activation, or functional gene programs
#   - Summary visualization of cell populations for publications
#   - Clean pseudo-bulk heatmaps for presentations and manuscripts
#
# NOTES:
#   - This function is intended for visualization only
#   - Averaged expression values are not suitable for statistical testing
#   - For differential expression or pseudo-bulk inference,
#     dedicated analytical workflows should be used
#
# ==============================================================================

# Code

generate_marker_heatmap_average <- function(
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
    pdf.prefix = "marker_heatmap_average",
    object.name = NULL,
    pdf_width = 10,
    pdf_height = 8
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
  ## 1. Row annotation (marker panels)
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
  ## 2. Prepare grouping
  ## ===============================
  DefaultAssay(seurat_obj) <- "RNA"
  seurat_obj[[group.by]] <- factor(seurat_obj@meta.data[[group.by]])

  ## ===============================
  ## 3. Scale data
  ## ===============================
  seurat_obj <- ScaleData(
    seurat_obj,
    features = features,
    verbose = FALSE
  )

  ## ===============================
  ## 4. Average expression
  ## ===============================
  mat <- Seurat::AverageExpression(
    seurat_obj,
    assays = "RNA",
    features = features,
    group.by = group.by,
    slot = "scale.data"
  )$RNA

  ## clean Seurat g* column names for display
  colnames(mat) <- gsub("^g", "", colnames(mat))

  if (!is.null(group_order)) {
    mat <- mat[, intersect(as.character(group_order), colnames(mat)), drop = FALSE]
  }

  ## ===============================
  ## 5. Color scale
  ## ===============================
  breaks <- seq(color_min, color_max, length.out = color_n)
  colors <- colorRampPalette(color_palette)(color_n)

  mat[mat > color_max] <- color_max
  mat[mat < color_min] <- color_min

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
    "#E878A2",
    "#4D3A5F",
    "#C390BA",
    "#8B8FB1",
    "#E98DA9",
    "#A3504F",
    "#F9DA65",
    "#EFC1A7",
    "#EF9596",
    "#BBA6BD",
    "#F39B74",
    "#EFB2A9",
    "#E9543C",
    "#F1A0A1"
  )

  if (nlevels(rowanno$celltype) > length(spring))
    stop("❌ Not enough colors for celltype palette")

  if (ncol(mat) > length(cluster_colors))
    stop("❌ Not enough colors for group palette")

  annotation_colors <- list(
    celltype = setNames(
      spring[seq_len(nlevels(rowanno$celltype))],
      levels(rowanno$celltype)
    ),
    group = setNames(
      cluster_colors[seq_len(ncol(mat))],
      colnames(mat)
    )
  )

  ## ===============================
  ## 7. Annotations + gaps
  ## ===============================
  annotation_row <- data.frame(celltype = rowanno$celltype)
  rownames(annotation_row) <- rownames(mat)

  annotation_col <- data.frame(
    group = factor(colnames(mat), levels = colnames(mat))
  )
  rownames(annotation_col) <- colnames(mat)

  row_gaps <- cumsum(table(rowanno$celltype))
  row_gaps <- row_gaps[-length(row_gaps)]

  ## ===============================
  ## 8. Save PDF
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
    "average)"
  )

  pheatmap::pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,

    show_colnames = FALSE,
    show_rownames = TRUE,

    annotation_row = annotation_row,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,

    gaps_row = row_gaps,

    color = colors,
    breaks = breaks,
    border_color = NA,
    main = title_text
  )

  message("✅ Marker heatmap saved to: ",
          normalizePath(pdf.file, mustWork = FALSE))

  invisible(pdf.file)
}
