find_tf_regulated_genes <- function(
    tf_name,
    output_dir,
    regulon_file = "regulons.csv",
    adjacency_file = "adjacencies.tsv",
    n_adj_sample = 1000
) {

  cat("\n========================================\n")
  cat("Finding genes regulated by", tf_name, "\n")
  cat("========================================\n")

  # Create output folder
  tf_dir <- file.path(output_dir, paste0(tf_name, "_analysis"))
  dir.create(tf_dir, showWarnings = FALSE, recursive = TRUE)
  cat("Output folder:", tf_dir, "\n")

  ## ---------- 1. Regulon analysis ----------
  cat("\n1. Searching regulon database...\n")

  reg_file <- file.path(output_dir, regulon_file)

  if (!file.exists(reg_file)) {
    stop("Regulon file not found: ", reg_file)
  }

  reg_data <- read.csv(reg_file, stringsAsFactors = FALSE)

  tf_rows <- reg_data[grepl(tf_name, reg_data$X, ignore.case = TRUE), ]

  if (nrow(tf_rows) == 0) {
    cat("TF", tf_name, "not found in regulon database\n")
    return(invisible(NULL))
  }

  cat("Found", nrow(tf_rows), "regulon(s) for", tf_name, "\n\n")

  for (i in seq_len(nrow(tf_rows))) {
    cat(sprintf("Regulon %d:\n", i))
    cat("  TF:", tf_rows$X[i], "\n")
    cat("  Motif ID:", tf_rows$X.1[i], "\n")
    cat("  AUC:", tf_rows$Enrichment[i], "\n")
    cat("  NES:", tf_rows$Enrichment.1[i], "\n")
    cat("  Target genes preview:",
        substr(tf_rows$Enrichment.6[i], 1, 100), "...\n\n")
  }

  ## ---------- 2. Extract target genes ----------
  cat("2. Extracting target genes...\n")

  target_str <- tf_rows$Enrichment.6[1]

  if (is.na(target_str) || target_str == "") {
    cat("No target genes found for", tf_name, "\n")
    return(invisible(NULL))
  }

  clean_str <- gsub("\\[|\\]", "", target_str)
  clean_str <- gsub("\\'", "", clean_str)
  pairs <- strsplit(clean_str, "\\), \\(")[[1]]

  genes <- c()
  scores <- c()

  for (pair in pairs) {
    pair <- gsub("\\(|\\)", "", pair)
    parts <- strsplit(pair, ", ")[[1]]
    if (length(parts) >= 2) {
      genes <- c(genes, parts[1])
      scores <- c(scores, as.numeric(parts[2]))
    }
  }

  tf_targets <- data.frame(
    Gene = genes,
    Score = scores,
    Regulon = paste0(tf_name, "(+)"),
    stringsAsFactors = FALSE
  )

  tf_targets <- tf_targets[order(tf_targets$Score, decreasing = TRUE), ]

  write.table(
    tf_targets,
    file.path(tf_dir, paste0(tf_name, "_target_genes.txt")),
    sep = "\t", row.names = FALSE
  )

  write.csv(
    tf_targets,
    file.path(tf_dir, paste0(tf_name, "_target_genes.csv")),
    row.names = FALSE
  )

  cat("✓ Saved", nrow(tf_targets), "target genes\n")
  cat("Top 10 targets:\n")
  print(head(tf_targets, 10))

  ## ---------- 3. Adjacency matrix ----------
  cat("\n3. Checking adjacency matrix...\n")

  adj_file <- file.path(output_dir, adjacency_file)

  if (!file.exists(adj_file)) {
    cat("Adjacency file not found\n")
    return(tf_targets)
  }

  adj_sample <- read.delim(adj_file, nrows = n_adj_sample)

  tf_edges <- adj_sample[grepl(tf_name, adj_sample$TF, ignore.case = TRUE), ]

  if (nrow(tf_edges) > 0) {
    tf_edges <- tf_edges[order(tf_edges$importance, decreasing = TRUE), ]

    write.table(
      tf_edges,
      file.path(tf_dir, paste0(tf_name, "_adjacency_relationships.txt")),
      sep = "\t", row.names = FALSE
    )

    cat("✓ Found", nrow(tf_edges), "TF–target edges\n")
    cat("Top adjacency targets:\n")
    print(head(tf_edges, 10))
  } else {
    cat("No TF relationships found in adjacency matrix sample\n")
  }

  cat("\n✓", tf_name, "analysis complete\n")
  cat("✓ Results saved in:", tf_dir, "\n")

  return(tf_targets)
}
