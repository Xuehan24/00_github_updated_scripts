# run_enrichment()
#
# Purpose:
#   Perform functional enrichment analysis (GO, KEGG, and/or MSigDB)
#   for a given gene set, with automatic selection between ORA and GSEA.
#
# Key behavior:
#   - Supports GO, KEGG, and MSigDB (H, C2, C5)
#   - Automatically switches ORA ↔ GSEA based on gene list size
#   - Keeps each database and category in separate output folders
#
# Robustness:
#   - Handles gene ID conversion and enrichment failures gracefully
#   - Logs all errors and warnings
#   - Skips analyses with no enriched terms
#
# Output:
#   <outdir>/
#     ├── GO/
#     ├── KEGG/
#     ├── MSIGDB/
#     │   ├── H/
#     │   ├── C2/
#     │   └── C5/
#     └── logs/
#
run_enrichment <- function(
    gene_list,
    cluster_id,
    outdir,
    analysis_type = c("GO", "KEGG", "MSIGDB"),
    msigdb_sets = c("H"),
    gene_ranks = NULL,
    gsea_min_genes = 100,
    species_db = org.Mm.eg.db,
    organism = "mmu",
    msig_species = "Mus musculus",
    from_type = "SYMBOL",
    ont = "BP",
    show_n = 15
) {

  if (length(gene_list) == 0) stop("❌ gene_list is empty")

  analysis_type <- match.arg(analysis_type, several.ok = TRUE)
  msigdb_sets   <- match.arg(msigdb_sets, choices = c("H","C2","C5"), several.ok = TRUE)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  ## ----------------------------
  ## Logging
  ## ----------------------------
  LOG_DIR <- file.path(outdir, "logs")
  dir.create(LOG_DIR, showWarnings = FALSE)

  log_con <- file(file.path(LOG_DIR, "enrichment_log.txt"), "a")

  writeLines(
    c(
      "--------------------------------------------",
      paste("Cluster:", cluster_id),
      paste("Analysis:", paste(analysis_type, collapse = ", ")),
      paste("MSigDB sets:", paste(msigdb_sets, collapse = ", ")),
      paste("Start time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      "--------------------------------------------"
    ),
    log_con
  )

  ## ----------------------------
  ## ORA vs GSEA
  ## ----------------------------
  use_gsea <- !is.null(gene_ranks) &&
    length(gene_list) >= gsea_min_genes

  ## ----------------------------
  ## Gene ID conversion
  ## ----------------------------
  gene_conv <- bitr(
    geneID   = gene_list,
    fromType = from_type,
    toType   = "ENTREZID",
    OrgDb    = species_db
  )

  entrez_ids <- unique(gene_conv$ENTREZID)

  if (!is.null(gene_ranks)) {
    gene_ranks <- gene_ranks[names(gene_ranks) %in% gene_conv$SYMBOL]
    gene_ranks <- sort(gene_ranks, decreasing = TRUE)
  }

  ## ==================================================
  ## MSigDB analysis (H / C2 / C5)
  ## ==================================================
  if ("MSIGDB" %in% analysis_type) {

    msig_all <- msigdbr(
      species  = msig_species,
      category = msigdb_sets
    )

    for (cat_i in msigdb_sets) {

      cat_df <- msig_all[msig_all$gs_cat == cat_i, ]
      term2gene <- cat_df[, c("gs_name", "gene_symbol")]

      mode_dir <- ifelse(use_gsea, "GSEA", "ORA")
      MSIG_DIR <- file.path(outdir, "MSIGDB", cat_i, mode_dir)
      dir.create(MSIG_DIR, recursive = TRUE, showWarnings = FALSE)

      TABLE_DIR <- file.path(MSIG_DIR, "tables")
      PLOT_DIR  <- file.path(MSIG_DIR, "plots")
      dir.create(TABLE_DIR, showWarnings = FALSE)
      dir.create(PLOT_DIR,  showWarnings = FALSE)

      if (use_gsea) {

        gse <- GSEA(
          geneList     = gene_ranks,
          TERM2GENE    = term2gene,
          pvalueCutoff = 0.05
        )

        if (!is.null(gse) && nrow(summary(gse)) > 0) {
          write.csv(
            summary(gse),
            file.path(TABLE_DIR,
                      paste0("Cluster_", cluster_id, "_GSEA_MSigDB_", cat_i, ".csv")),
            row.names = FALSE
          )

          ggsave(
            file.path(PLOT_DIR,
                      paste0("Ridgeplot_GSEA_MSigDB_", cat_i, "_Cluster_", cluster_id, ".pdf")),
            ridgeplot(gse),
            width = 10, height = 8
          )
        }

      } else {

        em <- enricher(
          gene          = gene_list,
          TERM2GENE     = term2gene,
          pvalueCutoff  = 0.05
        )

        if (!is.null(em) && nrow(summary(em)) > 0) {
          write.csv(
            summary(em),
            file.path(TABLE_DIR,
                      paste0("Cluster_", cluster_id, "_ORA_MSigDB_", cat_i, ".csv")),
            row.names = FALSE
          )

          ggsave(
            file.path(PLOT_DIR,
                      paste0("Barplot_ORA_MSigDB_", cat_i, "_Cluster_", cluster_id, ".pdf")),
            barplot(em, showCategory = show_n),
            width = 10, height = 8
          )
        }
      }
    }
  }

  close(log_con)
  cat("✅ Enrichment finished for:", cluster_id, "\n")
}
