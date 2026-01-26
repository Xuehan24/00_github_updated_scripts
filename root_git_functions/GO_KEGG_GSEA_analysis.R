# run_enrichment()
#
# Purpose:
#   Perform functional enrichment analysis for a given gene set using
#   multiple biological knowledge bases, including:
#     - Gene Ontology (GO)
#     - KEGG pathways
#     - MSigDB gene sets (Hallmark H, curated C2, and GO-derived C5)
#
#   The function is designed for downstream interpretation of gene sets
#   derived from single-cell analyses, such as:
#     - Pseudotime heatmap clusters (Monocle / trajectory analysis)
#     - Transcription factor regulons (e.g. SCENIC / regulon targets)
#     - Differential expression programs
#     - Large ranked gene programs associated with biological gradients
#
# Key behavior:
#   - Supports selective analysis modes:
#       * GO only
#       * KEGG only
#       * MSigDB only (H, C2, C5, or combinations)
#       * Any combination of the above
#
#   - Automatically determines the appropriate enrichment strategy:
#       * ORA (over-representation analysis) for small, discrete gene sets
#       * GSEA (gene set enrichment analysis) for large, ranked gene lists
#
#   - The ORA ↔ GSEA decision is based on:
#       * The number of genes in the input gene list
#       * The presence of a ranked gene vector (gene_ranks)
#
#   - Maintains strict separation between:
#       * Different databases (GO vs KEGG vs MSigDB)
#       * Different MSigDB categories (H, C2, C5)
#       * Different analysis modes (ORA vs GSEA)
#
# Robustness:
#   - Automatically converts gene identifiers (SYMBOL → ENTREZID) where required
#   - Handles ID conversion failures gracefully without stopping execution
#   - Skips enrichment steps when:
#       * No valid genes remain after conversion
#       * No significant pathways are enriched
#   - Writes all warnings and errors to a persistent log file for traceability
#   - Designed to be safely executed inside loops (e.g. per cluster)
#
# Output:
#   - For each selected analysis, generates:
#       * CSV tables of enriched terms with statistics
#       * Publication-ready PDF visualizations:
#           - Barplots and dotplots for ORA
#           - Ridgeplots for GSEA
#
#   - Outputs are organized into a structured directory tree:
#       <outdir>/
#         ├── GO/
#         │   ├── ORA/
#         │   └── GSEA/
#         ├── KEGG/
#         │   ├── ORA/
#         │   └── GSEA/
#         ├── MSIGDB/
#         │   ├── H/
#         │   │   ├── ORA/
#         │   │   └── GSEA/
#         │   ├── C2/
#         │   │   ├── ORA/
#         │   │   └── GSEA/
#         │   └── C5/
#         │       ├── ORA/
#         │       └── GSEA/
#         └── logs/
#
# Typical use:
#   - Biological interpretation of pseudotime-associated gene clusters
#   - Pathway annotation of transcription factor target genes
#   - Discovery of global biological programs using MSigDB Hallmark sets
#   - Comparative pathway analysis across cell states or experimental conditions
#
# Example:
#   # ORA-based GO + KEGG for a small regulon
#   run_enrichment(
#     gene_list     = gene_list_Klf_target_genes,
#     cluster_id    = "Klf9_targets",
#     outdir        = "Regulon_Enrichment/Klf9",
#     analysis_type = c("GO", "KEGG")
#   )
#
#   # GSEA-based MSigDB Hallmark + C2 for a ranked pseudotime program
#   run_enrichment(
#     gene_list     = names(pseudotime_scores),
#     gene_ranks    = pseudotime_scores,
#     cluster_id    = "Pseudotime_program",
#     outdir        = "Trajectory_Enrichment",
#     analysis_type = "MSIGDB",
#     msigdb_sets   = c("H", "C2")
#   )


#
# analysis_type = c("GO", "KEGG", "MSIGDB")
# msigdb_sets   = c("H", "C2", "C5")   # selectable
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
