# Step 7: Strict differential analysis with |Log2FC| > 1 threshold
cat("\nStep 7: Strict differential analysis (|Log2FC| > 1)...\n")

get_strict_differential_nodes <- function(treatment1, treatment2, n_nodes = 30) {
  
  # Get cells for both treatments
  t1_cells <- colnames(sce.tumor.6000)[sce.tumor.6000$type == treatment1]
  t2_cells <- colnames(sce.tumor.6000)[sce.tumor.6000$type == treatment2]
  
  # Calculate average activity for both treatments
  t1_activity <- rowMeans(auc_matrix[, t1_cells, drop = FALSE])
  t2_activity <- rowMeans(auc_matrix[, t2_cells, drop = FALSE])
  
  # Calculate fold change (RT_Bi_PD1 / RT_PD1)
  fold_change <- t2_activity / t1_activity
  log2_fc <- log2(fold_change)
  
  # Get TFs with STRICT differences (|Log2FC| > 1)
  significant_tfs <- names(which(abs(log2_fc) > 1))
  
  cat("TFs with |Log2FC| > 1:", length(significant_tfs), "\n")
  
  # Split by direction
  upregulated <- names(which(log2_fc > 1))   # Higher in RT_Bi_PD1
  downregulated <- names(which(log2_fc < -1)) # Higher in RT_PD1
  
  cat("Upregulated in", treatment2, "(Log2FC > 1):", length(upregulated), "\n")
  cat("Downregulated in", treatment2, "(Log2FC < -1):", length(downregulated), "\n")
  
  # Show the actual TFs with their Log2FC values
  if(length(downregulated) > 0) {
    cat("\nTFs higher in", treatment1, ":\n")
    for(tf in downregulated) {
      cat("-", tf, "(Log2FC:", round(log2_fc[tf], 3), ")\n")
    }
  }
  
  if(length(upregulated) > 0) {
    cat("\nTFs higher in", treatment2, ":\n")
    for(tf in upregulated) {
      cat("-", tf, "(Log2FC:", round(log2_fc[tf], 3), ")\n")
    }
  }
  
  # Select nodes for each group
  t1_nodes <- downregulated  # All TFs higher in RT_PD1
  t2_nodes <- upregulated    # All TFs higher in RT_Bi_PD1
  
  # Get edges for these differential TFs
  t1_edges <- edges[edges$TF %in% t1_nodes, ]
  t2_edges <- edges[edges$TF %in% t2_nodes, ]
  
  # Include their top targets to build networks
  t1_targets <- unique(t1_edges$target)
  t2_targets <- unique(t2_edges$target)
  
  # Combine TFs and targets, limit to reasonable size
  t1_final <- unique(c(t1_nodes, head(t1_targets, 20)))
  t2_final <- unique(c(t2_nodes, head(t2_targets, 20)))
  
  # Final edges
  t1_final_edges <- edges[edges$TF %in% t1_final & edges$target %in% t1_final, ]
  t2_final_edges <- edges[edges$TF %in% t2_final & edges$target %in% t2_final, ]
  
  return(list(
    t1_nodes = t1_final,
    t2_nodes = t2_final,
    t1_edges = t1_final_edges,
    t2_edges = t2_final_edges,
    log2_fc = log2_fc,
    t1_tfs = t1_nodes,
    t2_tfs = t2_nodes
  ))
}

# Get strict differential nodes
strict_diff_data <- get_strict_differential_nodes("RT_PD1", "RT_Bi_PD1")

cat("\n=== STRICT DIFFERENTIAL NODES SUMMARY ===\n")
cat("RT_PD1 enriched nodes (Log2FC < -1):", length(strict_diff_data$t1_nodes), "\n")
cat("RT_Bi_PD1 enriched nodes (Log2FC > 1):", length(strict_diff_data$t2_nodes), "\n")
cat("Total differential nodes:", length(strict_diff_data$t1_nodes) + length(strict_diff_data$t2_nodes), "\n")

# Step 8: Create strict differential network visualization
cat("\nStep 8: Creating strict differential network visualization (|Log2FC| > 1)...\n")

# Combine all differential nodes
all_nodes <- unique(c(strict_diff_data$t1_nodes, strict_diff_data$t2_nodes))

# Create combined edges
combined_edges <- data.frame()

# Add RT_PD1 edges (Log2FC < -1)
if(nrow(strict_diff_data$t1_edges) > 0) {
  t1_edges <- strict_diff_data$t1_edges
  t1_edges$treatment <- "RT_PD1"
  t1_edges$color <- "#1f77b4"  # Blue
  t1_edges$dashes <- FALSE
  combined_edges <- rbind(combined_edges, t1_edges)
}

# Add RT_Bi_PD1 edges (Log2FC > 1)
if(nrow(strict_diff_data$t2_edges) > 0) {
  t2_edges <- strict_diff_data$t2_edges
  t2_edges$treatment <- "RT_Bi_PD1"
  t2_edges$color <- "#ff7f0e"  # Orange
  t2_edges$dashes <- TRUE
  combined_edges <- rbind(combined_edges, t2_edges)
}

cat("RT_PD1 edges (Log2FC < -1):", sum(combined_edges$treatment == "RT_PD1"), "\n")
cat("RT_Bi_PD1 edges (Log2FC > 1):", sum(combined_edges$treatment == "RT_Bi_PD1"), "\n")

# Create node properties
node_properties <- data.frame(
  id = all_nodes,
  label = all_nodes,
  group = ifelse(all_nodes %in% unique(edges$TF), "TF", "Target"),
  treatment_specific = ifelse(all_nodes %in% strict_diff_data$t1_nodes, "RT_PD1", "RT_Bi_PD1"),
  stringsAsFactors = FALSE
)

# Add Log2FC information for TFs
node_properties$log2fc <- NA
tf_nodes <- node_properties$id[node_properties$group == "TF"]
node_properties$log2fc[node_properties$group == "TF"] <- round(strict_diff_data$log2_fc[tf_nodes], 3)

# Node styling - make highly differential TFs stand out
node_properties$shape <- ifelse(node_properties$group == "TF", "diamond", "circle")
node_properties$color <- ifelse(node_properties$treatment_specific == "RT_PD1", "#1f77b4", "#ff7f0e")

# Size based on absolute Log2FC (more differential = larger)
node_properties$value <- ifelse(
  node_properties$group == "TF",
  pmin(20, 10 + abs(node_properties$log2fc) * 5),  # Scale with Log2FC magnitude
  8  # Fixed size for targets
)

# Enhanced titles with strict threshold info
node_properties$title <- ifelse(
  node_properties$group == "TF",
  paste0(
    "<b>", node_properties$label, "</b><br>",
    "TF - STRONGLY higher in: ", node_properties$treatment_specific, "<br>",
    "Log2FC: ", node_properties$log2fc, " (|Log2FC| > 1)"
  ),
  paste0(
    "<b>", node_properties$label, "</b><br>",
    "Target<br>",
    "Network: ", node_properties$treatment_specific
  )
)

# Create visNetwork data
nodes_vis <- node_properties

edges_vis <- data.frame(
  from = combined_edges$TF,
  to = combined_edges$target,
  color = combined_edges$color,
  dashes = combined_edges$dashes,
  width = 2,
  arrows = "to",
  title = paste("Regulation from", combined_edges$TF, "to", combined_edges$target,
                "<br>STRONGLY higher in:", combined_edges$treatment,
                "<br>|Log2FC| > 1")
)

# Create the interactive strict differential plot
cat("Creating interactive strict differential network...\n")
vis_strict <- visNetwork(nodes_vis, edges_vis, width = "100%", height = "800px") %>%
  visNodes(borderWidth = 3, shadow = TRUE, font = list(size = 16)) %>%
  visEdges(smooth = list(enabled = TRUE, type = "continuous")) %>%
  visOptions(
    highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
    nodesIdSelection = list(enabled = TRUE, style = 'width: 200px;'),
    selectedBy = list(variable = "treatment_specific", style = 'width: 150px;')
  ) %>%
  visLegend(width = 0.3, position = "right",
            addNodes = list(
              list(label = "TF - RT_PD1", shape = "diamond", color = "#1f77b4", size = 25),
              list(label = "TF - RT_Bi", shape = "diamond", color = "#ff7f0e", size = 25),
              list(label = "Target - RT_PD1", shape = "circle", color = "#1f77b4", size = 20),
              list(label = "Target - RT_Bi", shape = "circle", color = "#ff7f0e", size = 20)
            ),
            addEdges = list(
              list(label = "RT_PD1 Edge", color = "#1f77b4", dashes = FALSE),
              list(label = "RT_Bi_PD1 Edge", color = "#ff7f0e", dashes = TRUE)
            ),
            useGroups = FALSE) %>%
  visPhysics(stabilization = list(iterations = 200)) %>%
  visLayout(randomSeed = 123) %>%
  visInteraction(navigationButtons = TRUE)

print(vis_strict)


# Step 9: Strict differential analysis summary
cat("\nStep 9: Strict differential analysis summary (|Log2FC| > 1)...\n")

# Key findings with strict threshold
rt_pd1_strict_tfs <- strict_diff_data$t1_tfs
rt_bi_strict_tfs <- strict_diff_data$t2_tfs

cat("\n=== STRICT DIFFERENTIAL TFs (|Log2FC| > 1) ===\n")

if(length(rt_pd1_strict_tfs) > 0) {
  cat("\nTFs STRONGLY higher in RT_PD1:\n")
  for(tf in rt_pd1_strict_tfs) {
    fc <- round(strict_diff_data$log2_fc[tf], 3)
    cat("-", tf, "(Log2FC:", fc, ")\n")
  }
} else {
  cat("\nNo TFs strongly higher in RT_PD1 (|Log2FC| > 1)\n")
}

if(length(rt_bi_strict_tfs) > 0) {
  cat("\nTFs STRONGLY higher in RT_Bi_PD1:\n")
  for(tf in rt_bi_strict_tfs) {
    fc <- round(strict_diff_data$log2_fc[tf], 3)
    cat("-", tf, "(Log2FC:", fc, ")\n")
  }
} else {
  cat("\nNo TFs strongly higher in RT_Bi_PD1 (|Log2FC| > 1)\n")
}

# Anti-tumor TFs with strict threshold
anti_tumor_tfs <- c("Bach2", "Pou2f3", "Tbx21", "Nfil3")
cat("\n=== ANTI-TUMOR TFs STATUS (|Log2FC| > 1) ===\n")
for(tf in anti_tumor_tfs) {
  if(tf %in% names(strict_diff_data$log2_fc)) {
    fc <- round(strict_diff_data$log2_fc[tf], 3)
    if(abs(fc) > 1) {
      status <- ifelse(fc < -1, "STRONGLY HIGHER in RT_PD1", "STRONGLY HIGHER in RT_Bi_PD1")
      significance <- "*** STRONG DIFFERENCE ***"
    } else {
      status <- ifelse(fc < 0, "Higher in RT_PD1", "Higher in RT_Bi_PD1")
      significance <- "(below |Log2FC| > 1 threshold)"
    }
    cat("-", tf, ": Log2FC =", fc, "->", status, significance, "\n")
  } else {
    cat("-", tf, ": Not found in network\n")
  }
}


# - Bach2 : Log2FC = -0.785 -> Higher in RT_PD1 (below |Log2FC| > 1 threshold) 
# - Pou2f3 : Log2FC = -1.135 -> STRONGLY HIGHER in RT_PD1 *** STRONG DIFFERENCE *** 
#   - Tbx21 : Log2FC = -1.34 -> STRONGLY HIGHER in RT_PD1 *** STRONG DIFFERENCE *** 
#   - Nfil3 : Log2FC = -0.349 -> Higher in RT_PD1 (below |Log2FC| > 1 threshold) 