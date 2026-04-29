# Step 7 (Fixed): Fix TF name matching and create networks with 50 edges
cat("\nStep 7: Fixing TF name matching and creating networks with 50 edges...\n")

# First, let's clean the TF names in the AUCell matrix to match the edges
clean_tf_names <- function(tf_names) {
  # Remove trailing "..."
  cleaned <- gsub("\\.\\.\\.$", "", tf_names)
  return(cleaned)
}

# Clean the AUCell matrix row names
rownames(auc_matrix) <- clean_tf_names(rownames(auc_matrix))

# Verify the cleaning worked
cat("Cleaned TF names in AUCell matrix (first 10):\n")
print(head(rownames(auc_matrix), 10))

cat("TF names in edges data (first 10):\n")
print(head(unique(edges$TF), 10))

# Function to get exactly 50 edges for a treatment
get_treatment_network_50edges <- function(treatment_name, top_tfs = 15) {
  cat("Processing treatment:", treatment_name, "\n")
  
  # Get cells for this treatment
  treatment_cells <- colnames(sce.tumor.6000)[sce.tumor.6000$type == treatment_name]
  
  if(length(treatment_cells) == 0) {
    cat("No cells found for treatment:", treatment_name, "\n")
    return(NULL)
  }
  
  # Calculate average activity for this treatment
  treatment_activity <- rowMeans(auc_matrix[, treatment_cells, drop = FALSE])
  
  # Get top TFs by activity
  top_tfs <- names(sort(treatment_activity, decreasing = TRUE))[1:top_tfs]
  
  cat("Top", length(top_tfs), "TFs for", treatment_name, ":\n")
  print(top_tfs)
  
  # Get edges for these top TFs
  treatment_edges <- edges[edges$TF %in% top_tfs, ]
  
  if(nrow(treatment_edges) == 0) {
    cat("No edges found for top TFs. Checking if any TFs match...\n")
    cat("Available TFs in edges:", head(unique(edges$TF), 10), "\n")
    return(NULL)
  }
  
  cat("Found", nrow(treatment_edges), "edges initially\n")
  
  # Select exactly 50 edges - prioritize high-confidence relationships
  if(nrow(treatment_edges) > 50) {
    # For simplicity, take the first 50 edges (they're already in a meaningful order)
    treatment_edges <- treatment_edges[1:50, ]
  }
  
  # Get all nodes involved in these 50 edges
  all_nodes <- unique(c(treatment_edges$TF, treatment_edges$target))
  
  cat("Final network for", treatment_name, ":\n")
  cat("- Selected edges:", nrow(treatment_edges), "\n")
  cat("- Total nodes:", length(all_nodes), "\n")
  cat("- TFs in network:", length(unique(treatment_edges$TF)), "\n")
  cat("- Target genes in network:", length(all_nodes) - length(unique(treatment_edges$TF)), "\n")
  
  return(list(edges = treatment_edges, nodes = all_nodes))
}

# Create networks for each treatment
treatments <- c("NC", "Bi_PD1", "RT_PD1", "RT_Bi_PD1")
treatment_networks <- list()

for(treatment in treatments) {
  treatment_networks[[treatment]] <- get_treatment_network_50edges(treatment, top_tfs = 10)
}


# Step 8: Create interactive visualizations with exactly 50 edges
cat("\nStep 8: Creating interactive network visualizations (50 edges each)...\n")

for(treatment in treatments) {
  cat("\n=== Creating network for:", treatment, "===\n")
  
  network_data <- treatment_networks[[treatment]]
  
  if(is.null(network_data)) {
    cat("No network data for", treatment, "\n")
    next
  }
  
  treatment_edges <- network_data$edges
  
  if(nrow(treatment_edges) == 0) {
    cat("No edges for", treatment, "\n")
    next
  }
  
  # Create graph
  g_treatment <- graph_from_data_frame(treatment_edges, directed = TRUE)
  
  # Create nodes data frame
  nodes <- data.frame(
    id = V(g_treatment)$name,
    label = V(g_treatment)$name,
    group = ifelse(V(g_treatment)$name %in% unique(treatment_edges$TF), "TF", "Target"),
    value = ifelse(V(g_treatment)$name %in% unique(treatment_edges$TF), 10, 4),
    title = paste("Node:", V(g_treatment)$name),
    font.size = ifelse(V(g_treatment)$name %in% unique(treatment_edges$TF), 25, 15)
  )
  
  # Create edges data frame
  edges_vis <- data.frame(
    from = treatment_edges$TF,
    to = treatment_edges$target,
    arrows = "to",
    width = 1.5,
    color = "gray"
  )
  
  # Create interactive plot - FIXED: using correct title function
  vis_plot <- visNetwork(nodes, edges_vis, width = "100%", height = "700px", 
                         main = paste("TF-Target Network -", treatment, "(50 Edges)")) %>%
    visGroups(groupname = "TF", 
              color = list(background = "red", border = "darkred", highlight = "orange"),
              shape = "diamond",
              size = 30) %>%
    visGroups(groupname = "Target", 
              color = list(background = "lightblue", border = "darkblue", highlight = "yellow"),
              shape = "circle",
              size = 20) %>%
    visLegend(width = 0.2, position = "right") %>%
    visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE, algorithm = "hierarchical"),
               nodesIdSelection = list(enabled = TRUE, style = 'width: 200px;')) %>%
    visPhysics(stabilization = list(iterations = 100)) %>%
    visLayout(randomSeed = 123)
  
  # Print the plot
  print(vis_plot)
  
  # Print summary
  cat("Network summary for", treatment, ":\n")
  cat("- Total edges:", nrow(treatment_edges), "\n")
  cat("- TFs:", paste(unique(treatment_edges$TF), collapse = ", "), "\n")
  cat("- Target genes:", length(unique(treatment_edges$target)), "\n\n")
}

