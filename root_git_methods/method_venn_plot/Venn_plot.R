# Venn plot functions ====
library(VennDiagram)

# Function for 2-set Venn diagram
create_venn_2sets <- function(set1, set2, names = c("Set1", "Set2"), 
                              colors = c("skyblue", "salmon"),
                              filename = NULL) {
  
  venn.plot <- draw.pairwise.venn(
    area1 = length(set1),
    area2 = length(set2),
    cross.area = length(intersect(set1, set2)),
    category = names,
    fill = colors,
    cex = 2,
    cat.cex = 2
  )
  
  # Save if filename provided
  if (!is.null(filename)) {
    ggsave(filename = filename, plot = venn.plot, width = 8, height = 8)
  }
  
  grid.draw(venn.plot)
  return(venn.plot)
}

# Function for 3-set Venn diagram
create_venn_3sets <- function(set1, set2, set3, names = c("Set1", "Set2", "Set3"),
                              colors = c("darkgreen", "skyblue", "salmon"),
                              filename = NULL) {
  
  venn.plot <- draw.triple.venn(
    area1 = length(set1),
    area2 = length(set2),
    area3 = length(set3),
    n12 = length(intersect(set1, set2)),
    n23 = length(intersect(set2, set3)),
    n13 = length(intersect(set1, set3)),
    n123 = length(Reduce(intersect, list(set1, set2, set3))),
    category = names,
    fill = colors,
    cex = 2,
    cat.cex = 2
  )
  
  # Save if filename provided
  if (!is.null(filename)) {
    ggsave(filename = filename, plot = venn.plot, width = 10, height = 10)
  }
  
  grid.draw(venn.plot)
  return(venn.plot)
}

# Function for 4-set Venn diagram
create_venn_4sets <- function(set1, set2, set3, set4, 
                              names = c("Set1", "Set2", "Set3", "Set4"),
                              colors = c("darkgreen", "skyblue", "salmon", "gold"),
                              filename = NULL) {
  
  venn.plot <- draw.quad.venn(
    area1 = length(set1),
    area2 = length(set2),
    area3 = length(set3),
    area4 = length(set4),
    n12 = length(intersect(set1, set2)),
    n13 = length(intersect(set1, set3)),
    n14 = length(intersect(set1, set4)),
    n23 = length(intersect(set2, set3)),
    n24 = length(intersect(set2, set4)),
    n34 = length(intersect(set3, set4)),
    n123 = length(Reduce(intersect, list(set1, set2, set3))),
    n124 = length(Reduce(intersect, list(set1, set2, set4))),
    n134 = length(Reduce(intersect, list(set1, set3, set4))),
    n234 = length(Reduce(intersect, list(set2, set3, set4))),
    n1234 = length(Reduce(intersect, list(set1, set2, set3, set4))),
    category = names,
    fill = colors,
    cex = 2,
    cat.cex = 2
  )
  
  # Save if filename provided
  if (!is.null(filename)) {
    ggsave(filename = filename, plot = venn.plot, width = 12, height = 12)
  }
  
  grid.draw(venn.plot)
  return(venn.plot)
}

# Usage examples:

# 2-set Venn: DEGs vs Aging genes
set1 <- unique(clean_DEGs_df$symbol)
set2 <- unique(aging_gene_df$symbol)

venn_2 <- create_venn_2sets(
  set1, set2, 
  names = c("DEGs", "Aging"),
  colors = c("skyblue", "salmon"),
  filename = "DEGs_vs_Aging_venn.png"
)

# 3-set Venn: Trajectory, DEGs, Aging
set1 <- unique(Trajectory_df$gene_short_name)
set2 <- unique(clean_DEGs_df$symbol)
set3 <- unique(aging_gene_df$symbol)

venn_3 <- create_venn_3sets(
  set1, set2, set3,
  names = c("Trajectory", "DEGs", "Aging"),
  colors = c("darkgreen", "skyblue", "salmon"),
  filename = "Trajectory_DEGs_Aging_venn.png"
)

# 4-set Venn: Trajectory, DEGs, Aging, Immunosuppression
set1 <- unique(Trajectory_df$gene_short_name)
set2 <- unique(clean_DEGs_df$symbol)
set3 <- unique(aging_gene_df$symbol)
set4 <- unique(symbols)  # Replace with your 4th dataset

venn_4 <- create_venn_4sets(
  set1, set2, set3, set4,
  names = c("Trajectory", "DEGs", "Aging", "Immunosuppression"),
  colors = c("darkgreen", "skyblue", "salmon", "gold"),
  filename = "Four_set_venn.png"
)

# GSEA for Venn plot overlap genes ===== 

# Get overlapping genes from any combination
get_overlap_genes <- function(sets) {
  overlap_genes <- Reduce(intersect, sets)
  return(overlap_genes)
}

# Example: Get genes overlapping in all 3 sets (Trajectory, DEGs, Aging)
overlap_genes <- get_overlap_genes(list(set1, set2, set3))
length(overlap_genes)

# Prepare gene list for GSEA
overlap_DEG <- DEG_df[DEG_df$gene %in% overlap_genes, ]
geneList <- overlap_DEG$avg_log2FC
names(geneList) <- overlap_DEG$gene
geneList <- sort(geneList, decreasing = TRUE)

# You can also get overlaps for specific combinations:
# DEGs and Aging only
deg_aging_overlap <- get_overlap_genes(list(
  unique(clean_DEGs_df$symbol), 
  unique(aging_gene_df$symbol)
))

# Trajectory and DEGs only
traj_deg_overlap <- get_overlap_genes(list(
  unique(Trajectory_df$gene_short_name),
  unique(clean_DEGs_df$symbol)
))