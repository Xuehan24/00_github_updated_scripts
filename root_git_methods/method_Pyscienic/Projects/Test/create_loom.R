library(SCopeLoomR)

# Read your CSV file
data_matrix <- read.csv("for.scenic.data.csv", row.names = 1)

# Convert to matrix and transpose (genes as rows, cells as columns)
count_matrix <- t(as.matrix(data_matrix))

# Create loom file
build_loom("sample_correct.loom",
           dgem = count_matrix,
           title = "SCENIC_analysis",
           genome = "mm10")

print("Loom file created successfully with SCopeLoomR")
