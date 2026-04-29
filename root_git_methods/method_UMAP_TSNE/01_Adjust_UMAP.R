# UMAP调整参数=======
# Tutorial
# https://www.h4rvey.com/Bioinformatics/UMAP%E8%B0%83%E5%8F%82%E6%8A%80%E5%B7%A7%EF%BC%9A%E5%BD%A2%E7%8A%B6%E7%94%B1%E6%88%91%E4%B8%8D%E7%94%B1%E5%A4%A9

# # PCA dims： 越小越聚集；越大越分开。
#   同样在1:10的时候CD8 T是一群，但是在增大纬度后，会逐渐分成两群。
# # n.neighbors：越小越枝丫，越大越圆润。
#     neighbors不影响亚群的区分，但是影响聚类的整体圆润度
#     ，以B细胞为例，
#     n.neighbor等于5的时候，枝枝丫丫；
#     但是到50的时候就显得圆润舒服很多。
# # min.dist： 越小越碎，越大越越圆润。
#   min.dist越小，cluster越稀碎；
#   越大，cluster越聚集。
#   如果离散点很多，就增加min.dist到0.5,
#   同时cluster会显得更胖。
# # spread：越小越收缩，越大越胖。
#   spread越小，相似细胞cluster会更聚集：
#   比如0.3的时候CD8和NKT挨的很近，
#   而spread是1的时候，NKT中的一个cluster会和CD8离得很远。
#   所以如果想让肉眼可见离群的cluster少一点，就spread小一点。

# 1. 探究PCA的dims=====
# 定义不同的 dims 范围
dims_list <- list(1:10, 1:20, 1:40, 1:50)
plot_list <- list()

# 循环运行 RunUMAP 并绘制图片
for (i in seq_along(dims_list)) {
  dims <- dims_list[[i]]
  # 运行 UMAP
  sce <- RunUMAP(sce, dims = dims, reduction = 'pca')
  # 绘制 UMAP 图
  plot1 <- DimPlot(sce, reduction = "umap", group.by = "orig.ident", raster = FALSE)
  plot2 <- DimPlot(sce, reduction = "umap", label = TRUE, cols = cell_type_colors)
  
  # 组合图片
  plot_combined <- plot1 | plot2 +
    plot_annotation(title = paste("Dims:", paste(head(dims, 1), ":", tail(dims, 1))))
  
  # 将图片添加到列表中
  plot_list[[i]] <- plot_combined
}

# 使用 patchwork 的 wrap_plots 函数将所有图片组合成两列
final_plot <- wrap_plots(plot_list, ncol = 2) & theme(plot.title = element_text(size = 14, face = "bold"))
final_plot



# 2. 探究neighbors的数量=====
neighbor_list <- list(5, 20, 30, 50)
plot_list <- list()

# 循环运行 RunUMAP 并绘制图片
for (i in seq_along(neighbor_list)) {
  neighbor <- neighbor_list[[i]]
  # 运行 UMAP
  sce <- RunUMAP(sce, dims = 1:30, n.neighbors = neighbor, reduction = 'pca')
  # 绘制 UMAP 图
  plot1 <- DimPlot(sce, reduction = "umap", group.by = "orig.ident", raster = FALSE)
  plot2 <- DimPlot(sce, reduction = "umap", label = TRUE, cols = cell_type_colors)
  
  # 组合图片
  plot_combined <- plot1 | plot2 +
    plot_annotation(title = paste("n.neighbors:", neighbor))
  
  # 将图片添加到列表中
  plot_list[[i]] <- plot_combined
}

# 使用 patchwork 的 wrap_plots 函数将所有图片组合成两列
final_plot <- wrap_plots(plot_list, ncol = 2) & theme(plot.title = element_text(size = 14, face = "bold"))
final_plot

# 3. 探究min.dist==============
min.dis_list <- list(0.001, 0.01, 0.1, 0.5)
plot_list <- list()

# 循环运行 RunUMAP 并绘制图片
for (i in seq_along(min.dis_list)) {
  min_dist <- min.dis_list[[i]]
  # 运行 UMAP
  sce <- RunUMAP(sce, dims = 1:30, reduction = 'pca', min.dist = min_dist)
  # 绘制 UMAP 图
  plot1 <- DimPlot(sce, reduction = "umap", group.by = "orig.ident", raster = FALSE)
  plot2 <- DimPlot(sce, reduction = "umap", label = TRUE, cols = cell_type_colors)
  
  # 组合图片
  plot_combined <- plot1 | plot2 +
    plot_annotation(title = paste("min.dist:", min_dist))
  
  # 将图片添加到列表中
  plot_list[[i]] <- plot_combined
}

# 使用 patchwork 的 wrap_plots 函数将所有图片组合成两列
final_plot <- wrap_plots(plot_list, ncol = 2) & theme(plot.title = element_text(size = 14, face = "bold"))
final_plot

# 4. 探究spread参数===========
spread_list <- list(1, 5, 10, 20)
plot_list <- list()

# 循环运行 RunUMAP 并绘制图片
for (i in seq_along(spread_list)) {
  spread <- spread_list[[i]]
  # 运行 UMAP
  sce <- RunUMAP(sce, dims = 1:30, reduction = 'pca', spread = spread)
  # 绘制 UMAP 图
  plot1 <- DimPlot(sce, reduction = "umap", group.by = "orig.ident", raster = FALSE)
  plot2 <- DimPlot(sce, reduction = "umap", label = TRUE, cols = cell_type_colors)
  
  # 组合图片
  plot_combined <- plot1 | plot2 +
    plot_annotation(title = paste("spread:", spread))
  
  # 将图片添加到列表中
  plot_list[[i]] <- plot_combined
}

# 使用 patchwork 的 wrap_plots 函数将所有图片组合成两列
final_plot <- wrap_plots(plot_list, ncol = 2) & theme(plot.title = element_text(size = 14, face = "bold"))
final_plot

# 使用优化后的参数运行UMAP======
sce <- RunUMAP(sce, dims = 1:10, n.neighbors = 60, min.dist = 0.3, spread = 0.3 , reduction = 'pca')

# 绘制最终的UMAP图组合 - 包含三个图
final_umap <- (DimPlot(sce, reduction = "umap", group.by = "orig.ident", raster = FALSE) + 
                 ggtitle("By Sample") +
                 theme(plot.title = element_text(hjust = 0.5))) |
  (DimPlot(sce, reduction = "umap", label = TRUE, cols = cell_type_colors) + 
     ggtitle("By Cell Type") +
     theme(plot.title = element_text(hjust = 0.5))) 

# 显示图形
final_umap
table(sce$seurat_clusters)
# 0     1     2     3     4     5     6     7     8     9    10    11    12 
# 26980 16286 13070  9430  7949  7416  6483  5387  2940  2464  1163  1256   958 
# 13    14    15    16    17    18 
# 1146   980   826   563   124   371 
# 添加总标题
final_umap <- final_umap + 
  plot_annotation(title = "UMAP",
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

print(final_umap)
print(current_directory)
# 保存最终UMAP图
png("Final_UMAP_Optimized_Parameters.png", width = 12, height = 6, units = "in", res = 300)

print(final_umap)
dev.off()

