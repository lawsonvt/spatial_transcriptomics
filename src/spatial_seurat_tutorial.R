# Copied from https://satijalab.org/seurat/articles/spatial_vignette

library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)

# create an out directory for the results
out_dir <- "results/spatial_seurat_tutorial/"

dir.create(out_dir, showWarnings = F, recursive = T)

#View(AvailableData())

# dataset of sagital mouse brain slices generated using the Visium v1 chemistry
InstallData("stxBrain")
# load data
brain <- LoadData("stxBrain", type = "anterior1")

# Data preprocessing

plot1 <- VlnPlot(brain, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(brain, features = "nCount_Spatial") + theme(legend.position = "right")
wrap_plots(plot1, plot2)
ggsave(paste0(out_dir, "preproccesing_qc_plot.png"), width=8, height=5)

# recommend using sctransform for this data
brain <- SCTransform(brain, assay = "Spatial", verbose = FALSE)

# interlude: how does this compare to log-normalization?
# rerun normalization to store sctransform residuals for all genes
brain <- SCTransform(brain, assay = "Spatial", return.only.var.genes = FALSE, verbose = FALSE)
# also run standard log normalization for comparison
brain <- NormalizeData(brain, verbose = FALSE, assay = "Spatial")

# Computes the correlation of the log normalized data and sctransform residuals with the
# number of UMIs
brain <- GroupCorrelation(brain, group.assay = "Spatial", assay = "Spatial", slot = "data", do.plot = FALSE)
brain <- GroupCorrelation(brain, group.assay = "Spatial", assay = "SCT", slot = "scale.data", do.plot = FALSE)

# make the plots
p1 <- GroupCorrelationPlot(brain, assay = "Spatial", cor = "nCount_Spatial_cor") + ggtitle("Log Normalization") +
  theme(plot.title = element_text(hjust = 0.5))
p2 <- GroupCorrelationPlot(brain, assay = "SCT", cor = "nCount_Spatial_cor") + ggtitle("SCTransform Normalization") +
  theme(plot.title = element_text(hjust = 0.5))
p1 + p2
ggsave(paste0(out_dir, "sctransform_better_correlation_than_lognorm.png"),
       width=8, height=5)

# Visualizing Gene Expression
SpatialFeaturePlot(brain, features = c("Hpca", "Ttr"))
ggsave(paste0(out_dir, "spatial_gene_plot_hpca_v_ttr.png"),
       width=8, height=5)

# plot <- SpatialFeaturePlot(brain, features = c("Ttr")) + 
#   theme(legend.text = element_text(size = 0),
#         legend.title = element_text(size = 20), legend.key.size = unit(1, "cm"))

p1 <- SpatialFeaturePlot(brain, features = "Ttr", pt.size.factor = 1)
p2 <- SpatialFeaturePlot(brain, features = "Ttr", alpha = c(0.1, 1))
p1 + p2

# Dimensionality reduction, clustering, and visualization

brain <- RunPCA(brain, assay = "SCT", verbose = FALSE)
brain <- FindNeighbors(brain, reduction = "pca", dims = 1:30)
brain <- FindClusters(brain, verbose = FALSE)
brain <- RunUMAP(brain, reduction = "pca", dims = 1:30)

# visualize as UMap and as 
p1 <- DimPlot(brain, reduction = "umap", label = TRUE) +
  labs(x="UMAP 1", y="UMAP 2")
p2 <- SpatialDimPlot(brain, label = TRUE, label.size = 3) +
  guides(fill="none")
p1 + p2
ggsave(paste0(out_dir, "clusters_umap_v_spatial.png"),
       width=8, height=5)

# highlight specific cell types
SpatialDimPlot(brain, 
               cells.highlight = CellsByIdentities(object = brain, 
                                                   idents = c(2, 1, 4, 3, 5, 8)), 
               facet.highlight = TRUE, ncol = 3)
ggsave(paste0(out_dir, "spatial_plot_individ_cell_clusters.png"),
       width=8, height=6)

# interactive plot
#SpatialDimPlot(brain, interactive = TRUE)

#SpatialFeaturePlot(brain, features = "Ttr", interactive = TRUE)

#LinkedDimPlot(brain)

# differential expression using clusters
de_markers <- FindMarkers(brain, ident.1 = 5, ident.2 = 6)
SpatialFeaturePlot(object = brain, features = rownames(de_markers)[1:3], alpha = c(0.1, 1), ncol = 3)

# differential expression using spatial information
brain <- FindSpatiallyVariableFeatures(brain, assay = "SCT", features = VariableFeatures(brain)[1:1000],
                                       selection.method = "moransi")


top.features <- head(SpatiallyVariableFeatures(brain, method = "moransi"), 6)
SpatialFeaturePlot(brain, features = top.features, ncol = 3, alpha = c(0.1, 1))

# subsetting out anatomical regions
# Subset to clusters of interest
cortex <- subset(brain, idents = c(1, 2, 3, 4, 6, 7))

# Extract and attach spatial coordinates from anterior1 image
centroids <- cortex[["anterior1"]]@boundaries$centroids
coords <- setNames(as.data.frame(centroids@coords), c("x", "y"))
rownames(coords) <- centroids@cells
cortex$x <- coords[colnames(cortex), "x"]
cortex$y <- coords[colnames(cortex), "y"]

# Perform spatial subsetting using image position Subset to upper right quadrant
cortex <- subset(cortex, y < 2719 | x > 7835, invert = TRUE)

# Further remove cells in lower right quadrant
m <- (9395 - 5747)/(4960 - 7715)
b <- 5747 - m * 7715
cortex <- subset(cortex, y > m * x + b, invert = TRUE)

# Visualize the subsetted data on full image vs cropped image
p1 <- SpatialDimPlot(cortex, crop = TRUE, label = TRUE)
p2 <- SpatialDimPlot(cortex, crop = FALSE, label = TRUE, pt.size.factor = 1, label.size = 3)
p1 + p2
ggsave(paste0(out_dir, "cortex_subset_vs_total_spatial.png"), width=8, height=5)

# integrating external single cell data

allen_reference <- readRDS("data/allen_cortex.rds")

# note that setting ncells=3000 normalizes the full dataset but learns noise models on 3k
# cells this speeds up SCTransform dramatically with no loss in performance

allen_reference <- SCTransform(allen_reference, ncells = 3000, verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:30)

# After subsetting, we renormalize cortex
cortex <- SCTransform(cortex, assay = "Spatial", verbose = FALSE) %>%
  RunPCA(verbose = FALSE)
# the annotation is stored in the 'subclass' column of object metadata
DimPlot(allen_reference, group.by = "subclass", label = TRUE)
ggsave(paste0(out_dir, "allen_reference_umap.png"), width=8, height=6)

# apply the ‘anchor’-based integration workflow introduced in Seurat v3, 
# that enables the probabilistic transfer of annotations from a reference to a query set

anchors <- FindTransferAnchors(reference = allen_reference, query = cortex, normalization.method = "SCT")
predictions.assay <- TransferData(anchorset = anchors, refdata = allen_reference$subclass, prediction.assay = TRUE,
                                  weight.reduction = cortex[["pca"]], dims = 1:30)
cortex[["predictions"]] <- predictions.assay

DefaultAssay(cortex) <- "predictions"

#Now we get prediction scores for each spot for each class. 
# Of particular interest in the frontal cortex region are the laminar excitatory neurons. 
# Here we can distinguish between distinct sequential layers of these neuronal subtypes, for example:

SpatialFeaturePlot(cortex, features = c("L2/3 IT", "L4"), pt.size.factor = 1.6, ncol = 2, crop = TRUE)

# Based on these prediction scores, we can also predict cell types whose location is spatially restricted. 
# We use the same methods based on marked point processes to define spatially variable features, 
# but use the cell type prediction scores as the “marks” rather than gene expression.

cortex <- FindSpatiallyVariableFeatures(cortex, assay = "predictions", selection.method = "moransi",
                                        features = rownames(cortex), r.metric = 5, slot = "data")
top.clusters <- head(SpatiallyVariableFeatures(cortex, selection.method = "moransi"), 4)
SpatialPlot(object = cortex, features = top.clusters, ncol = 2)

# Finally, we show that our integrative procedure is capable of recovering the known 
# spatial localization patterns of both neuronal and non-neuronal subsets, 
# including laminar excitatory, layer-1 astrocytes, and the cortical grey matter.

SpatialFeaturePlot(cortex, features = c("Astro", "L2/3 IT", "L4", "L5 PT", "L5 IT", "L6 CT", "L6 IT",
                                        "L6b", "Oligo"), pt.size.factor = 1, ncol = 2, crop = FALSE, alpha = c(0.1, 1))

# get to predictions matrix
predict_mat <- cortex@assays$predictions@data

# Working with multiple slices in Seurat

brain2 <- LoadData("stxBrain", type = "posterior1")
brain2 <- SCTransform(brain2, assay = "Spatial", verbose = FALSE)

brain.merge <- merge(brain, brain2)

DefaultAssay(brain.merge) <- "SCT"
VariableFeatures(brain.merge) <- c(VariableFeatures(brain), VariableFeatures(brain2))
brain.merge <- RunPCA(brain.merge, verbose = FALSE)
brain.merge <- FindNeighbors(brain.merge, dims = 1:30)
brain.merge <- FindClusters(brain.merge, verbose = FALSE)
brain.merge <- RunUMAP(brain.merge, dims = 1:30)

DimPlot(brain.merge, reduction = "umap", group.by = c("ident", "orig.ident")) 
ggsave(paste0(out_dir, "anterior_v_posterior_umap.png"), width=12, height=6)

SpatialDimPlot(brain.merge)
ggsave(paste0(out_dir, "anterior_v_posterior_spatial.png"), width=12, height=6)

SpatialFeaturePlot(brain.merge, features = c("Hpca", "Plp1"))
ggsave(paste0(out_dir, "anterior_v_posterior_spatial.gene_enrichment.png"), width=12, height=6)
