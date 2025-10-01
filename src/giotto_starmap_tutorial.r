library(Giotto)

# specify directories for things
data_dir <- "data/giotto_starmap_tutorial/"
dir.create(data_dir, recursive = T, showWarnings = F)

out_dir <- "results/giotto_starmap_tutorial/"
dir.create(out_dir, recursive = T, showWarnings = F)


# install extra package needed later in this example
if (!requireNamespace("ggridges", quietly = TRUE)) {
  install.packages("ggridges")
}

# Ensure Giotto can access a python env
genv_exists <- checkGiottoEnvironment()
if(!genv_exists){
  # The following command need only be run once to
  # install a default Giotto environment
  installGiottoEnvironment()
}

# set specific python path to use or python environment name
# leaving NULL will use default (see ?set_giotto_python_path())
python_path <- NULL
set_giotto_python_path(python_path = python_path)
# null is fine

# get the data

if (!requireNamespace("GiottoData", quietly = TRUE)) {
  remotes::install_github("drieslab/GiottoData")
}

# ** DOWNLOAD DATA TO WORKING DIRECTORY OR OTHER DESIRED DIRECTORY **
data_path <- file.path(data_dir, "starmap")

# if wget is installed, set method = 'wget'
# if you run into authentication issues with wget, then add " extra = '--no-check-certificate' "
GiottoData::getSpatialDataset(
  dataset = 'starmap_3D_cortex',
  directory = data_path,
  method = 'wget'
)

# Get filepaths to the two files downloaded
expr_path = file.path(data_path, "STARmap_3D_data_expression.txt")
loc_path = file.path(data_path, "STARmap_3D_data_cell_locations.txt")

# ** SET WORKING DIRECTORY WHERE PROJECT OUTPUTS WILL SAVE TO **
results_folder = out_dir

instrs <- createGiottoInstructions(
  save_dir = results_folder,
  save_plot = TRUE,
  show_plot = FALSE,
  return_plot = FALSE
)

# create the giotto object
star <- createGiottoObject(
  expression = expr_path,
  spatial_locs = loc_path,
  instructions = instrs
)
# data is 28 genes X 33,598 cells
head(colnames(star))
ncol(star)
nrow(star)
head(rownames(star))

dim(star)

# Data Processing
# First we perform filtering which helps ensure that the data used 
# in downstream steps such as dimension reduction and clustering are not 
# influenced by poor quality data. Additionally, removal of cells 
# with 0 counts is necessary for library size normalization.

# these generate plots and do not actually filter anything
filterDistributions(star,
                    detection = "feats",
                    save_param = list(save_name = '1_a_distribution_features')
)
filterDistributions(star,
                    detection = "cells",
                    method = "sum",
                    scale_axis = "log2",
                    scale_y = "log2",
                    save_param = list(save_name = '1_b_distribution_sum_per_cell')
)

# more plots
filterDistributions(star,
                    detection = "cells",
                    save_param = list(save_name = '1_c_distribution_cells')
)
filterDistributions(star,
                    detection = "cells",
                    scale_y = "log2",
                    save_param = list(save_name = '1_d_distribution_cells_log')
)

# previous plots discovered there were cells with zero expression
# investigate this further

star <- addStatistics(star, expression_values = "raw")

# flag cells with no expression
star$no_expression <- star$total_expr == 0
sum(star$no_expression)

# plot total cells, focusing on those with no expression
spatPlot2D(star,
           cell_color = "no_expression",
           color_as_factor = TRUE,
           save_param = list(save_name = "1_c_no_expression")
)
# THERE ARE 2 OUTLIERS FIND THEM?
locs <- star@spatial_locs$cell$raw
locs <- locs@coordinates
outlier_cells <- locs[locs$sdimx > 1600 &
                        locs$sdimy < 900,]
# turns out their are 3, two overlap but have different z locations
# makes sense this was a 2D plot

spatPlot3D(star,
           cell_color = "nr_feats",
           color_as_factor = TRUE, # make these values categorical
           save_param = list(save_name = "1_d_nr_feats_categorical")
)
# saved additional plots from exploring the plotly html

# This plot suggests that in this dataset, "nr_feats" below 27 can be a 
# proxy for technical artefacts. Furthermore, turning off the visibility of 
# cells with more than 27 feature species highlights that cells with fewer 
# detections are only found at the edges of the dataset. Cells with detection 
# sensitivity issues are found to wrap around the z max and x min faces.

# start with filtering
filterCombinations(star,
                   expression_thresholds = c(1, 2),
                   feat_det_in_min_cells = c(20000, 20000, 30000),
                   min_det_feats_per_cell = c(10, 20, 25),
                   save_param = list(
                     save_name = '2_a_filter_combs',
                     base_height = 5,
                     base_width = 8
                   )
)

# remove the zero count cells
# the other peripheral cells still have information to be gleaned

dim(star)

star <- filterGiotto(star,
                     expression_threshold = 1,
                     feat_det_in_min_cells = 1,
                     min_det_feats_per_cell = 10
)

# normalization and scaling

# normalization method that changes counts information into a percentage of the
# full expression of the cell, which is then log2 transformed
star <- processExpression(star, normParam("default"), expression_values = "raw")
# adds a "normalized" slot in the object

# this adds a scaled slot to the object
star <- processExpression(star, scaleParam("default"), expression_values = "normalized")
# "first scale feats and then cells"

# refresh the stats based on the normalized values (which is the default)
star <- addStatistics(star, expression_values = "normalized")

spatPlot3D(star,
           point_size = 2,
           cell_color = "total_expr",
           color_as_factor = FALSE,
           save_param = list(save_name = "3_splot_cube")
)

# this scales it so that each axis is the actual value
spatPlot3D(star,
           point_size = 2,
           cell_color = "total_expr",
           color_as_factor = FALSE,
           axis_scale = "real",
           save_param = list(save_name = "3_splot_real")
)

# pull out features metadata created by addStatistics
features_meta <- fDataDT(star)

# create a plot to look at the features with high and low percentgages
spatFeatPlot3D(star,
               feats = c(
                 "Slc17a7", # 100%
                 "Egr1", # 97.9%
                 "Sst", # 95.0%
                 "Vip" # 88.5%
               ),
               point_size = 1,
               save_param = list(save_name = "3_c_sfp3d")
)
# It turns out yes, the artefacts that we see on the z max and x min faces 
# are feature specific. Slc17a7 which has 100% feature presence in the dataset 
# show no technical artefacts, while Egr1 has a clear sensitivity issue at z max 
# and Sst and Vip show issues at x min.

# you can make adjustments to these cells using regression and impoutation, 
# but for brevity in this example we will just drop them
# and redoing the normalization

star$technical <- star$nr_feats < 27 # add a logical column "technical" to metadata

star <- subset(star, subset = technical == FALSE) # remove the "technical" marked cells

# repeat normalization and scaling for new expression space
star <- processExpression(star, normParam("default"), expression_values = "raw")
star <- processExpression(star, scaleParam("default"), expression_values = "normalized")
star <- addStatistics(star, expression_values = "normalized") # update stats

spatFeatPlot3D(star,
               feats = c(
                 "Slc17a7", # 100%
                 "Egr1", # 97.9%
                 "Sst", # 95.0%
                 "Vip" # 88.5%
               ),
               point_size = 1,
               expression_values = "normalized",
               save_param = list(save_name = "3_e_filter_technical")
)

# plots look better!

# update features metadata
features_meta <- fDataDT(star)

# Dimension reduction and clustering

# typically, we select features (highly variable features) for dimension reduction
# But since there are only 28, no need

star <- runPCA(star,
               feats_to_use = NULL, # usually this would default to "hvf", which we skipped.
)


screePlot(star, save_param = list(save_name = "4_scree"))
# based on looking at these plots, select 15 as a good number for dimensions
# for creating the UMAP

star <- runUMAP(star,
                dimensions_to_use = 1:15,
                n_components = 3 # make 3D UMAP
)

# create UMAP plots
dimPlot3D(star,
          save_param = list(save_name = "5_umap_3d")
)
# now in 2 dimensions!
dimPlot2D(star,
          save_param = list(save_name = "5_umap_2d")
)

# Clustering

star <- createNearestNetwork(star, dimensions = 1:15)

# Now that we have a nearest neighbor network, we can perform Leiden clustering.
# The resolution parameter allows us to control how granular the clustering is,
# with higher values preferring more clusters and a smaller value splitting 
#the data up less. 
#The resolution is a param that needs to be optimized for the clustering.

lres <- 0.2 # value determined through testing
lname <- sprintf("leiden_%s", as.character(lres))
star <- doLeidenCluster(star, resolution = lres, name = lname)

plotUMAP_3D(star,
            cell_color = lname, 
            show_center_label = FALSE,
            save_param = list(save_name = "6_a_umap_leiden")
)

plotUMAP_2D(star,
            cell_color = lname, 
            show_center_label = FALSE,
            save_param = list(save_name = "6_a_umap_leiden.2d")
)

spatPlot3D(star,
           cell_color = lname,
           cell_color_code = RColorBrewer::brewer.pal(5, "Set1"),
           save_param = list(save_name = "6_b_splot_leiden")
)

spatPlot3D(star,
           cell_color = lname,
           axis_scale = "real",
           cell_color_code = RColorBrewer::brewer.pal(5, "Set1"),
           save_param = list(save_name = "6_b_splot_leiden.real")
)

spatPlot2D(star,
           cell_color = lname,
           cell_color_code = RColorBrewer::brewer.pal(5, "Set1"),
           save_param = list(save_name = "6_b_splot_leiden.2D")
)

# Differential Expression

markers = findMarkers_one_vs_all(star,
                                 method = "scran",
                                 expression_values = "normalized",
                                 cluster_column = lname,
                                 min_feats = 5
)
# sort scran results on ranking (how well a feature serves as a positive marker)
data.table::setorder(markers, "ranking")

# select the 2 highest ranked markers by leiden cluster
top_markers <- markers[, head(.SD, 2), by = "cluster"]

# violinplot
violinPlot(star,
           feats = unique(top_markers$feats),
           cluster_column = lname,
           strip_position = "right", 
           save_param = list(save_name = "7_vplot")
)

# heatmap
plotMetaDataHeatmap(star,
                    expression_values = "scaled",
                    metadata_cols = lname,
                    save_param = list(save_name = "8_heatmap")
)

excit_feats <- c("Slc17a7", "Rasgrf2", "Rorb", "Cux2", "Pcp4", "Sema3e")
inhib_feats <- c("Gad1", "Sst", "Pvalb", "Vip", "Calb2", "Cck", "Npy", "Reln")
glial_feats <- c("Gja1", "Ctss", "Mbp", "Flt1")

GiottoVisuals::ridgePlot(star,
          feats = excit_feats,
          expression_values = "normalized", 
          scale_axis = "pseudo_log",
          group_by = lname,
          title = "leiden cluster - excitatory",
          save_param = list(
            base_height = 5,
            base_width = 11,
            save_name = "9_a_ridge_excite"
          )
)

GiottoVisuals::ridgePlot(star,
          feats = inhib_feats,
          expression_values = "normalized", 
          scale_axis = "pseudo_log",
          group_by = lname,
          title = "leiden cluster - inhibitory",
          save_param = list(
            base_height = 5,
            base_width = 11,
            save_name = "9_b_ridge_inhib"
          )
)

GiottoVisuals::ridgePlot(star,
          feats = glial_feats,
          expression_values = "normalized", 
          scale_axis = "pseudo_log",
          group_by = lname,
          title = "leiden cluster - glial",
          save_param = list(
            base_height = 5,
            base_width = 11,
            save_name = "9_c_ridge_glial"
          )
)

# set up metafeature definition table
mfeat_table <- data.frame(
  clus = c(
    rep("excitatory", length(excit_feats)),
    rep("inhibitory", length(inhib_feats)),
    rep("glial", length(glial_feats))
  ),
  feat = c(excit_feats, inhib_feats, glial_feats)
)

star <- createMetafeats(star,
                        feat_clusters = mfeat_table,
                        name = "neuro_sigs" # what to name the metafeature results
)

spatPlot3D(star,
           cell_color = "excitatory",
           spat_enr_names = "neuro_sigs",
           color_as_factor = FALSE,
           gradient_style = "sequential",
           save_param = list(save_name = "10_a_excit_metafeat")
)
spatPlot3D(star,
           cell_color = "inhibitory",
           spat_enr_names = "neuro_sigs",
           color_as_factor = FALSE,
           gradient_style = "sequential",
           save_param = list(save_name = "10_b_inhib_metafeat")
)
spatPlot3D(star,
           cell_color = "glial",
           spat_enr_names = "neuro_sigs",
           color_as_factor = FALSE,
           gradient_style = "sequential",
           save_param = list(save_name = "10_c_glial_metafeat")
)

# Cell annotation
# CC is corpus callosum
types <- c("L2-L4", "L5-L6", "CC", "interneuron", "L1")
names(types) <- seq.int(5)

star <- annotateGiotto(star,
                       annotation_vector = types,
                       cluster_column = lname,
                       name = "cell_types"
)

plotUMAP_3D(star,
            cell_color = "cell_types", 
            show_center_label = FALSE,
            cell_color_code = RColorBrewer::brewer.pal(5, "Set1"),
            save_param = list(save_name = "10_a_umap_leiden.cell_names")
)

spatPlot3D(star,
           cell_color = "cell_types",
           axis_scale = "real",
           cell_color_code = RColorBrewer::brewer.pal(5, "Set1"),
           save_param = list(save_name = "10_b_splot_leiden.cell_names_real")
)

star_se <- giottoToSpatialExperiment(star)

