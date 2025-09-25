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

# This plot suggests that in this dataset, "nr_feats" below 27 can be a 
# proxy for technical artefacts. Furthermore, turning off the visibility of 
# cells with more than 27 feature species highlights that cells with fewer 
# detections are only found at the edges of the dataset. Cells with detection 
# sensitivity issues are found to wrap around the z max and x min faces.

