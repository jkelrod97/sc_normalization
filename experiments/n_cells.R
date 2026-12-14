# =====================================================================
# Experiment: does the number of cells decide whether SAVER or bayNorm wins?
#
# On the full datasets, bayNorm beats SAVER on the datasets with few cells
# (CTA-seq, 18 cells; Smart-seq3, 97 cells) and SAVER wins on the datasets
# with more cells (130 to 247). To see whether the number of cells is what
# decides this, we take one random sample each of 15, 30, and 60 cells from
# each dataset with at least 97 cells, and rerun bayNorm and SAVER on each
# sample. With one sample per size, the results depend on which cells were drawn.
#
# How each sample is built:
#   - The cells are a random sample of the dataset's prepared cells
#     (results/<id>/prepared.RDS), so their observed counts and ground truth
#     are exactly those in the main analysis.
#   - Each size is a separate random sample (different seed per size).
#   - As in save_prepared(), genes with no observed counts in the sample are
#     dropped, and the ground truth is renormalized to proportions over the
#     remaining genes.
#
# Outputs (results/ and plots/ are not tracked by git), for each dataset id
# and sample size n:
#   results/experiments/n_cells/<id>_n<n>/distances.RDS
#       distances (as from get_distances), plus the cells used (attr "cells");
#       reused on later runs
#   plots/experiments/n_cells/<id>_n<n>/{tv_plot,sq_hellinger_plot,KL_plot}.png
#       the same plots as for the full datasets, but square and with short
#       titles, so the write-up can show all nine for a dataset on one page
#
# From the terminal (in the project folder):
#   Rscript experiments/n_cells.R                 # all datasets below
#   Rscript experiments/n_cells.R zeisel mcscrb   # only these datasets
#   Rscript experiments/n_cells.R --rerun         # recompute all samples
#
# Each dataset's preparation notebook must be run first. The SymSim dataset
# (medium variation, 200 cells, 3% capture efficiency) comes from experiments/symsim_grid.R,
# which must also be run first.
# =====================================================================

# Set project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

# Source custom functions and the list of datasets
source(paste0(project_path, "/sc_normalization_functions.R"))
source(paste0(project_path, "/datasets.R"))

# Increase memory max
mem.maxVSize(2000000)

# ----- Settings ------------------------------------------------------

# Datasets with at least 97 cells (CTA-seq, with 18 cells, is too small),
# with short names for the plot titles
n_cells_datasets <- c(zeisel    = "Zeisel",
                      hj_ss3    = "Smart-seq3",
                      flash_seq = "FLASH-seq",
                      mcscrb    = "mcSCRB-seq",
                      symsim    = "SymSim")

# Prepared data that is not in results/<id>/
prepared_ids <- c(symsim = "experiments/symsim_grid/sigma_0.4_capture_0.03_cells_200")

# Number of cells in each sample
sample_sizes <- c(15, 30, 60)

# Estimators to run
compared <- c("bayNorm_mean", "SAVER")

# Short plot titles for each distance (the names plot_distances() gives its plots)
distance_titles <- c(tv_plot           = "TV distance",
                     sq_hellinger_plot = "Squared Hellinger distance",
                     KL_plot           = "KL divergence")

# Output folders
out_dir  <- paste0(project_path, "/results/experiments/n_cells")
plot_dir <- paste0(project_path, "/plots/experiments/n_cells")

# ----- Run -----------------------------------------------------------

# Which datasets to run, and whether to recompute samples
args  <- commandArgs(trailingOnly = TRUE)
rerun <- "--rerun" %in% args
ids   <- setdiff(args, "--rerun")
if (!length(ids)) ids <- names(n_cells_datasets)
unknown <- setdiff(ids, names(n_cells_datasets))
if (length(unknown)) stop("Not in n_cells_datasets: ", paste(unknown, collapse = ", "))

for (id in ids) {
  prepared_id <- if (id %in% names(prepared_ids)) prepared_ids[[id]] else id
  prepared <- readRDS(dataset_paths(prepared_id, project_path)$prepared)

  for (n in sample_sizes) {
    name <- paste0(id, "_n", n)
    distances_file <- file.path(out_dir, name, "distances.RDS")

    if (rerun || !file.exists(distances_file)) {
      message(id, ": ", n, " cells")

      # Random sample of n cells (a separate sample for each size)
      set.seed(n)
      cells <- sample(colnames(prepared$obs), n)

      # Observed counts for these cells, dropping genes with no counts (as in save_prepared)
      obs <- prepared$obs[, cells, drop = FALSE]
      genes <- get_observed_genes(obs)
      obs <- obs[genes, , drop = FALSE]

      # Ground truth for these cells and genes, renormalized to proportions
      gp <- cell_props(prepared$gp[genes, cells, drop = FALSE])

      # Estimates and distances
      estimates <- get_estimates(obs, include = compared)
      if (!is.null(attr(estimates, "failures"))) print(attr(estimates, "failures"))
      df <- get_distances(gp, estimates)
      attr(df, "cells") <- cells

      dir.create(dirname(distances_file), recursive = TRUE, showWarnings = FALSE)
      saveRDS(df, distances_file)
    }

    # Plots, as for the full datasets, but with short titles
    # (only the compared estimators, in case saved distances include others)
    df <- readRDS(distances_file) %>% filter(estimator %in% compared)
    distance_plots <- plot_distances(df)
    for (plot_name in names(distance_plots)) {
      distance_plots[[plot_name]] <- distance_plots[[plot_name]] +
        ggtitle(paste0(distance_titles[[plot_name]], "\n", n_cells_datasets[[id]], ", ", n, " cells"))
    }
    dir.create(file.path(plot_dir, name), recursive = TRUE, showWarnings = FALSE)
    invisible(mapply(save_plot, PLOT = distance_plots, NAME = names(distance_plots),
                     MoreArgs = list(path = paste0(file.path(plot_dir, name), "/"),
                                     height = 10, width = 10)))
  }
}
