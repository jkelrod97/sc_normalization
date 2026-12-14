# =====================================================================
# Experiment: how do the methods compare across simulation settings?
#
# We simulate 12 datasets with SymSim (Zhang et al. 2019), covering every
# combination of:
#   - cell-to-cell variation: how much expression varies between cells (Sigma)
#   - number of cells
#   - capture efficiency: the average proportion of transcripts captured
# Everything else is the same for every dataset (see simulate_symsim_truth()
# and simulate_symsim_obs() in sc_normalization_functions.R).
#
# The settings were chosen to cover the range of the real datasets in cell-to-cell
# variation, number of cells, and depth, before running any estimator on them.
#
# Every dataset has its own random seed, so they are independent simulations.
# Sequencing depth is held fixed. The proportion of transcripts actually observed
# is in summary.RDS.
#
# We run every estimator that does not rely on GLM-PCA or NewWave, which are slow
# and require choosing a dimension.
#
# Outputs (results/ and plots/ are not tracked by git):
#   results/experiments/symsim_grid/<setting>/prepared.RDS
#       observed counts and ground truth (as from save_prepared)
#   results/experiments/symsim_grid/<setting>/distances.RDS
#       distances (as from get_distances); reused on later runs. attr "dropped"
#       names any estimators that failed or returned exact zeros. The estimates
#       themselves are not saved, because they are large.
#   results/experiments/symsim_grid/summary.RDS
#       one row per dataset: depth, sparsity, and cell-to-cell variation
#   plots/experiments/symsim_grid/{tv_plot,sq_hellinger_plot,KL_plot}.png
#       one figure per distance, with one panel per dataset
#
# From the terminal (in the project folder):
#   Rscript experiments/symsim_grid.R           # run missing datasets, then plot
#   Rscript experiments/symsim_grid.R --rerun   # simulate and recompute everything
# =====================================================================

# Load SymSim (it must be attached, because it loads its own datasets)
library(SymSim)

# Set project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

# Source custom functions
source(paste0(project_path, "/sc_normalization_functions.R"))

# Increase memory max
mem.maxVSize(2000000)

# ----- Settings ------------------------------------------------------

# Cell-to-cell variation (standard deviation of SymSim's EVFs; its default is 0.4)
sigma <- c(0.1, 0.4, 1)
sigma_labels <- c("Low variation", "Medium variation", "High variation")

# Mean capture efficiency
capture <- c(0.003, 0.03)

# Number of cells
ncells <- c(20, 200)

# Estimators to run, with short names for the plots
compared <- c(SAVER = "SAV", bayNorm_mean = "bayN", sanity = "San", npmle = "NPM",
              gt_modified = "GT", eb = "EB", eb_global_alpha = "EBg", laplace = "Lap")

# Output folders
grid_dir <- "experiments/symsim_grid"
plot_dir <- paste0(project_path, "/plots/", grid_dir)

# One row per dataset, each with its own seed
settings <- expand.grid(sigma = sigma, capture = capture, ncells = ncells)
settings$seed <- seq_len(nrow(settings))
settings$name <- sprintf("sigma_%s_capture_%s_cells_%d",
                         settings$sigma, settings$capture, settings$ncells)

# ----- Run -----------------------------------------------------------

rerun <- "--rerun" %in% commandArgs(trailingOnly = TRUE)

for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  id <- paste0(grid_dir, "/", s$name)
  paths <- dataset_paths(id, project_path)

  # Simulate, unless already saved
  if (rerun || !file.exists(paths$prepared)) {
    message("Simulating ", s$name)
    truth <- simulate_symsim_truth(sigma = s$sigma, ncells = s$ncells, seed = s$seed)
    obs <- simulate_symsim_obs(truth, alpha_mean = s$capture, seed = s$seed)
    save_prepared(id, obs = Matrix(obs), truth = truth$counts)
    # Any saved distances are for the old data
    unlink(paths$distances)
  }

  # Estimates and distances, unless already saved
  if (!file.exists(paths$distances)) {
    message("Estimating ", s$name)
    started <- Sys.time()
    prepared <- readRDS(paths$prepared)
    dir.create(paths$sanity_out, recursive = TRUE, showWarnings = FALSE)
    estimates <- get_estimates(prepared$obs, include = names(compared),
                               sanity_counts_path = paths$sanity_counts,
                               sanity_out_dir = paths$sanity_out)
    df <- get_distances(prepared$gp, estimates)
    attr(df, "dropped") <- setdiff(names(compared), names(estimates))
    attr(df, "failures") <- attr(estimates, "failures")
    saveRDS(df, paths$distances)
    message("Finished ", s$name, " in ",
            round(difftime(Sys.time(), started, units = "mins"), 1), " minutes")
  }
}

# ----- Summary of the datasets ---------------------------------------

grid_summary <- bind_rows(lapply(seq_len(nrow(settings)), function(i) {
  paths <- dataset_paths(paste0(grid_dir, "/", settings$name[i]), project_path)
  prepared <- readRDS(paths$prepared)
  depths <- colSums(prepared$obs)
  tibble(settings[i, ],
         genes        = nrow(prepared$obs),
         median_depth = median(depths),
         min_depth    = min(depths),
         # Median over cells of the proportion of true transcripts observed
         observed     = median(depths / prepared$truth_depths),
         # Median over cells of the proportion of zeros, among observed genes
         zeros        = median(colMeans(prepared$obs == 0)),
         # Cell-to-cell variation in the ground truth: median TV distance between
         # each cell's true proportions and the average over cells
         variation    = median(colSums(abs(prepared$gp - rowMeans(prepared$gp))) / 2),
         dropped      = paste(attr(readRDS(paths$distances), "dropped"), collapse = ", "))
}))
saveRDS(grid_summary, paste0(project_path, "/results/", grid_dir, "/summary.RDS"))
print(as.data.frame(grid_summary))

# ----- Plots ---------------------------------------------------------

# Distances for every dataset shown in the figures
grid_df <- bind_rows(lapply(seq_len(nrow(settings)), function(i) {
  paths <- dataset_paths(paste0(grid_dir, "/", settings$name[i]), project_path)
  readRDS(paths$distances) %>%
    mutate(estimator = as.character(estimator),
           sigma = settings$sigma[i], capture = settings$capture[i], ncells = settings$ncells[i])
})) %>%
  mutate(variation = factor(sigma, levels = .env$sigma, labels = sigma_labels),
         # Panel rows: number of cells, then capture efficiency
         data_size = fct_inorder(paste0(ncells, " cells, ", 100 * capture, "% capture")))

# ---------------------------------------------------------------------
# plot_grid: Boxplots of one distance, with one panel per dataset
#
# Estimators are ordered by their median distance within each panel, and labeled
# with short names under the boxes. KL divergence is plotted on a log10 scale.
#
# Arguments:
#   - df: distances for every dataset, with columns variation and data_size
#   - distance: name of the distance column to plot
#   - ylabel: name of the distance, for the title and y-axis
#
# Returns: ggplot object
# ---------------------------------------------------------------------
plot_grid <- function(df, distance, ylabel) {
  # Position of each estimator in its panel
  positions <- df %>%
    group_by(variation, data_size, estimator) %>%
    summarise(med = median(.data[[distance]]), .groups = "drop_last") %>%
    mutate(position = row_number(med)) %>%
    ungroup() %>%
    mutate(short = compared[estimator])
  df <- df %>%
    left_join(positions, by = c("variation", "data_size", "estimator")) %>%
    mutate(estimator = factor(estimator, levels = names(compared)))

  log_scale <- distance == "KL_div"
  p <- ggplot(df, aes(x = position, y = .data[[distance]], fill = estimator, group = position)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.4, width = 0.75) +
    # Short names just below each panel
    geom_text(data = positions, aes(x = position, label = short),
              y = -Inf, inherit.aes = FALSE, vjust = 1.6, size = 3.1, colour = "grey15") +
    facet_grid(data_size ~ variation, scales = "free_y") +
    coord_cartesian(clip = "off") +
    scale_x_continuous(breaks = NULL, expand = expansion(add = 0.6)) +
    scale_fill_manual(values = estimator_colors, name = NULL, breaks = names(compared),
                      labels = paste0(estimator_labels[names(compared)], " (", compared, ")")) +
    labs(title = paste0("Simulated data: ", ylabel), x = NULL, y = ylabel) +
    guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
    theme_bw(base_size = 13) +
    theme(legend.position = "top", legend.justification = "left",
          legend.text = element_text(size = 10.5),
          panel.grid.minor = element_blank(),
          panel.spacing.y = unit(1.6, "lines"),
          plot.margin = margin(8, 8, 20, 8),
          plot.title.position = "plot")
  if (log_scale) p <- p + scale_y_log10()
  p
}

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
grid_plots <- list(
  tv_plot           = plot_grid(grid_df, "tv_dist", "Total variation distance"),
  sq_hellinger_plot = plot_grid(grid_df, "sq_hellinger_dist", "Squared Hellinger distance"),
  KL_plot           = plot_grid(grid_df, "KL_div", "KL divergence"))
invisible(mapply(save_plot, PLOT = grid_plots, NAME = names(grid_plots),
                 MoreArgs = list(path = paste0(plot_dir, "/"), height = 12.5, width = 10)))
