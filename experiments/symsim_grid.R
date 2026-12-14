# =====================================================================
# Experiment: how do the methods compare across simulation settings?
#
# We simulate datasets with SymSim (Zhang et al. 2019) over a grid of:
#   - heterogeneity: one population, or five cell types that differ moderately
#     or strongly
#   - capture efficiency: the average proportion of transcripts captured
# Everything else is the same for every dataset (see simulate_symsim_truth()
# and simulate_symsim_obs() in sc_normalization_functions.R).
#
# The grid replaces two earlier preparation notebooks. Their settings are the
# 10% capture datasets with one population (F_symsim.Rmd) and with strongly
# different cell types (G_symsim.Rmd).
#
# How each dataset is built:
#   - Datasets with the same heterogeneity share the same true counts, so only
#     the technical noise differs between their capture efficiencies.
#   - The standard deviation of capture efficiency between cells is half the mean.
#   - Sequencing depth is held fixed, so at high capture efficiency the observed
#     counts are also limited by sequencing depth. The proportion of transcripts
#     actually observed is in summary.RDS.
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
#       one row per dataset: depth, sparsity, and proportion observed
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

# Heterogeneity: number of EVFs (out of 10) whose mean differs between cell types
heterogeneity <- c(one_population = 0, moderate = 4, strong = 9)
heterogeneity_labels <- c(one_population = "One population",
                          moderate       = "Five types, moderate",
                          strong         = "Five types, strong")

# Mean capture efficiency
capture <- c(0.01, 0.03, 0.1)

# Random seeds for the true counts. Add more for replicate datasets (the
# figures show the first).
seeds <- 0

# Estimators to run, with short names for the plots
compared <- c(SAVER = "SAV", bayNorm_mean = "bayN", sanity = "San", npmle = "NPM",
              gt_modified = "GT", eb = "EB", eb_global_alpha = "EBg", laplace = "Lap")

# Output folders
grid_dir <- "experiments/symsim_grid"
plot_dir <- paste0(project_path, "/plots/", grid_dir)

# One row per dataset
settings <- expand.grid(capture = capture, heterogeneity = names(heterogeneity), seed = seeds,
                        stringsAsFactors = FALSE)
settings$name <- sprintf("%s_capture_%02.0f_seed%d", settings$heterogeneity,
                         100 * settings$capture, settings$seed)

# ----- Run -----------------------------------------------------------

rerun <- "--rerun" %in% commandArgs(trailingOnly = TRUE)

truth <- NULL
truth_for <- ""
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  id <- paste0(grid_dir, "/", s$name)
  paths <- dataset_paths(id, project_path)

  # Simulate, unless already saved
  if (rerun || !file.exists(paths$prepared)) {
    message("Simulating ", s$name)
    # Reuse the true counts for every capture efficiency
    if (truth_for != paste(s$heterogeneity, s$seed)) {
      truth <- simulate_symsim_truth(heterogeneity[[s$heterogeneity]], seed = s$seed)
      truth_for <- paste(s$heterogeneity, s$seed)
    }
    obs <- simulate_symsim_obs(truth, alpha_mean = s$capture, seed = 13 + s$seed)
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
         dropped      = paste(attr(readRDS(paths$distances), "dropped"), collapse = ", "))
}))
saveRDS(grid_summary, paste0(project_path, "/results/", grid_dir, "/summary.RDS"))
print(as.data.frame(grid_summary))

# ----- Plots ---------------------------------------------------------

# Distances for every dataset shown in the figures
grid_df <- bind_rows(lapply(which(settings$seed == seeds[1]), function(i) {
  paths <- dataset_paths(paste0(grid_dir, "/", settings$name[i]), project_path)
  readRDS(paths$distances) %>%
    mutate(estimator = as.character(estimator),
           heterogeneity = settings$heterogeneity[i], capture = settings$capture[i])
})) %>%
  mutate(heterogeneity = factor(heterogeneity_labels[heterogeneity], levels = heterogeneity_labels),
         capture = factor(capture, levels = sort(unique(capture)),
                          labels = paste0(100 * sort(unique(capture)), "% capture")))

# ---------------------------------------------------------------------
# plot_grid: Boxplots of one distance, with one panel per dataset
#
# Estimators are ordered by their median distance within each panel, and labeled
# with short names under the boxes. KL divergence is plotted on a log10 scale.
#
# Arguments:
#   - df: distances for every dataset, with columns heterogeneity and capture
#   - distance: name of the distance column to plot
#   - ylabel: name of the distance, for the title and y-axis
#
# Returns: ggplot object
# ---------------------------------------------------------------------
plot_grid <- function(df, distance, ylabel) {
  # Position of each estimator in its panel
  positions <- df %>%
    group_by(heterogeneity, capture, estimator) %>%
    summarise(med = median(.data[[distance]]), .groups = "drop_last") %>%
    mutate(position = row_number(med)) %>%
    ungroup() %>%
    mutate(short = compared[estimator])
  df <- df %>%
    left_join(positions, by = c("heterogeneity", "capture", "estimator")) %>%
    mutate(estimator = factor(estimator, levels = names(compared)))

  log_scale <- distance == "KL_div"
  p <- ggplot(df, aes(x = position, y = .data[[distance]], fill = estimator, group = position)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.4, width = 0.75) +
    # Short names just below each panel
    geom_text(data = positions, aes(x = position, label = short),
              y = -Inf, inherit.aes = FALSE, vjust = 1.6, size = 3.1, colour = "grey15") +
    facet_grid(capture ~ heterogeneity, scales = "free_y") +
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
                 MoreArgs = list(path = paste0(plot_dir, "/"), height = 10, width = 10)))
