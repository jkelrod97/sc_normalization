# =====================================================================
# Experiment: how do the methods compare across simulation settings?
#
# We simulate 36 datasets with SymSim (Zhang et al. 2019), covering every
# combination of:
#   - cell-to-cell variation: how much expression varies between cells (Sigma)
#   - number of cells
#   - capture efficiency: the average proportion of transcripts captured
# Everything else is the same for every dataset (see simulate_symsim_truth()
# and simulate_symsim_obs() in sc_normalization_functions.R).
#
# The first 12 settings (20 or 200 cells, 0.3% or 3% capture) were chosen to cover
# the range of the real datasets in cell-to-cell variation, number of cells, and
# depth, before running any estimator on them. 85 cells and 6% and 10% capture
# were added later, to fill in between and above those settings.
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
#   plots/experiments/symsim_grid/{tv,sq_hellinger,KL}_rank_plot.png
#       one figure per distance: the rank of each estimator in every dataset
#   plots/experiments/symsim_grid/{tv,sq_hellinger,KL}_plot_cells_<n>.png
#       one figure per distance and number of cells, with one panel per dataset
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
capture <- c(0.003, 0.03, 0.06, 0.1)

# Number of cells
ncells <- c(20, 85, 200)

# Estimators to run, with short names for the plots
compared <- c(SAVER = "SAV", bayNorm_mean = "bayN", sanity = "San", npmle = "NPM",
              gt_modified = "GT", eb = "EB", eb_global_alpha = "EBg", laplace = "Lap")

# Output folders
grid_dir <- "experiments/symsim_grid"
plot_dir <- paste0(project_path, "/plots/", grid_dir)

# One row per dataset, each with its own seed. The original 12 settings keep the
# seeds (1-12) they were first simulated with; settings added later get the next
# seeds, so adding settings never changes the data for existing ones.
original <- expand.grid(sigma = sigma, capture = c(0.003, 0.03), ncells = c(20, 200))
settings <- expand.grid(sigma = sigma, capture = capture, ncells = ncells)
settings$seed <- match(interaction(settings), interaction(original))
is_new <- is.na(settings$seed)
settings$seed[is_new] <- nrow(original) + seq_len(sum(is_new))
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
         capture_label = factor(paste0(100 * capture, "% capture"),
                                levels = paste0(100 * .env$capture, "% capture")))

# ---------------------------------------------------------------------
# plot_grid: Boxplots of one distance for one number of cells, with one
# panel per dataset (rows: capture efficiency; columns: cell-to-cell variation)
#
# Estimators are ordered by their median distance within each panel, and labeled
# with short names under the boxes. KL divergence is plotted on a log10 scale.
#
# Arguments:
#   - df: distances for every dataset, with columns variation, capture_label, ncells
#   - n: number of cells to plot
#   - distance: name of the distance column to plot
#   - ylabel: name of the distance, for the title and y-axis
#
# Returns: ggplot object
# ---------------------------------------------------------------------
plot_grid <- function(df, n, distance, ylabel) {
  df <- filter(df, ncells == n)
  # Position of each estimator in its panel
  positions <- df %>%
    group_by(variation, capture_label, estimator) %>%
    summarise(med = median(.data[[distance]]), .groups = "drop_last") %>%
    mutate(position = row_number(med)) %>%
    ungroup() %>%
    mutate(short = compared[estimator])
  df <- df %>%
    left_join(positions, by = c("variation", "capture_label", "estimator")) %>%
    mutate(estimator = factor(estimator, levels = names(compared)))

  log_scale <- distance == "KL_div"
  p <- ggplot(df, aes(x = position, y = .data[[distance]], fill = estimator, group = position)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.4, width = 0.75) +
    # Short names just below each panel
    geom_text(data = positions, aes(x = position, label = short),
              y = -Inf, inherit.aes = FALSE, vjust = 1.6, size = 3.1, colour = "grey15") +
    facet_grid(capture_label ~ variation, scales = "free_y") +
    coord_cartesian(clip = "off") +
    scale_x_continuous(breaks = NULL, expand = expansion(add = 0.6)) +
    scale_fill_manual(values = estimator_colors, name = NULL, breaks = names(compared),
                      labels = paste0(estimator_labels[names(compared)], " (", compared, ")")) +
    labs(title = paste0("Simulated data, ", n, " cells: ", ylabel), x = NULL, y = ylabel) +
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

# ---------------------------------------------------------------------
# plot_ranks: Rank of each estimator by median distance, in every dataset
#
# One tile per estimator and dataset; 1 is the lowest median distance in that
# dataset. Ranks show the ordering only, not how far apart the estimators are
# (see the plot_grid figures for that).
#
# Arguments:
#   - df: distances for every dataset, with columns variation, capture, ncells
#   - distance: name of the distance column to rank by
#   - name: name of the distance as it reads mid-sentence, for the title
#
# Returns: ggplot object
# ---------------------------------------------------------------------
plot_ranks <- function(df, distance, name) {
  ranks <- df %>%
    group_by(variation, ncells, capture, estimator) %>%
    summarise(med = median(.data[[distance]]), .groups = "drop") %>%
    group_by(variation, ncells, capture) %>%
    mutate(rank = rank(med)) %>%
    ungroup() %>%
    mutate(estimator = factor(estimator, levels = rev(names(compared)),
                              labels = rev(estimator_labels[names(compared)])),
           capture = factor(paste0(100 * capture, "%"), levels = paste0(100 * .env$capture, "%")),
           ncells = factor(paste0(ncells, " cells"), levels = paste0(.env$ncells, " cells")))
  n_est <- length(compared)
  ggplot(ranks, aes(x = capture, y = estimator, fill = rank)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    # Light text on dark tiles, dark text on light tiles
    geom_text(aes(label = rank, colour = rank > n_est / 2), size = 3.6, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "grey15", `FALSE` = "white")) +
    scale_fill_gradient(low = "#1b4f72", high = "#eaf2f8", breaks = seq_len(n_est),
                        name = "Rank\n(1 = best)") +
    facet_grid(ncells ~ variation) +
    labs(title = paste0("Simulated data: rank of each method by median ", name),
         x = "Capture efficiency", y = NULL) +
    theme_minimal(base_size = 13) +
    theme(panel.grid = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.title.position = "plot")
}

distances <- c(tv = "tv_dist", sq_hellinger = "sq_hellinger_dist", KL = "KL_div")
distance_names <- c(tv = "Total variation distance", sq_hellinger = "Squared Hellinger distance",
                    KL = "KL divergence")
# The same names as they read mid-sentence
distance_phrases <- c(tv = "total variation distance", sq_hellinger = "squared Hellinger distance",
                      KL = "KL divergence")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
for (d in names(distances)) {
  save_plot(plot_ranks(grid_df, distances[[d]], distance_phrases[[d]]),
            paste0(d, "_rank_plot"), path = paste0(plot_dir, "/"), height = 9, width = 10.5)
  for (n in ncells) {
    save_plot(plot_grid(grid_df, n, distances[[d]], distance_names[[d]]),
              paste0(d, "_plot_cells_", n), path = paste0(plot_dir, "/"), height = 12.5, width = 10)
  }
}
