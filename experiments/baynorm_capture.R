# =====================================================================
# Experiment: does bayNorm do better when it knows the capture efficiency?
#
# bayNorm models each cell's observed counts as a binomial sample of its true
# counts, with a capture efficiency per cell. By default (estimate_bayNorm) we
# assume a mean capture efficiency of 6%, scaled by each cell's depth relative
# to the mean depth. In the SymSim grid the true capture efficiency is 0.3% to
# 10%, so the 6% default is wrong for most datasets.
#
# For every dataset in the SymSim grid, we rerun bayNorm with:
#   - bayNorm_nominal: the dataset's capture efficiency setting (alpha_mean in
#       SymSim), scaled by each cell's relative depth, as in the default
#   - bayNorm_effective: each cell's observed proportion of its true transcripts
#       (observed depth / true depth). This is the proportion bayNorm's binomial
#       model refers to; it is lower than the setting, because SymSim's
#       amplification and sequencing steps lose some captured transcripts.
# Both use information that is only known in a simulation, so they show the
# best bayNorm could do, not what it would do in practice.
#
# The default bayNorm (6%) and the other estimators come from the grid's saved
# distances, so experiments/symsim_grid.R must be run first.
#
# Outputs (results/ and plots/ are not tracked by git):
#   results/experiments/baynorm_capture/<setting>/distances.RDS
#       distances for the two new bayNorm versions; reused on later runs
#   results/experiments/baynorm_capture/summary.RDS
#       one row per dataset and bayNorm version: median distances, and the rank
#       bayNorm would have among the grid's estimators with that version
#   plots/experiments/baynorm_capture/{tv,sq_hellinger,KL}_plot.png
#       median distance of each bayNorm version and of SAVER, by dataset
#
# From the terminal (in the project folder):
#   Rscript experiments/baynorm_capture.R           # run missing datasets, then plot
#   Rscript experiments/baynorm_capture.R --rerun   # recompute everything
# =====================================================================

# Set project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

# Source custom functions
source(paste0(project_path, "/sc_normalization_functions.R"))

# Increase memory max
mem.maxVSize(2000000)

# ----- Settings ------------------------------------------------------

grid_dir <- "experiments/symsim_grid"
out_dir  <- "experiments/baynorm_capture"
plot_dir <- paste0(project_path, "/plots/", out_dir)

# The grid's datasets and settings
grid_summary <- readRDS(paste0(project_path, "/results/", grid_dir, "/summary.RDS"))

# Labels for the bayNorm versions, in display order
versions <- c(bayNorm_mean      = "bayNorm (6% assumed)",
              bayNorm_nominal   = "bayNorm (true capture setting)",
              bayNorm_effective = "bayNorm (true observed proportion)")

# ----- Run -----------------------------------------------------------

rerun <- "--rerun" %in% commandArgs(trailingOnly = TRUE)

for (i in seq_len(nrow(grid_summary))) {
  s <- grid_summary[i, ]
  out_path <- paste0(project_path, "/results/", out_dir, "/", s$name, "/distances.RDS")
  if (!rerun && file.exists(out_path)) next

  message("Running bayNorm on ", s$name)
  started <- Sys.time()
  prepared <- readRDS(dataset_paths(paste0(grid_dir, "/", s$name), project_path)$prepared)
  depths <- colSums(prepared$obs)
  estimates <- list(
    bayNorm_nominal   = estimate_bayNorm(prepared$obs, capture = s$capture),
    bayNorm_effective = estimate_bayNorm(prepared$obs, beta = depths / prepared$truth_depths))
  df <- get_distances(prepared$gp, estimates)
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(df, out_path)
  message("Finished ", s$name, " in ",
          round(difftime(Sys.time(), started, units = "mins"), 1), " minutes")
}

# ----- Summary -------------------------------------------------------

distances <- c(tv = "tv_dist", sq_hellinger = "sq_hellinger_dist", KL = "KL_div")

# Median distance of every estimator in every dataset, including the new versions
medians <- bind_rows(lapply(seq_len(nrow(grid_summary)), function(i) {
  s <- grid_summary[i, ]
  grid_df <- readRDS(dataset_paths(paste0(grid_dir, "/", s$name), project_path)$distances)
  new_df  <- readRDS(paste0(project_path, "/results/", out_dir, "/", s$name, "/distances.RDS"))
  bind_rows(mutate(grid_df, estimator = as.character(estimator)),
            mutate(new_df, estimator = as.character(estimator))) %>%
    group_by(estimator) %>%
    summarise(across(all_of(unname(distances)), median), .groups = "drop") %>%
    mutate(name = s$name, sigma = s$sigma, capture = s$capture, ncells = s$ncells)
}))

# For each bayNorm version: its median distances, and the rank it would have
# among the grid's other estimators (1 = best) if it replaced the default bayNorm
others <- filter(medians, !estimator %in% names(versions))
baynorm_summary <- medians %>%
  filter(estimator %in% names(versions)) %>%
  rowwise() %>%
  mutate(across(all_of(unname(distances)),
                ~ 1 + sum(others[[cur_column()]][others$name == name] < .x),
                .names = "{.col}_rank")) %>%
  ungroup() %>%
  arrange(ncells, capture, sigma, match(estimator, names(versions)))
saveRDS(baynorm_summary, paste0(project_path, "/results/", out_dir, "/summary.RDS"))
print(as.data.frame(baynorm_summary), digits = 3)

# ----- Plots ---------------------------------------------------------

# One line per bayNorm version, plus SAVER (the usual best) for reference
plot_df <- medians %>%
  filter(estimator %in% c(names(versions), "SAVER")) %>%
  mutate(estimator = factor(estimator, levels = c(names(versions), "SAVER"),
                            labels = c(versions, "SAVER")),
         variation = factor(sigma, levels = c(0.1, 0.4, 1),
                            labels = c("Low variation", "Medium variation", "High variation")),
         ncells = factor(paste0(ncells, " cells"), levels = paste0(sort(unique(ncells)), " cells")),
         capture = factor(paste0(100 * capture, "%"), levels = paste0(100 * sort(unique(capture)), "%")))

line_colors <- c("#0072B2", "#56B4E9", "#009E73", "grey45")
names(line_colors) <- c(versions, "SAVER")

plot_versions <- function(distance, ylabel) {
  p <- ggplot(plot_df, aes(x = capture, y = .data[[distance]], colour = estimator,
                           group = estimator, linetype = estimator == "SAVER")) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_grid(ncells ~ variation, scales = "free_y") +
    scale_colour_manual(values = line_colors, name = NULL) +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
    labs(title = paste0("bayNorm with the assumed and true capture efficiency: ", ylabel),
         x = "Capture efficiency (setting)", y = paste0("Median ", ylabel)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_bw(base_size = 13) +
    theme(legend.position = "top", legend.justification = "left",
          panel.grid.minor = element_blank(), plot.title.position = "plot")
  if (distance == "KL_div") p <- p + scale_y_log10()
  p
}

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
plots <- list(
  tv_plot           = plot_versions("tv_dist", "total variation distance"),
  sq_hellinger_plot = plot_versions("sq_hellinger_dist", "squared Hellinger distance"),
  KL_plot           = plot_versions("KL_div", "KL divergence"))
invisible(mapply(save_plot, PLOT = plots, NAME = names(plots),
                 MoreArgs = list(path = paste0(plot_dir, "/"), height = 9, width = 10.5)))
