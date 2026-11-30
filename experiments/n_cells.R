# =====================================================================
# Experiment: does the number of cells decide whether SAVER or bayNorm wins?
#
# On the full datasets, bayNorm beats SAVER on the datasets with few cells
# (CTA-seq, 18 cells; Smart-seq3, 97 cells) and SAVER wins on the datasets
# with more cells (130 to 247). One explanation: SAVER predicts each cell's
# prior mean for a gene from that cell's other genes, with regressions fit
# across cells, and these need enough cells to be estimated well. bayNorm
# uses one prior per gene (scaled by depth), which is more stable with few
# cells.
#
# To test this, we take random subsets of 15, 30, and 60 cells from each
# dataset that has at least 97 cells, and rerun SAVER and bayNorm on each.
#
# How each subset is built:
#   - The cells are a random subset of the dataset's prepared cells
#     (results/<id>/prepared.RDS), so their observed counts and ground truth
#     are exactly those in the main analysis.
#   - As in save_prepared(), genes with no observed counts in the subset are
#     dropped, and the ground truth is renormalized to proportions over the
#     remaining genes.
#   - Subsets are nested within a replicate: replicate r draws one random
#     ordering of the cells, and the subsets of 15, 30, and 60 cells are its
#     first 15, 30, and 60 cells. This makes the comparison across sizes less
#     noisy.
#   - The full dataset (from results/<id>/distances.RDS) is added as the
#     largest size, with a single "replicate".
#
# Outputs (results/ and plots/ are not tracked by git):
#   results/experiments/n_cells/<id>/n<size>_rep<r>.RDS
#       distances for one subset (and the cells used); reused on later runs
#   results/experiments/n_cells/distances.RDS
#       all distances, one row per dataset, size, replicate, estimator, and cell
#   results/experiments/n_cells/summary.RDS
#       for each dataset, size, and replicate: the median distance of each
#       estimator and the ratio SAVER / bayNorm of these medians
#   results/experiments/n_cells/table.RDS
#       for each dataset and size: the mean ratio across replicates, and the
#       percent of cells where SAVER is closer to the truth than bayNorm
#   plots/experiments/n_cells/{tv,sq_hellinger,KL}_ratio.png
#       the ratio SAVER / bayNorm by number of cells, one panel per dataset
#
# From the terminal (in the project folder):
#   Rscript experiments/n_cells.R                 # all datasets below
#   Rscript experiments/n_cells.R zeisel mcscrb   # only these datasets
#   Rscript experiments/n_cells.R --rerun         # recompute all subsets
#
# Each dataset's main analysis must be run first (run_all.R), since the full
# dataset's distances are read from results/<id>/distances.RDS.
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
# with short labels for the plots
n_cells_datasets <- c(symsim    = "B. SymSim",
                      zeisel    = "C. Zeisel",
                      hj_ss3    = "D. Smart-seq3",
                      flash_seq = "E. FLASH-seq",
                      mcscrb    = "F. mcSCRB-seq")

# Numbers of cells per subset
subset_sizes <- c(15, 30, 60)

# Replicates (random subsets) per size
n_reps <- 20

# Estimators to compare
compared <- c("bayNorm_mean", "SAVER")

# Output folders
out_dir  <- paste0(project_path, "/results/experiments/n_cells")
plot_dir <- paste0(project_path, "/plots/experiments/n_cells")

# ----- Functions -----------------------------------------------------

# ---------------------------------------------------------------------
# subset_cells: Cells in one subset
#
# Replicate `rep` draws one random ordering of the cells (seeded by `rep`), and
# the subset is its first `size` cells, so subsets are nested within a replicate.
#
# Arguments:
#   - cell_ids: all cell ids in the dataset
#   - size: number of cells in the subset
#   - rep: replicate number
#
# Returns: character vector of `size` cell ids
# ---------------------------------------------------------------------
subset_cells <- function(cell_ids, size, rep) {
  set.seed(1000 + rep)
  cell_ids[sample(length(cell_ids))][seq_len(size)]
}

# ---------------------------------------------------------------------
# run_subset: Run the compared estimators on one subset and get distances
#
# Arguments:
#   - prepared: the dataset's prepared data (results/<id>/prepared.RDS)
#   - cells: cell ids in the subset
#
# Returns: tibble of distances (as from get_distances); stops if an estimator
#   fails or returns exact zeros
# ---------------------------------------------------------------------
run_subset <- function(prepared, cells) {
  # Observed counts for these cells, dropping genes with no counts (as in save_prepared)
  obs <- prepared$obs[, cells, drop = FALSE]
  genes <- get_observed_genes(obs)
  obs <- obs[genes, , drop = FALSE]

  # Ground truth for these cells and genes, renormalized to proportions
  gp <- cell_props(prepared$gp[genes, cells, drop = FALSE])

  # Estimates (SAVER and bayNorm print progress bars; hide them)
  invisible(capture.output(
    estimates <- suppressMessages(get_estimates(obs, include = compared))
  ))
  if (!is.null(attr(estimates, "failures"))) {
    stop(paste(names(attr(estimates, "failures")), attr(estimates, "failures"),
               sep = ": ", collapse = "; "))
  }
  missing <- setdiff(compared, names(estimates))
  if (length(missing)) stop("No estimate (exact zeros?) for: ", paste(missing, collapse = ", "))

  get_distances(gp, estimates)
}

# ----- Run -----------------------------------------------------------

# Which datasets to run, and whether to recompute subsets
args  <- commandArgs(trailingOnly = TRUE)
rerun <- "--rerun" %in% args
ids   <- setdiff(args, "--rerun")
if (!length(ids)) ids <- names(n_cells_datasets)
unknown <- setdiff(ids, names(n_cells_datasets))
if (length(unknown)) stop("Not in n_cells_datasets: ", paste(unknown, collapse = ", "))

for (id in ids) {
  prepared <- readRDS(dataset_paths(id, project_path)$prepared)
  dir.create(file.path(out_dir, id), recursive = TRUE, showWarnings = FALSE)

  for (size in subset_sizes) {
    for (rep in seq_len(n_reps)) {
      file <- file.path(out_dir, id, sprintf("n%d_rep%02d.RDS", size, rep))
      if (!rerun && file.exists(file)) next

      message(sprintf("%s: %d cells, replicate %d of %d", id, size, rep, n_reps))
      cells <- subset_cells(colnames(prepared$obs), size, rep)
      result <- tryCatch(run_subset(prepared, cells), error = function(e) {
        message("  FAILED: ", conditionMessage(e))
        NULL
      })
      if (!is.null(result)) saveRDS(list(cells = cells, distances = result), file)
    }
  }
}

# ----- Combine -------------------------------------------------------

# Subsets: every saved file, for every dataset (not only the ones run now)
subset_df <- map_dfr(names(n_cells_datasets), function(id) {
  files <- list.files(file.path(out_dir, id), pattern = "^n[0-9]+_rep[0-9]+\\.RDS$",
                      full.names = TRUE)
  map_dfr(files, function(f) {
    size_rep <- as.integer(str_match(basename(f), "^n([0-9]+)_rep([0-9]+)")[, 2:3])
    readRDS(f)$distances %>%
      mutate(dataset = id, n_cells = size_rep[1], rep = size_rep[2], full = FALSE)
  })
})

# Full datasets, from the main analysis
full_df <- map_dfr(names(n_cells_datasets), function(id) {
  readRDS(dataset_paths(id, project_path)$distances) %>%
    filter(estimator %in% compared) %>%
    mutate(dataset = id, n_cells = n_distinct(cell_id), rep = 1L, full = TRUE)
})

distances <- bind_rows(subset_df, full_df) %>%
  filter(estimator %in% compared) %>%
  mutate(dataset = factor(dataset, levels = names(n_cells_datasets))) %>%
  select(dataset, n_cells, full, rep, estimator, cell_id, tv_dist, sq_hellinger_dist, KL_div)

# Check every subset has both estimators for every cell
stopifnot(distances %>% count(dataset, n_cells, rep, cell_id) %>% pull(n) %>% {all(. == length(compared))})

saveRDS(distances, file.path(out_dir, "distances.RDS"))

# Per replicate: median distance of each estimator, and ratio SAVER / bayNorm
metrics <- c("tv_dist", "sq_hellinger_dist", "KL_div")
summary_df <- distances %>%
  group_by(dataset, n_cells, full, rep, estimator) %>%
  summarise(across(all_of(metrics), median), .groups = "drop") %>%
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "median") %>%
  pivot_wider(names_from = estimator, values_from = median) %>%
  mutate(ratio = SAVER / bayNorm_mean)

saveRDS(summary_df, file.path(out_dir, "summary.RDS"))

# Per dataset and size: mean ratio across replicates, and percent of cells
# (pooled over replicates) where SAVER is closer to the truth than bayNorm
pct_saver_closer <- distances %>%
  pivot_longer(all_of(metrics), names_to = "metric") %>%
  pivot_wider(names_from = estimator, values_from = value) %>%
  group_by(dataset, n_cells, full, metric) %>%
  summarise(pct_saver_closer = 100 * mean(SAVER < bayNorm_mean), .groups = "drop")

table_df <- summary_df %>%
  group_by(dataset, n_cells, full, metric) %>%
  summarise(n_reps = n(), mean_ratio = mean(ratio), .groups = "drop") %>%
  left_join(pct_saver_closer, by = c("dataset", "n_cells", "full", "metric")) %>%
  arrange(dataset, n_cells)

saveRDS(table_df, file.path(out_dir, "table.RDS"))

# ----- Plots ---------------------------------------------------------

# Ratio SAVER / bayNorm by number of cells, one panel per dataset. Points are
# replicates (the full dataset is a single larger point); the line joins the
# mean ratio at each size. Below 1, SAVER is better; above 1, bayNorm is better.
plot_ratio <- function(metric_name, ylabel) {
  df <- summary_df %>%
    filter(metric == metric_name) %>%
    mutate(dataset = factor(n_cells_datasets[as.character(dataset)],
                            levels = n_cells_datasets))
  means <- df %>% group_by(dataset, n_cells, full) %>% summarise(ratio = mean(ratio), .groups = "drop")

  ggplot(df, aes(x = n_cells, y = ratio)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
    geom_point(data = filter(df, !full), alpha = 0.35, size = 3,
               position = position_jitter(width = 0.04, height = 0, seed = 1)) +
    geom_line(data = means, linewidth = 1.2, color = "sienna") +
    geom_point(data = means, size = 5, color = "sienna") +
    geom_point(data = filter(df, full), size = 7, shape = 18, color = "black") +
    scale_x_log10(breaks = c(15, 30, 60, 100, 200)) +
    scale_y_log10() +
    facet_wrap(~ dataset, nrow = 1) +
    xlab("Number of cells (log scale)") +
    ylab(paste0("SAVER / bayNorm\n(median ", ylabel, ")")) +
    ggtitle(paste0("Number of cells: SAVER vs bayNorm (", ylabel, ")"),
            subtitle = paste0("Below 1: SAVER better. Above 1: bayNorm better. ",
                              "Gray: one random subset each (", n_reps, " per size). ",
                              "Brown: mean. Black diamond: full dataset.")) +
    theme_bw(base_size = 26) +
    theme(plot.title.position = "plot",
          plot.subtitle = element_text(size = 20))
}

ratio_plots <- list(
  tv_ratio           = plot_ratio("tv_dist", "TV distance"),
  sq_hellinger_ratio = plot_ratio("sq_hellinger_dist", "sq. Hellinger distance"),
  KL_ratio           = plot_ratio("KL_div", "KL divergence")
)

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
invisible(mapply(save_plot, PLOT = ratio_plots, NAME = names(ratio_plots),
                 MoreArgs = list(path = paste0(plot_dir, "/"))))

message("\nDone. Mean ratio SAVER / bayNorm (TV distance):")
print(table_df %>% filter(metric == "tv_dist") %>% select(-metric), n = Inf)
