# Source functions
source("~/Desktop/cmu/research/methods/sc_normalization/functions/npmle_code.R")

# Has set_rownames
library(magrittr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(Matrix)
library(DropletUtils)
library(purrr)
library(pbapply)

# Project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

# Load in toy data
N_obs <- read.csv("/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization/toy_data/N_obs.csv",
                  header = FALSE) %>%
  as.vector() %>%
  unlist() %>%
  setNames(NULL)

# True probabilities (uniform distribution)
P_true <- read.csv("/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization/toy_data/P_true.csv",
                   header = FALSE) %>%
  as.vector() %>%
  unlist() %>%
  setNames(NULL)

# Compare estimates
est_df <- data.frame(
  GT_smooth = estimate_GT_smoothed(N_obs),
  GT_modified = estimate_GT_modified(N_obs),
  laplace = estimate_addc(N_obs, 1),
  NPMLE = estimate_NPMLE(N_obs)
)

# Calculate KL for each estimator
KL_df <- apply(est_df, 2, function(col) KL_div(P_true, col))

# Unique counts in order
unique_n <- sort(unique(N_obs))

# DF for plotting
plot_df <- est_df[match(unique_n, N_obs), ] %>% 
  set_rownames(NULL) %>%
  mutate(count = unique_n)
plot_df$n_occurances <- lapply(plot_df$count,
                               function(n) {sum(N_obs == n)}) %>% unlist()

# Reshape
plot_df_long <- pivot_longer(
  plot_df,
  cols = c(GT_modified, GT_smooth, laplace, NPMLE),
  names_to = "estimator",
  values_to = "probability"
)

# This is not quite right--see plots in Yandi's paper
# # Plot it
# ggplot(aes(x = n_occurances, y = probability, color = estimator), data = plot_df_long) +
#   geom_line() +
#   geom_line(linewidth = 0.8, alpha = 0.8) +
#   geom_point(size = 1.5) +
#   theme_bw()

# Now, we try some real single cell data

# Load in counts matrix
rna_515_6 <- readRDS(paste0(project_path, "/data/rna_515_6.RDS"))

# Grab first 200 cells
rna_515_6 <- rna_515_6[, 1:200]

# Calculate "ground truth" proportion for each cell
ground_proportions <- sweep(rna_515_6, 2, colSums(rna_515_6), "/")

# We try different proportions of UMIs to keep (GTEstimate requires at least two unique count values other than 0. Really small proportions break this rule).
prop_umis_to_keep <- c(0.1, 0.25, 0.5)

# Set seed for reproducibility
set.seed(42)

# Downsample
downsampled_mats <- lapply(prop_umis_to_keep, function(p){downsampleMatrix(rna_515_6[, 1:200],
                                                                           p,
                                                                           bycol = TRUE)})

# We can see how the depth differs for the different proportions
downsampled_mats %>% lapply(function(x){x %>% colSums() %>% quantile()})
# Let's save this matrix so we can use it in Python
saveRDS(downsampled_mats[[1]], paste0(project_path, "/data/downsampled_mat_0.25.RDS"))

# Ok, now we will get estimates for GT modified, GT smooth, and Laplace for each cell. We do this separately
# for each of the three down-samplings.
estimate_df <- map2_dfr(downsampled_mats, prop_umis_to_keep, function(mat, p) {
  data.frame(
    true_prop   = as.vector(ground_proportions),
    cell_id = rep(colnames(ground_proportions), each = nrow(ground_proportions)),
    laplace     = as.vector(pbapply(mat, 2, estimate_addc, 1)),
    gt_smooth   = as.vector(pbapply(mat, 2, estimate_GT_smoothed)),
    gt_modified = as.vector(pbapply(mat, 2, estimate_GT_modified)),
    NPMLE = as.vector(pbapply(mat, 2, estimate_NPMLE)),
    prop_umis   = p
  )
})

# Now, we get KL divergence for each estimator
KL_df <- estimate_df %>%
  group_by(prop_umis, cell_id) %>%
  summarise(
    across(c(laplace, gt_smooth, gt_modified, NPMLE),
           ~ KL_div(true_prop, .x)),
    .groups = "drop"
  )

# Reshape
KL_df_long <- pivot_longer(
  KL_df,
  cols = c(laplace, gt_smooth, gt_modified, NPMLE),
  names_to = "estimator",
  values_to = "KL"
)

# Plot it
ggplot(KL_df_long, aes(x = estimator, y = KL, color = estimator)) +
  geom_boxplot() +
  theme_bw() +
  facet_wrap(~ prop_umis, nrow = 1)

# Let's compare the median and mean KL divergence for each estimator/prop_umis combo
KL_df %>% split(KL_df$prop_umis) %>% lapply(function (x) {x %>% select(laplace, gt_smooth, gt_modified, NPMLE) %>% apply(2, mean)})
KL_df %>% split(KL_df$prop_umis) %>% lapply(function (x) {x %>% select(laplace, gt_smooth, gt_modified, NPMLE) %>% apply(2, quantile)})


