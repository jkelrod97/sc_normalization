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
library(GTestimate)
library(tidytext)

# Project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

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
# # Let's save this matrix so we can use it in Python
# saveRDS(downsampled_mats[[1]], paste0(project_path, "/data/downsampled_mat_0.25.RDS"))

# # Let's get Sanity estimates
# # Path to Sanity bin
# sanity_bin <- "/Users/juliaelrod/Sanity/bin/Sanity_macOS"   # or Sanity_macOS
# 
# # Path to counts files
# counts_files <- paste0(project_path, "/data/sanity/", prop_umis_to_keep, ".txt")
# 
# # Save counts as txt
# mapply(function(mat, matpath) {
# write.table(
#   data.frame(GeneID = rownames(mat), as.matrix(mat), check.names = FALSE),
#   file = matpath,
#   sep = "\t",
#   quote = FALSE,
#   row.names = FALSE
# )}, downsampled_mats, counts_files)
# 
# # Directory to save output
# out_dir <- paste0(project_path, "/data/sanity/output")
# 
# # Run sanity
# mapply(function(mat, prop) {
#   if (!exists(paste0(out_dir, "/", prop))) {
#     dir.create(paste0(out_dir, "/", prop))
#   }
# system2(sanity_bin,
#         args = c("-f", paste0(project_path, "/data/sanity/", prop, ".txt"),
#                  "-d", paste0(out_dir, "/", prop),
#                  "-n", 4,
#                  "-e", 1))   # -e 1 for extended output if you want δ, μ, etc.
# }, downsampled_mats, prop_umis_to_keep)
# 
# # Read in Sanity output
# sanity_ests <- lapply(prop_umis_to_keep, function(prop) {
#   read.table(file.path(out_dir, "/", prop, "/log_transcription_quotients.txt"),
#              header = TRUE, row.names = 1, sep = "\t", check.names = FALSE) %>%
#     exp()
# })
# 
# # Ok, now we will get estimates for GT modified, GT smooth, and Laplace for each cell. We do this separately
# # for each of the three down-samplings.
# estimate_df <- pmap_dfr(
#   list(downsampled_mats, prop_umis_to_keep, sanity_ests),
#   function(mat, p, san_est) {
#     mat     <- as.matrix(mat)
#     san_est <- as.matrix(san_est)
#     san_all_genes <- matrix(0, nrow = nrow(mat), ncol = ncol(mat)) %>% set_rownames(rownames(mat)) %>% set_colnames(colnames(mat))
#     san_all_genes[rownames(san_est), ] <- san_est
#     gp      <- as.matrix(ground_proportions)
#     data.frame(
#       true_prop   = as.vector(gp),
#       gene        = rep(rownames(gp), times = ncol(gp)),
#       cell_id     = rep(colnames(gp), each = nrow(gp)),
#       laplace     = as.vector(pbapply(mat, 2, estimate_addc, 1)),
#       gt_smooth   = as.vector(pbapply(mat, 2, estimate_GT_smoothed)),
#       gt_modified = as.vector(pbapply(mat, 2, estimate_GT_modified)),
#       NPMLE       = as.vector(pbapply(mat, 2, estimate_NPMLE)),
#       sanity      = as.vector(san_all_genes),
#       gtestimate = as.vector(GTestimate(mat, log1p.transform = F, rescale = T, size.factor = 1)),
#       prop_umis   = p
#     )
#   }
# )
# 
# # Save as RDS
# saveRDS(estimate_df, paste0(project_path, "/data/515_RDS/estimate_df_515.RDS"))

# Load RDS
estimate_df <- readRDS(paste0(project_path, "/data/515_RDS/estimate_df_515.RDS"))

# Now, we get TV distance for each estimator
TV_df <- estimate_df %>%
  group_by(prop_umis, cell_id) %>%
  summarise(
    across(c(laplace, gt_smooth, gt_modified, NPMLE, sanity, gtestimate),
           ~ TV_dist(true_prop, .x)),
    .groups = "drop"
  )

# Reshape
TV_df_long <- pivot_longer(
  TV_df,
  cols = c(laplace, gt_smooth, gt_modified, NPMLE, sanity, gtestimate),
  names_to = "estimator",
  values_to = "TV"
) 

# Fixed color mapping — one color per estimator, keyed by name
estimator_colors <- c(
  NPMLE       = "#1b9e77",
  laplace     = "#d95f02",
  gt_modified = "#7570b3",
  gt_smooth = "#e7298a",
  sanity      = "#66a61e",
  gtestimate = "lightpink"
)

# Plot it
TV_df_long %>%
  ggplot(aes(
    x = reorder_within(estimator, TV, prop_umis, fun = median),
    y = TV,
    fill = estimator          # keep fill on the RAW estimator name
  )) +
  geom_boxplot() +
  theme_bw() +
  facet_wrap(~ prop_umis, nrow = 1, scales = "free_x") +   # free_x is required
  scale_x_reordered() +
  scale_fill_manual(values = estimator_colors) +
  labs(x = "estimator")
  

# Let's compare the median and mean KL divergence for each estimator/prop_umis combo
KL_df %>% split(KL_df$prop_umis) %>% lapply(function (x) {x %>% select(laplace, gt_smooth, gt_modified, NPMLE) %>% apply(2, mean)})
KL_df %>% split(KL_df$prop_umis) %>% lapply(function (x) {x %>% select(laplace, gt_smooth, gt_modified, NPMLE) %>% apply(2, quantile)})

# Now, let's look at the coefficient of variation for each gene (as is done in Breda et al., 2021)

# True CV
true_means <- ground_proportions %>% rowMeans()
true_sds <- ground_proportions %>% rowSds()
true_CV <- true_sds / true_means
true_CV[is.nan(true_CV)] <- 0

# CV for each estimator/prop UMI combo
true_cv_df <- tibble(gene = names(true_CV), true_cv = true_CV)

observed_per_prop <- map2_dfr(
  downsampled_mats, prop_umis_to_keep,
  ~ tibble(prop_umis = .y, gene = rownames(.x))
)

cv_df <- estimate_df %>%
  pivot_longer(
    cols      = c(laplace, gt_smooth, gt_modified, NPMLE, sanity, GTestimate),
    names_to  = "estimator",
    values_to = "estimate"
  ) %>%
  group_by(gene, estimator, prop_umis) %>%
  summarize(
    cv      = sd(estimate) / mean(estimate),
    .groups = "drop"
  ) %>%
  inner_join(observed_per_prop, by = c("gene", "prop_umis")) %>%
  left_join(true_cv_df,         by = "gene") %>%
  mutate(cv_diff = cv - true_cv)

ggplot(cv_df, aes(y = cv_diff,
                  x = reorder(estimator, abs(cv_diff), median, na.rm = TRUE),
                  color = estimator)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~ prop_umis, nrow = 1) +
  labs(x = "estimator", y = "Estimated CV − True CV") +
  theme_bw()
