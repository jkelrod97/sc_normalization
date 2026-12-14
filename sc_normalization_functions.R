# Functions for comparing single-cell normalization methods.
#
# Some functions are adapted from the Python code accompanying Han et al. (2025),
# https://arxiv.org/abs/2509.07355: KL_div, emp_count, estimate_NPMLE and its
# helper functions, and estimate_GT_modified_fast. Each is marked
# "Adapted from Han et al. (2025)" below.
#
# Several other estimators are wrappers around existing methods: bayNorm, SAVER,
# Sanity, fastglmpca (GLM-PCA), and NewWave.

# Load packages
library(pbapply)
library(DropletUtils)
library(tictoc)
library(tidyverse)
library(bayNorm)
library(SAVER)
library(Matrix)
library(fastglmpca)
library(NewWave)

# Contents:
#   1. Estimators                  get_estimates, then each estimator in the
#                                  order get_estimates runs them
#   2. Distances and divergences   get_distances, TV, squared Hellinger, KL
#   3. Plotting                    plot_distances, plot_helper, save_plot,
#                                  estimator_colors, estimator_labels,
#                                  pare_estimators, plot_distances_pared
#   4. Dataset pipeline            dataset_paths, get_dataset, save_prepared,
#                                  downsample_to_depths, simulate_symsim_truth,
#                                  simulate_symsim_obs, render_dataset
#   5. Helper functions            general, estimator, distance, and NPMLE helpers

# =====================================================================
# 1. ESTIMATORS
# get_estimates runs every estimator on a counts matrix. The estimators
# follow in the order get_estimates runs them.
# =====================================================================

# ---------------------------------------------------------------------
# get_estimates: Run every estimator on a counts matrix and collect the results
#
# Each estimator runs only if it is not already in `preload`, not in
# `excluded`, and (if `include` is given) in `include`. An estimator that errors is skipped (and recorded) rather than
# stopping the run. Estimators that return exact zeros are dropped, and a
# ready-to-paste `excluded` vector is printed for the next run.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - preload: optional named list of estimates from a previous run (as returned
#       by get_estimates); these estimators are not recomputed
#   - sanity_bin: path to the Sanity binary
#   - sanity_counts_path: file path to save counts for Sanity (including .txt extension)
#   - sanity_out_dir: path to the Sanity output folder
#   - excluded: character vector of estimator names to skip,
#       e.g. c("glmpca_50", "glmpca_100")
#   - include: optional character vector of estimator names to run; if given,
#       every other estimator is skipped, e.g. c("bayNorm_mean", "SAVER")
#   - seed: random seed, reset before each estimator runs, so every estimator
#       is reproducible regardless of which others were preloaded or skipped
#
# Returns: named list of genes x cells matrices of estimated proportions, one per
#   estimator. If any estimator failed, attr(, "failures") holds the error messages.
# ---------------------------------------------------------------------
get_estimates <- function(mat,
                          preload = NULL,
                          sanity_bin = "/Users/juliaelrod/Sanity/bin/Sanity_macOS",
                          sanity_counts_path,
                          sanity_out_dir,
                          excluded = character(0),
                          include = NULL,
                          seed = 13) {
  # Check preload
  if (!is.null(preload)) {
    if (!is.list(preload)) {
      stop("preload must be a list")
    }
    estimates <- preload
    # Failures from an earlier run don't apply to this one
    attr(estimates, "failures") <- NULL
  } else {
    estimates <-  list()
  }
  
  # Collects error messages from any estimator that fails, so a single failure
  # doesn't discard the estimators that already ran successfully
  failures <- list()
  
  # Only adds new value if not already in list; skips estimators that error out
  add_est <- function(lst, name, value, when = TRUE) {
    attr(lst, "expected") <- union(attr(lst, "expected"), name)
    
    # If `include` is given, silently skip everything not in it
    if (!is.null(include) && !name %in% include) return(lst)
    
    # Skip manually excluded estimators. `value` is a lazy promise that is
    # never forced here, so the estimator is not computed at all.
    if (name %in% excluded) {
      message("Skipping: ", name, " (in `excluded`)")
      return(lst)
    }
    
    if (when && !name %in% names(lst)) {
      message("Running: ", name)
      
      # `value` is an unevaluated promise until this point (R's lazy argument
      # evaluation). Forcing it inside tryCatch() means an error in the
      # estimator is caught here rather than aborting the whole pipeline.
      # Reset the seed right before forcing it, so each estimator's random
      # draws (e.g., GLM-PCA / NewWave initialization) are reproducible.
      set.seed(seed)
      result <- tryCatch(
        value,
        error = function(e) {
          message("  FAILED (", name, "): ", conditionMessage(e))
          # Record failure in the enclosing get_estimates() environment
          failures[[name]] <<- conditionMessage(e)
          NULL
        }
      )
      
      # Guard against NULL: `lst[[name]] <- NULL` would DELETE the element
      # rather than store an empty one
      if (!is.null(result)) lst[[name]] <- result
    }
    
    lst
  }
  
  # Get rid of unexpected estimators (e.g., from a prior run)
  prune_est <- function(lst) {
    # Catch typos: warn about names in `excluded` that match no estimator
    unknown <- setdiff(excluded, attr(lst, "expected"))
    if (length(unknown)) {
      warning("Names in `excluded` that match no estimator: ",
              paste(unknown, collapse = ", "))
    }
    unknown <- setdiff(include, attr(lst, "expected"))
    if (length(unknown)) {
      warning("Names in `include` that match no estimator: ",
              paste(unknown, collapse = ", "))
    }
    
    stale <- setdiff(names(lst), attr(lst, "expected"))
    if (length(stale)) message("Dropping stale estimators: ", paste(stale, collapse = ", "))
    lst[stale] <- NULL
    
    # If an excluded estimator is already in the preloaded list, drop it too,
    # so the output never contains anything you asked to skip
    lst[intersect(names(lst), excluded)] <- NULL
    if (!is.null(include)) lst[setdiff(names(lst), include)] <- NULL
    
    attr(lst, "expected") <- NULL
    lst
  }
  
  # Per-cell negative binomial size parameters (prior alpha0), shared by both
  # empirical Bayes estimators. Fit lazily, at most once, and only if one of
  # them actually runs.
  nb_alpha0 <- NULL
  get_nb_alpha0 <- function() {
    if (is.null(nb_alpha0)) nb_alpha0 <<- fit_nb_alpha0(mat)
    nb_alpha0
  }
  
  # Calculate estimates and store in list (skipping any already present)
  estimates <- estimates %>%
    # 1: laplace
    add_est("laplace",    estimate_laplace_scaled(mat)) %>%
    # 2: modified GT
    add_est("gt_modified",     pbapply(mat, 2, estimate_GT_modified_fast)) %>%
    # 3: NPMLE
    add_est("npmle",           pbapply(mat, 2, estimate_NPMLE, verbose = FALSE)) %>%
    # 4: sanity
    add_est("sanity",          estimate_sanity(mat, sanity_bin, sanity_counts_path, sanity_out_dir)) %>%
    # 5: Empirical Bayes shrinkage (Gamma-Poisson)
    add_est("eb",              estimate_eb(mat, alpha0 = get_nb_alpha0())) %>%
    # 6: Empirical Bayes shrinkage with global alpha via mean (Gamma-Poisson)
    add_est("eb_global_alpha", estimate_eb_global_alpha(mat, alpha0 = get_nb_alpha0())) %>%
    # 7: bayNorm (mean)
    add_est("bayNorm_mean",    estimate_bayNorm(mat)) %>%
    # 8: SAVER
    add_est("SAVER",    estimate_saver(mat)) %>%
    # 9: fastglmpca 
    add_est("glmpca_1",    estimate_glmpca(mat, K = 1)) %>%
    add_est("glmpca_2",    estimate_glmpca(mat, K = 2)) %>%
    add_est("glmpca_5",    estimate_glmpca(mat, K = 5)) %>%
    add_est("glmpca_25",   estimate_glmpca(mat, K = 25),  when = ncol(mat) > 25) %>%
    add_est("glmpca_50",   estimate_glmpca(mat, K = 50),  when = ncol(mat) > 50) %>%
    add_est("glmpca_75",   estimate_glmpca(mat, K = 75),  when = ncol(mat) > 75) %>%
    add_est("glmpca_100",  estimate_glmpca(mat, K = 100), when = ncol(mat) > 100) %>%
    add_est("glmpca_150",  estimate_glmpca(mat, K = 150), when = ncol(mat) > 150) %>%
    # 10. NewWave
    add_est("NewWave_1",    estimate_newWave(mat, K = 1)) %>%
    add_est("NewWave_2",    estimate_newWave(mat, K = 2)) %>%
    add_est("NewWave_3",    estimate_newWave(mat, K = 3)) %>%
    add_est("NewWave_6",    estimate_newWave(mat, K = 6)) %>%
    add_est("NewWave_12",    estimate_newWave(mat, K = 12)) %>%
    add_est("NewWave_20",    estimate_newWave(mat, K = 20),  when = ncol(mat) > 20) %>%
    # 11. bayNorm with a NewWave (K = 1) prior
    #   bayNorm_NW:          one dispersion shared by all genes (NewWave default)
    #   bayNorm_NW_genedisp: a separate dispersion for each gene
    add_est("bayNorm_NW",          estimate_bayNorm_NW(mat, commondispersion = TRUE)) %>%
    add_est("bayNorm_NW_genedisp", estimate_bayNorm_NW(mat, commondispersion = FALSE)) %>%
    # Drop stale and excluded estimators
    prune_est()
  
  # Check to see if any estimators return exact zeros. 
  # If so, return message and remove estimator.
  zero_ests <- character(0)
  for (estimator in names(estimates)) {
    # na.rm = TRUE so an NA in the output doesn't make `if()` error out
    if (any(estimates[[estimator]] == 0, na.rm = TRUE)) {
      message("\n", estimator, " returned exact zeros and has been excluded.")
      estimates[[estimator]] <- NULL
      zero_ests <- c(zero_ests, estimator)
    }
  }
  
  # Print a ready-to-paste `excluded` vector for the next run
  if (length(zero_ests)) {
    message("\nTo skip these next time, use:\n  excluded = c(",
            paste0('"', union(excluded, zero_ests), '"', collapse = ", "), ")")
  }
  
  # Attach failure log so you can inspect what didn't run
  if (length(failures)) {
    message("\n", length(failures), " estimator(s) failed: ",
            paste(names(failures), collapse = ", "))
    attr(estimates, "failures") <- failures
  }
  
  # Return estimates
  return (estimates)
}

# ---------------------------------------------------------------------
# estimate_laplace_scaled: Laplace (add-one) smoothing after scaling to a common depth
#
# Scale each cell to scale.factor counts, add a pseudocount of 1, then convert
# to proportions. Equivalent to exponentiating Seurat's NormalizeData() output,
# log1p(x / depth * scale.factor), and renormalizing.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - scale.factor: total counts each cell is scaled to before adding 1 (default 10,000)
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_laplace_scaled <- function(mat, scale.factor = 1e4) {
  mat <- as.matrix(mat)
  cell_props(sweep(mat, 2, colSums(mat) / scale.factor, "/") + 1)
}

# ---------------------------------------------------------------------
# estimate_GT_modified_fast: Modified Good-Turing estimate for one cell
#
# If t > freq(t + 1), use the empirical count t; otherwise use the (add-one
# smoothed) Good-Turing estimate (freq(t + 1) + 1) / freq(t) * (t + 1). A t + 1
# that is never observed has frequency 0. Computed once per unique count
# (rather than once per gene) for speed.
#
# Adapted from Han et al. (2025): estimate_GT_modified
#
# Arguments:
#   - N_obs: numeric vector of observed counts for one cell (one entry per gene)
#
# Returns: numeric vector of estimated proportions, same length and names as N_obs
# ---------------------------------------------------------------------
estimate_GT_modified_fast <- function(N_obs) {
  # Frequencies of each unique count
  PX <- emp_count(N_obs)
  # Unique counts only
  counts <- as.numeric(names(PX))          
  
  # Vectorized GT over the UNIQUE counts (rather than N_obs)
  # For each observed unique count t, get the frequency of t + 1
  next_ct  <- c(PX[as.character(counts + 1)])
  # If t + 1 is never observed, its frequency is 0 (as in Han et al.'s PX.get(t + 1, 0))
  next_ct[is.na(next_ct)] <- 0
  # Frequency of each observed unique count t
  this_ct  <- PX[as.character(counts)]      # P(t)
  # Logical indicating whether to use the empirical count (if t > freq(t + 1))
  use_emp  <- counts > next_ct
  
  # Get GT value for all unique counts
  gt_val   <- ((next_ct + 1) / this_ct) * (counts + 1)
  # Replace with empirical count if specified
  est_by_count <- ifelse(use_emp, counts, gt_val)
  names(est_by_count) <- as.character(counts)
  
  # Map each observation back to its count's estimate
  regfunc_robbins <- est_by_count[as.character(N_obs)] %>% setNames(NULL)
  # Turn into proportion
  (regfunc_robbins / sum(regfunc_robbins)) %>% setNames(names(N_obs))
}

# ---------------------------------------------------------------------
# estimate_NPMLE: NPMLE (nonparametric maximum likelihood) empirical Bayes estimate for one cell
#
# Fits a discrete prior on the Poisson rates by NPMLE (npmle_poisson_fw), then
# estimates each gene by its posterior mean under that prior (bayes_rule).
#
# Adapted from Han et al. (2025): estimate_NPMLE
#
# Arguments:
#   - N_obs: numeric vector of observed counts for one cell (one entry per gene)
#   - smoothing_zero: amount added to the estimates for zero counts before normalizing
#   - verbose: if TRUE, print the log-likelihood at each iteration
#
# Returns: numeric vector of estimated proportions, same length and names as N_obs
# ---------------------------------------------------------------------
estimate_NPMLE <- function(N_obs, smoothing_zero = 0, verbose = TRUE) {
  # Empirical count table (frequency of each unique count)
  emp <- emp_count(N_obs)
  # Get unique elements
  unique_elements <- emp %>% names() %>% as.numeric()
  # Get counts for each unique element
  counts <- emp %>% c() %>% setNames(NULL)
  # Fit the NPMLE prior. progress_tol = 1e-8 (rather than smaller) so the early
  # stop in npmle_poisson_fw() can trigger: smaller values sit below optim()'s
  # numerical drift once the log-likelihood has plateaued.
  res <- npmle_poisson_fw(counts, unique_elements, weight_tol = 1e-6, atom_tol = 1e-5, progress_tol = 1e-8, iter_max = 20, verbose = verbose)
  lambdas_npmle1 <- res$atoms_best; mu0_npmle1 <- res$weights_best
  regfunc_npmle1 <- bayes_rule(lambdas_npmle1, mu0_npmle1, N_obs)
  regfunc_npmle1[N_obs == 0] <- regfunc_npmle1[N_obs == 0] + smoothing_zero # smoothing the estimated probability for unseens
  return ( (regfunc_npmle1 / sum(regfunc_npmle1)) %>% setNames(names(N_obs)))
}

# ---------------------------------------------------------------------
# estimate_sanity: Sanity estimate (runs the Sanity binary)
#
# Writes the counts to a text file, runs Sanity on it (4 threads), and reads back
# the log transcription quotients. These are exponentiated and renormalized,
# since Sanity's normalization does not quite sum to 1.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - sanity_bin: path to the Sanity binary
#   - counts_path: file path to save counts (including .txt extension)
#   - out_dir: path to the Sanity output folder (created if it doesn't exist)
#
# Returns: genes x cells matrix of estimated proportions, with 0 for any gene Sanity
#   does not return
# ---------------------------------------------------------------------
estimate_sanity <- function(mat, sanity_bin, counts_path, out_dir) {
  # If out_dir doesn't exist, create it
  if(!dir.exists(out_dir)) {
    dir.create(out_dir)
  }
  
  # Save counts as txt
  write.table(
    data.frame(GeneID = rownames(mat), as.matrix(mat), check.names = FALSE),
    file = counts_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  # Run sanity
  tic()
  system2(sanity_bin,
          args = c("-f", counts_path,
                   "-d", out_dir,
                   "-n", 4,
                   "-e", 1))
  
  toc() 
  # Read results back
  ltq <- read.table(file.path(out_dir, "log_transcription_quotients.txt"),
                    header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
  # Sanity's normalization does not quite sum to 1. We renormalize the estimates
  # to make sure we have a proper distribution. We do not want log scale, so we take the exponent before doing this.
  sanity_est <- sweep(exp(ltq), 2, colSums(exp(ltq)), "/")
  # Estimate zero for all unobserved genes
  full_mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  # Add sanity estimates back in
  full_mat[rownames(sanity_est), ] <- as.matrix(sanity_est)
  
  # Return matrix with sanity estimates for observed genes and 0s for unobserved genes
  return (full_mat)
}

# ---------------------------------------------------------------------
# estimate_eb: Empirical Bayes shrinkage (Gamma-Poisson), with a separate prior for each cell
#
# The posterior mean for each gene is (y + alpha0) / (1 + beta0). beta0 is
# constant within a cell, so it cancels when we normalize, and the estimated
# proportions are just (y + alpha0) normalized.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - alpha0: numeric vector of prior Gamma shapes, one per cell
#       (default: fit_nb_alpha0(mat))
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_eb <- function(mat, alpha0 = fit_nb_alpha0(mat)) {
  cell_props(sweep(as.matrix(mat), 2, alpha0, "+"))
}

# ---------------------------------------------------------------------
# estimate_eb_global_alpha: Empirical Bayes shrinkage with one global prior for all cells
#
# Same as estimate_eb, but every cell uses the same alpha0: the mean of the
# per-cell alpha0 values.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - alpha0: numeric vector of prior Gamma shapes, one per cell; their mean is used
#       (default: fit_nb_alpha0(mat))
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_eb_global_alpha <- function(mat, alpha0 = fit_nb_alpha0(mat)) {
  cell_props(as.matrix(mat) + mean(alpha0))
}

# ---------------------------------------------------------------------
# estimate_bayNorm: bayNorm estimate (posterior mean version)
#
# Runs bayNorm with per-cell capture efficiencies. By default each cell's capture
# efficiency is `capture` scaled by its depth relative to the mean depth.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - Conditions: optional vector of condition labels, one per cell; if given,
#       bayNorm is run separately within each condition
#   - capture: mean capture efficiency
#   - sqCapture: if TRUE, scale capture by the squared relative depth instead
#   - flatCapture: if TRUE, use the same capture efficiency for every cell
#       (takes precedence over sqCapture)
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_bayNorm <- function(mat, Conditions = NULL, capture = 0.06, sqCapture = F, flatCapture = F) {
  # First calculate vector of B_js
  if (!sqCapture & !flatCapture) {
    beta_V <- colSums(mat) / mean(colSums(mat)) * capture 
  } else if (flatCapture) {
    beta_V <- rep(capture, ncol(mat))
    } else {
    beta_V <- (colSums(mat) / mean(colSums(mat)))^2 * capture
  }
  # If there are no conditions, we just run bayNorm mean and extract the fitted
  # counts matrix.
  if (is.null(Conditions)) {
    bay_out <- bayNorm(mat, mean_version = TRUE, BETA_vec = beta_V)
    out_counts <- bay_out$Bay_out
  } else {
    # If there are conditions, run bayNorm mean separately within each condition,
    # then combine the per-condition outputs back into one matrix in the original cell order.
    bay_out <- bayNorm(mat, mean_version = TRUE, Conditions = Conditions, BETA_vec = beta_V)
    out_counts <- bay_out$Bay_out_list %>%
      reduce(cbind) %>%
      `[`(, colnames(mat), drop = FALSE)
    # Deal with zeros
    if (any(out_counts == 0)) {
      out_counts <- out_counts %>% 
        apply(2, function(x){
          # pc is a pseudocount to replace zeros
          # It is the minimum nonzero value in that cell.
          # We then divide it by the total number of zeros in that cell.
          pc <- x %>% 
            unique() %>% 
            sort() %>% 
            nth(2)
          x[x == 0] <- pc / sum(x == 0)
          x
        })
    }
  }
  # Renormalize so all columns sum to 1
  out_norm <- sweep(out_counts, 2, colSums(out_counts), "/")
  # Return output
  out_norm
}

# ---------------------------------------------------------------------
# estimate_saver: SAVER estimate
#
# Resets the parallel backend before and after running, so a failed run cannot
# leave stale workers behind for the next call.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - Conditions: optional vector of condition labels, named by cell; if given,
#       SAVER is run separately within each condition
#   - CORES: number of cores for SAVER to use
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_saver <- function(mat, Conditions = NULL, CORES = 4) {
  # Start from a known-clean parallel state
  # If a previous run (yours or someone else's) left a dead backend registered,
  # this unregisters it so SAVER doesn't inherit stale worker sockets.
  foreach::registerDoSEQ()
  # Guaranteed cleanup
  # on.exit() fires on normal return, on error, AND on user interrupt, so the
  # backend can never be left dangling for the next call.
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  # Turn mat into sparse matrix (avoids SAVER bug caused by regular matrices having two classes--matrix and array)
  mat <- Matrix(mat)
  if (!is.null(Conditions)) {
    # Make sure order is consistent
    cond <- Conditions[colnames(mat)]
    # Split matrix into groups
    cell_groups <- split(colnames(mat), cond)
    # Run SAVER by group
    est_list <- lapply(cell_groups, function(cells) {
      # Reset between groups too -- each saver() call builds its own cluster,
      # so a failure in group 2 shouldn't contaminate group 3.
      on.exit(foreach::registerDoSEQ(), add = TRUE)
      # Matrix for this group only
      group_mat <- mat[, cells, drop = FALSE]
      # Print out cell group
      print(cells)
      # Run SAVER and return estimate
      saver(group_mat, ncores = CORES)$estimate
    })
    # Put back into matrix
    est_mat <- do.call(cbind, est_list)
    # Put back in original column order
    est_mat <- est_mat[, colnames(mat), drop = FALSE]  
  } else {
    # Run SAVER and return estimate
    est_mat <- saver(mat, ncores = CORES)$estimate
  }
  # Normalize and return
  cell_props(est_mat)
}

# ---------------------------------------------------------------------
# estimate_glmpca: GLM-PCA estimate (Poisson GLM-PCA via fastglmpca)
#
# Fits a Poisson GLM-PCA with K latent factors and returns the fitted means.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - K: number of latent factors
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_glmpca <- function(mat, K) {
  # Initialize
  fit0 <- init_glmpca_pois(mat, K = K)
  # Fit the model
  fit <- fit_glmpca_pois(mat, fit0 = fit0)
  # Put d into a diagonal matrix (nrow is needed so a length-1 d gives a 1 x 1 matrix)
  fit$D <- diag(fit$d, nrow = length(fit$d))
  # Get fitted counts
  fitted_counts <- with(fit,
                        exp(tcrossprod(U %*% D,V) +
                              tcrossprod(X,B) +
                              tcrossprod(W,Z)))
  # Normalize and return
  fitted_counts %>% cell_props()
}

# ---------------------------------------------------------------------
# estimate_newWave: NewWave estimate
#
# Fits a NewWave (negative binomial) model with K latent factors and returns the
# fitted means. Prints how long the fit took.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - K: number of latent factors
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_newWave <- function(mat, K = 2) {
  # Start timer
  tic()
  # Fit the model
  fit <- newFit(mat, K = K, children = 1)
  # Get fitted means
  mu <- t(newMu(fit))
  # Add back dimension names
  dimnames(mu) <- dimnames(mat)
  # Normalize
  mu_norm <- sweep(mu, 2, colSums(mu), "/")
  # Stop timer
  time_msg <- toc(quiet = T)$callback_msg
  # Message
  message(paste0(time_msg, " during NewWave run with K = ", K))
  # Return
  mu_norm
}

# ---------------------------------------------------------------------
# estimate_bayNorm_NW: bayNorm-style posterior mean with a NewWave prior
#
# Uses a NewWave fit (K = 1) as the negative binomial prior on the true counts,
# with capture efficiencies from bayNorm::BetaFun (mean 0.06). Each gene's
# estimate is the posterior mean of its true count given the observed count.
#
# Two versions are run in get_estimates():
#   - bayNorm_NW (commondispersion = TRUE, NewWave's default): one dispersion
#       (theta) shared by all genes
#   - bayNorm_NW_genedisp (commondispersion = FALSE): a separate dispersion
#       for each gene. The NewWave means are refit too, so they can also differ
#       slightly from bayNorm_NW.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#   - commondispersion: TRUE for one dispersion shared by all genes, FALSE for
#       a separate dispersion for each gene
#
# Returns: genes x cells matrix of estimated proportions (each column sums to 1)
# ---------------------------------------------------------------------
estimate_bayNorm_NW <- function(mat, commondispersion = TRUE) {
  # Fit NewWave model
  message("Fitting NewWave prior (",
          if (commondispersion) "one dispersion shared by all genes"
          else "a separate dispersion for each gene", ")")
  tic()
  NW_1_fit <- newFit(mat, K = 1, children = 1, commondispersion = commondispersion)
  toc()
  # Get fitted means
  NW_1_mu <- t(newMu(NW_1_fit))
  # Add back dimension names
  dimnames(NW_1_mu) <- dimnames(mat)
  # Get inverse dispersion parameter theta
  theta <- newTheta(NW_1_fit)
  # Add back names
  names(theta) <- rownames(mat)

  # Get BETA vec
  BETA_vec <- BetaFun(Data = mat, MeanBETA = 0.06)$BETA

  # Rescale from observation scale to true population scale
  MU_input <-  sweep(NW_1_mu, MARGIN = 2, STATS = BETA_vec, FUN = "/")

  # Beta by cell
  BETA_mat <- matrix(BETA_vec, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat), byrow = T)

  # Size by gene: row g holds gene g's theta. With commondispersion = TRUE,
  # NewWave fits a single theta shared across genes, so every row is the same
  # value; with commondispersion = FALSE, each gene has its own theta.
  SIZE_mat <- matrix(theta, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat), byrow = F)

  r         <- SIZE_mat / MU_input + BETA_mat
  post_size <- SIZE_mat + mat

  # Posterior mean of the true count
  x_mean <- mat + post_size * (1 - BETA_mat) / r

  # Convert to per-cell probabilities
  p_mean <- sweep(x_mean, 2, colSums(x_mean), "/")

  # Return
  p_mean
}

# =====================================================================
# 2. DISTANCES AND DIVERGENCES
# get_distances computes every distance for every estimator. The distance
# functions follow in the order get_distances uses them.
# =====================================================================

# ---------------------------------------------------------------------
# get_distances: Compute TV distance, squared Hellinger distance, and KL divergence
# between the true proportions and each estimator, for every cell
#
# Arguments:
#   - ground_proportions: genes x cells matrix of true proportions
#   - estimates_list: named list of genes x cells matrices of estimated proportions
#       (as returned by get_estimates)
#
# Returns: tibble with one row per estimator and cell, and columns cell_id, estimator,
#   tv_dist, sq_hellinger_dist, and KL_div
# ---------------------------------------------------------------------
get_distances <- function(ground_proportions, estimates_list) {
  if (!(is.matrix(ground_proportions) || is(ground_proportions, "Matrix"))) {
    stop("ground_proportions must be a matrix or sparse Matrix object.")
  }
  if (!is.list(estimates_list)) {
    stop("estimates_list must be a list.")
  }
  
  # Calculate TV distance
  TV_dist_list <- lapply(estimates_list, function(est_mat) {
    TV_dist_mat(est_mat, ground_proportions)
  })
  
  # Calculate squared Hellinger distance
  sq_HELLINGER_dist_list <- lapply(estimates_list, function(est_mat) {
    hellinger_sq_mat(est_mat, ground_proportions)
  })
  
  # Calculate KL divergence
  KL_div_list <- lapply(estimates_list, function(est_mat) {
    KL_div_mat(ground_proportions, est_mat)
  })
  
  # Put into data frame
  df <- list(
    flatten_dist(TV_dist_list, "tv_dist"),
    flatten_dist(sq_HELLINGER_dist_list, "sq_hellinger_dist"),
    flatten_dist(KL_div_list, "KL_div")
  ) |>
    reduce(full_join, by = c("cell_id", "estimator"))
}

# ---------------------------------------------------------------------
# TV_dist_mat: Total variation distance for each cell (column)
#
# Arguments:
#   - PMAT, QMAT: genes x cells matrices of proportions (same dimensions)
#   - WARNING: if TRUE, warn when columns do not sum to 1
#
# Returns: numeric vector of TV distances, one per cell
# ---------------------------------------------------------------------
TV_dist_mat <- function(PMAT, QMAT, WARNING = T) {
  if (WARNING) check_col_sums(PMAT, QMAT)
  # Cell-wise TV distance
  0.5 * colSums(abs(PMAT - QMAT))
}

# ---------------------------------------------------------------------
# hellinger_sq_mat: Squared Hellinger distance for each cell (column)
#
# Arguments:
#   - PMAT, QMAT: genes x cells matrices of proportions (same dimensions)
#   - WARNING: if TRUE, warn when columns do not sum to 1
#
# Returns: numeric vector of squared Hellinger distances, one per cell
# ---------------------------------------------------------------------
hellinger_sq_mat <- function(PMAT, QMAT, WARNING = T) {
  if (WARNING) check_col_sums(PMAT, QMAT)
  # Cell-wise Hellinger^2 distance
  0.5 * colSums((sqrt(PMAT) - sqrt(QMAT))^2)
}

# ---------------------------------------------------------------------
# KL_div_mat: KL divergence KL(P || Q) for each cell (column)
#
# Arguments:
#   - PMAT: genes x cells matrix of true proportions
#   - QMAT: genes x cells matrix of estimated proportions (no zeros)
#
# Returns: numeric vector of KL divergences (in bits), one per cell, named by cell
# ---------------------------------------------------------------------
KL_div_mat <- function(PMAT, QMAT) {
  # Get KL divergence for each cell
  out_vec <- sapply(seq_len(ncol(PMAT)), function(j) KL_div(PMAT[, j], QMAT[, j]))
  # Restore cell IDs
  names(out_vec) <- colnames(PMAT)
  # Return
  out_vec
}

# ---------------------------------------------------------------------
# KL_div: KL divergence KL(P || Q) for one cell, in bits
#
# Sums only over genes with P > 0 (true zeros contribute nothing). Stops with an
# error if Q contains zeros, since we only consider nonzero estimates.
#
# Adapted from Han et al. (2025): KL_div
#
# Arguments:
#   - P: numeric vector of true proportions
#   - Q: numeric vector of estimated proportions, same length as P
#
# Returns: KL divergence (a 1 x 1 matrix)
# ---------------------------------------------------------------------
KL_div <- function(P, Q) {
  if (any(Q == 0)) {
    stop("Q contains zeros. Our intention is to only consider nonzero estimates.")
  } else {
    # We only consider genes that are true non-zeros
    # (True zeros contribute ~0 to KL divergence)
    mask <- (P > 0)
    # Return KL divergence
    return (P[mask] %*%  log2(P[mask] / Q[mask]))
  }
}

# =====================================================================
# 3. PLOTTING
# =====================================================================

# ---------------------------------------------------------------------
# plot_distances: Boxplots comparing the estimators on each distance
#
# Arguments:
#   - df: data frame of distances (output of get_distances)
#   - add_to_title: optional text added to the second line of each plot title
#   - COLORS: named vector of fill colors, one per estimator
#
# Returns: list of three ggplots: tv_plot, sq_hellinger_plot, and KL_plot
# ---------------------------------------------------------------------
plot_distances <- function(df, add_to_title = NULL, COLORS = estimator_colors) {
  # TV Distance
  tv_plot <- plot_helper(df,
                         estimator_string = "tv_dist",
                         ylabel = "Total variation distance",
                         axis_label = "TVD",
                         add_to_title = add_to_title,
                         COLORS = COLORS)
  
  # Squared Hellinger distance
  sq_hellinger_plot <- plot_helper(df,
                                   estimator_string = "sq_hellinger_dist",
                                   ylabel = "Squared Hellinger distance",
                                   axis_label = "Sq. Hellinger dist.",
                                   add_to_title = add_to_title,
                                   COLORS = COLORS)
  
  # KL divergence
  KL_plot <- plot_helper(df,
                         estimator_string = "KL_div",
                         ylabel = "KL divergence",
                         add_to_title = add_to_title,
                         COLORS = COLORS)
  
  # Return list of plots
  list("tv_plot" = tv_plot,
       "sq_hellinger_plot" = sq_hellinger_plot,
       "KL_plot" = KL_plot)
}

# ---------------------------------------------------------------------
# plot_helper: Boxplot of one distance by estimator
#
# Estimators are ordered by their median distance. KL divergence is plotted
# on a log10 scale.
#
# Arguments:
#   - df: data frame of distances (output of get_distances)
#   - estimator_string: name of the distance column to plot ("tv_dist",
#       "sq_hellinger_dist", or "KL_div")
#   - ylabel: full name of the distance, used in the title
#   - axis_label: y-axis label (defaults to ylabel); a short label keeps the
#       axis title from running into the plot title
#   - add_to_title: optional text added to the second line of the title
#   - COLORS: named vector of fill colors, one per estimator
#   - angle: angle of the x-axis labels
#   - x_axis_size: text size of the x-axis labels
#   - y_axis_size: text size of the y-axis labels
#
# Returns: ggplot object
# ---------------------------------------------------------------------
plot_helper <- function(df, 
                        estimator_string,
                        ylabel,
                        axis_label = ylabel,
                        add_to_title = NULL,
                        COLORS = estimator_colors,
                        angle = 45,
                        x_axis_size = 30,
                        y_axis_size = 30) {
  df_plot <- ggplot(df, aes(
    x = reorder(estimator, .data[[estimator_string]], FUN = median),
    y = .data[[estimator_string]],
    fill = estimator)) +
    geom_boxplot() +
    scale_fill_manual(values = COLORS) +
    xlab("Estimator") +
    ylab(axis_label) +
    theme_bw() +
    theme(legend.position = "none",
          title = element_text(size = 35)) +
    ggtitle(paste0("Comparing normalization methods (", ylabel, ") \n", add_to_title)) +
    theme(axis.text.x = element_text(angle = angle, hjust = 1, size = x_axis_size),
          axis.text.y = element_text(size = y_axis_size),
          # Extra left margin so the first angled x-axis label is not cut off
          plot.margin = margin(t = 10, r = 10, b = 10, l = 120),
          # Start the title at the left edge of the plot so long titles fit
          plot.title.position = "plot")
  if (estimator_string == "KL_div") {
    df_plot <- df_plot + scale_y_log10() 
  }
  df_plot
}

# ---------------------------------------------------------------------
# save_plot: Save a plot as a PNG
#
# Arguments:
#   - PLOT: ggplot object
#   - NAME: file name, without extension
#   - path: folder to save in (ending in "/")
#   - suffix: optional text appended to NAME
#   - height, width: plot size in inches
#
# Returns: the saved file path (invisibly, from ggsave). The file is saved to
#   paste0(path, NAME, suffix, ".png").
# ---------------------------------------------------------------------
save_plot <- function(PLOT, NAME, path, suffix = NULL, height = 10, width = 20){
  ggsave(paste0(path, NAME, suffix, ".png"), PLOT, height = height, width = width)
}

# ---------------------------------------------------------------------
# estimator_colors: Default fill color for each estimator in the plots
#
# A named character vector (not a function), used as the default COLORS in
# plot_distances and plot_helper.
#
# SAVER, bayNorm, Sanity, NPMLE, Good-Turing, and the two empirical Bayes
# versions use the Okabe-Ito colorblind-friendly palette. The other colors were
# chosen to stay distinct from these (including under simulated red-green color
# blindness) and light enough for the black median line to show. All dimensions
# of GLM-PCA share one color, as do all dimensions of NewWave.
# ---------------------------------------------------------------------
estimator_colors <- c(
  SAVER           = "#D55E00",
  bayNorm_mean    = "#0072B2",
  sanity          = "#009E73",
  npmle           = "#CC79A7",
  gt_modified     = "#56B4E9",
  eb              = "#F0E442",
  eb_global_alpha = "#E69F00",
  laplace         = "#994466",
  bayNorm_NW          = "#8877FF",
  bayNorm_NW_genedisp = "#8877FF",
  setNames(rep("#E3CFA4", 8), paste0("glmpca_", c(1, 2, 5, 25, 50, 75, 100, 150))),
  setNames(rep("#E0D4F5", 6), paste0("NewWave_", c(1, 2, 3, 6, 12, 20)))
)

# ---------------------------------------------------------------------
# estimator_labels: Readable name for each estimator, for plots
#
# A named character vector (not a function). GLM-PCA and NewWave are not listed,
# because their names depend on the dimension (see pare_estimators).
# ---------------------------------------------------------------------
estimator_labels <- c(
  SAVER           = "SAVER",
  bayNorm_mean    = "bayNorm",
  sanity          = "Sanity",
  npmle           = "NPMLE",
  gt_modified     = "Good-Turing",
  eb              = "Empirical Bayes",
  eb_global_alpha = "Empirical Bayes (global alpha)",
  laplace         = "Laplace",
  bayNorm_NW      = "bayNorm_NW"
)

# ---------------------------------------------------------------------
# pare_estimators: Keep only the reduced set of estimators, with readable names
#
# The reduced set is Good-Turing, NPMLE, Sanity, Empirical Bayes, bayNorm,
# bayNorm_NW, SAVER, and Laplace, plus GLM-PCA and NewWave at their best and
# worst dimensions L. Best and worst are the lowest and highest median of
# `distance` in this dataset, so the dimensions kept can differ between datasets
# and between distances. Labels show the actual L.
#
# Arguments:
#   - df: data frame of distances (output of get_distances)
#   - distance: name of the distance column used to choose the best and worst
#       dimensions ("tv_dist", "sq_hellinger_dist", or "KL_div")
#
# Returns: list with
#   - df: df with only the reduced estimators, renamed (estimator is a factor)
#   - colors: named vector of fill colors for the renamed estimators
# ---------------------------------------------------------------------
pare_estimators <- function(df, distance) {
  df <- df %>% mutate(estimator = as.character(estimator))

  # GLM-PCA / NewWave at the dimensions with the lowest and highest median distance
  best_worst <- function(prefix, label) {
    medians <- df %>%
      filter(grepl(paste0("^", prefix, "_[0-9]+$"), estimator)) %>%
      group_by(estimator) %>%
      summarise(med = median(.data[[distance]])) %>%
      arrange(med)
    if (!nrow(medians)) return(character(0))
    keep <- unique(medians$estimator[c(1, nrow(medians))])
    setNames(paste0(label, " (L = ", sub(paste0(prefix, "_"), "", keep), ")"), keep)
  }
  # Map names of estimators to better names for plotting
  name_map <- c(estimator_labels[setdiff(names(estimator_labels), "eb_global_alpha")],
                best_worst("glmpca", "GLM-PCA"), best_worst("NewWave", "NewWave"))
  # Only keep estimators that are actually in df
  name_map <- name_map[names(name_map) %in% df$estimator]

  # Pare down estimators and rename
  df_pared <- df %>%
    filter(estimator %in% names(name_map)) %>%
    mutate(estimator = factor(name_map[estimator], levels = name_map))

  # Recode colors
  colors <- estimator_colors[names(name_map)]
  names(colors) <- name_map

  list(df = df_pared, colors = colors)
}

# ---------------------------------------------------------------------
# plot_distances_pared: plot_distances() with the reduced set of estimators
#
# The reduced set is chosen separately for each distance (see pare_estimators).
#
# Arguments:
#   - df: data frame of distances (output of get_distances)
#   - add_to_title: optional text added to the second line of each plot title
#
# Returns: list of three ggplots: tv_plot, sq_hellinger_plot, and KL_plot
# ---------------------------------------------------------------------
plot_distances_pared <- function(df, add_to_title = NULL) {
  distances <- c(tv_plot = "tv_dist", sq_hellinger_plot = "sq_hellinger_dist", KL_plot = "KL_div")
  plots <- lapply(names(distances), function(plot_name) {
    pared <- pare_estimators(df, distances[[plot_name]])
    plot_distances(pared$df, add_to_title = add_to_title, COLORS = pared$colors)[[plot_name]]
  })
  setNames(plots, names(distances))
}

# =====================================================================
# 4. DATASET PIPELINE
# Each dataset has a preparation notebook (notebooks/prep/) that ends with
# save_prepared(). notebooks/analysis.Rmd then runs the same analysis on every
# dataset; render_dataset() renders it for one dataset. Datasets are listed in
# datasets.R.
# =====================================================================

# ---------------------------------------------------------------------
# dataset_paths: Standard file locations for one dataset
#
# Paths are built from `project_path`, which each notebook (and run_all.R)
# sets before sourcing this file.
#
# Arguments:
#   - id: dataset id (a name in `datasets`, from datasets.R)
#   - project_path: path to the project folder (default: the `project_path`
#       set by the notebook or script)
#
# Returns: list of paths
#   - results: results/<id>/ (everything computed for this dataset)
#   - prepared, estimates, distances: RDS files in results/<id>/
#   - sanity_counts, sanity_out: Sanity input file and output folder
#   - plots: plots/<id>/
#   - report: reports/<id>.html
# ---------------------------------------------------------------------
dataset_paths <- function(id, project_path = get("project_path", envir = parent.frame())) {
  results <- paste0(project_path, "/results/", id)
  list(results       = results,
       prepared      = file.path(results, "prepared.RDS"),
       estimates     = file.path(results, "estimates.RDS"),
       distances     = file.path(results, "distances.RDS"),
       sanity_counts = file.path(results, "sanity", "counts.txt"),
       sanity_out    = file.path(results, "sanity", "output"),
       plots         = paste0(project_path, "/plots/", id),
       report        = paste0(project_path, "/reports/", id, ".html"))
}

# ---------------------------------------------------------------------
# get_dataset: Look up one dataset's settings
#
# Arguments:
#   - id: dataset id
#   - registry: list of datasets (default: `datasets`, from datasets.R)
#
# Returns: the dataset's list of settings (title, prep, excluded), with any
#   missing settings filled in with defaults
# ---------------------------------------------------------------------
get_dataset <- function(id, registry = datasets) {
  if (!id %in% names(registry)) {
    stop("Unknown dataset id \"", id, "\". Known ids: ", paste(names(registry), collapse = ", "))
  }
  modifyList(list(id = id, title = id, prep = NA, excluded = character(0)),
             registry[[id]])
}

# ---------------------------------------------------------------------
# save_prepared: Save a dataset's observed counts and ground truth for analysis
#
# Called at the end of each preparation notebook. Keeps only genes observed in
# `obs`, converts `truth` to cell-wise proportions for those genes, and saves
# both to results/<id>/prepared.RDS, which notebooks/analysis.Rmd reads.
# A dense Matrix (e.g. dgeMatrix) is converted to a sparse dgCMatrix, because
# fastglmpca and NewWave do not accept dense Matrix objects.
#
# Arguments:
#   - id: dataset id
#   - obs: genes x cells matrix (or sparse Matrix) of observed counts
#   - truth: genes x cells matrix of true counts, with the same genes and cells
#       as obs (same row and column names, in the same order)
#   - project_path: path to the project folder (default: the `project_path`
#       set by the notebook)
#
# Returns: the saved list (invisibly), with id, obs, gp (true proportions),
#   n_genes_total, and truth_depths
# ---------------------------------------------------------------------
save_prepared <- function(id, obs, truth,
                          project_path = get("project_path", envir = parent.frame())) {
  stopifnot(identical(dim(obs), dim(truth)),
            identical(rownames(obs), rownames(truth)),
            identical(colnames(obs), colnames(truth)))

  # fastglmpca and NewWave need a base matrix or a sparse dgCMatrix
  if (is(obs, "Matrix")) obs <- as(obs, "CsparseMatrix")

  # Observed genes
  observed_genes <- get_observed_genes(obs)

  prepared <- list(
    id            = id,
    # Observed counts only for observed genes
    obs           = obs[observed_genes, , drop = FALSE],
    # Ground-truth proportions only for observed genes
    gp            = cell_props(truth[observed_genes, , drop = FALSE]),
    n_genes_total = nrow(obs),
    truth_depths  = colSums(truth)
  )

  path <- dataset_paths(id, project_path)$prepared
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(prepared, path)
  message("Saved ", id, ": ", length(observed_genes), " observed genes (of ",
          nrow(obs), ") x ", ncol(obs), " cells -> ", path)
  invisible(prepared)
}

# ---------------------------------------------------------------------
# downsample_to_depths: Down-sample deep cells to match a set of shallower depths
#
# Rank matching: the deepest cell is down-sampled to the largest target depth,
# the second deepest to the second largest, and so on. Ties in cell depth are
# broken by column order (earlier columns get the smaller target).
#
# Arguments:
#   - counts: genes x cells matrix (or sparse Matrix) of deep counts
#   - target_depths: numeric vector of depths to match, one per cell (any order)
#   - seed: random seed, set right before down-sampling
#
# Returns: down-sampled genes x cells matrix (same class as returned by
#   DropletUtils::downsampleMatrix)
# ---------------------------------------------------------------------
downsample_to_depths <- function(counts, target_depths, seed = 13) {
  depths <- colSums(counts)
  stopifnot(length(depths) == length(target_depths))

  # Down-sampling proportion for each cell (in column order), by rank matching
  prop_vec <- sort(target_depths)[rank(depths, ties.method = "first")] / depths

  # Proportions must be in (0, 1]
  stopifnot(all(prop_vec > 0 & prop_vec <= 1))

  # Down-sample
  set.seed(seed)
  downsampleMatrix(counts, prop_vec, bycol = TRUE)
}

# ---------------------------------------------------------------------
# simulate_symsim_truth: Simulate true counts with SymSim (Zhang et al. 2019)
#
# SymSim must be attached with library(SymSim) first, because it loads its own
# datasets with data().
#
# Arguments:
#   - n_de_evf: how different the cell types are. 0 simulates one homogeneous
#       population. Otherwise, cells come from five types related by SymSim's
#       built-in tree Phyla5() (one type with 20 cells, the rest split equally),
#       and n_de_evf is the number of "extrinsic variability factors" (EVFs, out
#       of 10) whose mean differs between types. Below 5, SymSim warns that the
#       types may not closely follow the tree.
#   - ngenes, ncells: number of genes and cells
#   - seed: random seed used internally by SymSim
#
# Sigma = 0.4 (the SymSim default) is the standard deviation of the EVFs that
# drive cell-to-cell variation within a population.
#
# Returns: list from SimulateTrueCounts: counts (genes x cells), gene_effects,
#   cell_meta, kinetic_params, and in_module
# ---------------------------------------------------------------------
simulate_symsim_truth <- function(n_de_evf, ngenes = 8000, ncells = 200, seed = 0) {
  if (n_de_evf == 0) {
    res <- SimulateTrueCounts(ncells_total = ncells, ngenes = ngenes,
                              evf_type = "one.population", Sigma = 0.4, randseed = seed)
  } else {
    res <- SimulateTrueCounts(ncells_total = ncells, ngenes = ngenes,
                              evf_type = "discrete", Sigma = 0.4, randseed = seed,
                              n_de_evf = n_de_evf, phyla = Phyla5(), min_popsize = 20)
  }
  dimnames(res$counts) <- list(paste0("gene_", 1:ngenes), paste0("cell_", 1:ncells))
  res
}

# ---------------------------------------------------------------------
# simulate_symsim_obs: Simulate observed counts from SymSim true counts
#
# Applies the technical steps of a UMI-based experiment (mRNA capture,
# amplification, and sequencing) to the true counts.
#
# Arguments:
#   - truth: output of simulate_symsim_truth
#   - alpha_mean: mean capture efficiency (proportion of transcripts captured)
#   - alpha_sd: standard deviation of capture efficiency between cells. The
#       default keeps it proportional to the mean.
#   - depth_mean, depth_sd: mean and standard deviation of sequencing depth
#       (reads per cell)
#   - seed: random seed for the gene lengths and the technical steps
#
# Returns: genes x cells matrix of observed UMI counts
# ---------------------------------------------------------------------
simulate_symsim_obs <- function(truth, alpha_mean, alpha_sd = alpha_mean / 2,
                                depth_mean = 1e5, depth_sd = 3e3, seed = 13) {
  # SymSim's pool of real gene lengths (for gene-length bias)
  pool <- new.env()
  data("gene_len_pool", package = "SymSim", envir = pool)
  set.seed(seed)
  gene_len <- sample(pool$gene_len_pool, nrow(truth$counts), replace = FALSE)

  obs <- True2ObservedCounts(true_counts = truth$counts, meta_cell = truth$cell_meta,
                             protocol = "UMI", alpha_mean = alpha_mean, alpha_sd = alpha_sd,
                             gene_len = gene_len, depth_mean = depth_mean, depth_sd = depth_sd)$counts
  dimnames(obs) <- dimnames(truth$counts)
  obs
}

# ---------------------------------------------------------------------
# render_dataset: Run the analysis for one dataset
#
# Renders notebooks/analysis.Rmd for this dataset, producing reports/<id>.html,
# plots in plots/<id>/, and results in results/<id>/. Estimates already saved in
# results/<id>/estimates.RDS are reused unless rerun = TRUE.
#
# Arguments:
#   - id: dataset id (its preparation notebook must have been run first)
#   - rerun: if TRUE, recompute all estimates instead of reusing saved ones
#   - project_path: path to the project folder (default: the `project_path`
#       set by the notebook or script)
#
# Returns: path to the rendered report (invisibly)
# ---------------------------------------------------------------------
render_dataset <- function(id, rerun = FALSE,
                           project_path = get("project_path", envir = parent.frame())) {
  paths <- dataset_paths(id, project_path)
  if (!file.exists(paths$prepared)) {
    stop("No prepared data for \"", id, "\" (", paths$prepared, "). ",
         "Run its preparation notebook first.")
  }
  message("Rendering analysis for ", id, " ...")
  rmarkdown::render(paste0(project_path, "/notebooks/analysis.Rmd"),
                    params            = list(id = id, rerun = rerun),
                    output_file       = basename(paths$report),
                    output_dir        = dirname(paths$report),
                    knit_root_dir     = project_path,
                    intermediates_dir = tempdir(),
                    envir             = new.env(),
                    quiet             = TRUE)
  invisible(paths$report)
}

# =====================================================================
# 5. HELPER FUNCTIONS
# =====================================================================

# ----- General helpers ------------------------------------------------

# ---------------------------------------------------------------------
# cell_props: Convert counts to cell-wise proportions
#
# Divides each column by its sum. Cells with no counts (0 / 0 = NaN) are set to 0.
#
# Arguments:
#   - mat: genes x cells matrix of counts (or other nonnegative values)
#
# Returns: genes x cells matrix of proportions
# ---------------------------------------------------------------------
cell_props <- function(mat) {
  mat0 <- sweep(mat, 2, colSums(mat), "/")
  # Set any NaNs to 0
  mat0[is.nan(mat0)] <- 0
  # Return
  mat0
}

# ---------------------------------------------------------------------
# get_observed_genes: Genes with at least one nonzero count
#
# Arguments:
#   - mat: genes x cells matrix of counts, with gene names as row names
#
# Returns: character vector of gene names
# ---------------------------------------------------------------------
get_observed_genes <- function(mat){rownames(mat)[(rowSums(mat) != 0)]}

# ---------------------------------------------------------------------
# sparsity: Fraction of zero counts in each cell, rounded to 2 decimal places
#
# Arguments:
#   - mat: genes x cells matrix of counts
#
# Returns: numeric vector, one value per cell
# ---------------------------------------------------------------------
sparsity <- function(mat) {
  round((1 - colMeans(mat != 0)), 2)
}

# ---------------------------------------------------------------------
# emp_count: Frequency of each unique count
#
# Adapted from Han et al. (2025): emp_count
#
# Arguments:
#   - obs: numeric vector of counts
#
# Returns: table of frequencies, named by count and sorted by count
# ---------------------------------------------------------------------
emp_count <- function(obs) {
  tab <- table(obs)
  tab[order(as.numeric(names(tab)))]
}

# ----- Estimator helpers ----------------------------------------------

# ---------------------------------------------------------------------
# fit_nb_alpha0: Per-cell prior shape for the empirical Bayes estimators
#
# Fits a negative binomial to each cell's counts and returns the size parameter r.
# Under the Gamma-Poisson model, this is the prior Gamma shape alpha0 for that cell.
#
# If the default fit fails for a cell, it is refitted with both parameters bounded
# above zero. This happens for cells with extreme overdispersion (e.g. a few
# mcSCRB-seq cells where one gene has ~25% of the UMIs), where the unbounded
# optimizer steps to a negative size. The fallback only runs when the default fit
# errors, so cells that fit normally are unaffected.
#
# Arguments:
#   - mat: genes x cells matrix (or sparse Matrix) of observed counts
#
# Returns: numeric vector of alpha0 values, one per cell
# ---------------------------------------------------------------------
fit_nb_alpha0 <- function(mat) {
  pbapply(as.matrix(mat), 2, function(x) {
    fit <- tryCatch(MASS::fitdistr(x, "negative binomial"),
                    error = function(e) MASS::fitdistr(x, "negative binomial",
                                                       lower = c(1e-8, 1e-8)))
    fit$estimate[["size"]]
  })
}

# ----- Distance helpers -----------------------------------------------

# ---------------------------------------------------------------------
# check_col_sums: Warn if the columns of PMAT or QMAT do not sum to 1 (to 5 decimal places)
#
# Arguments:
#   - PMAT, QMAT: genes x cells matrices of proportions
#
# Returns: nothing; called for its warnings
# ---------------------------------------------------------------------
check_col_sums <- function(PMAT, QMAT) {
  if (any(round(colSums(PMAT), 5) != 1)) {
    warning("Columns of PMAT do not sum to 1")
  }
  if (any(round(colSums(QMAT), 5) != 1)) {
    warning("Columns of QMAT do not sum to 1")
  }
}

# ---------------------------------------------------------------------
# flatten_dist: Turn a list of per-cell distances into a long data frame
#
# Arguments:
#   - x: named list (one element per estimator) of numeric vectors named by cell
#   - value_name: name for the distance column
#
# Returns: tibble with columns cell_id, estimator, and <value_name>
# ---------------------------------------------------------------------
flatten_dist <- function(x, value_name) {
  out <- imap(x, function(v, est) {
    tibble(cell_id = names(v), estimator = est, value = unname(v))
  }) |>
    list_rbind()
  names(out)[names(out) == "value"] <- value_name
  out
}

# ----- NPMLE helpers (used by estimate_NPMLE) -------------------------

# ---------------------------------------------------------------------
# npmle_poisson_fw: Fit the NPMLE of the prior on the Poisson rates
#
# Starts from the empirical distribution, then repeats: add the atom that most
# improves the likelihood (update_atoms_new), re-optimize the weights
# (get_mu_npmle_new, falling back to get_mu_npmle_EM), merge atoms that are
# too close together, and drop atoms with tiny weights. Stops after iter_max
# iterations or once the average log-likelihood improves by less than progress_tol.
#
# Adapted from Han et al. (2025): npmle_poisson_fw
#
# Arguments:
#   - counts: frequency of each unique count
#   - unique_elements: the unique counts, in the same order as counts
#   - weight_tol: atoms with weight below this are dropped
#   - atom_tol: atoms closer together than this are merged
#   - progress_tol: stop once an iteration improves the average log-likelihood by less than this
#   - iter_max: maximum number of iterations
#   - verbose: if TRUE, print the log-likelihood at each iteration
#
# Returns: list with atoms_best and weights_best: the prior with the highest
#   average log-likelihood
# ---------------------------------------------------------------------
npmle_poisson_fw <- function(counts, unique_elements, weight_tol = 1e-6, atom_tol = 1e-6, progress_tol = 1e-6, iter_max = 20, verbose = TRUE) {
  sample_size <- sum(counts)
  
  # Initialize with empirical distribution
  atoms <- unique_elements
  weights <- counts / sample_size
  
  atoms_best <- atoms
  weights_best <- weights
  
  obj <- avg_loglikelihood(atoms, weights, unique_elements, counts)
  
  iter <- 0
  if (verbose) {
    print(paste0("Initial average LL = ", obj))
  }
  
  while (iter < iter_max) {
    # Update atoms by discovering a new one
    atoms <- update_atoms_new(atoms, weights, counts, unique_elements, verbose)
    res_w <- get_mu_npmle_new(atoms, weights, unique_elements, counts/sum(counts))
    if (!res_w$success) {
      # SWITCH TO EM if FW failed
      weights <- get_mu_npmle_EM(atoms, weights, unique_elements, counts/sum(counts), EM_iter = 20000)
    } else {
      weights <- res_w$weights
    }

    # merge atoms that are too close to each other
    maw <- merge_atoms_weights(atoms,weights,atom_tol)
    atoms <- maw$merged_atoms; weights <- maw$merged_weights

    # Drop atoms with tiny weights
    mask <- weights >= weight_tol
    atoms <- atoms[mask]
    weights <- weights[mask]
    
    obj_new <- avg_loglikelihood(atoms, weights, unique_elements, counts)
    
    # Record this iteration's improvement before obj is updated below,
    # so we can test it against progress_tol further down
    improved <- obj_new - obj
    
    if (obj_new > obj) {
      atoms_best <- atoms
      weights_best <- weights
      obj <- obj_new
    }
    
    # check stopping criterion
    iter <- iter + 1
    if (verbose) {
      print(paste0("iteration ", iter, ", average LL = ", obj_new))
    }
    
    # Stop early once an iteration improves the objective by less than
    # progress_tol (i.e., the log-likelihood has plateaued)
    if (improved < progress_tol) break
    
  }
  
  return(list(atoms_best = atoms_best,
              weights_best = weights_best))
}

# ---------------------------------------------------------------------
# update_atoms_new: Add one new atom to the prior
#
# Searches a grid of 10 * max(unique_elements) points on [0, max(unique_elements)]
# and adds the point that maximizes the first-order condition (FOC_function).
#
# Adapted from Han et al. (2025): update_atoms_new
#
# Arguments:
#   - atoms, weights: current prior atoms and weights
#   - counts: frequency of each unique count
#   - unique_elements: the unique counts
#   - verbose: if TRUE, print the maximum FOC value
#
# Returns: sorted vector of atoms, including the new one (if it is not already present)
# ---------------------------------------------------------------------
update_atoms_new <- function(atoms, weights, counts, unique_elements, verbose = FALSE) {
  x <- seq(from = 0, to = max(unique_elements), length.out = (10 * max(unique_elements))) 
  y <- FOC_function(x, atoms, weights, counts, unique_elements)
  new_atom <- x[which.max(y)]
  
  if (verbose) {
    print(paste0("max FOC: ", max(y)))
  }
  
  if (!(new_atom %in% atoms)) {
    new_atoms <- c(atoms, new_atom)
  } else {
    new_atoms = atoms
  }
  return (sort(new_atoms))
}

# ---------------------------------------------------------------------
# FOC_function: First-order condition for adding an atom at each theta
#
# For each candidate theta, the derivative of the average log-likelihood in the
# direction of a point mass at theta (values above 1 mean adding it would help).
#
# Adapted from Han et al. (2025): FOC_function
#
# Arguments:
#   - theta: numeric vector of candidate atoms
#   - atoms, weights: current prior atoms and weights
#   - counts: frequency of each unique count
#   - unique_elements: the unique counts
#
# Returns: 1 x length(theta) matrix of FOC values
# ---------------------------------------------------------------------
FOC_function <- function(theta, atoms, weights, counts, unique_elements) {
  fitted_mixture <- mixture_density(atoms, weights, unique_elements)
  poisson_pmfs <- outer(unique_elements, theta, dpois)
  results <- (counts / (fitted_mixture + 1e-50)) %*% poisson_pmfs / sum(counts)
  return (results)
} 

# ---------------------------------------------------------------------
# mixture_density: Poisson mixture probability at each observation
#
# Adapted from Han et al. (2025): mixture_density
#
# Arguments:
#   - prior_atoms, prior_weights: prior atoms and weights
#   - obs: numeric vector of counts
#
# Returns: 1 x length(obs) matrix of mixture probabilities
# ---------------------------------------------------------------------
mixture_density <- function(prior_atoms, prior_weights, obs) {
  mixture_values <- prior_weights %*% t(outer(obs, prior_atoms, dpois))
  return (mixture_values)
}

# ---------------------------------------------------------------------
# get_mu_npmle_new: Optimize the prior weights for fixed atoms (L-BFGS-B)
#
# Maximizes the average log-likelihood over the weights with optim(), using
# settings that match the scipy defaults in Han et al.'s code.
#
# Adapted from Han et al. (2025): get_mu_npmle_new
#
# Arguments:
#   - lambdas: prior atoms (held fixed)
#   - mu0: starting weights (reset to uniform if the number of atoms changed)
#   - Xs: the unique counts
#   - Phat: empirical proportion of each unique count
#
# Returns: list with success (TRUE if optim converged) and weights (normalized to sum to 1)
# ---------------------------------------------------------------------
get_mu_npmle_new <- function(lambdas, mu0, Xs, Phat) {
  m <- length(lambdas)
  
  if (length(mu0) != m) {
    # Number of lambdas has changed, reinit mu0
    mu0 <- rep(1, m) / m
  }
  
  # Precompute the Poisson likelihood matrix once, outside target()/jac().
  # It depends only on Xs and lambdas, which are fixed for the whole optim()
  # call (only mu varies), so there is no need to rebuild it on every evaluation.
  #   M  = P(Xs | lambdas), dim (length(Xs) x m)   -- used by jac()
  #   Mt = t(M),            dim (m x length(Xs))   -- used by target()/jac()
  M  <- outer(Xs, lambdas, dpois)
  Mt <- t(M)
  
  # define target
  target <- function(mu) {
    # Negative average log-likelihood (small constants avoid log(0))
    mup <- mu + 1e-10
    ret <- log(mup %*% Mt + 1e-20) %*% matrix(Phat)
    return (-(ret - log(sum(mup))))
  }
  
  # define jac
  jac <- function(mu) {
    # Gradient of target() with respect to mu
    mup <- mu + 1e-10
    ret <- (Phat / (mup %*% Mt + 1e-20)) %*% M - (1 / sum(mup))
    return ( -ret)
  }
  
  
  result <- optim(fn = target,
                  par = mu0,
                  method = "L-BFGS-B",
                  gr = jac,
                  lower = rep(0, m),
                  upper = rep(Inf, m),
                  control = list(
                    pgtol = 1e-6,      # matches scipy gtol (from tol=1e-6)
                    factr = 1e7,       # matches scipy default ftol ≈ 2.22e-9
                    lmm   = 10,        # matches scipy maxcor=10
                    maxit = 15000      # matches scipy default maxiter
                  ))
  
  return(list(success = (result$convergence == 0),
              weights = result$par / sum(result$par)))
}

# ---------------------------------------------------------------------
# get_mu_npmle_EM: Optimize the prior weights for fixed atoms (EM)
#
# Fallback for when get_mu_npmle_new fails to converge.
#
# Adapted from Han et al. (2025): get_mu_npmle_EM
#
# Arguments:
#   - lambdas: prior atoms (held fixed)
#   - mu0: starting weights (reset to uniform if the number of atoms changed)
#   - Xs: the unique counts
#   - Phat: empirical proportion of each unique count
#   - EM_iter: maximum number of EM iterations
#   - tol: stop once no weight changes by more than this
#
# Returns: numeric vector of weights, normalized to sum to 1
# ---------------------------------------------------------------------
get_mu_npmle_EM <- function(lambdas, mu0, Xs, Phat, EM_iter = 20000, tol = 1e-10) {
  m <- length(lambdas)
  if (length(mu0) != m) mu0 <- rep(1, m) / m
  A <- likelihood_matrix(lambdas, Xs)        # (n_unique, m)
  Phat <- Phat / sum(Phat)
  mu <- mu0
  for (i in 1:EM_iter) {
    Amu <- as.vector(A %*% mu)
    mu_new <- as.vector(t(A) %*% (Phat / Amu)) * mu
    # Stop early once the weights have stopped changing
    converged <- max(abs(mu_new - mu)) < tol
    mu <- mu_new
    if (converged) break
  }
  mu / sum(mu)
}

# ---------------------------------------------------------------------
# merge_atoms_weights: Merge atoms that are too close together
#
# Assumes atoms are sorted. Each atom within atom_tol of the previous kept atom is
# merged into it: the weights are summed and the larger atom's position is kept.
#
# Adapted from Han et al. (2025): merge_atoms_weights
#
# Arguments:
#   - atoms: sorted vector of prior atoms
#   - weights: prior weights, in the same order as atoms
#   - atom_tol: atoms closer together than this are merged
#
# Returns: list with merged_atoms and merged_weights
# ---------------------------------------------------------------------
merge_atoms_weights <- function(atoms, weights, atom_tol = 1e-3) {
  merged_atoms <- atoms[1]
  merged_weights <- weights[1]
  
  if (length(atoms) > 1) {
    for (i in 2:length(atoms)) {
      if (atoms[i] - tail(merged_atoms, 1) < atom_tol) {
        # Combine the weights and update the position to the larger atom
        merged_weights[length(merged_weights)] <- merged_weights[length(merged_weights)] + weights[i]
        merged_atoms[length(merged_atoms)] <- atoms[i]
      } else {
        # Otherwise, keep the current atom and weight
        merged_atoms <- c(merged_atoms, atoms[i])
        merged_weights <- c(merged_weights, weights[i])
      }
    }
  }
  return(list(merged_atoms = merged_atoms,
              merged_weights = merged_weights))
}

# ---------------------------------------------------------------------
# avg_loglikelihood: Average log-likelihood of the observed counts under a Poisson mixture
#
# Adapted from Han et al. (2025): avg_loglikehood
#
# Arguments:
#   - atoms, weights: prior atoms and weights
#   - unique_elements: the unique counts
#   - counts: frequency of each unique count
#
# Returns: average log-likelihood (a 1 x 1 matrix)
# ---------------------------------------------------------------------
avg_loglikelihood <- function(atoms, weights, unique_elements, counts) {
  sample_size <- sum(counts)
  A <- likelihood_matrix(atoms, unique_elements)
  if (any(is.nan(A))) {
    stop("A contains NaN values")
  }
  obj <- matrix(counts, nrow = 1) %*% log(1e-99 + A %*% as.matrix(weights)) / sample_size
  return (obj)
}

# ---------------------------------------------------------------------
# likelihood_matrix: Poisson probabilities P(X = x | lambda) for every count and atom
#
# Adapted from Han et al. (2025): likelihood_matrix
#
# Arguments:
#   - atoms: prior atoms (Poisson rates)
#   - unique_elements: the unique counts
#
# Returns: length(unique_elements) x length(atoms) matrix
# ---------------------------------------------------------------------
likelihood_matrix <- function(atoms, unique_elements) {
  outer(unique_elements, atoms, dpois)
}

# ---------------------------------------------------------------------
# bayes_rule: Posterior mean E[lambda | X = x] under a discrete prior
#
# Used by estimate_NPMLE to turn the fitted prior into estimates.
#
# Adapted from Han et al. (2025): bayes_rule
#
# Arguments:
#   - prior_atoms, prior_weights: prior atoms and weights
#   - obs: numeric vector of observed counts
#
# Returns: numeric vector of posterior means, same length as obs
# ---------------------------------------------------------------------
bayes_rule <- function(prior_atoms, prior_weights, obs) {
  # Get unique observations
  unique_obs <- sort(unique(obs))
  # Indices of raw observations that map to unique observations
  inverse_indices <- match(obs, unique_obs)
  # Initialize Bayes estimate
  bayes_estimate <- rep(0, length(unique_obs))
  # Keep positive atoms only
  prior_atoms_pos <- prior_atoms[prior_atoms > 0]
  # Keep weights for positive atoms only
  prior_weights_pos <- prior_weights[prior_atoms > 0]
  # Loop over unique observations
  for (i in 1:length(unique_obs)) {
    # Unique observation at index i
    y <- unique_obs[i]
    # For zeros
    if (y == 0) {
      bayes_estimate[i] <- sum(prior_weights * exp(-prior_atoms) * prior_atoms) / sum(prior_weights * exp(-prior_atoms))
    } else {
      num_log <- -prior_atoms_pos + (y + 1) * log(prior_atoms_pos)
      denom_log <- -prior_atoms_pos + y * log(prior_atoms_pos)
      num_log_max <- max(num_log)
      bayes_estimate[i] <- sum(prior_weights_pos * exp(num_log - num_log_max)) / sum(prior_weights_pos * exp(denom_log - num_log_max))
    }
  }
  return(bayes_estimate[inverse_indices])
}
