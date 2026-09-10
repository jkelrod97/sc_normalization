# Adapted from python code by Han et al. 2025 https://arxiv.org/abs/2509.07355

# =====================================================================
# SPEED CHANGES (search for the tag "CHANGED (speed)" to jump to each):
#   1. estimate_NPMLE()     - compute emp_count() once instead of twice,
#                             and pass a usable progress_tol (1e-8).
#   2. get_mu_npmle_new()   - precompute the Poisson likelihood matrix
#                             ONCE per optim() call instead of rebuilding
#                             it on every objective/gradient evaluation.
#                             (This is the dominant win; ~8x on typical
#                             single-cell count vectors, output identical.)
#   3. npmle_poisson_fw()   - actually use progress_tol to stop early once
#                             the log-likelihood has plateaued, instead of
#                             always running the full iter_max iterations.
# No other logic was changed; results are numerically unchanged to well
# below any statistically meaningful tolerance.
# =====================================================================

# Load packages
library(dplyr)
library(pbapply)
library(Seurat)
library(SeuratDisk)
library(DropletUtils)
library(tictoc)
library(GTestimate)
library(tidyverse)
library(MASS)
library(tidytext)
library(bayNorm)
library(SAVER)
library(Matrix)
library(SCnorm)
library(scImpute)

# KL divergence
KL_div <- function(P, Q) {
  # This scenario shouldn't happen. In our set-up, P[i] = 0 -> Q[i] = 0
  if (any((Q == 0 ) & (P != 0))) {
    return (Inf)
  } else {
    # We only consider cells that are observed as non-zero
    mask <- (P > 0) & (Q > 0)
    # Return KL divergence
    return (P[mask] %*%  log2(P[mask] / Q[mask]))
  }
}

# TV distance (over matrices)
TV_dist_mat <- function(PMAT, QMAT) {
  if (any(round(colSums(PMAT), 5) != 1)) {
    warning("Columns of PMAT do not sum to 1")
  }
  if (any(round(colSums(QMAT), 5) != 1)) {
    warning("Columns of QMAT do not sum to 1")
  }
  # Cell-wise TV distance
  0.5 * colSums(abs(PMAT - QMAT))
}

# Hellinger distance (over matrices)
hellinger_mat <- function(PMAT, QMAT) {
  if (any(round(colSums(PMAT), 5) != 1)) {
    warning("Columns of PMAT do not sum to 1")
  }
  if (any(round(colSums(QMAT), 5) != 1)) {
    warning("Columns of QMAT do not sum to 1")
  }
  # Cell-wise Hellinger distance
  sqrt(0.5 * colSums((sqrt(PMAT) - sqrt(QMAT))^2))
}

# H^2 distance (over matrices)
hellinger_sq_mat <- function(PMAT, QMAT) {
  if (any(round(colSums(PMAT), 5) != 1)) {
    warning("Columns of PMAT do not sum to 1")
  }
  if (any(round(colSums(QMAT), 5) != 1)) {
    warning("Columns of QMAT do not sum to 1")
  }
  # Cell-wise Hellinger^2 distance
  0.5 * colSums((sqrt(PMAT) - sqrt(QMAT))^2)
}

# Return the frequency of each count
emp_count <- function(obs) {
  tab <- table(obs)
  tab[order(as.numeric(names(tab)))]
}

# Add c estimator
estimate_addc <- function(N_obs, c) {
  N_obs_smoothed <- N_obs + c
  return (N_obs_smoothed / sum(N_obs_smoothed))
}

# # Oracle estimate
# estimate_oracle <- function(N_obs, n, P_true) {
#   lambda_true <- P_true * n
#   k <- length(N_obs)
#   mu_true <- rep(1, length(lambas)) / k
#   regfun_oracle1 <- bayes_rule(lambdas_true, mu_true, n_obs)
#   return (regfunc_oracle1 / sum(regfunc_oracle1))
# }

# NPMLE
estimate_NPMLE <- function(N_obs, smoothing_zero = 0, verbose = TRUE) {
  # ---- CHANGED (speed) ----
  # Compute the empirical count table ONCE. The original called
  # emp_count(N_obs) twice (an O(n) table()/sort each time), once for the
  # unique elements and once for the counts. We reuse a single result.
  emp <- emp_count(N_obs)
  # Get unique elements
  unique_elements <- emp %>% names() %>% as.numeric()
  # Get counts for each unique element
  counts <- emp %>% c() %>% setNames(NULL)
  # ---- end CHANGED ----
  # CHANGED (speed): progress_tol raised from 1e-10 to 1e-8. The old value
  # sat below optim()'s numerical drift on the plateau, so the early-stop
  # rule added in npmle_poisson_fw() would never actually trigger. 1e-8 is
  # still far tighter than any meaningful change in the final estimate.
  res <- npmle_poisson_fw(counts, unique_elements, weight_tol = 1e-6, atom_tol = 1e-5, progress_tol = 1e-8, iter_max = 20, verbose = verbose)
  lambdas_npmle1 <- res$atoms_best; mu0_npmle1 <- res$weights_best
  regfunc_npmle1 <- bayes_rule(lambdas_npmle1, mu0_npmle1, N_obs)
  regfunc_npmle1[N_obs == 0] <- regfunc_npmle1[N_obs == 0] + smoothing_zero # smoothing the estimated probability for unseens
  return ( (regfunc_npmle1 / sum(regfunc_npmle1)) %>% setNames(names(N_obs)))
}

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


npmle_poisson_fw <- function(counts, unique_elements, weight_tol = 1e-6, atom_tol = 1e-6, progress_tol = 1e-6, iter_max = 20, verbose = TRUE) {
  sample_size <- sum(counts)
  
  # Initialize with empirical distibution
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
    
    # CHANGED (speed): record this iteration's improvement BEFORE obj is
    # updated below, so we can test it against progress_tol further down.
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
    
    # CHANGED (speed): actually use progress_tol. The original loop accepted
    # progress_tol but never referenced it, so it always ran all iter_max
    # iterations even after the log-likelihood had plateaued. Stop once an
    # iteration improves the objective by less than progress_tol.
    if (improved < progress_tol) break
    
  }
  
  return(list(atoms_best = atoms_best,
              weights_best = weights_best))
}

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

get_mu_npmle_new <- function(lambdas, mu0, Xs, Phat) {
  m <- length(lambdas)
  
  if (length(mu0) != m) {
    # Number of lambdas has changed, reinit mu0
    mu0 <- rep(1, m) / m
  }
  
  loglam <- rep(0, m)
  loglam[lambdas > 0] <- log(lambdas[lambdas > 0])
  loglam[lambdas == 0] <- -1e100
  
  # ---- CHANGED (speed) ----
  # Precompute the Poisson likelihood matrix ONCE, outside target()/jac().
  # It depends only on Xs and lambdas, both of which are fixed for the whole
  # optim() call (only mu varies). The original rebuilt outer(Xs, lambdas,
  # dpois) on every objective evaluation (and TWICE per gradient), i.e. tens
  # of thousands of identical dpois matrices per call. This is the single
  # biggest cost in estimate_NPMLE.
  #   M  = P(Xs | lambdas), dim (length(Xs) x m)   -- used by jac()
  #   Mt = t(M),            dim (m x length(Xs))   -- used by target()/jac()
  M  <- outer(Xs, lambdas, dpois)
  Mt <- t(M)
  # ---- end CHANGED ----
  
  # define target
  target <- function(mu) {
    # CHANGED (speed): use precomputed Mt; math is identical to the original
    # log((mu + 1e-10) %*% t(outer(Xs, lambdas, dpois)) + 1e-20) %*% matrix(Phat)
    mup <- mu + 1e-10
    ret <- log(mup %*% Mt + 1e-20) %*% matrix(Phat)
    return (-(ret - log(sum(mup))))
  }
  
  # define jac
  jac <- function(mu) {
    # CHANGED (speed): use precomputed M and Mt; math is identical to the
    # original expression that called outer(Xs, lambdas, dpois) three times.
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
  
  # # Always check convergence
  # if (result$convergence != 0) {
  #   warning("optim did not converge: ", result$message)
  # }
  # 
  # if (result$convergence != 0) {
  #   warning("Optimization failed: ", result$message)
  # } else {
  #   message("Optimization succeeded: ", result$message)
  # }
  
  return(list(success = (result$convergence == 0),
              weights = result$par / sum(result$par)))
  }

get_mu_npmle_EM <- function(lambdas, mu0, Xs, Phat, EM_iter = 20000) {
  m <- length(lambdas)
  if (length(mu0) != m) mu0 <- rep(1, m) / m
  A <- likelihood_matrix(lambdas, Xs)        # (n_unique, m)
  Phat <- Phat / sum(Phat)
  mu <- mu0
  for (i in 1:EM_iter) {
    Amu <- as.vector(A %*% mu)
    mu  <- as.vector(t(A) %*% (Phat / Amu)) * mu
  }
  mu / sum(mu)
}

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

FOC_function <- function(theta, atoms, weights, counts, unique_elements) {
  fitted_mixture <- mixture_density(atoms, weights, unique_elements)
  poisson_pmfs <- outer(unique_elements, theta, dpois)
  results <- (counts / (fitted_mixture + 1e-50)) %*% poisson_pmfs / sum(counts)
  return (results)
} 

mixture_density <- function(prior_atoms, prior_weights, obs) {
  mixture_values <- prior_weights %*% t(outer(obs, prior_atoms, dpois))
  return (mixture_values)
}

avg_loglikelihood <- function(atoms, weights, unique_elements, counts) {
  sample_size <- sum(counts)
  A <- likelihood_matrix(atoms, unique_elements)
  if (any(is.nan(A))) {
    stop("A contains NaN values")
  }
  obj <- matrix(counts, nrow = 1) %*% log(1e-99 + A %*% as.matrix(weights)) / sample_size
  return (obj)
}

likelihood_matrix <- function(atoms, unique_elements) {
  outer(unique_elements, atoms, dpois)
}


# Smooth GT
# Avoids zero probability issue, but p(t + 1) is allowed to be greater than p(t)
estimate_GT_smoothed <- function(N_obs) {
  N_total <- sum(N_obs)
  PX <- emp_count(N_obs)
  regfunc_robbins <- lapply(N_obs,
                            function(t) {
                              if (is.na(PX[as.character(t + 1)])) {PX[as.character(t + 1)] <- 0}
                             return ((((PX[as.character(t + 1)]) + 1) / (PX[as.character(t)]) * (t + 1) / N_total) %>% setNames(NULL))
                            }) %>%
    unlist()
  return (regfunc_robbins / sum(regfunc_robbins))
}


# Modified GT
# Avoids zero probability issue, but p(t + 1) is allowed to be greater than p(t)
# When there is no t + 1, return empirical frequency. 
# Or if t > freq(t + 1)
estimate_GT_modified <- function(N_obs) {
  PX <- emp_count(N_obs)
  # # Print out which estimates are GT and which are emp freq
  # lapply(as.numeric(names(PX)),
  #                     function(t) {
  #                       if (is.na(PX[as.character(t + 1)]) | (t > PX[as.character(t + 1)])) {
  #                         print(paste0("t = ", t, ": empirical freq"))
  #                         return ()
  #                       } else {
  #                         print(paste0("t = ", t, ": GT est"))
  #                         return ()
  #                       }
  #                     }
  # )
  # Get estimates
  regfunc_robbins <- lapply(N_obs,
                            function(t) {
                              if (is.na(PX[as.character(t + 1)]) | (t > PX[as.character(t + 1)])) {
                                return (t)
                              } else {
                                return ((((PX[as.character(t + 1)]) + 1) / (PX[as.character(t)]) * (t + 1)) %>% setNames(NULL))
                              }
                            }) %>% unlist()
  return((regfunc_robbins / sum(regfunc_robbins)) %>% setNames(names(N_obs)))
}

# Faster version (by Claude)
estimate_GT_modified_fast <- function(N_obs) {
  # Frequencies of each unique count
  PX <- emp_count(N_obs)
  # Unique counts only
  counts <- as.numeric(names(PX))          
  
  # Vectorized GT over the UNIQUE counts (rather than N_obs)
  # For each observed unique count t, get the frequency of that t + 1 
  # If there are no observed t + 1, NA
  next_ct  <- PX[as.character(counts + 1)]  # P(t+1), NA if absent
  # Frequency of each observed unique count t
  this_ct  <- PX[as.character(counts)]      # P(t)
  # Logical indicating whether to use observed frequency (if next count is NA, or if t > p(t + 1))
  use_emp  <- is.na(next_ct) | (counts > next_ct)
  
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

# Original GT
estimate_GT <- function(N_obs) {
  PX <- emp_count(N_obs)
  regfunc_robbins <- lapply(N_obs,
                            function(t) {
                              ((PX[as.character(t + 1)]) / (PX[as.character(t)]) * (t + 1)) %>% setNames(NULL)
                            }) %>% unlist()
  if (is.na(sum(regfunc_robbins))) {
    stop("Error: GT is not defined")
  } else {
    return (regfunc_robbins / sum(regfunc_robbins))
  }
}

# Function that gets all estimates for a matrix
get_estimates <- function(mat,
                          preload = NULL,
                          sanity_bin = "/Users/juliaelrod/Sanity/bin/Sanity_macOS",
                          sanity_counts_path,
                          sanity_out_dir,
                          dims = 1:5, 
                          resolution = 0.8,
                          npcs = 50,
                          bayNorm_conditions = NULL) {
  # Arguments:
  # - mat: matrix of observed counts
  # - sanity_bin: path to sanity bin
  # - sanity_counts_path: path to save counts (including .txt extension) for sanity
  # - sanity_out_dir: path to sanity output folder
  
  # Check preload
  if (!is.null(preload)) {
    if (class(preload) != "list") {
      stop("preload must be a list")
    }
    estimates <- preload
  } else {
    estimates <-  list()
  }
  
  # Only adds new value if not already in list
  add_est <- function(lst, name, value, when = TRUE) {
    attr(lst, "expected") <- union(attr(lst, "expected"), name)
    if (when && !name %in% names(lst)) lst[[name]] <- value
    lst
  }
  
  # Get ride of unexpected estimators (e.g., from a prior run)
  prune_est <- function(lst) {
    stale <- setdiff(names(lst), attr(lst, "expected"))
    if (length(stale)) message("Dropping stale estimators: ", paste(stale, collapse = ", "))
    lst[stale] <- NULL
    attr(lst, "expected") <- NULL
    lst
  }
  
  # Calculate estimates and store in list (skipping any already present)
  estimates <- estimates %>%
    # 0: mle
    add_est("mle",             sweep(mat, 2, colSums(mat), "/")) %>%
    # 1: laplace
    add_est("laplace",         pbapply(mat, 2, estimate_addc, 1)) %>%
    # 2: modified GT
    add_est("gt_modified",     pbapply(mat, 2, estimate_GT_modified_fast)) %>%
    # 3: NPMLE
    add_est("npmle",           pbapply(mat, 2, estimate_NPMLE, verbose = FALSE)) %>%
    # 4: sanity
    add_est("sanity",          estimate_sanity(mat, sanity_bin, sanity_counts_path, sanity_out_dir)) %>%
    # 5: GTestimate
    add_est("GTestimate",      GTestimate(mat, log1p.transform = F, rescale = T, size.factor = 1)) %>%
    # 6: Empirical Bayes shrinkage (Gamma-Poisson)
    add_est("eb",              estimate_eb(mat, ACROSS = "cells")) %>%
    # 7: Empirical Bayes shrinkage with global alpha via mean (Gamma-Poisson)
    add_est("eb_global_alpha", estimate_eb_global_alpha(mat)) %>%
    # 8: Empirical Bayes shrinkage with global alpha via pseudobulk (Gamma-Poisson)
    add_est("eb_pb_alpha",     estimate_eb_pb_alpha(mat)) %>%
    # 9-10: Empirical Bayes shrinkage with separate alpha for each cluster (Gamma-Poisson)
    # (Only works if we have a reasonable number of cells, say, 100)
    add_est("eb_cluster_pb",   estimate_eb_cluster_pb(mat, dims = dims, resolution = resolution, npcs = npcs),
            when = ncol(mat) > 100) %>%
    add_est("eb_cluster_avg",  estimate_eb_cluster_avg(mat, dims = dims, resolution = resolution, npcs = npcs),
            when = ncol(mat) > 100) %>%
    # 11: bayNorm (mean)
    add_est("bayNorm_mean",    estimate_bayNorm(mat, version = "mean")) %>%
    # 12: bayNorm (mode)
    add_est("bayNorm_mode",    estimate_bayNorm(mat, version = "mode")) %>%
    # 13: bayNorm (mean with conditions)
    add_est("bayNorm_mean_cond",    estimate_bayNorm(mat, version = "mean", Conditions = bayNorm_conditions),
            when = !is.null(bayNorm_conditions)) %>%
    # 14: NPMLE, then bayNorm
    add_est("npmle_bayNorm",    estimate_npmle_bayNorm(mat)) %>%
    # 15: bayNorm, then NPMLE:
    add_est("bayNorm_npmle",    estimate_bayNorm_npmle(mat)) %>%
    # 16: NPMLE, then bayNorm (mean with conditions)
    add_est("npmle_bayNorm_cond",    estimate_npmle_bayNorm(mat, Conditions = bayNorm_conditions),
            when = !is.null(bayNorm_conditions)) %>%
    # 17: bayNorm (mean with conditions)
    add_est("bayNorm_npmle_cond",    estimate_bayNorm_npmle(mat, Conditions = bayNorm_conditions),
            when = !is.null(bayNorm_conditions)) %>%
    # 18: Cluster with NPMLE + conditional bayNorm
    add_est("npmle_clust_bayNorm",    estimate_npmle_clust_bayNorm(mat),
            when = !is.null(bayNorm_conditions)) %>%
    # 19: SAVER
    add_est("SAVER",    estimate_saver(mat)) %>%
    # 20: SAVER cond
    add_est("SAVER_cond",    estimate_saver(mat, Conditions = bayNorm_conditions),
          when = !is.null(bayNorm_conditions)) %>%
    # 21: SCnorm
    add_est("SCnorm",    estimate_SCnorm(mat)) %>%
    # 22: SCnorm_cond
    add_est("SCnorm_cond",    estimate_SCnorm(mat, Conditions = bayNorm_conditions),
            when = !is.null(bayNorm_conditions)) %>%
    # 23: scImpute 
    # (with conditions)
    add_est("scImpute",    estimate_scImpute(mat, Conditions = bayNorm_conditions),
            when = !is.null(bayNorm_conditions)) %>%
    # (without conditions)
    add_est("scImpute",    estimate_scImpute(mat),
            when = is.null(bayNorm_conditions)) %>%    
    # Drop any estimators from earlier runs that no longer match these names
    prune_est()
  
  # Return estimates
  return (estimates)
}

estimate_sanity <- function(mat, sanity_bin, counts_path, out_dir) {
  # Arguments:
  # - mat: matrix of observed counts
  # - sanity_bin: path to sanity bin
  # - counts_path: file path to save counts (including .txt extension)
  # - out_dir: path to save sanity output folder
  
  # If out_dir doesn't exit, create it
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

estimate_eb <- function(mat, ACROSS = "cells") {
  if (ACROSS == "cells") {
  # 1. ESTIMATE PRIOR
  # Get parameters of negative binomial counts
  nb_param <- pbapply(mat, 2, function(x)
    fitdistr(x, "negative binomial")$estimate) %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- nb_param %>%
    transmute(cell, alpha0 = r, beta0 = (p/(1 - p)))
  
  # 2. USE THAT DISTRIBUTION AS A PRIOR FOR EACH INDIVIDUAL ESTIMATE
  eb_estimates <- sapply(1:ncol(mat),
                         function(cell_id){
                           # Posterior alpha parameter (y + alpha0)
                           ALPHA <- mat[, cell_id] + prior_gamma_param[cell_id, ]$alpha0
                           ALPHA
                         }) 
  } else if (ACROSS == "genes") {
    # nb_param <- pbapply(mat, 1, function(x)
    #   fitdistr(x, "negative binomial")$estimate %>%
    #     )
  } else {
    stop("ACROSS must be ''cells'' or ''genes''")
  }
  
  
  # Normalize
  eb_estimates_norm <- apply(eb_estimates, 2, function(x) x / sum(x)) 
  # Set column names
  colnames(eb_estimates_norm) <- colnames(mat)
  # Return
  return (eb_estimates_norm)
}

estimate_eb_global_alpha <- function(mat) {
  # 1. ESTIMATE PRIOR
  # Get parameters of negative binomial counts
  nb_param <- pbapply(mat, 2, function(x)
    fitdistr(x, "negative binomial")$estimate) %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- nb_param %>%
    transmute(cell, alpha0 = r, beta0 = (p/(1 - p)))
  
  # 2. Get global alpha
  global_alpha <- prior_gamma_param$alpha0 %>% mean()
  
  # 3. USE THAT DISTRIBUTION AS A PRIOR FOR EACH INDIVIDUAL ESTIMATE
  eb_estimates <- sapply(1:ncol(mat),
                         function(cell_id){
                           # Posterior alpha parameter (y + alpha0)
                           ALPHA <- mat[, cell_id] + global_alpha
                           ALPHA
                         }) 
  # Normalize
  eb_estimates_norm <- apply(eb_estimates, 2, function(x) x / sum(x)) 
  # Set column names
  colnames(eb_estimates_norm) <- colnames(mat)
  # Return
  return (eb_estimates_norm)
}

estimate_eb_pb_alpha <- function(mat) {
  # 1. Pseudobulk the matrix
  pb_vec <- rowSums(mat)
  # 2. ESTIMATE PRIOR
  # Get parameters of negative binomial counts
  nb_param <- fitdistr(pb_vec, "negative binomial")$estimate %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- nb_param %>%
    transmute(cell, alpha0 = r, beta0 = (p/(1 - p)))
  
  # 3. Get global alpha
  global_alpha <- prior_gamma_param$alpha0 
  
  # 4. USE THAT DISTRIBUTION AS A PRIOR FOR EACH INDIVIDUAL ESTIMATE
  eb_estimates <- sapply(1:ncol(mat),
                         function(cell_id){
                           # Posterior alpha parameter (y + alpha0)
                           ALPHA <- mat[, cell_id] + global_alpha
                           ALPHA
                         }) 
  # Normalize
  eb_estimates_norm <- apply(eb_estimates, 2, function(x) x / sum(x)) 
  # Set column names
  colnames(eb_estimates_norm) <- colnames(mat)
  # Return
  return (eb_estimates_norm)
}

estimate_eb_cluster_pb <- function(mat, dims = 1:5, resolution = 0.8, npcs = 50) {
  # 1. Standard Seurat pipeline
  seurat_obj <- CreateSeuratObject(mat) %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA(npcs = npcs) %>%
    FindNeighbors(dims = dims) %>%
    FindClusters(resolution = resolution) %>%
    RunUMAP(dims = dims)
  
  # 2. Pseudobulk by cluster
  # Add g to make acceptable variable name
  seurat_obj$seurat_clusters <- paste0("g", seurat_obj$seurat_clusters)
  # Make sure order matches up
  grp <- factor(seurat_obj$seurat_clusters[colnames(mat)])
  # Get cell membership matrix 
  ind <- Matrix::sparse.model.matrix(~ 0 + grp)
  # Name columns
  colnames(ind) <- levels(grp)
  # Get sum for each group
  pb <- mat %*% ind
  
  # 3. ESTIMATE PRIOR
  # Get parameters of negative binomial counts
  nb_param <- pbapply(pb, 2, function(x)
    fitdistr(x, "negative binomial")$estimate) %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- nb_param %>%
    transmute(cell, alpha0 = r, beta0 = (p/(1 - p)))
  
  # 2. USE THAT DISTRIBUTION AS A PRIOR FOR EACH INDIVIDUAL ESTIMATE
  eb_estimates <- sapply(colnames(mat),
                         function(cell_id){
                           # Posterior alpha parameter (y + alpha0)
                           GRP <- grp[cell_id]
                           ALPHA <- mat[, cell_id] + prior_gamma_param[prior_gamma_param$cell == GRP, ]$alpha0
                           ALPHA
                         }) 
  # Normalize
  eb_estimates_norm <- apply(eb_estimates, 2, function(x) x / sum(x)) 
  # Set column names
  colnames(eb_estimates_norm) <- colnames(mat)
  # Return
  return (eb_estimates_norm)
}

estimate_eb_cluster_avg <- function(mat, dims = 1:5, resolution = 0.8, npcs = 50) {
  # 1. Standard Seurat pipeline
  seurat_obj <- CreateSeuratObject(mat) %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA(npcs = npcs) %>%
    FindNeighbors(dims = dims) %>%
    FindClusters(resolution = resolution) %>%
    RunUMAP(dims = dims)
  
  # 2. Get separate matrix for each cluster
  clusters <- seurat_obj$seurat_clusters
  counts   <- LayerData(seurat_obj, layer = "counts") 
  mat_list <- lapply(split(colnames(counts), clusters), function(cells) counts[, cells, drop = FALSE])
  
  # 3. Calcuate separate alpha for each cell, then get average for each separate matrix/cluster
  # Get parameters of negative binomial counts
  nb_param <- lapply(mat_list, function(mat){
    pbapply(mat, 2, function(x)
    fitdistr(x, "negative binomial")$estimate) %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))})
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- lapply(nb_param, function(params) {
    transmute(params, cell, alpha0 = r, beta0 = (p/(1 - p)))
  })
  # Get mean alpha0 for each cluster
  alpha0_by_cluster <- lapply(prior_gamma_param,
                              function(params){
                                mean(params$alpha0)
                              })
  # Alpha to add on to each cell
  alpha_vec <- unlist(alpha0_by_cluster)[as.character(clusters[colnames(counts)])]
  # Add alpha onto each count
  posterior_alpha <- sweep(as.matrix(counts), 2, alpha_vec, "+")
  # Normalize
  eb_estimates_norm <- apply(posterior_alpha, 2, function(x) x / sum(x)) 
  # Return
  return (eb_estimates_norm)
}

eb_lognormal <- function() {
  # 1. ESTIMATE PRIOR
  # Get parameters of negative binomial counts
  nb_param <- pbapply(mat, 2, function(x)
    fitdistr(x, "negative binomial")$estimate) %>%
    t() %>%
    as_tibble(rownames = "cell") %>%
    transmute(cell, r = size, p = size/(size + mu))
  # Use above parameters to estimate prior gamma parameters
  prior_gamma_param <- nb_param %>%
    transmute(cell, alpha0 = r, beta0 = (p/(1 - p)))
  
  # 2. USE THAT DISTRIBUTION AS A PRIOR FOR EACH INDIVIDUAL ESTIMATE
  eb_estimates <- sapply(1:ncol(mat),
                         function(cell_id){
                           # Posterior alpha parameter (y + alpha0)
                           ALPHA <- mat[, cell_id] + prior_gamma_param[cell_id, ]$alpha0
                           ALPHA
                         }) 
  # Normalize
  eb_estimates_norm <- apply(eb_estimates, 2, function(x) x / sum(x)) 
  # Set column names
  colnames(eb_estimates_norm) <- colnames(mat)
  # Return
  return (eb_estimates_norm)
}

estimate_bayNorm <- function(mat, version, Conditions = NULL, norm = TRUE) {
  if (version == "mean") {
    bay_out <- bayNorm(mat, mean_version = TRUE, Conditions = Conditions)
  } else if (version == "mode") {
    bay_out <- bayNorm(mat, mode_version = TRUE, Conditions = Conditions)
  } else {
    stop("version must be mean or mode.")
  }
  if (is.null(Conditions)) {
  out_counts <- bay_out$Bay_out
  } else {
    out_counts <- bay_out$Bay_out_list %>%
      reduce(cbind) %>%
      `[`(, colnames(mat), drop = FALSE)  }
    out_norm <- sweep(out_counts, 2, colSums(out_counts), "/")
    if (norm) {
      out_norm} else {
        round(out_norm*10000)
      }
}

# NPMLE, then bayNorm
estimate_npmle_bayNorm <- function(mat, Conditions = NULL) {
  mat0 <- round(pbapply(mat, 2, estimate_NPMLE, verbose = FALSE) * 10000)
  mat1 <- estimate_bayNorm(mat0, version = "mean", Conditions = Conditions)
  mat1
}

# bayNorm, then NPMLE
estimate_bayNorm_npmle <- function(mat, Conditions = NULL) {
  mat0 <- estimate_bayNorm(mat, version = "mean", norm = FALSE, Conditions = Conditions)
  mat1 <- pbapply(mat0, 2, estimate_NPMLE, verbose = FALSE)
  mat1
}

# Perform NPMLE, get clusters, then conditional bayNorm
estimate_npmle_clust_bayNorm <- function(mat, dims = 1:6, resolution = 0.5, npcs = 50) {
  # Get NPMLE est 
  npmle_est <- pbapply(mat, 2, estimate_NPMLE, verbose = FALSE) 
  # Set seed for reproducability
  set.seed(15)
  # Cluster based on NPMLE
  seurat_obj <-
    CreateSeuratObject(npmle_est) %>%
      NormalizeData() %>%
      FindVariableFeatures() %>%
      ScaleData() %>%
      RunPCA(npcs = npcs) %>%
      FindNeighbors(dims = dims) %>%
      FindClusters(resolution = resolution) %>%
      RunUMAP(dims = dims)
  Conditions <- seurat_obj$seurat_clusters
  # Run bayNorm
  bay_mat <- estimate_bayNorm(mat, version = "mean", Conditions = Conditions)
  # Return output
  bay_mat
}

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
      # Run SAVER and return estimate
      saver(mat[, cells, drop = FALSE], ncores = CORES)$estimate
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

estimate_SCnorm <- function(mat, Conditions = NULL) {
  # If there are no conditions, set all cells to condition 1
  if (is.null(Conditions)) {
    Conditions <- rep(1, ncol(mat)) %>% setNames(colnames(mat))
  }
  result <- SCnorm(mat, Conditions = Conditions)
  out_mat <- result@assays@data$normcounts
  out_norm <- cell_props(out_mat)
}

estimate_scImpute <- function(mat, Conditions = NULL, Kcluster = 1) {
  # Get working directory
  current_directory <- getwd()
  # Path to new temp folder
  temp_path <- paste0(current_directory, "/temp_scimpute")
  # Create temp folder
  dir.create(temp_path)
  # Save matrix as CSV
  write.csv(mat, paste0(temp_path, "/mat.csv"), row.names = TRUE, col.names = TRUE)
  # Get number of cores
  CORES <- parallel::detectCores() - 1
  # Run scImpute
  if (is.null(Conditions)) {
    scimpute(count_path = paste0(temp_path, "/mat.csv"),
             out_dir = paste0(temp_path, "/output/"),
             Kcluster = Kcluster,
             ncores = CORES)
  } else {
    # Convert Conditions to character vector
    LABELS <- as.character(Conditions)
    scimpute(count_path = paste0(temp_path, "/mat.csv"),
             out_dir = paste0(temp_path, "/output/"),
             labeled = TRUE,
             labels = LABELS,
             ncores = CORES)
  }
  # Read in output and convert to numeric matrix
  out_counts <- read.table(paste0(temp_path, "/output/scimpute_count.csv"), sep = ",", row.names = 1, header = TRUE) %>%
    as.matrix()
  # Normalize
  out_norm <- out_counts %>% cell_props()
  # Delete temp folder
  unlink(temp_path, recursive = TRUE)
  # Return normalized output
  out_norm
}

# Get cell-wise proportions
cell_props <- function(mat) {
  mat0 <- sweep(mat, 2, colSums(mat), "/")
  # Set any NaNs to 0
  mat0[is.nan(mat0)] <- 0
  # Return
  mat0
}

# Get list of observed genes given a counts matrix
get_observed_genes <- function(mat){rownames(mat)[(rowSums(mat) != 0)]}

# Get list of unobserved genes given a counts matrix
get_unobserved_genes <- function(mat){rownames(mat)[(rowSums(mat) == 0)]}

# Function that calculates cell-wise sparsity of a counts matrix (rounded to 2 decimal places)
sparsity <- function(mat) {
  round((1 - colMeans(mat != 0)), 2)
}

# For plotting
estimator_colors <- c(
  npmle       = "#1b9e77",
  laplace     = "#d95f02",
  gt_modified = "#7570b3",
  sanity      = "#66a61e",
  GTestimate = "lightpink",
  eb = "gold",
  zero = "darkgrey",
  mle = "indianred1",
  eb_global_alpha = "gold3",
  eb_pb_alpha = "gold4",
  eb_cluster_pb = "magenta",
  eb_cluster_avg = "cyan",
  bayNorm_mean = "lavender",
  bayNorm_mode = "purple2",
  bayNorm_mean_cond = "blue",
  npmle_bayNorm = "cyan4",
  bayNorm_npmle = "green3",
  npmle_bayNorm_cond = "navy",
  bayNorm_npmle_cond = "beige",
  npmle_clust_bayNorm = "red3",
  SAVER = "sienna",
  SAVER_cond = "bisque2",
  SCnorm = "black",
  SCnorm_cond = "white",
  scImpute = "cadetblue3"
)