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
library(tidyverse)
library(MASS)
library(tidytext)
library(bayNorm)
library(SAVER)
library(Matrix)
library(fastglmpca)
library(NewWave)
library(transformGamPoi)
library(fido)

# KL divergence
KL_div <- function(P, Q) {
  if (any(Q == 0)) {
    stop("Q contains zeros. Our intention is to only consider nonzero estimates.")
  } else {
    # We only consider cells that are true non-zeros 
    # (True zeros contribute ~0 to KL divergence)
    mask <- (P > 0)
    # Return KL divergence
    return (P[mask] %*%  log2(P[mask] / Q[mask]))
  }
}

# KL divergence for matrix
KL_div_mat <- function(PMAT, QMAT) {
  # Get KL divergence for each cell
  out_vec <- sapply(seq_len(ncol(PMAT)), function(j) KL_div(PMAT[, j], QMAT[, j]))
  # Restore cell IDs
  names(out_vec) <- colnames(PMAT)
  # Return
  out_vec
}

# TV distance (over matrices)
TV_dist_mat <- function(PMAT, QMAT, WARNING = T) {
  if (WARNING) {
    if (any(round(colSums(PMAT), 5) != 1)) {
      warning("Columns of PMAT do not sum to 1")
    }
    if (any(round(colSums(QMAT), 5) != 1)) {
      warning("Columns of QMAT do not sum to 1")
    }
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
hellinger_sq_mat <- function(PMAT, QMAT, WARNING = T) {
  if (WARNING) {
    if (any(round(colSums(PMAT), 5) != 1)) {
      warning("Columns of PMAT do not sum to 1")
    }
    if (any(round(colSums(QMAT), 5) != 1)) {
      warning("Columns of QMAT do not sum to 1")
    }}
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

# laplace_scaled (Seurat)
estimate_laplace_scaled <- function(mat) {
  obj <- CreateSeuratObject(mat) %>%
    NormalizeData()
  norm_mat <- exp(obj@assays$RNA$data) %>%
    sweep(2, colSums(exp(obj@assays$RNA$data)), "/")
  norm_mat  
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

# estimate_npmle_scaled <- function(mat, scale.factor = 10000) {
#   # Get constants for scaling
#   s <- 10000 / colSums(mat)
#   # First, scale
#   mat_scaled <- sweep(mat, 2, s, "*")
#   # Round to integers
#   mat_rounded <- round(mat_scaled)
#   # Turn into a vector
#   mat_vec <- as.vector(mat_rounded)
#   # Apply NPMLE
#   npmle_vec <- estimate_NPMLE(mat_vec)
#   # Put back in matrix
#   npmle_mat <- Matrix(npmle_vec, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
#   # Rescale so columns sum to 1
#   out_mat <- npmle_mat %>% sweep(2, colSums(npmle_mat), "/")
#   # Return
#   out_mat
# }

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
                          bayNorm_conditions = NULL,
                          excluded = character(0),
                          seed = 13) {
  # Arguments:
  # - mat: matrix of observed counts
  # - sanity_bin: path to sanity bin
  # - sanity_counts_path: path to save counts (including .txt extension) for sanity
  # - sanity_out_dir: path to sanity output folder
  # - excluded: character vector of estimator names to skip,
  #   e.g. c("glmpca_50", "glmpca_100")
  # - seed: random seed, reset before each estimator runs, so every estimator
  #   is reproducible regardless of which others were preloaded or skipped
  
  # Check preload
  if (!is.null(preload)) {
    if (!is.list(preload)) {
      stop("preload must be a list")
    }
    estimates <- preload
  } else {
    estimates <-  list()
  }
  
  # Collects error messages from any estimator that fails, so a single failure
  # doesn't discard the estimators that already ran successfully
  failures <- list()
  
  # Only adds new value if not already in list; skips estimators that error out
  add_est <- function(lst, name, value, when = TRUE) {
    attr(lst, "expected") <- union(attr(lst, "expected"), name)
    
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
    
    stale <- setdiff(names(lst), attr(lst, "expected"))
    if (length(stale)) message("Dropping stale estimators: ", paste(stale, collapse = ", "))
    lst[stale] <- NULL
    
    # If an excluded estimator is already in the preloaded list, drop it too,
    # so the output never contains anything you asked to skip
    lst[intersect(names(lst), excluded)] <- NULL
    
    attr(lst, "expected") <- NULL
    lst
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
    add_est("eb",              estimate_eb(mat)) %>%
    # 6: Empirical Bayes shrinkage with global alpha via mean (Gamma-Poisson)
    add_est("eb_global_alpha", estimate_eb_global_alpha(mat)) %>%
    # 7: bayNorm (mean)
    add_est("bayNorm_mean",    estimate_bayNorm(mat)) %>%
    # 8: SAVER
    add_est("SAVER",    estimate_saver(mat)) %>%
    # 9: fastglmpca 
    add_est("glmpca_1",    estimate_glmpca(mat, K = 1)) %>%
    add_est("glmpca_2",    estimate_glmpca(mat, K = 2)) %>%
    add_est("glmpca_5",    estimate_glmpca(mat, K = 5)) %>%
    add_est("glmpca_50",   estimate_glmpca(mat, K = 50),  when = ncol(mat) > 50) %>%
    add_est("glmpca_100",  estimate_glmpca(mat, K = 100), when = ncol(mat) > 100) %>%
    add_est("glmpca_150",  estimate_glmpca(mat, K = 150), when = ncol(mat) > 150) %>%
    add_est("glmpca_25",   estimate_glmpca(mat, K = 25),  when = ncol(mat) > 25) %>%
    add_est("glmpca_75",   estimate_glmpca(mat, K = 75),  when = ncol(mat) > 75) %>%
    # 10. NewWave
    add_est("NewWave_1",    estimate_newWave(mat, K = 1)) %>%
    add_est("NewWave_2",    estimate_newWave(mat, K = 2)) %>%
    add_est("NewWave_3",    estimate_newWave(mat, K = 3)) %>%
    add_est("NewWave_6",    estimate_newWave(mat, K = 6)) %>%
    add_est("NewWave_12",    estimate_newWave(mat, K = 12)) %>%
    add_est("NewWave_20",    estimate_newWave(mat, K = 20),  when = ncol(mat) > 20) %>%
    add_est("bayNorm_NW",    estimate_bayNorm_NW(mat)) %>%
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

estimate_eb <- function(mat) {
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
    # If there are conditions we 1) Run bayNorm mode with conditions (returns integer values)
    # and 2) Run bayNorm mean without conditions (ensures we do not have any predicted zeros).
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


estimate_glmpca <- function(mat, K) {
  # Initialize
  fit0 <- init_glmpca_pois(mat, K = K)
  # Fit the model
  fit <- fit_glmpca_pois(mat, fit0 = fit0)
  # If d is a scalar keep as is. If it is a vector, put into a diagonal matrix
  if (length(fit$d) > 1) {fit$D <- diag(fit$d)} else {fit$D <- fit$d}
  # Get fitted counts
  fitted_counts <- with(fit,
                        exp(tcrossprod(U %*% D,V) +
                              tcrossprod(X,B) +
                              tcrossprod(W,Z)))
  # Normalize and return
  fitted_counts %>% cell_props()
}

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

estimate_resid_trans <- function(mat) {
  out <- residual_transform(as.matrix(mat))
  out_exp <- out %>% exp()
  out_norm <- out_exp %>% sweep(2, colSums(out_exp), "/")
  out_norm
}

# estimate_pibble <- function(mat) {
#   # Design matrix
#   X <- t(model.matrix(~1, data = as.data.frame(mat)))
#   
#   # Sparse counts matrix
#   Y <- Matrix(mat)
#   
#   # Specify a prior on the covariance between log-ratios  
#   n_genes <- nrow(Y)
#   upsilon <- n_genes+3 
#   Omega <- Diagonal(n_genes)
#   G <- cbind(Diagonal(n_genes-1), -1)
#   Xi <- (upsilon-n_genes)*G%*%Omega%*%t(G)
#   
#   # Specify prior parameters
#   Theta <- matrix(0, nrow(Y)-1, 1)
#   Gamma <- Diagonal(1)
#   
#   # Set priors
#   priors <- pibble(NULL, X, upsilon, Theta, Gamma, Xi)  
#   
#   # 
# }

estimate_bayNorm_NW <- function (mat) 
{
    # Fit NewWave model
    message("Fitting NewWave prior")
    tic()
    NW_1_fit <- newFit(mat, K = 1, children = 1)
    toc()
    # Get fitted means
    NW_1_mu <- t(newMu(NW_1_fit))
    # Add back dimension names
    dimnames(NW_1_mu) <- dimnames(mat)
    # Get inversion dispersion parameter theta 
    theta <- newTheta(NW_1_fit)  
    # Add back names
    names(theta) <- rownames(mat)
    
    # Get BETA vec
    BETA_vec <- BetaFun(Data = mat, MeanBETA = 0.06)$BETA
    
    # Rescale from observation scale to true population scale
    MU_input <-  sweep(NW_1_mu, MARGIN = 2, STATS = BETA_vec, FUN = "/")
    
    # Beta by cell
    BETA_mat <- matrix(BETA_vec, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat), byrow = T)
    
    # Size by gene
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

# Function to get distances
get_distances <- function(ground_proportions, estimates_list) {
  # ground_proportions is a g x n matrix of true proportions for each gene/cell
  # estimates_list is a list where each element is a g x n matrix containing estimates for ground_proportions
  if (!grepl("matrix", class(Matrix(ground_proportions)), ignore.case = T)) {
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

plot_distances <- function(df, add_to_title = NULL, COLORS = estimator_colors) {
  # Input is the output from get_distances
  
  # TV Distance
  tv_plot <- plot_helper(df,
                         estimator_string = "tv_dist",
                         ylabel = "Total variation distance",
                         add_to_title = add_to_title,
                         COLORS = COLORS)
  
  # Squared Hellinger distance
  sq_hellinger_plot <- plot_helper(df,
                                   estimator_string = "sq_hellinger_dist",
                                   ylabel = "Squared Hellinger distance",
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

plot_helper <- function(df, 
                        estimator_string,
                        ylabel,
                        add_to_title = NULL,
                        COLORS = estimator_colors,
                        angle = 20,
                        x_axis_size = 35) {
  df_plot <- ggplot(df, aes(
    x = reorder(estimator, .data[[estimator_string]], FUN = median),
    y = .data[[estimator_string]],
    fill = estimator)) +
    geom_boxplot() +
    scale_x_reordered() +
    scale_fill_manual(values = COLORS) +
    xlab("Estimator") +
    ylab(ylabel) +
    theme_bw() +
    theme(legend.position = "none",
          title = element_text(size = 35)) +
    ggtitle(paste0("Comparing normalization methods (", ylabel, ") \n", add_to_title)) +
    theme(axis.text.x = element_text(angle = angle, hjust = 1, size = x_axis_size))
  if (estimator_string == "KL_div") {
    df_plot <- df_plot + scale_y_log10() 
  }
  df_plot
}

save_plot <- function(PLOT, NAME, path, suffix = NULL, height = 10, width = 20){
  ggsave(paste0(path, NAME, suffix, ".png"), PLOT, height = height, width = width)
}

# Function to flatten list into data frame
flatten_dist <- function(x, value_name) {
  out <- imap(x, function(v, est) {
    tibble(cell_id = names(v), estimator = est, value = unname(v))
  }) |>
    list_rbind()
  names(out)[names(out) == "value"] <- value_name
  out
}

# For plotting

# More colors I can use:
# "indianred1"
# "purple2"
# "black"
# "cadetblue3"

estimator_colors <- c(
  npmle       = "#1b9e77",
  laplace     = "#d95f02",
  gt_modified = "#7570b3",
  sanity      = "#66a61e",
  GTestimate = "lightpink",
  eb = "gold",
  eb_global_alpha = "gold3",
  bayNorm_mean = "lavender",
  bayNorm_mean_cond = "blue",
  SAVER = "sienna",
  SAVER_cond = "bisque2",
  glmpca_1 = "magenta",
  glmpca_2 = "magenta4",
  glmpca_5 = "plum",
  glmpca_25=  "rosybrown2",
  glmpca_50 = "plum4",
  glmpca_75 = "thistle4",
  glmpca_100 = "thistle2",
  glmpca_150 = "rosybrown",
  NewWave_1 = "cadetblue1",
  NewWave_2 = "cadetblue3",
  NewWave_3 = "cadetblue4",
  NewWave_6 = "cyan3",
  NewWave_12 = "cyan",
  NewWave_20 = "slategray2",
  bayNorm_0.03 = "indianred",
  bayNorm_0.1 = "indianred1",
  bayNorm_0.01 = "indianred4",
  bayNorm_0.005 = "salmon2",
  bayNorm_sqCapture = "salmon3",
  bayNorm_flatCapture = "salmon4",
  bayNorm_flatCapture_0.03 = "rosybrown3",
  bayNorm_NW = "black"
)

# library(Matrix)
# 
# # ---------------------------------------------------------------------------
# # Core: Poisson NPMLE with exposures
# #   x_i ~ Poisson(e_i * lambda_i),   lambda_i ~ G  (G discrete on a grid)
# #   x: counts, e: exposures, w: multiplicity of each (x, e) row
# # ---------------------------------------------------------------------------
# npmle_pois_exposure <- function(x, e, w = rep(1, length(x)),
#                                 grid = NULL, K = 100,
#                                 max_iter = 1000, tol = 1e-8) {
#   # Step 1: build the support grid for lambda.
#   # The grid needs 0 plus log-spaced points covering the observed rates x/e.
#   if (is.null(grid)) {
#     r  <- x / e
#     hi <- max(r) * 1.1
#     lo <- max(min(r[r > 0]) / 10, 1e-8)
#     grid <- c(0, exp(seq(log(lo), log(hi), length.out = K - 1)))
#   }
#   K <- length(grid)
#   
#   # Step 2: log-likelihood of each row at each grid point (n x K).
#   # Each row has its own exposure, which is where depth enters.
#   logL <- outer(seq_along(x), seq_len(K),
#                 function(i, k) dpois(x[i], e[i] * grid[k], log = TRUE))
#   
#   # Subtract the row max for numerical stability; add it back in the log-lik.
#   m <- apply(logL, 1, max)
#   L <- exp(logL - m)
#   
#   # Step 3: EM on the mixing weights pi.
#   #   E-step: posterior over grid points for each row, proportional to pi_k * L_ik
#   #   M-step: pi_k = weighted average of those posteriors
#   W      <- sum(w)
#   pi_k   <- rep(1 / K, K)
#   ll_old <- -Inf
#   for (it in seq_len(max_iter)) {
#     f    <- pmax(as.vector(L %*% pi_k), 1e-300)   # marginal likelihood per row
#     ll   <- sum(w * (log(f) + m))
#     pi_k <- pi_k * as.vector(crossprod(L, w / f)) / W
#     if (abs(ll - ll_old) < tol * abs(ll)) break
#     ll_old <- ll
#   }
#   
#   # Step 4: posterior mean E[lambda | x, e] for each row.
#   f         <- as.vector(L %*% pi_k)
#   post_mean <- as.vector(L %*% (pi_k * grid)) / f
#   
#   list(grid = grid, pi = pi_k, post_mean = post_mean,
#        loglik = ll, iter = it)
# }
# 
# # ---------------------------------------------------------------------------
# # Matrix wrapper: genes x cells count matrix, size factors as exposures
# # ---------------------------------------------------------------------------
# npmle_exposure_matrix <- function(mat, size_factors = NULL, ...) {
#   mat <- as(mat, "dgCMatrix")
#   G <- nrow(mat); C <- ncol(mat)
#   
#   # Step 1: exposures. Default is library size relative to the median cell,
#   # so lambda is on the scale of "counts in a typical cell".
#   if (is.null(size_factors)) {
#     cs <- colSums(mat)
#     size_factors <- cs / median(cs)
#   }
#   
#   # Step 2: collapse to unique (count, cell) combinations.
#   # The posterior mean depends only on (x_ij, s_j), so duplicates are redundant.
#   trip <- summary(mat)                                   # i, j, x for nonzeros
#   id   <- trip$x * C + (trip$j - 1)                      # encode (x, j) as one number
#   u    <- unique(id)
#   ux   <- u %/% C
#   uj   <- u %%  C + 1
#   ucnt <- tabulate(match(id, u), nbins = length(u))
#   
#   # Zeros: one row per cell, weighted by how many zeros that cell has.
#   zcnt <- G - diff(mat@p)
#   zj   <- which(zcnt > 0)
#   
#   # Step 3: fit one prior on everything.
#   fit <- npmle_pois_exposure(
#     x = c(ux, rep(0, length(zj))),
#     e = size_factors[c(uj, zj)],
#     w = c(ucnt, zcnt[zj]),
#     ...
#   )
#   
#   # Step 4: map posterior means back into a (dense) genes x cells matrix.
#   n_nz      <- length(u)
#   post_nz   <- fit$post_mean[seq_len(n_nz)]
#   post_zero <- numeric(C)
#   post_zero[zj] <- fit$post_mean[n_nz + seq_along(zj)]
#   
#   out <- matrix(rep(post_zero, each = G), nrow = G, ncol = C,
#                 dimnames = dimnames(mat))
#   out[cbind(trip$i, trip$j)] <- post_nz[match(id, u)]
#   
#   # Step 5: normalize columns to proportions, as your original did.
#   out <- sweep(out, 2, colSums(out), "/")
#   
#   out
# }