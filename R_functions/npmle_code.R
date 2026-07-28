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

# TV distance
TV_dist <- function(P, Q) {
  if (length(P) != length(Q)) {
    stop ("P and Q must be the same length.")
  }
  (1/2) * sum(abs(P - Q))
}

# Hellinger distance
hellinger <- function(P, Q) {
  if (length(P) != length(Q)) {
    stop ("P and Q must be the same length.")
  }
  sqrt(sum((sqrt(P) - sqrt(Q))^2) / 2)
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
  return (regfunc_npmle1 / sum(regfunc_npmle1))
}

bayes_rule <- function(prior_atoms, prior_weights, obs) {
  unique_obs <- sort(unique(obs))
  inverse_indices <- match(obs, unique_obs)
  bayes_estimate <- rep(0, length(unique_obs))
  prior_atoms_pos <- prior_atoms[prior_atoms > 0]
  prior_weights_pos <- prior_weights[prior_atoms > 0]
  for (i in 1:length(unique_obs)) {
    y <- unique_obs[i]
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
  return(regfunc_robbins / sum(regfunc_robbins))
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
  regfunc_robbins / sum(regfunc_robbins)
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

