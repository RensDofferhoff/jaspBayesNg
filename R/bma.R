# Log-space Bayesian Model Averaging (BMA), leave-one-out BF_M, inclusion BFs, and model selection.

.jb_leave_one_out_lse <- function(log_v) {
  n <- length(log_v)
  if (n <= 1L) return(rep(-Inf, n))
  prefix <- rep(-Inf, n)
  suffix <- rep(-Inf, n)
  acc <- -Inf
  for (i in seq_len(n)) {
    prefix[i] <- acc
    acc <- jb_logaddexp(acc, log_v[i])
  }
  acc <- -Inf
  for (i in rev(seq_len(n))) {
    suffix[i] <- acc
    acc <- jb_logaddexp(acc, log_v[i])
  }
  jb_logaddexp(prefix, suffix)
}

#' Compute log-space model posteriors and cancellation-free O(n) leave-one-out model odds (`BF_M`).
#'
#' Mirrors `jaspBayesCore::bma::compute_model_posteriors` / `jasp_bayes.compute_model_posteriors`:
#' avoids `1 - P(M_i | y)` catastrophic cancellation when one model dominates.
#'
#' @param log_evidence Numeric vector of log marginal likelihoods or log BFs vs a common baseline.
#' @param prior_probs Numeric vector of non-negative model prior probabilities (normalized internally).
#' @return Named list with `log_prior_probs`, `prior_probs`, `log_post_probs`, `post_probs`,
#'   `log_bf_m`, and `bf_m`.
#' @export
jb_compute_model_posteriors <- function(log_evidence, prior_probs) {
  le <- as.numeric(log_evidence)
  pr <- as.numeric(prior_probs)
  n <- length(le)
  if (n == 0L || length(pr) != n) {
    stop("log_evidence and prior_probs must have matching positive length", call. = FALSE)
  }
  pr[!is.finite(pr) | pr < 0] <- 0.0
  log_pr_raw <- ifelse(pr > 0, log(pr), -Inf)
  log_pr_sum <- jb_logsumexp(log_pr_raw)
  if (!is.finite(log_pr_sum)) {
    log_prior <- rep(-log(n), n)
  } else {
    log_prior <- log_pr_raw - log_pr_sum
  }
  prior_norm <- jb_safe_exp(log_prior)

  log_unnorm <- ifelse(is.finite(le) & is.finite(log_prior), le + log_prior, -Inf)
  log_post_sum <- jb_logsumexp(log_unnorm)
  if (!is.finite(log_post_sum)) {
    log_post <- log_prior
  } else {
    log_post <- log_unnorm - log_post_sum
  }
  post_norm <- jb_safe_exp(log_post)

  log_other_post <- .jb_leave_one_out_lse(log_post)
  log_other_prior <- .jb_leave_one_out_lse(log_prior)
  log_bf_m <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    if (!is.finite(log_prior[i]) || !is.finite(log_other_prior[i])) {
      log_bf_m[i] <- NA_real_
    } else if (!is.finite(log_post[i])) {
      log_bf_m[i] <- -Inf
    } else if (!is.finite(log_other_post[i])) {
      log_bf_m[i] <- Inf
    } else {
      log_bf_m[i] <- (log_post[i] - log_other_post[i]) - (log_prior[i] - log_other_prior[i])
    }
  }
  list(
    log_prior_probs = log_prior,
    prior_probs     = prior_norm,
    log_post_probs  = log_post,
    post_probs      = post_norm,
    log_bf_m        = log_bf_m,
    bf_m            = jb_safe_exp(log_bf_m)
  )
}

#' Compute all-models inclusion Bayes factors strictly in log-space (zero `1 - p` cancellation).
#'
#' Mirrors `jaspBayesCore::bma::inclusion_bfs` / `jasp_bayes.inclusion_bfs`.
#' Forced terms (where `forced_mask[j]` is TRUE or all models include column `j`) receive `bf_incl = 1`.
#'
#' @param which_mat Logical or numeric (`> 0`) matrix (`n_models x p`).
#' @param log_post_probs Numeric vector of normalized log posterior model probabilities.
#' @param log_prior_probs Numeric vector of normalized log prior model probabilities.
#' @param forced_mask Optional logical vector of length `p` marking forced/nuisance terms.
#' @param exact_prior_incl Optional numeric vector of length `p` giving exact analytical marginal
#'   prior inclusion probabilities (useful under truncated/MCMC model searches).
#' @return Named list with `p_incl_prior`, `p_excl_prior`, `p_incl`, `p_excl`, `log_bf_incl`, `bf_incl`.
#' @export
jb_inclusion_bfs <- function(which_mat,
                             log_post_probs,
                             log_prior_probs,
                             forced_mask = NULL,
                             exact_prior_incl = NULL) {
  wm <- as.matrix(which_mat) > 0
  n_mod <- nrow(wm)
  p <- ncol(wm)
  lp <- as.numeric(log_post_probs)
  lpr <- as.numeric(log_prior_probs)
  if (length(lp) != n_mod || length(lpr) != n_mod) {
    stop("log_post_probs and log_prior_probs must match nrow(which_mat)", call. = FALSE)
  }
  if (is.null(forced_mask)) {
    forced <- rep(FALSE, p)
  } else {
    forced <- as.logical(rep_len(forced_mask, p))
  }
  has_exact_pr <- !is.null(exact_prior_incl) && length(exact_prior_incl) == p

  p_incl_prior <- numeric(p)
  p_excl_prior <- numeric(p)
  p_incl <- numeric(p)
  p_excl <- numeric(p)
  log_bf_incl <- numeric(p)

  for (j in seq_len(p)) {
    incl <- wm[, j]
    excl <- !incl
    if (isTRUE(forced[j]) || all(incl)) {
      p_incl_prior[j] <- 1.0
      p_excl_prior[j] <- 0.0
      p_incl[j] <- 1.0
      p_excl[j] <- 0.0
      log_bf_incl[j] <- 0.0
      next
    }
    if (!any(incl)) {
      p_incl_prior[j] <- 0.0
      p_excl_prior[j] <- 1.0
      p_incl[j] <- 0.0
      p_excl[j] <- 1.0
      log_bf_incl[j] <- NA_real_
      next
    }

    if (has_exact_pr && is.finite(exact_prior_incl[j])) {
      pr_i <- min(max(as.numeric(exact_prior_incl[j]), 0.0), 1.0)
      pr_e <- max(1.0 - pr_i, 0.0)
      lpr_i <- if (pr_i > 0) log(pr_i) else -Inf
      lpr_e <- if (pr_e > 0) log(pr_e) else -Inf
    } else {
      lpr_i <- jb_logsumexp(lpr[incl])
      lpr_e <- jb_logsumexp(lpr[excl])
      pr_i <- jb_safe_exp(lpr_i)
      pr_e <- jb_safe_exp(lpr_e)
    }

    lp_i <- jb_logsumexp(lp[incl])
    lp_e <- jb_logsumexp(lp[excl])

    p_incl_prior[j] <- pr_i
    p_excl_prior[j] <- pr_e
    p_incl[j] <- jb_safe_exp(lp_i)
    p_excl[j] <- jb_safe_exp(lp_e)

    if (!is.finite(lpr_i) || !is.finite(lpr_e)) {
      log_bf_incl[j] <- NA_real_
    } else if (!is.finite(lp_i) && !is.finite(lp_e)) {
      log_bf_incl[j] <- NA_real_
    } else if (!is.finite(lp_e)) {
      log_bf_incl[j] <- Inf
    } else if (!is.finite(lp_i)) {
      log_bf_incl[j] <- -Inf
    } else {
      log_bf_incl[j] <- (lp_i - lp_e) - (lpr_i - lpr_e)
    }
  }

  list(
    p_incl_prior = p_incl_prior,
    p_excl_prior = p_excl_prior,
    p_incl       = p_incl,
    p_excl       = p_excl,
    log_bf_incl  = log_bf_incl,
    bf_incl      = jb_safe_exp(log_bf_incl)
  )
}

#' Compute Mathot matched-models inclusion Bayes factors strictly in log-space.
#'
#' Supports both ANOVA hereditary interaction-matrix matching (`interactions_mat`) and
#' Regression covariate/grouped-dummy signature matching (`col_groups`).
#'
#' @param which_mat Logical or numeric (`> 0`) matrix (`n_models x p`).
#' @param log_post_probs Normalized log posterior model probabilities.
#' @param log_prior_probs Normalized log prior model probabilities.
#' @param col_groups Optional integer vector of length `p` grouping multi-level dummies together.
#' @param interactions_mat Optional logical `p x p` matrix where `interactions_mat[i, j]` is TRUE
#'   iff term `j` is a higher-order interaction containing term `i` (ANOVA/RM-ANOVA hereditary rule).
#' @param normalize_matched Logical; when TRUE (Regression signature matching), normalize
#'   `p_incl_prior` / `p_incl` within the matched subset so `p_incl + p_excl = 1`. When FALSE
#'   (ANOVA Analysis of Effects), report raw subset masses matching JASP `jaspAnova`.
#' @export
jb_matched_inclusion_bfs <- function(which_mat,
                                     log_post_probs,
                                     log_prior_probs,
                                     col_groups = NULL,
                                     interactions_mat = NULL,
                                     normalize_matched = is.null(interactions_mat)) {
  wm <- as.matrix(which_mat) > 0
  n_mod <- nrow(wm)
  p <- ncol(wm)
  lp <- as.numeric(log_post_probs)
  lpr <- as.numeric(log_prior_probs)
  if (length(lp) != n_mod || length(lpr) != n_mod) {
    stop("log_post_probs and log_prior_probs must match nrow(which_mat)", call. = FALSE)
  }
  if (is.null(col_groups) || length(col_groups) != p) {
    col_groups <- seq_len(p)
  }

  p_incl_prior <- numeric(p)
  p_excl_prior <- numeric(p)
  p_incl <- numeric(p)
  p_excl <- numeric(p)
  log_bf_incl <- numeric(p)

  for (j in seq_len(p)) {
    col_j <- wm[, j]
    if (all(col_j)) {
      p_incl_prior[j] <- 1.0
      p_excl_prior[j] <- 0.0
      p_incl[j] <- 1.0
      p_excl[j] <- 0.0
      log_bf_incl[j] <- 0.0
      next
    }

    if (!is.null(interactions_mat)) {
      idx_hi <- as.logical(interactions_mat[j, ])
      idx_lo <- as.logical(interactions_mat[, j])
      no_hi <- if (any(idx_hi)) apply(wm[, idx_hi, drop = FALSE], 1L, function(r) !any(r)) else rep(TRUE, n_mod)
      has_lo <- if (any(idx_lo)) apply(wm[, idx_lo, drop = FALSE], 1L, all) else rep(TRUE, n_mod)
      idx_in <- which(no_hi & col_j)
      idx_out <- which(has_lo & no_hi & !col_j)
    } else {
      same_grp <- which(col_groups == col_groups[j])
      other_cols <- wm[, -same_grp, drop = FALSE]
      sig <- if (ncol(other_cols) > 0L) {
        apply(other_cols, 1L, paste0, collapse = "")
      } else {
        rep("", n_mod)
      }
      sigs_both <- intersect(sig[col_j], sig[!col_j])
      idx_in <- which(col_j & (sig %in% sigs_both))
      idx_out <- which(!col_j & (sig %in% sigs_both))
      if (length(idx_in) == 0L || length(idx_out) == 0L) {
        idx_in <- which(col_j)
        idx_out <- which(!col_j)
      }
    }

    lpr_in <- jb_logsumexp(lpr[idx_in])
    lpr_out <- jb_logsumexp(lpr[idx_out])
    lp_in <- jb_logsumexp(lp[idx_in])
    lp_out <- jb_logsumexp(lp[idx_out])

    if (isTRUE(normalize_matched)) {
      lpr_tot <- jb_logaddexp(lpr_in, lpr_out)
      lp_tot <- jb_logaddexp(lp_in, lp_out)
      p_incl_prior[j] <- if (is.finite(lpr_tot)) jb_safe_exp(lpr_in - lpr_tot) else NA_real_
      p_excl_prior[j] <- if (is.finite(lpr_tot)) jb_safe_exp(lpr_out - lpr_tot) else NA_real_
      p_incl[j] <- if (is.finite(lp_tot)) jb_safe_exp(lp_in - lp_tot) else NA_real_
      p_excl[j] <- if (is.finite(lp_tot)) jb_safe_exp(lp_out - lp_tot) else NA_real_
    } else {
      p_incl_prior[j] <- jb_safe_exp(lpr_in)
      p_excl_prior[j] <- jb_safe_exp(lpr_out)
      p_incl[j] <- jb_safe_exp(lp_in)
      p_excl[j] <- jb_safe_exp(lp_out)
    }

    if (!is.finite(lpr_in) || !is.finite(lpr_out)) {
      log_bf_incl[j] <- NA_real_
    } else if (!is.finite(lp_in) && !is.finite(lp_out)) {
      log_bf_incl[j] <- NA_real_
    } else if (!is.finite(lp_out)) {
      log_bf_incl[j] <- Inf
    } else if (!is.finite(lp_in)) {
      log_bf_incl[j] <- -Inf
    } else {
      log_bf_incl[j] <- (lp_in - lp_out) - (lpr_in - lpr_out)
    }
  }

  list(
    p_incl_prior = p_incl_prior,
    p_excl_prior = p_excl_prior,
    p_incl       = p_incl,
    p_excl       = p_excl,
    log_bf_incl  = log_bf_incl,
    bf_incl      = jb_safe_exp(log_bf_incl)
  )
}

#' Cumulative-mass BMA model selection mirroring `jasp_bayes.select_bma_models`.
#'
#' Retains descending-posterior models until cumulative mass reaches `target_mass` and remaining
#' probabilities drop below `min_prob` (capped at `max_models`), plus guarantees the highest-posterior
#' model for every effect whose total inclusion mass >= `effect_min_mass`.
#'
#' @export
jb_select_bma_models <- function(post_probs,
                                 effects_mat = NULL,
                                 target_mass = 0.999,
                                 min_prob = 1e-5,
                                 max_models = 512L,
                                 effect_min_mass = 1e-4) {
  pp <- as.numeric(post_probs)
  pp[!is.finite(pp) | pp < 0] <- 0.0
  tot <- sum(pp)
  if (length(pp) == 0L || tot <= 0) {
    return(list(indices = integer(0), weights = numeric(0), omitted_mass = 0.0))
  }
  pp <- pp / tot
  ord <- order(pp, decreasing = TRUE)
  max_m <- max(1L, as.integer(max_models))

  selected <- integer(0)
  cum_mass <- 0.0
  for (idx in ord) {
    if (length(selected) >= max_m) break
    p_i <- pp[idx]
    if (length(selected) > 0L && cum_mass >= target_mass && p_i < min_prob) break
    selected <- c(selected, idx)
    cum_mass <- cum_mass + p_i
  }
  if (length(selected) == 0L) selected <- ord[1L]

  if (!is.null(effects_mat) && ncol(effects_mat) > 0L) {
    em <- as.matrix(effects_mat) > 0
    for (ei in seq_len(ncol(em))) {
      cand <- which(em[, ei])
      if (length(cand) == 0L) next
      if (sum(pp[cand]) < effect_min_mass) next
      if (!any(selected %in% cand)) {
        best_e <- cand[which.max(pp[cand])]
        selected <- c(selected, best_e)
      }
    }
  }
  selected <- sort(unique(as.integer(selected)))
  retained_mass <- min(1.0, sum(pp[selected]))
  omitted_mass <- max(0.0, 1.0 - retained_mass)
  weights <- if (retained_mass > 0) pp[selected] / retained_mass else rep(1.0 / length(selected), length(selected))
  list(indices = selected, weights = weights, omitted_mass = omitted_mass)
}

#' Standard JASP BMA omitted-mass disclosure footnote when `omitted_mass > threshold`.
#' @export
jb_omitted_mass_footnote <- function(n_retained, n_total, omitted_mass, threshold = 1e-4) {
  if (!is.finite(omitted_mass) || omitted_mass <= threshold || n_retained >= n_total) {
    return(NULL)
  }
  sprintf(
    "Model-averaged posteriors are based on the top %d of %d models (%.2f%% posterior mass omitted).",
    as.integer(n_retained),
    as.integer(n_total),
    omitted_mass * 100.0
  )
}
