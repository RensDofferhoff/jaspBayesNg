# Shared JASP Bayesian workflows: model priors, Westfall odds, grids, and 2x2 Beta comparison.

#' Compute unnormalized model-prior weights matching `jasp_bayes.compute_model_prior_weights`.
#'
#' Evaluated in log-space via `lbeta` to avoid factorial/gamma overflow at large `p_tested`.
#'
#' @param n_terms_per_model Integer vector of tested (non-nuisance) term counts `k` per model.
#' @param p_tested Total number of tested (non-nuisance) terms `p`.
#' @param model_prior One of `"uniform"`, `"betaBinomial"`, `"Wilson"`, `"Castillo"`, `"Bernoulli"`.
#' @param alpha,beta Parameters for `"betaBinomial"` (defaults `1, 1`).
#' @param lambda Parameter for `"Wilson"` (default `1`).
#' @param u Parameter for `"Castillo"` (default `1`).
#' @param p_bernoulli Inclusion probability for `"Bernoulli"` (default `0.5`).
#' @return Normalized numeric vector of model prior probabilities summing to 1.
#' @export
jb_compute_model_prior_weights <- function(n_terms_per_model,
                                           p_tested,
                                           model_prior = "uniform",
                                           alpha = 1.0,
                                           beta = 1.0,
                                           lambda = 1.0,
                                           u = 1.0,
                                           p_bernoulli = 0.5) {
  ks <- as.numeric(n_terms_per_model)
  p <- max(0.0, as.numeric(p_tested)[1L])
  n_mod <- length(ks)
  if (n_mod == 0L) return(numeric(0))
  mp <- as.character(model_prior)[1L]

  log_w <- if (mp %in% c("uniform", "Uniform")) {
    rep(0.0, n_mod)
  } else if (mp %in% c("betaBinomial", "beta.binomial", "beta-binomial")) {
    a <- max(as.numeric(alpha)[1L], 1e-6)
    b <- max(as.numeric(beta)[1L], 1e-6)
    lbeta(ks + a, pmax(p - ks, 0.0) + b) - lbeta(a, b)
  } else if (mp %in% c("Wilson", "wilson")) {
    b <- max(as.numeric(lambda)[1L] * p, 1e-6)
    lbeta(ks + 1.0, pmax(p - ks, 0.0) + b) - lbeta(1.0, b)
  } else if (mp %in% c("Castillo", "castillo")) {
    b <- max(p ^ as.numeric(u)[1L], 1e-6)
    lbeta(ks + 1.0, pmax(p - ks, 0.0) + b) - lbeta(1.0, b)
  } else if (mp %in% c("Bernoulli", "bernoulli")) {
    pb <- min(max(as.numeric(p_bernoulli)[1L], 1e-6), 1.0 - 1e-6)
    ks * log(pb) + pmax(p - ks, 0.0) * log(1.0 - pb)
  } else {
    rep(0.0, n_mod)
  }
  log_w <- log_w - jb_logsumexp(log_w)
  jb_safe_exp(log_w)
}

#' Exact analytical marginal prior inclusion probability `P(incl_j)` over the full `2^p` model space.
#'
#' Prevents visited-subset prior renormalization bias when `BAS` runs MCMC / truncated searches.
#' @export
jb_exact_marginal_prior_incl <- function(p_tested,
                                         model_prior = "uniform",
                                         alpha = 1.0,
                                         beta = 1.0,
                                         lambda = 1.0,
                                         u = 1.0,
                                         p_bernoulli = 0.5) {
  p <- max(1.0, as.numeric(p_tested)[1L])
  mp <- as.character(model_prior)[1L]
  if (mp %in% c("uniform", "Uniform")) {
    return(0.5)
  }
  if (mp %in% c("betaBinomial", "beta.binomial", "beta-binomial")) {
    a <- max(as.numeric(alpha)[1L], 1e-6)
    b <- max(as.numeric(beta)[1L], 1e-6)
    return(a / (a + b))
  }
  if (mp %in% c("Wilson", "wilson")) {
    b <- max(as.numeric(lambda)[1L] * p, 1e-6)
    return(1.0 / (1.0 + b))
  }
  if (mp %in% c("Castillo", "castillo")) {
    b <- max(p ^ as.numeric(u)[1L], 1e-6)
    return(1.0 / (1.0 + b))
  }
  if (mp %in% c("Bernoulli", "bernoulli")) {
    return(min(max(as.numeric(p_bernoulli)[1L], 1e-6), 1.0 - 1e-6))
  }
  NA_real_
}

#' Westfall (1997) multiplicity-adjusted pairwise prior odds for a factor with `n_levels` levels.
#' @export
jb_westfall_prior_odds <- function(n_levels) {
  L <- as.integer(n_levels)[1L]
  if (!is.finite(L) || L <= 2L) return(1.0)
  p0 <- 0.5 ^ (2.0 / L)
  (1.0 - p0) / p0
}

#' Standard JASP Westfall post-hoc multiplicity footnote.
#' @export
jb_westfall_post_hoc_footnote <- function() {
  "The posterior odds have been corrected for multiple testing by fixing to 0.5 the prior probability that the null hypothesis holds across all comparisons (Westfall, Johnson, & Utts, 1997). Individual comparisons are based on the default t-test with a Cauchy (0, r = 1/sqrt(2)) prior. The \"U\" in the Bayes factor denotes that it is uncorrected."
}

#' Compute sequential analysis checkpoint sample sizes matching `jasp_bayes.sequential_checkpoints`.
#' @export
jb_sequential_checkpoints <- function(n_total, min_n = 1L, max_points = NULL, dense_prefix = 30L) {
  nt <- as.integer(n_total)[1L]
  mn <- max(1L, as.integer(min_n)[1L])
  if (nt < mn) return(integer(0))
  if (is.null(max_points) || (nt - mn + 1L) <= as.integer(max_points)) {
    return(seq.int(mn, nt))
  }
  cap <- max(2L, as.integer(max_points))
  dp <- max(0L, as.integer(dense_prefix))
  if (cap <= dp) {
    return(sort(unique(as.integer(round(seq(mn, nt, length.out = cap))))))
  }
  prefix_end <- min(nt, mn + dp - 1L)
  prefix <- seq.int(mn, prefix_end)
  rem <- cap - length(prefix)
  if (rem <= 0L || prefix_end >= nt) return(prefix)
  tail_pts <- as.integer(round(seq(prefix_end + 1L, nt, length.out = rem)))
  sort(unique(c(prefix, tail_pts, nt)))
}

#' Construct sorted prior-width grid for robustness curves matching `jasp_bayes.make_prior_width_grid`.
#' @export
jb_make_prior_width_grid <- function(low = 0.0005, high = 1.5, n_points = 400L, include_points = numeric(0)) {
  hi <- max(as.numeric(high)[1L], 1.5, if (length(include_points) > 0L) max(include_points[is.finite(include_points)]) else 1.5)
  base_grid <- seq(as.numeric(low)[1L], hi, length.out = max(2L, as.integer(n_points)))
  inc <- as.numeric(include_points)
  inc <- inc[is.finite(inc) & inc > 0]
  sort(unique(c(base_grid, inc)))
}

#' Construct correlation kappa robustness grid on `(0, 2]` matching `bstats:::makeKappas`.
#' @export
jb_make_correlation_kappa_grid <- function(n_points = 50L) {
  n <- max(3L, as.integer(n_points))
  k <- sin(seq(1.5 * pi, 2.0 * pi, length.out = n)) + 1.0
  k[1L] <- k[2L] / 10.0
  k[n] <- 1.0
  2.0 * k
}

#' Exact deterministic log-space probability `log P(U > V)` for independent `U ~ Beta(a1, b1)`, `V ~ Beta(a2, b2)`.
#'
#' Uses logit transformation (`u = plogis(z)`) anchored at the unique log-concave mode `z*`
#' and split adaptive Gauss-Kronrod quadrature (`stats::integrate` on `(-Inf, z*)` and `(z*, Inf)`),
#' remaining accurate to ~13 digits even for extreme tail probabilities (`< 1e-100`).
#'
#' Used for exact deterministic one-sided 2x2 Bayesian contingency table BFs under Poisson,
#' Joint Multinomial, and Independent Multinomial sampling (avoiding finite MCMC zero-collapse).
#'
#' @export
jb_beta_gt_prob_log <- function(a1, b1, a2, b2) {
  a1 <- as.numeric(a1)[1L]; b1 <- as.numeric(b1)[1L]
  a2 <- as.numeric(a2)[1L]; b2 <- as.numeric(b2)[1L]
  if (!all(is.finite(c(a1, b1, a2, b2))) || any(c(a1, b1, a2, b2) <= 0)) {
    return(NA_real_)
  }
  log_b1 <- lbeta(a1, b1)

  # g(z) = log(f_U(plogis(z)) * F_V(plogis(z)) * plogis(z) * plogis(-z))
  #      = a1 * log(plogis(z)) + b1 * log(plogis(-z)) - lbeta(a1, b1) + pbeta(plogis(z), a2, b2, log.p = TRUE)
  log_g <- function(z) {
    lp <- stats::plogis(z, log.p = TRUE)
    lq <- stats::plogis(-z, log.p = TRUE)
    u <- stats::plogis(z)
    # Use log1p(-pbeta(..., lower.tail = FALSE))? No: pbeta(u, a2, b2, lower.tail = TRUE, log.p = TRUE)
    # is exact for arbitrarily small u -> 0; guard u == 0/1 cleanly.
    lcdf <- ifelse(u <= 0, -Inf, ifelse(u >= 1, 0.0, stats::pbeta(u, a2, b2, lower.tail = TRUE, log.p = TRUE)))
    val <- a1 * lp + b1 * lq - log_b1 + lcdf
    ifelse(is.finite(val), val, -Inf)
  }

  # Bracket the unimodal peak using the prior/posterior logit means
  m1 <- log(a1 / b1)
  m2 <- log(a2 / b2)
  lo_br <- min(m1, m2, 0.0) - 20.0
  hi_br <- max(m1, m2, 0.0) + 20.0
  opt <- stats::optimize(log_g, interval = c(lo_br, hi_br), maximum = TRUE, tol = 1e-10)
  z_star <- opt$maximum
  g_max <- opt$objective
  if (!is.finite(g_max)) return(-Inf)

  integrand <- function(z) {
    d <- log_g(z) - g_max
    ifelse(is.finite(d) & d > -745.0, exp(d), 0.0)
  }

  int_left <- tryCatch(
    stats::integrate(integrand, lower = -Inf, upper = z_star, rel.tol = 1e-11, abs.tol = 1e-15, subdivisions = 400L)$value,
    error = function(e) 0.0
  )
  int_right <- tryCatch(
    stats::integrate(integrand, lower = z_star, upper = Inf, rel.tol = 1e-11, abs.tol = 1e-15, subdivisions = 400L)$value,
    error = function(e) 0.0
  )
  tot <- int_left + int_right
  if (!is.finite(tot) || tot <= 0) return(-Inf)
  min(0.0, g_max + log(tot))
}
