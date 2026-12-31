# Core numeric, BF display/header, and Vovk-Sellke MPR helpers for `jaspBayesNg`.

#' Overflow-safe elementwise exponential matching `jasp_bayes.safe_exp`.
#' @export
jb_safe_exp <- function(x) {
  xv <- as.numeric(x)
  out <- numeric(length(xv))
  for (i in seq_along(xv)) {
    v <- xv[i]
    if (is.na(v)) {
      out[i] <- NA_real_
    } else if (v >= 709.78) {
      out[i] <- Inf
    } else if (v <= -745.0) {
      out[i] <- 0.0
    } else {
      out[i] <- exp(v)
    }
  }
  out
}

#' Overflow-safe log-sum-exp over numeric vector (returns `-Inf` if empty or all `-Inf`).
#' @export
jb_logsumexp <- function(x) {
  xv <- as.numeric(x)
  if (length(xv) == 0L) return(-Inf)
  if (any(is.na(xv))) return(NA_real_)
  if (any(xv == Inf)) return(Inf)
  fin <- xv[is.finite(xv)]
  if (length(fin) == 0L) return(-Inf)
  m <- max(fin)
  m + log(sum(exp(fin - m)))
}

#' Vectorized exact log(exp(a) + exp(b)) without overflow or cancellation.
#' @export
jb_logaddexp <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  n <- max(length(a), length(b))
  if (n == 0L) return(numeric(0))
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  out <- numeric(n)
  for (i in seq_len(n)) {
    ai <- a[i]; bi <- b[i]
    if (is.na(ai) || is.na(bi)) {
      out[i] <- NA_real_
    } else if (ai == -Inf) {
      out[i] <- bi
    } else if (bi == -Inf) {
      out[i] <- ai
    } else if (ai == Inf || bi == Inf) {
      out[i] <- Inf
    } else {
      hi <- max(ai, bi)
      lo <- min(ai, bi)
      out[i] <- hi + log1p(exp(lo - hi))
    }
  }
  out
}

#' Compute shift-invariant log-space posterior hypothesis probabilities `P(H_i | data)`.
#'
#' Exact R mirror of `jasp_bayes.compute_php_from_log_bfs`. Given log Bayes factors `log_bfs`
#' (relative to any common baseline) and arbitrary non-negative `prior_weights` (defaulting to
#' equal weights when `NULL`), evaluates:
#'
#' `P(H_i | data) = w_i * exp(log_bf_i) / sum_j w_j * exp(log_bf_j)`
#'
#' strictly in log-space after subtracting the maximum finite log-unnormalized weight so
#' extreme log-BFs (e.g. `+/-1000`) neither overflow nor underflow. Hypotheses with zero
#' prior weight always receive posterior probability `0.0` (even when `log_bf_i` is `+Inf`).
#'
#' @param log_bfs 1-dimensional numeric vector of log Bayes factors (or log marginal likelihoods).
#' @param prior_weights Optional 1-dimensional numeric vector of finite non-negative prior weights
#'   with at least one strictly positive entry (normalized internally without overflow).
#' @return Numeric vector of posterior hypothesis probabilities of the same length as `log_bfs`.
#' @export
jb_compute_php_from_log_bfs <- function(log_bfs, prior_weights = NULL) {
  if (!is.null(dim(log_bfs)) && length(dim(log_bfs)) > 1L) {
    stop("log_bfs must be a 1-dimensional numeric vector.", call. = FALSE)
  }
  lbf <- as.numeric(log_bfs)
  n <- length(lbf)
  if (n == 0L) {
    if (!is.null(prior_weights) && length(prior_weights) != 0L) {
      stop(
        sprintf("Prior weights length (%d) does not match log_bfs length (0).", length(prior_weights)),
        call. = FALSE
      )
    }
    return(numeric(0))
  }

  if (is.null(prior_weights)) {
    priors <- rep(1.0 / n, n)
  } else {
    if (!is.null(dim(prior_weights)) && length(dim(prior_weights)) > 1L) {
      stop("prior_weights must be a 1-dimensional numeric vector.", call. = FALSE)
    }
    w <- as.numeric(prior_weights)
    if (length(w) != n) {
      stop(
        sprintf("Prior weights length (%d) does not match log_bfs length (%d).", length(w), n),
        call. = FALSE
      )
    }
    if (any(!is.finite(w)) || any(w < 0.0)) {
      stop("Prior weights must be finite and non-negative.", call. = FALSE)
    }
    w_max <- max(w)
    if (w_max <= 0.0) {
      stop("Prior weights must sum to a strictly positive value.", call. = FALSE)
    }
    w_scaled <- w / w_max
    priors <- w_scaled / sum(w_scaled)
  }

  pos_inf <- (priors > 0.0) & !is.na(lbf) & is.infinite(lbf) & (lbf > 0.0)
  if (any(pos_inf)) {
    w_inf_sum <- sum(priors[pos_inf])
    out <- numeric(n)
    out[pos_inf] <- priors[pos_inf] / w_inf_sum
    return(out)
  }

  log_unnorm <- rep(-Inf, n)
  active <- (priors > 0.0) & is.finite(lbf)
  log_unnorm[active] <- lbf[active] + log(priors[active])
  lse <- jb_logsumexp(log_unnorm)
  if (!is.finite(lse)) {
    return(numeric(n))
  }
  out <- numeric(n)
  fin_u <- is.finite(log_unnorm)
  out[fin_u] <- jb_safe_exp(log_unnorm[fin_u] - lse)
  out
}

#' Normalize JASP alternative/hypothesis strings to `"two-sided"`, `"greater"`, or `"less"`.
#'
#' Accepts `NULL`, `"two-sided"` / `"twoSided"`, `"greater"` / `"plus"` / `"+"` /
#' `"right"` / `"positive"` / `"hplus"` / `"h+"`, and `"less"` / `"minus"` / `"-"` /
#' `"left"` / `"negative"` / `"hminus"` / `"h-"`.
#' @export
jb_normalize_hypothesis <- function(alt) {
  if (is.null(alt) || length(alt) == 0L || is.na(alt[1L])) return("two-sided")
  s <- tolower(trimws(as.character(alt)[1L]))
  if (s %in% c("greater", "right", "positive", "plus", "hplus", "+", "h+")) return("greater")
  if (s %in% c("less", "left", "negative", "minus", "hminus", "-", "h-")) return("less")
  "two-sided"
}

.jb_normalize_bf_type <- function(bf_type) {
  if (is.null(bf_type) || length(bf_type) == 0L || is.na(bf_type[1L])) {
    return("BF10")
  }
  bt <- tolower(trimws(as.character(bf_type)[1L]))
  if (bt %in% c("logbf10", "log_bf10", "log(bf)", "log(bf10)")) return("LogBF10")
  if (bt == "bf01") return("BF01")
  if (bt == "bf10") return("BF10")
  "BF10"
}

#' Convert raw `BF10` (or exact `log_bf10`) into requested display scale (`BF10`, `BF01`, `LogBF10`).
#'
#' Vectorized wrapper around `jaspGraphsNg::jg_bf_display_value(..., allow_nan = TRUE)`.
#' @export
jb_recode_bf <- function(bf10 = NA_real_, bf_type = "BF10", log_bf10 = NULL) {
  bt <- .jb_normalize_bf_type(bf_type)
  b_missing <- missing(bf10) || is.null(bf10)
  l_missing <- is.null(log_bf10)
  if (!l_missing && length(log_bf10) == 0L && (b_missing || length(bf10) == 0L || (length(bf10) == 1L && is.na(bf10[1L])))) {
    return(numeric(0))
  }
  if (!b_missing && length(bf10) == 0L && l_missing) {
    return(numeric(0))
  }
  if (!b_missing && length(bf10) == 0L && !l_missing) {
    b_missing <- TRUE
  }
  n <- max(
    if (b_missing) 0L else length(bf10),
    if (l_missing) 0L else length(log_bf10)
  )
  if (n == 0L) return(NA_real_)
  b_vec <- if (b_missing) rep(NA_real_, n) else rep_len(as.numeric(bf10), n)
  l_vec <- if (l_missing || length(log_bf10) == 0L) rep(NA_real_, n) else rep_len(as.numeric(log_bf10), n)
  out <- numeric(n)
  for (i in seq_len(n)) {
    li <- if (is.na(l_vec[i])) NULL else l_vec[i]
    out[i] <- jaspGraphsNg::jg_bf_display_value(
      b_vec[i], bf_type = bt, log_bf10 = li, allow_nan = TRUE
    )
  }
  out
}

#' Return formatted Bayes factor column header via `jaspGraphsNg::jg_bf_symbol`.
#'
#' Supports directional hypotheses (`"greater"` / `"plus"` / `"+"` yielding `BF₊₀`, `BF₀₊`,
#' `log(BF₊₀)` and `"less"` / `"minus"` / `"-"` yielding `BF₋₀`, `BF₀₋`, `log(BF₋₀)`).
#' Passing `hypothesis = NULL` or `"two-sided"` returns the standard two-sided symbols
#' (`BF₁₀`, `BF₀₁`, `log(BF₁₀)`). The optional `alternative` parameter is retained as a
#' backwards-compatible alias for `hypothesis`.
#'
#' @param bf_type One of `"BF10"`, `"BF01"`, or `"LogBF10"` (defaults to `"BF10"`).
#' @param hypothesis Optional hypothesis direction (`NULL`, `"two-sided"`, `"greater"` / `"plus"` / `"+"`,
#'   or `"less"` / `"minus"` / `"-"`).
#' @param alternative Backwards-compatible alias for `hypothesis` used only when `hypothesis` is `NULL`.
#' @return Length-1 character vector containing the Unicode-formatted Bayes factor header.
#' @export
jb_bf_header <- function(bf_type = c("BF10", "BF01", "LogBF10"),
                         hypothesis = NULL,
                         alternative = NULL) {
  bt <- .jb_normalize_bf_type(bf_type)
  hyp_raw <- if (!is.null(hypothesis)) hypothesis else alternative
  jaspGraphsNg::jg_bf_symbol(bt, hypothesis = jb_normalize_hypothesis(hyp_raw))
}

#' Return formatted inclusion Bayes factor column header matching `jaspGraphsNg::jg_bf_incl_symbol`.
#'
#' Passing `hypothesis = NULL` or `"two-sided"` delegates directly to
#' `jaspGraphsNg::jg_bf_incl_symbol` (`BFᵢₙcₗ`, `BFₑₓcₗ`, `log(BFᵢₙcₗ)`).
#' Directional hypotheses append the matching Unicode subscript (`₊` for `"greater"` / `"plus"` / `"+"`
#' and `₋` for `"less"` / `"minus"` / `"-"`), yielding `BFᵢₙcₗ₊`, `BFₑₓcₗ₊`, `log(BFᵢₙcₗ₊)` or
#' `BFᵢₙcₗ₋`, `BFₑₓcₗ₋`, `log(BFᵢₙcₗ₋)`.
#'
#' @param bf_type One of `"BF10"`, `"BF01"`, or `"LogBF10"` (defaults to `"BF10"`).
#' @param hypothesis Optional hypothesis direction (`NULL`, `"two-sided"`, `"greater"` / `"plus"` / `"+"`,
#'   or `"less"` / `"minus"` / `"-"`).
#' @return Length-1 character vector containing the Unicode-formatted inclusion BF header.
#' @export
jb_bf_incl_header <- function(bf_type = c("BF10", "BF01", "LogBF10"),
                              hypothesis = NULL) {
  bt <- .jb_normalize_bf_type(bf_type)
  hyp <- jb_normalize_hypothesis(hypothesis)
  if (hyp == "two-sided") {
    return(jaspGraphsNg::jg_bf_incl_symbol(bt))
  }
  dir_sub <- if (hyp == "greater") "\u208a" else "\u208b"
  if (bt == "BF01") return(paste0("BF\u2091\u2093c\u2097", dir_sub))
  if (bt == "LogBF10") return(paste0("log(BF\u1d62\u2099c\u2097", dir_sub, ")"))
  paste0("BF\u1d62\u2099c\u2097", dir_sub)
}

#' Vectorized Vovk-Sellke Maximum p-Ratio upper bound on BF10: `1 / (-e * p * ln(p))` for `0 < p < 1/e`.
#' @export
jb_vovk_sellke_mpr <- function(p) {
  pv <- as.numeric(p)
  inv_e <- exp(-1.0)
  e_val <- exp(1.0)
  out <- numeric(length(pv))
  for (i in seq_along(pv)) {
    x <- pv[i]
    if (!is.finite(x) || x < 0.0) {
      out[i] <- NA_real_
    } else if (x <= 0.0) {
      out[i] <- Inf
    } else if (x >= inv_e) {
      out[i] <- 1.0
    } else {
      out[i] <- 1.0 / (-e_val * x * log(x))
    }
  }
  out
}
