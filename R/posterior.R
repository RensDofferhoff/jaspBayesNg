# Posterior credible intervals (Chen-Shao HPD, equal-tailed) and weighted empirical quantiles.

#' Compute Chen-Shao shortest highest posterior density (HPD) interval.
#' @export
jb_hpd_interval <- function(draws, prob = 0.95) {
  x <- as.numeric(draws)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) return(c(NA_real_, NA_real_))
  if (n == 1L) return(c(x[1L], x[1L]))
  x <- sort(x)
  p <- min(max(as.numeric(prob)[1L], 0.0), 1.0)
  span <- max(1L, min(n - 1L, as.integer(floor(p * n))))
  n_gaps <- n - span
  widths <- x[(1L + span):n] - x[seq_len(n_gaps)]
  best <- which.min(widths)
  c(x[best], x[best + span])
}

#' Compute Type-7 equal-tailed credible interval.
#' @export
jb_equal_tailed_interval <- function(draws, prob = 0.95) {
  x <- as.numeric(draws)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(c(NA_real_, NA_real_))
  alpha <- 1.0 - min(max(as.numeric(prob)[1L], 0.0), 1.0)
  unname(as.numeric(stats::quantile(x, probs = c(alpha / 2.0, 1.0 - alpha / 2.0), type = 7L, names = FALSE)))
}

#' Summarize posterior draws (mean, median, sd, lower, upper).
#' @export
jb_summarize_posterior_draws <- function(draws, ci_level = 0.95, interval = c("equal_tailed", "hpd")) {
  interval <- match.arg(interval)
  x <- as.numeric(draws)
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(list(mean = NA_real_, median = NA_real_, sd = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  ci <- if (interval == "hpd") jb_hpd_interval(x, ci_level) else jb_equal_tailed_interval(x, ci_level)
  list(
    mean   = mean(x),
    median = stats::median(x),
    sd     = if (length(x) > 1L) stats::sd(x) else 0.0,
    lower  = ci[1L],
    upper  = ci[2L]
  )
}

#' Exact deterministic weighted empirical CDF midpoint quantiles.
#' @export
jb_weighted_quantiles <- function(values, weights, probs) {
  v <- as.numeric(values)
  w <- as.numeric(weights)
  ok <- is.finite(v) & is.finite(w) & (w > 0)
  v <- v[ok]
  w <- w[ok]
  ps <- as.numeric(probs)
  if (length(v) == 0L) return(rep(NA_real_, length(ps)))
  if (length(v) == 1L) return(rep(v[1L], length(ps)))
  ord <- order(v)
  v <- v[ord]
  w <- w[ord] / sum(w)
  cdf <- cumsum(w) - 0.5 * w
  stats::approx(x = cdf, y = v, xout = ps, yleft = v[1L], yright = v[length(v)], ties = "ordered")$y
}
