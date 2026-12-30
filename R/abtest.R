# Pure-R shared Bayesian A/B Test workflow helpers and Vega-Lite v6 plot builders.
#
# Zero CRAN engine dependencies (`abtest` stays inside individual R NG modules).
# Takes plain numeric inputs/outputs so both `jaspFrequenciesNg` (`ABTestBayesian`)
# and `jaspSummaryStatisticsNg` (`SummaryStatsABTestBayesian`) emit identical
# log-space tables and theme-free clipped Vega-Lite v6 charts matching `jasp_bayes.abtest`.

.jb_decode_lbl <- function(s) {
  if (is.null(s) || length(s) == 0L) return("")
  jaspNg::jasp_decode(as.character(s)[1L])
}

.jb_fmt_unique_ticks <- function(vals) {
  cand2 <- sprintf("%.2f", vals)
  if (length(unique(cand2)) == length(vals)) return(cand2)
  cand3 <- sprintf("%.3g", vals)
  if (length(unique(cand3)) == length(vals)) return(cand3)
  cand4 <- sprintf("%.4g", vals)
  if (length(unique(cand4)) == length(vals)) return(cand4)
  as.character(vals)
}

#' Standard JASP Bayesian A/B Test directionality footnote.
#' @export
JB_AB_TEST_FOOTNOTE <- "A positive log odds ratio means that the success rate in Group 2 is higher than in Group 1."

#' Human-readable axis/title label for Bayesian A/B Test parameter scales.
#'
#' Accepts both JASP QML camelCase names (`"logOddsRatio"`, `"oddsRatio"`,
#' `"relativeRisk"`, `"absoluteRisk"`, `"p1P2"`, `"p1"`, `"p2"`) and CRAN `abtest`
#' short codes (`"logor"`, `"or"`, `"rrisk"`, `"arisk"`, `"p1p2"`).
#'
#' @param what Character scalar naming the A/B test parameter scale.
#' @return Decoded human-readable label string.
#' @export
jb_ab_what_label <- function(what) {
  key <- as.character(what)[1L]
  if (is.na(key)) return("")
  switch(key,
    logOddsRatio = "Log Odds Ratio",
    logor        = "Log Odds Ratio",
    oddsRatio    = "Odds Ratio",
    or           = "Odds Ratio",
    relativeRisk = "Relative Risk",
    rrisk        = "Relative Risk",
    absoluteRisk = "Absolute Risk",
    arisk        = "Absolute Risk",
    p1P2         = "p1 & p2",
    p1p2         = "p1 & p2",
    p1           = "p1",
    p2           = "p2",
    .jb_decode_lbl(key)
  )
}

#' Validate and normalize `(H1, H+, H-, H0)` prior model probabilities to sum to 1.
#'
#' Returns a named numeric vector `c("H1" = ..., "H+" = ..., "H-" = ..., "H0" = ...)`
#' compatible directly with `abtest::ab_test(..., prior_prob = ...)` and `jb_ab_test_rows()`.
#'
#' @param prior_h1 Prior weight for two-sided alternative `H1` (log odds ratio != 0).
#' @param prior_h_plus Prior weight for positive alternative `H+` (log odds ratio > 0).
#' @param prior_h_minus Prior weight for negative alternative `H-` (log odds ratio < 0).
#' @param prior_h0 Prior weight for point null `H0` (log odds ratio = 0).
#' @return Named numeric vector of normalized prior probabilities summing to 1.
#' @export
jb_normalize_ab_model_priors <- function(prior_h1, prior_h_plus, prior_h_minus, prior_h0) {
  raw <- c(
    "H1" = as.numeric(prior_h1)[1L],
    "H+" = as.numeric(prior_h_plus)[1L],
    "H-" = as.numeric(prior_h_minus)[1L],
    "H0" = as.numeric(prior_h0)[1L]
  )
  if (any(!is.finite(raw)) || any(raw < 0.0)) {
    stop("Model prior probabilities must be finite and non-negative.", call. = FALSE)
  }
  w_max <- max(raw)
  if (!is.finite(w_max) || w_max <= 0.0) {
    stop("At least one hypothesis must have positive prior model probability.", call. = FALSE)
  }
  scaled <- raw / w_max
  scaled / sum(scaled)
}

#' Build deterministic proportional cumulative count sequence from scalar A/B summary totals.
#'
#' Mirrors `jasp_bayes.abtest.ab_proportional_sequence` for summary-statistics sequential
#' analysis, returning a `data.frame(y1, n1, y2, n2)` usable directly as `abtest::ab_test(data = ...)`.
#'
#' @param y1,n1 Group 1 successes and sample size.
#' @param y2,n2 Group 2 successes and sample size.
#' @param max_steps Maximum number of proportional checkpoints (default `50L`).
#' @return `data.frame` with integer columns `y1`, `n1`, `y2`, `n2`.
#' @export
jb_ab_proportional_sequence <- function(y1, n1, y2, n2, max_steps = 50L) {
  y1_i <- as.integer(y1)[1L]
  n1_i <- as.integer(n1)[1L]
  y2_i <- as.integer(y2)[1L]
  n2_i <- as.integer(n2)[1L]
  empty <- data.frame(
    y1 = integer(0),
    n1 = integer(0),
    y2 = integer(0),
    n2 = integer(0),
    stringsAsFactors = FALSE
  )
  if (any(!is.finite(c(y1_i, n1_i, y2_i, n2_i)))) {
    stop("Counts y1, n1, y2, n2 must be finite integers.", call. = FALSE)
  }
  n_total <- n1_i + n2_i
  if (n_total <= 0L) return(empty)

  ms <- max(2L, as.integer(max_steps)[1L])
  n_steps <- min(max(n_total, 2L), ms)
  fracs <- seq(1.0 / n_steps, 1.0, length.out = n_steps)

  y1_seq <- integer(0)
  n1_seq <- integer(0)
  y2_seq <- integer(0)
  n2_seq <- integer(0)
  last_tot <- 0L

  for (f in fracs) {
    n1_k <- max(0L, as.integer(round(n1_i * f)))
    n2_k <- max(0L, as.integer(round(n2_i * f)))
    y1_k <- min(n1_k, max(0L, as.integer(round(y1_i * f))))
    y2_k <- min(n2_k, max(0L, as.integer(round(y2_i * f))))
    tot_k <- n1_k + n2_k
    if (tot_k == 0L || tot_k == last_tot) next
    last_tot <- tot_k
    y1_seq <- c(y1_seq, y1_k)
    n1_seq <- c(n1_seq, n1_k)
    y2_seq <- c(y2_seq, y2_k)
    n2_seq <- c(n2_seq, n2_k)
  }

  # Ensure exact observed final totals on the last row when inputs are valid counts
  k_len <- length(n1_seq)
  if (k_len > 0L && last_tot == n_total && n1_i >= 0L && n2_i >= 0L &&
      y1_i >= 0L && y1_i <= n1_i && y2_i >= 0L && y2_i <= n2_i) {
    y1_seq[k_len] <- y1_i
    n1_seq[k_len] <- n1_i
    y2_seq[k_len] <- y2_i
    n2_seq[k_len] <- n2_i
  }

  data.frame(
    y1 = y1_seq,
    n1 = n1_seq,
    y2 = y2_seq,
    n2 = n2_seq,
    stringsAsFactors = FALSE
  )
}

.jb_ab_hyp_label <- function(h) {
  switch(as.character(h)[1L],
    "H1" = "Log odds ratio \u2260 0",
    "H+" = "Log odds ratio > 0",
    "H-" = "Log odds ratio < 0",
    "H0" = "Log odds ratio = 0",
    .jb_decode_lbl(h)
  )
}

.jb_extract_hyp_vec <- function(x, hyps, aliases = NULL, default_h0 = NULL) {
  n_h <- length(hyps)
  nms <- names(x)
  if (!is.null(nms)) {
    out <- rep(NA_real_, n_h)
    for (i in seq_len(n_h)) {
      h <- hyps[i]
      if (h %in% nms) {
        out[i] <- as.numeric(x[[h]])[1L]
      } else if (!is.null(aliases) && !is.null(aliases[[h]])) {
        hit <- intersect(aliases[[h]], nms)
        if (length(hit) > 0L) {
          out[i] <- as.numeric(x[[hit[1L]]])[1L]
        } else if (identical(h, "H0") && !is.null(default_h0)) {
          out[i] <- default_h0
        }
      } else if (identical(h, "H0") && !is.null(default_h0)) {
        out[i] <- default_h0
      }
    }
    return(out)
  }
  xv <- as.numeric(x)
  if (length(xv) != n_h) {
    stop(
      sprintf("Unnamed vector length (%d) must match hypothesis_order length (%d).", length(xv), n_h),
      call. = FALSE
    )
  }
  xv
}

#' Build ordered Bayesian A/B Test model comparison table rows strictly in log-space.
#'
#' Mirrors `jasp_bayes.abtest.build_ab_test_rows`. Accepts plain numeric vectors (named or
#' positional matching `hypothesis_order`) — including direct outputs from `abtest::ab_test`
#' where `log_bfs` uses names `bf10`, `bfplus0`, `bfminus0` (with `H0 = 0` implied).
#'
#' @param prior_probs Numeric vector of prior model probabilities (named or positional).
#' @param post_probs Numeric vector of posterior model probabilities, or `NULL` to compute
#'   via `jb_compute_php_from_log_bfs(log_bfs, prior_probs)`.
#' @param log_bfs Numeric vector of log Bayes factors vs `H0` (named or positional).
#' @param bf_type Display scale: `"BF10"`, `"BF01"`, or `"LogBF10"`.
#' @param hypothesis_order Character vector of hypotheses (default `c("H1", "H+", "H-", "H0")`).
#' @param keys Length-4 character vector of output row keys (default
#'   `c("models", "prior_prob", "post_prob", "bf")`).
#' @param bayes_factor_order Row ordering strategy: `"bestModelTop"` (default),
#'   `"nullModelTop"`, or `"given"` (preserve `hypothesis_order`).
#' @return List of named row lists ready for `jaspNg::jasp_report()$table()`.
#' @export
jb_ab_test_rows <- function(prior_probs,
                            post_probs,
                            log_bfs,
                            bf_type = "BF10",
                            hypothesis_order = c("H1", "H+", "H-", "H0"),
                            keys = c("models", "prior_prob", "post_prob", "bf"),
                            bayes_factor_order = c("bestModelTop", "nullModelTop", "given")) {
  bayes_factor_order <- match.arg(bayes_factor_order)
  hyps <- as.character(hypothesis_order)
  ks <- as.character(keys)
  if (length(ks) != 4L) {
    stop("keys must be a character vector of length 4.", call. = FALSE)
  }
  if (length(hyps) == 0L) return(list())

  lbf_aliases <- list(
    "H1" = c("bf10", "log_bf10"),
    "H+" = c("bfplus0", "log_bf_plus_0"),
    "H-" = c("bfminus0", "log_bf_minus_0"),
    "H0" = c("bf00", "log_bf00")
  )
  pr_vec <- .jb_extract_hyp_vec(prior_probs, hyps)
  lbf_vec <- .jb_extract_hyp_vec(log_bfs, hyps, aliases = lbf_aliases, default_h0 = 0.0)
  po_vec <- if (is.null(post_probs)) {
    jb_compute_php_from_log_bfs(lbf_vec, prior_weights = pr_vec)
  } else {
    .jb_extract_hyp_vec(post_probs, hyps)
  }

  active <- which(is.finite(pr_vec) & pr_vec > 0.0)
  if (length(active) == 0L) return(list())

  # Canonical tie-break order matches Python `abtest.build_ab_test_rows`: H0, H+, H-, H1
  pref_names <- c("H0", "H+", "H-", "H1")
  pref_idx <- match(pref_names, hyps)
  pref_idx <- pref_idx[!is.na(pref_idx) & (pref_idx %in% active)]
  extra_idx <- setdiff(active, pref_idx)
  canon_active <- c(pref_idx, extra_idx)

  if (bayes_factor_order == "bestModelTop") {
    po_act <- po_vec[canon_active]
    po_act[!is.finite(po_act)] <- -Inf
    ordered <- canon_active[order(po_act, decreasing = TRUE)]
  } else if (bayes_factor_order == "nullModelTop") {
    h0_idx <- which(hyps == "H0")
    h0_act <- intersect(h0_idx, active)
    rest_names <- c("H+", "H-", "H1")
    rest_pref <- match(rest_names, hyps)
    rest_pref <- rest_pref[!is.na(rest_pref) & (rest_pref %in% active)]
    rest_other <- setdiff(active, c(h0_act, rest_pref))
    ordered <- c(h0_act, rest_pref, rest_other)
  } else {
    ordered <- active
  }

  top_idx <- ordered[1L]
  ref_lbf <- lbf_vec[top_idx]
  labels <- vapply(hyps, .jb_ab_hyp_label, character(1L), USE.NAMES = FALSE)

  out <- vector("list", length(ordered))
  for (k in seq_along(ordered)) {
    i <- ordered[k]
    diff_lbf <- if (i == top_idx) {
      0.0
    } else if (is.finite(ref_lbf)) {
      lbf_vec[i] - ref_lbf
    } else {
      lbf_vec[i]
    }
    bf_disp <- jb_recode_bf(jb_safe_exp(diff_lbf), bf_type = bf_type, log_bf10 = diff_lbf)
    out[[k]] <- stats::setNames(
      list(labels[i], pr_vec[i], po_vec[i], bf_disp),
      ks
    )
  }
  out
}

#' Build Group 1 / Group 2 descriptives rows (`group`, `counts`, `total`, `proportion`).
#'
#' Mirrors `jasp_bayes.abtest.build_ab_descriptives_rows`.
#'
#' @param y1,n1 Group 1 successes and total sample size.
#' @param y2,n2 Group 2 successes and total sample size.
#' @return 2-element list of row lists ready for `jaspNg::jasp_report()$table()`.
#' @export
jb_ab_descriptives_rows <- function(y1, n1, y2, n2) {
  y1_i <- as.integer(y1)[1L]
  n1_i <- as.integer(n1)[1L]
  y2_i <- as.integer(y2)[1L]
  n2_i <- as.integer(n2)[1L]
  list(
    list(
      group      = "Group 1",
      counts     = y1_i,
      total      = n1_i,
      proportion = if (is.finite(n1_i) && n1_i > 0L) as.numeric(y1_i) / as.numeric(n1_i) else NaN
    ),
    list(
      group      = "Group 2",
      counts     = y2_i,
      total      = n2_i,
      proportion = if (is.finite(n2_i) && n2_i > 0L) as.numeric(y2_i) / as.numeric(n2_i) else NaN
    )
  )
}

# ── Theme-Free Clipped Vega-Lite v6 Plot Builders ────────────────────────────

#' Theme-free Vega-Lite v6 multi-curve density plot for A/B Test `p1 & p2`.
#'
#' Mirrors `jasp_bayes.abtest.plot_ab_p1p2`. Accepts:
#' - a named or unnamed list of density vectors paired with `x_grid`,
#' - a named or unnamed list of `list(x = ..., y = ...)` (or `density = ...`) objects (`x_grid = NULL`),
#' - a numeric matrix of curve columns paired with `x_grid`, or
#' - a long `data.frame` with columns `(x, density/y, curve/label/group)`.
#'
#' @param curves Curve densities (list, matrix, or long data.frame).
#' @param x_grid Optional numeric x-axis grid shared across curves.
#' @param x_label X-axis title (default `"Probability"`).
#' @param y_label Y-axis title (default `"Density"`).
#' @param title Optional chart title (default `""`, omitted when empty).
#' @param width,height Plot dimensions in pixels.
#' @param curve_names Optional explicit curve labels overriding list/matrix names.
#' @return Theme-free `jasp_vl_spec` Vega-Lite v6 chart (`clip = TRUE`, zero `jasp_zoom`).
#' @export
jb_plot_ab_p1p2 <- function(curves,
                            x_grid = NULL,
                            x_label = "Probability",
                            y_label = "Density",
                            title = "",
                            width = 460L,
                            height = 320L,
                            curve_names = NULL) {
  x_lbl <- .jb_decode_lbl(x_label)
  y_lbl <- .jb_decode_lbl(y_label)
  title_lbl <- if (!is.null(title) && nzchar(as.character(title)[1L])) .jb_decode_lbl(title) else NULL

  if (is.data.frame(curves)) {
    y_col <- if ("density" %in% names(curves)) "density" else if ("y" %in% names(curves)) "y" else NULL
    c_col <- if ("curve" %in% names(curves)) "curve" else if ("label" %in% names(curves)) "label" else if ("group" %in% names(curves)) "group" else NULL
    if (is.null(y_col) || is.null(c_col) || !("x" %in% names(curves))) {
      stop("data.frame `curves` must contain columns x, density/y, and curve/label/group.", call. = FALSE)
    }
    x_all <- as.numeric(curves[["x"]])
    d_all <- as.numeric(curves[[y_col]])
    c_all <- vapply(as.character(curves[[c_col]]), .jb_decode_lbl, character(1L), USE.NAMES = FALSE)
    ok <- is.finite(x_all) & is.finite(d_all)
    df <- data.frame(x = x_all[ok], density = d_all[ok], curve = c_all[ok], stringsAsFactors = FALSE)
    curve_order <- unique(df$curve)
  } else {
    if (is.matrix(curves)) {
      nc <- ncol(curves)
      if (nc == 0L) stop("curves must contain at least one curve.", call. = FALSE)
      c_list <- lapply(seq_len(nc), function(j) as.numeric(curves[, j]))
      names(c_list) <- colnames(curves)
    } else if (is.list(curves)) {
      c_list <- curves
    } else {
      stop("curves must be a list, matrix, or data.frame.", call. = FALSE)
    }
    if (length(c_list) == 0L) stop("curves must contain at least one curve.", call. = FALSE)

    raw_names <- if (!is.null(curve_names)) {
      as.character(curve_names)
    } else if (!is.null(names(c_list))) {
      nm <- names(c_list)
      bad <- is.na(nm) | !nzchar(nm)
      if (any(bad)) nm[bad] <- sprintf("Curve %d", which(bad))
      nm
    } else {
      sprintf("Curve %d", seq_along(c_list))
    }
    if (length(raw_names) != length(c_list)) {
      stop("curve_names length must match number of curves.", call. = FALSE)
    }
    clean_names <- vapply(raw_names, .jb_decode_lbl, character(1L), USE.NAMES = FALSE)
    curve_order <- unique(clean_names)

    parts <- vector("list", length(c_list))
    for (i in seq_along(c_list)) {
      el <- c_list[[i]]
      if (is.list(el)) {
        yi <- as.numeric(if (!is.null(el$y)) el$y else el$density)
        xi <- if (!is.null(el$x)) as.numeric(el$x) else if (!is.null(x_grid)) as.numeric(x_grid) else seq(0.0, 1.0, length.out = length(yi))
      } else {
        yi <- as.numeric(el)
        xi <- if (!is.null(x_grid)) as.numeric(x_grid) else seq(0.0, 1.0, length.out = length(yi))
      }
      if (length(xi) != length(yi) || length(xi) == 0L) {
        stop(sprintf("Curve '%s' must have non-empty equal-length x and y vectors.", clean_names[i]), call. = FALSE)
      }
      ok <- is.finite(xi) & is.finite(yi)
      parts[[i]] <- data.frame(
        x       = xi[ok],
        density = yi[ok],
        curve   = rep(clean_names[i], sum(ok)),
        stringsAsFactors = FALSE
      )
    }
    df <- do.call(rbind, parts)
  }

  if (nrow(df) == 0L) {
    stop("jb_plot_ab_p1p2 requires at least one finite curve point.", call. = FALSE)
  }

  col_enc <- jaspGraphsNg::vl_n(
    "curve",
    title  = NULL,
    sort   = curve_order,
    legend = jaspGraphsNg::vl_legend(title = NULL)
  )

  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))),
      y     = jaspGraphsNg::vl_q("density", title = y_lbl, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Curve"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = y_lbl)
      )
    ) |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(width),
      height = as.integer(height),
      title  = title_lbl
    )
}

#' Theme-free Vega-Lite v6 sequential posterior hypothesis probability plot.
#'
#' Mirrors `jasp_bayes.abtest.plot_ab_sequential`. Accepts either:
#' - wide format: `steps` (length `T`) and `prob_matrix` (`T x M` matrix, data.frame, or list of `M`
#'   vectors) with `model_names` (length `M`, or column names when `model_names` is omitted), OR
#' - long format: equal-length vectors `steps`, `prob_matrix` (probabilities), and `model_names`.
#'
#' @param steps Numeric vector of sequential sample sizes / checkpoint steps.
#' @param prob_matrix Matrix/data.frame (`length(steps) x n_models`), list of column vectors,
#'   or long-format probability vector.
#' @param model_names Model labels (default `c("H1", "H+", "H-", "H0")`).
#' @param width,height Plot dimensions in pixels.
#' @param x_label X-axis title (default `"n"`).
#' @param y_label Y-axis title (default `"Posterior Probability"`).
#' @param legend_title Legend title (default `"Hypothesis"`).
#' @return Theme-free layered `jasp_vl_spec` Vega-Lite v6 chart (`clip = TRUE`, zero `jasp_zoom`).
#' @export
jb_plot_ab_sequential <- function(steps,
                                  prob_matrix,
                                  model_names = c("H1", "H+", "H-", "H0"),
                                  width = 520L,
                                  height = 320L,
                                  x_label = "n",
                                  y_label = "Posterior Probability",
                                  legend_title = "Hypothesis") {
  x_lbl <- .jb_decode_lbl(x_label)
  y_lbl <- .jb_decode_lbl(y_label)
  leg_lbl <- .jb_decode_lbl(legend_title)
  steps_num <- as.numeric(steps)
  if (length(steps_num) == 0L) {
    stop("steps must be non-empty.", call. = FALSE)
  }

  model_names_missing <- missing(model_names)

  if (is.matrix(prob_matrix) || is.data.frame(prob_matrix)) {
    mat <- as.matrix(prob_matrix)
    nr <- nrow(mat)
    nc <- ncol(mat)
    if (nr != length(steps_num) || nc == 0L) {
      stop(
        sprintf("prob_matrix dimensions (%d x %d) must match length(steps) = %d.", nr, nc, length(steps_num)),
        call. = FALSE
      )
    }
    cn <- colnames(mat)
    m_names <- if (model_names_missing && !is.null(cn) && length(cn) == nc) {
      as.character(cn)
    } else if (length(model_names) == nc) {
      as.character(model_names)
    } else if (!is.null(cn) && length(cn) == nc) {
      as.character(cn)
    } else {
      stop(
        sprintf("model_names length (%d) does not match ncol(prob_matrix) (%d).", length(model_names), nc),
        call. = FALSE
      )
    }
    m_names <- vapply(m_names, .jb_decode_lbl, character(1L), USE.NAMES = FALSE)
    parts <- lapply(seq_len(nc), function(j) {
      data.frame(
        step  = steps_num,
        prob  = as.numeric(mat[, j]),
        model = rep(m_names[j], nr),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, parts)
    mod_ord <- unique(m_names)
  } else if (is.list(prob_matrix)) {
    nc <- length(prob_matrix)
    if (nc == 0L) stop("prob_matrix list must be non-empty.", call. = FALSE)
    ln <- names(prob_matrix)
    m_names <- if (model_names_missing && !is.null(ln) && length(ln) == nc) {
      as.character(ln)
    } else if (length(model_names) == nc) {
      as.character(model_names)
    } else if (!is.null(ln) && length(ln) == nc) {
      as.character(ln)
    } else {
      stop(
        sprintf("model_names length (%d) does not match length(prob_matrix) (%d).", length(model_names), nc),
        call. = FALSE
      )
    }
    m_names <- vapply(m_names, .jb_decode_lbl, character(1L), USE.NAMES = FALSE)
    parts <- lapply(seq_len(nc), function(j) {
      pv <- as.numeric(prob_matrix[[j]])
      if (length(pv) != length(steps_num)) {
        stop(sprintf("Series '%s' length (%d) must match length(steps) (%d).", m_names[j], length(pv), length(steps_num)), call. = FALSE)
      }
      data.frame(
        step  = steps_num,
        prob  = pv,
        model = rep(m_names[j], length(steps_num)),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, parts)
    mod_ord <- unique(m_names)
  } else {
    pv <- as.numeric(prob_matrix)
    mn <- vapply(as.character(model_names), .jb_decode_lbl, character(1L), USE.NAMES = FALSE)
    if (length(pv) != length(steps_num)) {
      stop("In long format, steps and prob_matrix must have the same length.", call. = FALSE)
    }
    if (length(mn) == 1L) {
      mn <- rep(mn, length(steps_num))
    } else if (length(mn) != length(steps_num)) {
      stop("In long format, model_names must have length 1 or match length(steps).", call. = FALSE)
    }
    df <- data.frame(step = steps_num, prob = pv, model = mn, stringsAsFactors = FALSE)
    mod_ord <- unique(mn)
  }

  ok <- is.finite(df$step) & is.finite(df$prob)
  df <- df[ok, , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("jb_plot_ab_sequential requires at least one finite (step, prob) point.", call. = FALSE)
  }
  mod_ord <- intersect(mod_ord, unique(df$model))

  col_enc <- jaspGraphsNg::vl_n(
    "model",
    title  = leg_lbl,
    sort   = mod_ord,
    legend = jaspGraphsNg::vl_legend(title = leg_lbl)
  )
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))

  lines <- jaspGraphsNg::vl_chart() |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("step", title = x_lbl),
      y     = jaspGraphsNg::vl_q("prob", title = y_lbl, scale = y_scale),
      color = col_enc
    )

  pts <- jaspGraphsNg::vl_chart() |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("step", title = x_lbl),
      y     = jaspGraphsNg::vl_q("prob", title = y_lbl, scale = y_scale),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("model:N", title = leg_lbl),
        jaspGraphsNg::vl_tooltip("step:Q", title = x_lbl),
        jaspGraphsNg::vl_tooltip("prob:Q", format = ".3f", title = y_lbl)
      )
    )

  jaspGraphsNg::vl_layer(lines, pts, data = df) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' 2D Bayes Factor Robustness Check heatmap (`mu_psi` x `sigma_psi`) on log10(BF) scale.
#'
#' Mirrors `jasp_bayes.abtest.plot_ab_robustness_heatmap`. Accepts:
#' - a matrix `bf_mat` of shape `length(sigma_grid) x length(mu_grid)` (rows = `sigma_grid`,
#'   cols = `mu_grid`, auto-transposing if non-square `length(mu_grid) x length(sigma_grid)`),
#' - a flat vector of length `length(sigma_grid) * length(mu_grid)` (row-major over `sigma_grid` x `mu_grid`), OR
#' - equal-length coordinate triples `(mu_grid, sigma_grid, bf_mat)` (as from `expand.grid`).
#'
#' @param mu_grid Numeric vector of prior mean grid values (or flattened coordinates).
#' @param sigma_grid Numeric vector of prior SD grid values (or flattened coordinates).
#' @param bf_mat Matrix or numeric vector of positive Bayes factors.
#' @param bf_label Legend/tooltip Bayes factor label (default `"BF10"`).
#' @param width,height Plot dimensions in pixels.
#' @return Theme-free `jasp_vl_spec` Vega-Lite v6 heatmap chart (zero `jasp_zoom`).
#' @export
jb_plot_ab_robustness_heatmap <- function(mu_grid,
                                          sigma_grid,
                                          bf_mat,
                                          bf_label = "BF10",
                                          width = 480L,
                                          height = 360L) {
  mu_num <- as.numeric(mu_grid)
  sg_num <- as.numeric(sigma_grid)
  if (length(mu_num) == 0L || length(sg_num) == 0L) {
    stop("Robustness heatmap requires non-empty mu_grid and sigma_grid.", call. = FALSE)
  }

  is_triples <- !is.matrix(bf_mat) &&
    length(bf_mat) == length(mu_num) &&
    length(mu_num) == length(sg_num) &&
    (length(unique(round(mu_num, 6L))) < length(mu_num) ||
     length(unique(round(sg_num, 6L))) < length(sg_num) ||
     length(bf_mat) == 1L)

  if (is_triples) {
    mu_r <- round(mu_num, 6L)
    sg_r <- round(sg_num, 6L)
    bf_n <- as.numeric(bf_mat)
    mu_u <- sort(unique(mu_r))
    sg_u <- sort(unique(sg_r), decreasing = TRUE)
    mat <- matrix(NA_real_, nrow = length(sg_u), ncol = length(mu_u))
    for (i in seq_along(bf_n)) {
      mi <- match(mu_r[i], mu_u)
      si <- match(sg_r[i], sg_u)
      bv <- bf_n[i]
      if (!is.na(mi) && !is.na(si) && is.finite(bv) && bv > 0.0) {
        mat[si, mi] <- bv
      }
    }
  } else {
    n_mu <- length(mu_num)
    n_sg <- length(sg_num)
    if (is.matrix(bf_mat)) {
      raw_m <- matrix(as.numeric(bf_mat), nrow = nrow(bf_mat), ncol = ncol(bf_mat))
      if (nrow(raw_m) == n_sg && ncol(raw_m) == n_mu) {
        mat_raw <- raw_m
      } else if (nrow(raw_m) == n_mu && ncol(raw_m) == n_sg) {
        mat_raw <- t(raw_m)
      } else {
        stop(
          sprintf("bf_mat dim (%d x %d) does not match sigma_grid (%d) x mu_grid (%d).",
                  nrow(raw_m), ncol(raw_m), n_sg, n_mu),
          call. = FALSE
        )
      }
    } else {
      bf_v <- as.numeric(bf_mat)
      if (length(bf_v) != n_sg * n_mu) {
        stop(
          sprintf("bf_mat length (%d) does not match length(sigma_grid) * length(mu_grid) (%d).",
                  length(bf_v), n_sg * n_mu),
          call. = FALSE
        )
      }
      mat_raw <- matrix(bf_v, nrow = n_sg, ncol = n_mu, byrow = TRUE)
    }
    mu_ord <- order(mu_num, decreasing = FALSE)
    sg_ord <- order(sg_num, decreasing = TRUE)
    mu_u <- mu_num[mu_ord]
    sg_u <- sg_num[sg_ord]
    mat <- mat_raw[sg_ord, mu_ord, drop = FALSE]
    mat[!is.finite(mat) | mat <= 0.0] <- NA_real_
  }

  mu_labels <- .jb_fmt_unique_ticks(mu_u)
  sg_labels <- .jb_fmt_unique_ticks(sg_u)

  jaspGraphsNg::jg_heatmap(
    row_labels      = sg_labels,
    col_labels      = mu_labels,
    values          = mat,
    value_label     = .jb_decode_lbl(bf_label),
    x_label         = "Prior mean \u03bc\u03c8",
    y_label         = "Prior SD \u03c3\u03c8",
    annotate        = (length(sg_u) <= 10L && length(mu_u) <= 10L),
    value_format    = ".2f",
    color_scheme    = "redblue",
    domain_mid      = 1.0,
    log_scale       = TRUE,
    auto_text_color = TRUE,
    width           = as.integer(width),
    height          = as.integer(height)
  )
}

#' Theme-free Vega-Lite v6 prior density curve plot for Bayesian A/B Test.
#'
#' Mirrors `jasp_bayes.abtest.plot_ab_prior`.
#'
#' @param x_grid Numeric vector of parameter grid coordinates.
#' @param y_grid Numeric vector of prior density values.
#' @param x_label X-axis title (default `"Log Odds Ratio"`).
#' @param width,height Plot dimensions in pixels.
#' @param y_label Y-axis title (default `"Density"`).
#' @param x_domain Optional length-2 numeric x-axis domain (defaults to `[0, 1]` for `"p1"`/`"p2"`,
#'   unbounded `zero = FALSE` otherwise).
#' @param title Optional chart title (default `""`, omitted when empty).
#' @return Theme-free `jasp_vl_spec` Vega-Lite v6 chart (`clip = TRUE`, zero `jasp_zoom`).
#' @export
jb_plot_ab_prior <- function(x_grid,
                             y_grid,
                             x_label = "Log Odds Ratio",
                             width = 460L,
                             height = 300L,
                             y_label = "Density",
                             x_domain = NULL,
                             title = "") {
  x_arr <- as.numeric(x_grid)
  y_arr <- as.numeric(y_grid)
  if (length(x_arr) != length(y_arr) || length(x_arr) < 2L) {
    stop("x_grid and y_grid must be same-length numeric vectors of length >= 2.", call. = FALSE)
  }
  ok <- is.finite(x_arr) & is.finite(y_arr)
  x_arr <- x_arr[ok]
  y_arr <- y_arr[ok]
  if (length(x_arr) < 2L) {
    stop("jb_plot_ab_prior requires at least 2 finite (x, y) points.", call. = FALSE)
  }

  x_lbl <- .jb_decode_lbl(x_label)
  y_lbl <- .jb_decode_lbl(y_label)
  title_lbl <- if (!is.null(title) && nzchar(as.character(title)[1L])) .jb_decode_lbl(title) else NULL

  y_max <- max(y_arr, na.rm = TRUE)
  if (!is.finite(y_max) || y_max <= 0.0) y_max <- 1.0
  x_scale <- if (!is.null(x_domain) && length(x_domain) == 2L && all(is.finite(as.numeric(x_domain)))) {
    jaspGraphsNg::vl_scale(domain = as.numeric(x_domain))
  } else if (x_lbl %in% c("p1", "p2")) {
    jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, max(y_max * 1.10, 1e-9)))

  df <- data.frame(x = x_arr, density = y_arr)
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = y_lbl, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Prior Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(width),
      height = as.integer(height),
      title  = title_lbl
    )
}

#' Theme-free Vega-Lite v6 Prior and Posterior density plot for Bayesian A/B Test.
#'
#' Mirrors `jasp_bayes.abtest.plot_ab_prior_posterior`. When `bf10` is supplied and
#' `show_pizza = TRUE`, delegates to `jaspGraphsNg::jg_prior_and_posterior()` to include the
#' signature JASP BF summary header and probability wheel; otherwise builds a clipped layered
#' Prior (dashed) + Posterior (solid) Vega-Lite v6 chart with optional Savage-Dickey points,
#' credible interval whisker bar, and posterior median marker.
#'
#' @param x_grid Numeric vector of parameter coordinates.
#' @param prior_y Numeric vector of prior density values.
#' @param post_y Numeric vector of posterior density values.
#' @param ci Optional length-2 numeric vector `c(lower, upper)` for the credible interval.
#' @param median_val Optional scalar posterior median.
#' @param x_label X-axis parameter title (default `"Log Odds Ratio"`).
#' @param width,height Plot dimensions in pixels.
#' @param bf10 Optional scalar `BF10` (`>= 0`) to attach JASP BF summary header & pizza wheel.
#' @param log_bf10 Optional exact `log(BF10)` for overflow-safe BF formatting.
#' @param bf_type Display scale (`"BF10"`, `"BF01"`, or `"LogBF10"`).
#' @param null_x Null hypothesis value for Savage-Dickey density dots (default `0.0`).
#' @param prior_at_null,posterior_at_null Optional precomputed densities at `null_x`.
#' @param ci_level Credible interval probability level (default `0.95`).
#' @param show_pizza Logical; include JASP BF pizza header when `bf10` is provided.
#' @param show_savage_dickey Optional logical; defaults to `TRUE` when `null_x` falls inside `x_grid`.
#' @param show_cri Logical; draw the credible interval bar when `ci` is provided (default `TRUE`).
#' @return Theme-free `jasp_vl_spec` Vega-Lite v6 chart (`clip = TRUE`, zero `jasp_zoom`).
#' @export
jb_plot_ab_prior_posterior <- function(x_grid,
                                       prior_y,
                                       post_y,
                                       ci = NULL,
                                       median_val = NULL,
                                       x_label = "Log Odds Ratio",
                                       width = 480L,
                                       height = 320L,
                                       bf10 = NULL,
                                       log_bf10 = NULL,
                                       bf_type = "BF10",
                                       null_x = 0.0,
                                       prior_at_null = NULL,
                                       posterior_at_null = NULL,
                                       ci_level = 0.95,
                                       show_pizza = !is.null(bf10),
                                       show_savage_dickey = NULL,
                                       show_cri = TRUE) {
  x_arr <- as.numeric(x_grid)
  pr_arr <- as.numeric(prior_y)
  po_arr <- as.numeric(post_y)
  n <- length(x_arr)
  if (n < 2L || length(pr_arr) != n || length(po_arr) != n) {
    stop("x_grid, prior_y, and post_y must be same-length numeric vectors of length >= 2.", call. = FALSE)
  }
  ok <- is.finite(x_arr) & is.finite(pr_arr) & is.finite(po_arr)
  x_arr <- x_arr[ok]
  pr_arr <- pr_arr[ok]
  po_arr <- po_arr[ok]
  n <- length(x_arr)
  if (n < 2L) {
    stop("jb_plot_ab_prior_posterior requires at least 2 finite points.", call. = FALSE)
  }

  x_lbl <- .jb_decode_lbl(x_label)

  ci_lo <- NULL
  ci_hi <- NULL
  if (!is.null(ci) && length(ci) >= 2L) {
    c1 <- as.numeric(ci[1L])
    c2 <- as.numeric(ci[2L])
    if (is.finite(c1) && is.finite(c2)) {
      ci_lo <- min(c1, c2)
      ci_hi <- max(c1, c2)
    }
  }
  med <- NULL
  if (!is.null(median_val) && length(median_val) >= 1L) {
    mv <- as.numeric(median_val)[1L]
    if (is.finite(mv)) med <- mv
  }

  nx <- if (!is.null(null_x) && length(null_x) >= 1L) as.numeric(null_x)[1L] else NA_real_
  do_sd <- if (is.null(show_savage_dickey)) {
    is.finite(nx) && min(x_arr) <= nx && max(x_arr) >= nx
  } else {
    isTRUE(show_savage_dickey)
  }

  has_valid_bf <- !is.null(bf10) && length(bf10) >= 1L &&
    !is.na(as.numeric(bf10)[1L]) && as.numeric(bf10)[1L] >= 0.0

  if (has_valid_bf && isTRUE(show_pizza)) {
    eff_bt <- as.character(bf_type)[1L]
    if (!(eff_bt %in% c("BF10", "BF01", "LogBF10"))) eff_bt <- "BF10"
    return(jaspGraphsNg::jg_prior_and_posterior(
      x                  = x_arr,
      prior_density      = pr_arr,
      posterior_density  = po_arr,
      bf10               = as.numeric(bf10)[1L],
      log_bf10           = log_bf10,
      median             = med,
      ci_lower           = ci_lo,
      ci_upper           = ci_hi,
      ci_level           = as.numeric(ci_level)[1L],
      prior_at_zero      = prior_at_null,
      posterior_at_zero  = posterior_at_null,
      null_x             = if (is.finite(nx)) nx else 0.0,
      parameter_label    = x_lbl,
      hypothesis         = "two-sided",
      bf_type            = eff_bt,
      show_pizza         = TRUE,
      show_savage_dickey = do_sd,
      show_cri           = isTRUE(show_cri),
      width              = as.integer(width),
      height             = as.integer(height)
    ))
  }

  curves_df <- data.frame(
    x       = c(x_arr, x_arr),
    density = c(pr_arr, po_arr),
    curve   = c(rep("Prior", n), rep("Posterior", n)),
    stringsAsFactors = FALSE
  )
  max_y <- max(c(pr_arr, po_arr, 1e-9), na.rm = TRUE)
  has_cri <- isTRUE(show_cri) && !is.null(ci_lo) && !is.null(ci_hi)
  has_top_bar <- has_cri || (isTRUE(show_cri) && !is.null(med))
  y_top <- max_y * if (has_top_bar) 1.22 else 1.10

  x_scale <- jaspGraphsNg::vl_scale(zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  curve_dom <- c("Posterior", "Prior")

  lines <- jaspGraphsNg::vl_chart(curves_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      color = jaspGraphsNg::vl_n(
        "curve",
        title  = NULL,
        sort   = curve_dom,
        legend = jaspGraphsNg::vl_legend(title = NULL)
      ),
      strokeDash = jaspGraphsNg::vl_n(
        "curve",
        title = NULL,
        sort  = curve_dom,
        scale = jaspGraphsNg::vl_scale(
          domain = curve_dom,
          range  = I(list(I(list(1, 0)), I(list(6, 4))))
        )
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  layers <- list(lines)

  if (isTRUE(do_sd) && is.finite(nx)) {
    p0 <- prior_at_null
    q0 <- posterior_at_null
    if (is.null(p0) && min(x_arr) <= nx && max(x_arr) >= nx) {
      p0 <- stats::approx(x_arr, pr_arr, xout = nx)$y
    }
    if (is.null(q0) && min(x_arr) <= nx && max(x_arr) >= nx) {
      q0 <- stats::approx(x_arr, po_arr, xout = nx)$y
    }
    if (!is.null(p0) && !is.null(q0) && is.finite(p0) && is.finite(q0)) {
      null_lbl <- if (nx == 0.0) "0" else sprintf("%g", nx)
      sd_df <- data.frame(
        x       = c(nx, nx),
        density = c(as.numeric(p0), as.numeric(q0)),
        point   = c(paste("Prior at", null_lbl), paste("Posterior at", null_lbl)),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sd_df) |>
        jaspGraphsNg::vl_mark_point(size = 75, filled = TRUE, strokeWidth = 1.5, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
          y     = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
          shape = jaspGraphsNg::vl_n("point", legend = NULL),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("point:N", title = "Savage\u2013Dickey"),
            jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
          )
        )
    }
  }

  if (has_top_bar) {
    bar_y <- max_y * 1.12
    ci_pct <- as.integer(round(as.numeric(ci_level)[1L] * 100.0))
    if (has_cri) {
      ci_df <- data.frame(lo = ci_lo, hi = ci_hi, y = bar_y)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("lo", title = x_lbl, scale = x_scale),
          x2 = jaspGraphsNg::vl_field("hi"),
          y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
        )

      ticks_df <- data.frame(
        x     = c(ci_lo, ci_hi),
        y     = c(bar_y, bar_y),
        label = c(sprintf("%d%% CI Lower", ci_pct), sprintf("%d%% CI Upper", ci_pct)),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ticks_df) |>
        jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 10, orient = "vertical", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
          )
        )
    }

    if (!is.null(med)) {
      med_df <- data.frame(x = med, y = bar_y, label = "Posterior Median", stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(med_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Median")
          )
        )
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
