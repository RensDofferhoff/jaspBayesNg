test_that("core math, BF recoding/headers, and Vovk-Sellke MPR match jasp-bayes", {
  expect_equal(jb_safe_exp(1000), Inf)
  expect_equal(jb_safe_exp(-1000), 0.0)
  expect_true(is.na(jb_safe_exp(NA_real_)))
  expect_equal(jb_logsumexp(c(1000, 1000)), 1000 + log(2), tolerance = 1e-12)
  expect_equal(jb_logsumexp(numeric(0)), -Inf)
  expect_equal(jb_logaddexp(1000, 1000), 1000 + log(2), tolerance = 1e-12)

  expect_equal(jb_normalize_hypothesis("twoSided"), "two-sided")
  expect_equal(jb_normalize_hypothesis("greater"), "greater")
  expect_equal(jb_normalize_hypothesis("less"), "less")

  expect_equal(jb_bf_header("BF10", "twoSided"), "BF\u2081\u2080")
  expect_equal(jb_bf_header("BF01", "greater"), "BF\u2080\u208a")
  expect_equal(jb_bf_incl_header("BF10"), "BF\u1d62\u2099c\u2097")
  expect_equal(jb_bf_incl_header("BF01"), "BF\u2091\u2093c\u2097")
  expect_equal(jb_bf_incl_header("LogBF10"), "log(BF\u1d62\u2099c\u2097)")

  expect_equal(jb_recode_bf(NA_real_, "BF10", log_bf10 = log(4)), 4, tolerance = 1e-12)
  expect_equal(jb_recode_bf(NA_real_, "BF01", log_bf10 = log(4)), 0.25, tolerance = 1e-12)
  expect_equal(jb_recode_bf(Inf, "LogBF10", log_bf10 = 1234.5), 1234.5)
  expect_true(is.na(jb_recode_bf(NA_real_, "BF10")))

  expect_equal(jb_vovk_sellke_mpr(0.5), 1.0)
  expect_equal(jb_vovk_sellke_mpr(0.0), Inf)
  expect_true(is.na(jb_vovk_sellke_mpr(-0.1)))
  expect_equal(jb_vovk_sellke_mpr(0.01), 1 / (-exp(1) * 0.01 * log(0.01)), tolerance = 1e-12)
})

test_that("log-space BMA model posteriors and inclusion BFs have zero 1-p cancellation", {
  # Strong evidence where linear 1 - P(M|y) completely underflows to 0
  mp <- jb_compute_model_posteriors(c(0, 80), c(0.5, 0.5))
  expect_equal(mp$log_bf_m[2L], 80, tolerance = 1e-12)
  expect_equal(mp$log_bf_m[1L], -80, tolerance = 1e-12)
  expect_equal(mp$bf_m[2L], exp(80), tolerance = 1e-11)

  # Inclusion BF at extreme evidence (BAS #1 regression test): never collapses to 1.0 or NA!
  wm <- matrix(c(1, 0,
                 1, 1), nrow = 2L, byrow = TRUE)
  inc <- jb_inclusion_bfs(wm, mp$log_post_probs, mp$log_prior_probs, forced_mask = c(TRUE, FALSE))
  expect_equal(inc$bf_incl[1L], 1.0)
  expect_equal(inc$log_bf_incl[2L], 80.0, tolerance = 1e-12)
  expect_equal(inc$bf_incl[2L], exp(80.0), tolerance = 1e-11)

  # Matched inclusion BFs in log-space (both signature mode and ANOVA interaction-matrix mode)
  wm3 <- matrix(c(
    0, 0, 0,
    1, 0, 0,
    0, 1, 0,
    1, 1, 0,
    1, 1, 1
  ), nrow = 5L, byrow = TRUE)
  mp3 <- jb_compute_model_posteriors(c(0, 100, 1, 105, 106), rep(0.2, 5L))
  inter <- matrix(FALSE, 3L, 3L)
  inter[1L, 3L] <- TRUE
  inter[2L, 3L] <- TRUE
  m_anova <- jb_matched_inclusion_bfs(wm3, mp3$log_post_probs, mp3$log_prior_probs,
                                      interactions_mat = inter, normalize_matched = FALSE)
  expect_true(is.finite(m_anova$log_bf_incl[1L]) && m_anova$log_bf_incl[1L] > 90)
  expect_equal(m_anova$log_bf_incl[3L], 1.0, tolerance = 1e-12)

  # Cumulative-mass BMA selection + footnote
  probs64 <- rep(1 / 64, 64L)
  sel <- jb_select_bma_models(probs64)
  expect_equal(length(sel$indices), 64L)
  expect_equal(sel$omitted_mass, 0.0, tolerance = 1e-15)
  expect_null(jb_omitted_mass_footnote(64L, 64L, 0.0))
  expect_match(jb_omitted_mass_footnote(10L, 64L, 0.02), "2\\.00% posterior mass omitted")
})

test_that("HPD/equal-tailed summaries, model priors, Westfall odds, and deterministic 2x2 Beta prob work", {
  set.seed(42)
  draws <- rnorm(4000, mean = 1.5, sd = 0.5)
  s_et <- jb_summarize_posterior_draws(draws, 0.95, "equal_tailed")
  s_hpd <- jb_summarize_posterior_draws(draws, 0.95, "hpd")
  expect_true(s_et$lower < s_et$mean && s_et$mean < s_et$upper)
  expect_true(s_hpd$lower < s_hpd$mean && s_hpd$mean < s_hpd$upper)

  w_unif <- jb_compute_model_prior_weights(c(0, 1, 1, 2), 2, "uniform")
  expect_equal(w_unif, rep(0.25, 4L))
  expect_equal(jb_exact_marginal_prior_incl(10, "betaBinomial", alpha = 2, beta = 3), 0.4)
  expect_equal(jb_westfall_prior_odds(2L), 1.0)
  expect_equal(jb_westfall_prior_odds(3L), (1 - 0.5^(2/3)) / (0.5^(2/3)), tolerance = 1e-12)

  # BF #2 exact regression check: [[12, 1], [1, 12]], jointMultinomial a = 1, alt = "less"
  # U ~ Beta(13, 2), V ~ Beta(2, 13): exact log P(U < V) = log P(V > U)
  lp_less <- jb_beta_gt_prob_log(2, 13, 13, 2)
  # Unrestricted jointMultinomial log BF10 for [[12,1],[1,12]], a=1 is 9.6873142...
  # Exact one-sided BF_{-0} = exp(lbf10_unres + lp_less - log(0.5)) == 0.12058763517652774!
  if (requireNamespace("BayesFactor", quietly = TRUE)) {
    bf_unres <- BayesFactor::contingencyTableBF(matrix(c(12, 1, 1, 12), 2L, 2L), sampleType = "jointMulti", priorConcentration = 1)
    lbf_unres <- as.numeric(bf_unres@bayesFactor$bf[1L])
    bf_less <- exp(lbf_unres + lp_less - log(0.5))
    expect_equal(bf_less, 0.12058763517652774, tolerance = 1e-10)
  } else {
    expect_true(is.finite(lp_less) && lp_less < -10)
  }
})

test_that("jb_compute_php_from_log_bfs handles extreme log-BFs, weights, infinities, and validation", {
  # Uniform defaults
  p_eq <- jb_compute_php_from_log_bfs(c(0.0, log(3.0)))
  expect_equal(p_eq, c(0.25, 0.75), tolerance = 1e-12)

  # Extreme +/-1000 log-BFs without overflow or underflow
  expect_equal(
    jb_compute_php_from_log_bfs(c(1000.0, 1000.0 - log(3.0))),
    c(0.75, 0.25),
    tolerance = 1e-12
  )
  expect_equal(
    jb_compute_php_from_log_bfs(c(-1000.0, -1000.0 + log(4.0))),
    c(0.2, 0.8),
    tolerance = 1e-12
  )
  expect_equal(jb_compute_php_from_log_bfs(c(1000.0, -1000.0)), c(1.0, 0.0))

  # Shift invariance across large offsets with arbitrary non-uniform weights
  base <- jb_compute_php_from_log_bfs(c(-2.5, 0.0, 1.2), prior_weights = c(2.0, 1.0, 3.0))
  up   <- jb_compute_php_from_log_bfs(c(997.5, 1000.0, 1001.2), prior_weights = c(2.0, 1.0, 3.0))
  dn   <- jb_compute_php_from_log_bfs(c(-1002.5, -1000.0, -998.8), prior_weights = c(2.0, 1.0, 3.0))
  expect_equal(up, base, tolerance = 1e-12)
  expect_equal(dn, base, tolerance = 1e-12)
  expect_equal(sum(base), 1.0, tolerance = 1e-12)

  # Zero prior weight strictly forces 0.0 posterior even with +1000 or +Inf log-BF
  p_zero <- jb_compute_php_from_log_bfs(c(1000.0, 0.0, log(2.0)), prior_weights = c(0.0, 1.0, 1.0))
  expect_equal(p_zero, c(0.0, 1.0 / 3.0, 2.0 / 3.0), tolerance = 1e-12)
  expect_equal(jb_compute_php_from_log_bfs(c(Inf, 0.0), prior_weights = c(0.0, 1.0)), c(0.0, 1.0))

  # Multiple +Inf log-BFs with positive prior weights split mass by prior weights
  expect_equal(
    jb_compute_php_from_log_bfs(c(Inf, Inf, 500.0), prior_weights = c(1.0, 3.0, 10.0)),
    c(0.25, 0.75, 0.0),
    tolerance = 1e-12
  )

  # Huge and tiny unnormalized prior weights without overflow/underflow
  expect_equal(
    jb_compute_php_from_log_bfs(c(0.0, 0.0), prior_weights = c(1e300, 3e300)),
    c(0.25, 0.75),
    tolerance = 1e-12
  )
  expect_equal(
    jb_compute_php_from_log_bfs(c(0.0, 0.0), prior_weights = c(1e-300, 3e-300)),
    c(0.25, 0.75),
    tolerance = 1e-12
  )

  # Empty, all -Inf, and NA/NaN inputs match Python `compute_php_from_log_bfs`
  expect_equal(jb_compute_php_from_log_bfs(numeric(0)), numeric(0))
  expect_equal(jb_compute_php_from_log_bfs(c(-Inf, -Inf)), c(0.0, 0.0))
  expect_equal(jb_compute_php_from_log_bfs(c(NA_real_, 0.0)), c(0.0, 1.0))
  expect_equal(jb_compute_php_from_log_bfs(c(NA_real_, NaN)), c(0.0, 0.0))

  # Validation errors
  expect_error(jb_compute_php_from_log_bfs(c(0.0, 1.0), prior_weights = c(0.0, 0.0)))
  expect_error(jb_compute_php_from_log_bfs(c(0.0, 1.0), prior_weights = c(-1.0, 2.0)))
  expect_error(jb_compute_php_from_log_bfs(c(0.0, 1.0), prior_weights = c(NA_real_, 1.0)))
  expect_error(jb_compute_php_from_log_bfs(c(0.0, 1.0), prior_weights = c(Inf, 1.0)))
  expect_error(jb_compute_php_from_log_bfs(c(0.0, 1.0), prior_weights = c(1.0)))
  expect_error(jb_compute_php_from_log_bfs(numeric(0), prior_weights = c(1.0)))
  expect_error(jb_compute_php_from_log_bfs(matrix(c(0, 1, 2, 3), nrow = 2L)))
})

test_that("A/B test priors, labels, proportional sequence, descriptives, and rows match jasp-bayes", {
  expect_equal(
    JB_AB_TEST_FOOTNOTE,
    "A positive log odds ratio means that the success rate in Group 2 is higher than in Group 1."
  )

  # Labels: QML camelCase, CRAN abtest short codes, and fallback
  expect_equal(jb_ab_what_label("logOddsRatio"), "Log Odds Ratio")
  expect_equal(jb_ab_what_label("logor"), "Log Odds Ratio")
  expect_equal(jb_ab_what_label("oddsRatio"), "Odds Ratio")
  expect_equal(jb_ab_what_label("or"), "Odds Ratio")
  expect_equal(jb_ab_what_label("relativeRisk"), "Relative Risk")
  expect_equal(jb_ab_what_label("rrisk"), "Relative Risk")
  expect_equal(jb_ab_what_label("absoluteRisk"), "Absolute Risk")
  expect_equal(jb_ab_what_label("arisk"), "Absolute Risk")
  expect_equal(jb_ab_what_label("p1P2"), "p1 & p2")
  expect_equal(jb_ab_what_label("p1p2"), "p1 & p2")
  expect_equal(jb_ab_what_label("p1"), "p1")
  expect_equal(jb_ab_what_label("p2"), "p2")
  expect_equal(jb_ab_what_label("Custom Metric"), "Custom Metric")

  # Model prior normalization
  pr <- jb_normalize_ab_model_priors(0.0, 0.25, 0.25, 0.5)
  expect_equal(names(pr), c("H1", "H+", "H-", "H0"))
  expect_equal(unname(pr), c(0.0, 0.25, 0.25, 0.5), tolerance = 1e-12)
  pr_huge <- jb_normalize_ab_model_priors(1e300, 1e300, 1e300, 1e300)
  expect_equal(unname(pr_huge), rep(0.25, 4L), tolerance = 1e-12)
  expect_error(jb_normalize_ab_model_priors(0, 0, 0, 0))
  expect_error(jb_normalize_ab_model_priors(-0.1, 0.5, 0.5, 0.1))
  expect_error(jb_normalize_ab_model_priors(NA_real_, 0.5, 0.5, 0.1))

  # Proportional sequence (summary statistics sequential helper)
  seq_df <- jb_ab_proportional_sequence(10L, 50L, 22L, 50L, max_steps = 10L)
  expect_s3_class(seq_df, "data.frame")
  expect_equal(names(seq_df), c("y1", "n1", "y2", "n2"))
  expect_equal(nrow(seq_df), 10L)
  expect_true(all(diff(seq_df$n1 + seq_df$n2) > 0L))
  expect_true(all(seq_df$y1 >= 0L & seq_df$y1 <= seq_df$n1))
  expect_true(all(seq_df$y2 >= 0L & seq_df$y2 <= seq_df$n2))
  expect_equal(
    as.integer(seq_df[nrow(seq_df), ]),
    c(10L, 50L, 22L, 50L)
  )
  seq_empty <- jb_ab_proportional_sequence(0L, 0L, 0L, 0L)
  expect_equal(nrow(seq_empty), 0L)

  # Descriptives rows
  desc <- jb_ab_descriptives_rows(10L, 50L, 22L, 50L)
  expect_equal(length(desc), 2L)
  expect_equal(desc[[1L]]$group, "Group 1")
  expect_equal(desc[[1L]]$proportion, 0.2, tolerance = 1e-12)
  expect_equal(desc[[2L]]$group, "Group 2")
  expect_equal(desc[[2L]]$proportion, 0.44, tolerance = 1e-12)
  desc_zero <- jb_ab_descriptives_rows(0L, 0L, 5L, 10L)
  expect_true(is.nan(desc_zero[[1L]]$proportion))
  expect_equal(desc_zero[[2L]]$proportion, 0.5, tolerance = 1e-12)

  # A/B test table rows: bestModelTop, nullModelTop, given, CRAN aliases, NULL post_probs, extreme BFs
  lbfs <- c("H1" = 2.0, "H+" = 2.5, "H-" = -1.2, "H0" = 0.0)
  posts <- jb_compute_php_from_log_bfs(lbfs, pr)
  names(posts) <- names(pr)

  rows_best <- jb_ab_test_rows(pr, posts, lbfs, bf_type = "BF10", bayes_factor_order = "bestModelTop")
  expect_equal(length(rows_best), 3L)
  expect_equal(rows_best[[1L]]$models, "Log odds ratio > 0")
  expect_equal(rows_best[[1L]]$bf, 1.0, tolerance = 1e-12)
  expect_true(rows_best[[1L]]$post_prob >= rows_best[[2L]]$post_prob)
  expect_true(rows_best[[2L]]$post_prob >= rows_best[[3L]]$post_prob)

  # Direct CRAN abtest::ab_test()$logbf names + NULL post_probs + nullModelTop + custom keys
  cran_logbf <- c(bf10 = 2.0, bfplus0 = 2.5, bfminus0 = -1.2)
  rows_null <- jb_ab_test_rows(
    prior_probs = pr,
    post_probs = NULL,
    log_bfs = cran_logbf,
    bf_type = "LogBF10",
    keys = c("Models", "P(M)", "P(M|data)", "BF"),
    bayes_factor_order = "nullModelTop"
  )
  expect_equal(rows_null[[1L]][["Models"]], "Log odds ratio = 0")
  expect_equal(rows_null[[1L]][["BF"]], 0.0, tolerance = 1e-12)
  expect_equal(rows_null[[2L]][["Models"]], "Log odds ratio > 0")
  expect_equal(rows_null[[2L]][["BF"]], 2.5, tolerance = 1e-12)
  expect_equal(rows_null[[3L]][["BF"]], -1.2, tolerance = 1e-12)

  # Unnamed positional vectors + extreme log-BFs without overflow/NaN
  rows_ext <- jb_ab_test_rows(
    c(0.25, 0.25, 0.25, 0.25),
    NULL,
    c(1000.0, 1002.0, -1000.0, 0.0),
    bf_type = "LogBF10"
  )
  expect_equal(rows_ext[[1L]]$models, "Log odds ratio > 0")
  expect_equal(rows_ext[[1L]]$bf, 0.0, tolerance = 1e-12)
  expect_equal(rows_ext[[2L]]$bf, -2.0, tolerance = 1e-12)
  expect_equal(rows_ext[[3L]]$bf, -1002.0, tolerance = 1e-12)
  expect_equal(rows_ext[[4L]]$bf, -2002.0, tolerance = 1e-12)

  # Preserve hypothesis_order when bayes_factor_order = "given"
  rows_given <- jb_ab_test_rows(
    c(0.25, 0.25, 0.25, 0.25),
    NULL,
    c(0.0, 2.0, -1.0, 1.0),
    hypothesis_order = c("H0", "H+", "H-", "H1"),
    bf_type = "BF01",
    bayes_factor_order = "given"
  )
  expect_equal(rows_given[[1L]]$models, "Log odds ratio = 0")
  expect_equal(rows_given[[1L]]$bf, 1.0, tolerance = 1e-12)
  expect_equal(rows_given[[2L]]$bf, exp(-2.0), tolerance = 1e-12)
})

test_that("A/B test Vega-Lite v6 plot builders are theme-free, clipped, valid, and token-safe", {
  collect_marks <- function(spec) {
    out <- list()
    if (!is.null(spec$mark)) {
      m <- if (is.list(spec$mark)) spec$mark else list(type = spec$mark)
      out[[length(out) + 1L]] <- m
    }
    for (k in c("layer", "vconcat", "hconcat", "concat")) {
      if (!is.null(spec[[k]]) && is.list(spec[[k]])) {
        for (ch in spec[[k]]) {
          if (is.list(ch)) out <- c(out, collect_marks(ch))
        }
      }
    }
    out
  }

  assert_vl6_clean <- function(chart, require_clip = TRUE) {
    expect_s3_class(chart, "jasp_vl_spec")
    spec <- jaspGraphsNg::vl_spec(chart)
    expect_equal(spec[["$schema"]], "https://vega.github.io/schema/vega-lite/v6.json")
    expect_null(spec$background)
    json_txt <- jaspNg::jasp_to_json(spec)
    expect_false(grepl("jasp_zoom", json_txt, fixed = TRUE))
    marks <- collect_marks(spec)
    expect_true(length(marks) >= 1L)
    if (isTRUE(require_clip)) {
      for (m in marks) {
        if (!(m$type %in% c("arc", "text", "rect"))) {
          expect_true(isTRUE(m$clip))
        }
        if (m$type %in% c("line", "point")) {
          expect_null(m$color)
        }
      }
    }
    invisible(spec)
  }

  xx <- seq(0.01, 0.99, length.out = 60L)
  pr1 <- dbeta(xx, 2, 2)
  po1 <- dbeta(xx, 12, 42)
  pr2 <- dbeta(xx, 2, 2)
  po2 <- dbeta(xx, 24, 30)

  # 1. jb_plot_ab_p1p2: named list + x_grid, list of (x, y) without x_grid, matrix, and data.frame
  p_p1p2_list <- jb_plot_ab_p1p2(
    list("p1 Prior" = pr1, "p1 Posterior" = po1, "p2 Prior" = pr2, "p2 Posterior" = po2),
    x_grid = xx,
    x_label = "p1 & p2",
    title = "Success Probabilities"
  )
  spec_p1p2 <- assert_vl6_clean(p_p1p2_list)
  expect_equal(spec_p1p2$title, "Success Probabilities")

  p_p1p2_xy <- jb_plot_ab_p1p2(list("p1" = list(x = xx, y = pr1), "p2" = list(x = xx, y = po2)))
  assert_vl6_clean(p_p1p2_xy)

  p_p1p2_mat <- jb_plot_ab_p1p2(cbind("p1 Prior" = pr1, "p2 Prior" = pr2), x_grid = xx)
  assert_vl6_clean(p_p1p2_mat)

  p_p1p2_df <- jb_plot_ab_p1p2(data.frame(
    x = c(xx, xx), density = c(pr1, po1), curve = c(rep("Prior", length(xx)), rep("Posterior", length(xx)))
  ))
  assert_vl6_clean(p_p1p2_df)

  # 2. jb_plot_ab_sequential: wide matrix, named list, and long format
  steps <- c(0, 20, 40, 60, 100)
  p_mat <- cbind(
    "H1" = c(0.25, 0.20, 0.22, 0.25, 0.20),
    "H+" = c(0.25, 0.45, 0.55, 0.62, 0.72),
    "H-" = c(0.25, 0.10, 0.06, 0.03, 0.01),
    "H0" = c(0.25, 0.25, 0.17, 0.10, 0.07)
  )
  p_seq_mat <- jb_plot_ab_sequential(steps, p_mat)
  spec_seq <- assert_vl6_clean(p_seq_mat)
  expect_equal(length(spec_seq$layer), 2L)

  p_seq_sub <- jb_plot_ab_sequential(steps, p_mat[, 2:4], model_names = c("H+", "H-", "H0"))
  assert_vl6_clean(p_seq_sub)

  p_seq_long <- jb_plot_ab_sequential(
    c(steps, steps),
    c(p_mat[, "H+"], p_mat[, "H0"]),
    c(rep("H+", length(steps)), rep("H0", length(steps)))
  )
  assert_vl6_clean(p_seq_long)

  # 3. jb_plot_ab_robustness_heatmap: matrix, auto-transposed non-square matrix, and coordinate triples
  mu_g <- c(-0.5, 0.0, 0.5)
  sg_g <- c(0.2, 0.5, 1.0, 1.5)
  bf_m <- matrix(exp(seq(-1.5, 2.5, length.out = 12L)), nrow = 4L, ncol = 3L)
  p_rob_mat <- jb_plot_ab_robustness_heatmap(mu_g, sg_g, bf_m, bf_label = "BF10")
  assert_vl6_clean(p_rob_mat, require_clip = FALSE)

  # Non-square mu x sigma matrix auto-transposed cleanly
  p_rob_tr <- jb_plot_ab_robustness_heatmap(mu_g, sg_g, t(bf_m), bf_label = "BF+0")
  assert_vl6_clean(p_rob_tr, require_clip = FALSE)

  # Flat coordinate triples matching expand.grid / Python ab_rob_step
  grd <- expand.grid(mu = mu_g, sigma = sg_g)
  p_rob_trip <- jb_plot_ab_robustness_heatmap(grd$mu, grd$sigma, as.numeric(t(bf_m)), bf_label = "BF01")
  assert_vl6_clean(p_rob_trip, require_clip = FALSE)

  # 4. jb_plot_ab_prior: unbounded log odds ratio and bounded p1
  xg <- seq(-3, 3, length.out = 100L)
  yg <- dnorm(xg, 0, 1)
  p_pr <- jb_plot_ab_prior(xg, yg, x_label = "Log Odds Ratio")
  assert_vl6_clean(p_pr)

  p_pr_p1 <- jb_plot_ab_prior(xx, pr1, x_label = "p1")
  spec_pr_p1 <- assert_vl6_clean(p_pr_p1)
  expect_equal(unlist(spec_pr_p1$encoding$x$scale$domain), c(0.0, 1.0))

  # 5. jb_plot_ab_prior_posterior: bare, with CI + median, and with BF pizza wheel
  post_g <- dnorm(xg, 0.8, 0.4)
  p_pp_bare <- jb_plot_ab_prior_posterior(xg, yg, post_g)
  assert_vl6_clean(p_pp_bare)

  p_pp_ci <- jb_plot_ab_prior_posterior(
    xg, yg, post_g,
    ci = c(0.02, 1.58),
    median_val = 0.8,
    x_label = "Log Odds Ratio"
  )
  spec_pp_ci <- assert_vl6_clean(p_pp_ci)
  expect_true(length(spec_pp_ci$layer) >= 4L)

  p_pp_pizza <- jb_plot_ab_prior_posterior(
    xg, yg, post_g,
    ci = c(0.02, 1.58),
    median_val = 0.8,
    bf10 = 14.2,
    log_bf10 = log(14.2),
    bf_type = "BF10"
  )
  spec_pp_pizza <- assert_vl6_clean(p_pp_pizza)
  expect_true(!is.null(spec_pp_pizza$vconcat))

  # Validate all 5 plot specs inside a real jasp_report document
  rpt <- jaspNg::jasp_report()
  rpt$plot("ab_p1p2", "p1 & p2", p_p1p2_list, width = 460L, height = 320L)
  rpt$plot("ab_seq", "Sequential Analysis", p_seq_mat, width = 520L, height = 320L)
  rpt$plot("ab_rob", "Robustness Check", p_rob_mat, width = 480L, height = 360L)
  rpt$plot("ab_prior", "Prior", p_pr, width = 460L, height = 300L)
  rpt$plot("ab_pp_ci", "Prior and Posterior (CrI)", p_pp_ci, width = 480L, height = 320L)
  rpt$plot("ab_pp_pizza", "Prior and Posterior (BF)", p_pp_pizza, width = 480L, height = 320L)
  doc <- rpt$to_document()
  jaspNg::expect_valid_document(doc)
  jaspNg::expect_no_leaked_tokens(doc, check_ids = TRUE)
})

test_that("jaspBayesNg DESCRIPTION keeps zero heavy CRAN Bayesian engine dependencies", {
  desc_path <- system.file("DESCRIPTION", package = "jaspBayesNg")
  if (!nzchar(desc_path)) {
    desc_path <- file.path("..", "..", "DESCRIPTION")
  }
  expect_true(file.exists(desc_path))
  dcf <- read.dcf(desc_path)
  parse_pkgs <- function(field) {
    if (!(field %in% colnames(dcf)) || is.na(dcf[1L, field])) return(character(0))
    toks <- trimws(unlist(strsplit(dcf[1L, field], ",")))
    toks <- sub("\\s*\\(.*\\)$", "", toks)
    toks[nzchar(toks)]
  }
  imports <- parse_pkgs("Imports")
  suggests <- parse_pkgs("Suggests")
  depends <- parse_pkgs("Depends")
  linking <- parse_pkgs("LinkingTo")

  expect_setequal(imports, c("jaspGraphsNg", "jaspNg", "stats"))
  expect_setequal(suggests, c("testthat"))
  expect_length(linking, 0L)

  all_deps <- c(imports, suggests, depends, linking)
  forbidden <- c("BayesFactor", "BAS", "rstanarm", "bsts", "BART", "RoBTT", "BFpack", "abtest", "rstan", "brms")
  expect_length(intersect(all_deps, forbidden), 0L)
})
