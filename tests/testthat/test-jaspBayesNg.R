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
