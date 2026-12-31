# Pure-R MCMC convergence diagnostics (Vehtari et al. 2021) and pointer-free draw extraction.

.jb_clean_names <- function(nms, n, prefix) {
  if (n == 0L) return(character(0))
  if (is.null(nms) || length(nms) != n) {
    return(paste0(prefix, seq_len(n)))
  }
  out <- as.character(nms)
  bad <- is.na(out) | !nzchar(trimws(out))
  if (any(bad)) {
    out[bad] <- paste0(prefix, which(bad))
  }
  out
}

.jb_stack_chain_list <- function(chain_list, default_param = "theta") {
  if (!is.list(chain_list) || length(chain_list) == 0L) {
    stop("Chain list must be a non-empty list of numeric vectors or matrices.", call. = FALSE)
  }
  n_chains <- length(chain_list)
  chain_nms <- names(chain_list)
  first <- chain_list[[1L]]

  is_mat_like <- function(el) is.matrix(el) || is.data.frame(el) || (!is.null(dim(el)) && length(dim(el)) == 2L)

  if (is_mat_like(first)) {
    mats <- vector("list", n_chains)
    ref_cols <- NULL
    ref_n_iter <- NULL
    ref_n_params <- NULL
    ref_iter_nms <- NULL

    for (ci in seq_len(n_chains)) {
      el <- chain_list[[ci]]
      if (!is_mat_like(el)) {
        stop("All elements in chain list must be matrices when the first element is a matrix.", call. = FALSE)
      }
      mat <- as.matrix(el)
      if (!is.numeric(mat)) {
        stop(sprintf("Chain %d contains non-numeric draws.", ci), call. = FALSE)
      }
      nr <- nrow(mat)
      nc <- ncol(mat)
      if (ci == 1L) {
        ref_n_iter <- nr
        ref_n_params <- nc
        ref_cols <- colnames(mat)
        ref_iter_nms <- rownames(mat)
      } else {
        if (nr != ref_n_iter) {
          stop(
            sprintf("All chains must have the same number of iterations (chain 1 has %d, chain %d has %d).",
                    ref_n_iter, ci, nr),
            call. = FALSE
          )
        }
        if (nc != ref_n_params) {
          stop(
            sprintf("All chains must have the same number of parameters (chain 1 has %d, chain %d has %d).",
                    ref_n_params, ci, nc),
            call. = FALSE
          )
        }
        c_cols <- colnames(mat)
        if (!is.null(ref_cols) && !is.null(c_cols)) {
          if (!identical(c_cols, ref_cols)) {
            if (setequal(c_cols, ref_cols) && length(unique(c_cols)) == length(ref_cols)) {
              mat <- mat[, ref_cols, drop = FALSE]
            } else {
              stop(
                sprintf("Chain %d column names do not match chain 1.", ci),
                call. = FALSE
              )
            }
          }
        } else if (is.null(ref_cols) && !is.null(c_cols)) {
          ref_cols <- c_cols
        }
      }
      mats[[ci]] <- mat
    }

    if (ref_n_iter == 0L || ref_n_params == 0L) {
      stop("Draws must have at least one iteration and one parameter.", call. = FALSE)
    }
    param_nms <- if (!is.null(ref_cols)) {
      .jb_clean_names(ref_cols, ref_n_params, "param_")
    } else if (ref_n_params == 1L) {
      default_param
    } else {
      paste0("param_", seq_len(ref_n_params))
    }
    iter_nms <- .jb_clean_names(ref_iter_nms, ref_n_iter, "")
    ch_nms <- .jb_clean_names(chain_nms, n_chains, "chain:")

    arr <- array(
      NA_real_,
      dim = c(ref_n_iter, n_chains, ref_n_params),
      dimnames = list(iterations = iter_nms, chains = ch_nms, parameters = param_nms)
    )
    for (ci in seq_len(n_chains)) {
      arr[, ci, ] <- as.numeric(mats[[ci]])
    }
    return(arr)
  }

  # Otherwise, expect a list of 1D numeric vectors (1 parameter across chains)
  vecs <- vector("list", n_chains)
  ref_len <- NULL
  ref_iter_nms <- NULL
  for (ci in seq_len(n_chains)) {
    el <- chain_list[[ci]]
    if (is_mat_like(el) || (!is.null(dim(el)) && length(dim(el)) > 1L) || !is.numeric(el)) {
      stop(sprintf("Chain %d must be a 1D numeric vector.", ci), call. = FALSE)
    }
    v <- as.numeric(el)
    if (ci == 1L) {
      ref_len <- length(v)
      ref_iter_nms <- names(el)
    } else if (length(v) != ref_len) {
      stop(
        sprintf("All chains must have the same number of iterations (chain 1 has %d, chain %d has %d).",
                ref_len, ci, length(v)),
        call. = FALSE
      )
    }
    vecs[[ci]] <- v
  }
  if (ref_len == 0L) {
    stop("Draws must have at least one iteration.", call. = FALSE)
  }
  iter_nms <- .jb_clean_names(ref_iter_nms, ref_len, "")
  ch_nms <- .jb_clean_names(chain_nms, n_chains, "chain:")
  arr <- array(
    NA_real_,
    dim = c(ref_len, n_chains, 1L),
    dimnames = list(iterations = iter_nms, chains = ch_nms, parameters = default_param)
  )
  for (ci in seq_len(n_chains)) {
    arr[, ci, 1L] <- vecs[[ci]]
  }
  arr
}

.jb_finalize_draws_array <- function(arr, pars = NULL, default_single_param = "param_1") {
  if (!is.array(arr) || length(dim(arr)) != 3L || !is.numeric(arr)) {
    stop("Internal error: expected a 3D numeric array [iter, chain, param].", call. = FALSE)
  }
  d <- as.integer(dim(arr))
  if (any(d <= 0L)) {
    stop("Extracted draws array must have non-zero dimensions [iter, chain, param].", call. = FALSE)
  }
  dn <- dimnames(arr)
  iter_nms <- .jb_clean_names(if (!is.null(dn)) dn[[1L]] else NULL, d[1L], "")
  chain_nms <- .jb_clean_names(if (!is.null(dn)) dn[[2L]] else NULL, d[2L], "chain:")
  raw_param_nms <- if (!is.null(dn)) dn[[3L]] else NULL
  param_nms <- if (!is.null(raw_param_nms)) {
    .jb_clean_names(raw_param_nms, d[3L], "param_")
  } else if (d[3L] == 1L) {
    default_single_param
  } else {
    paste0("param_", seq_len(d[3L]))
  }

  # Materialize a fresh base numeric array with clean dimnames and zero S3/S4 attributes
  out <- array(
    as.numeric(arr),
    dim = d,
    dimnames = list(
      iterations = iter_nms,
      chains     = chain_nms,
      parameters = param_nms
    )
  )

  if (!is.null(pars)) {
    pars_chr <- as.character(pars)
    pars_chr <- pars_chr[!is.na(pars_chr) & nzchar(pars_chr)]
    if (length(pars_chr) == 0L) {
      stop("`pars` must be NULL or a non-empty character vector of parameter names.", call. = FALSE)
    }
    matched <- character(0)
    for (p in pars_chr) {
      if (p %in% param_nms) {
        matched <- c(matched, p)
      } else if (!grepl("[", p, fixed = TRUE)) {
        pref_hits <- param_nms[startsWith(param_nms, paste0(p, "["))]
        if (length(pref_hits) > 0L) matched <- c(matched, pref_hits)
      }
    }
    matched <- unique(matched)
    if (length(matched) == 0L) {
      preview <- param_nms[seq_len(min(length(param_nms), 10L))]
      stop(
        sprintf(
          "None of the requested parameters (%s) were found in draws (available: %s).",
          paste(pars_chr, collapse = ", "),
          paste(preview, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    out <- out[, , matched, drop = FALSE]
  }

  if (jaspNg::jasp_has_externalptr(out)) {
    stop("Extracted draws array unexpectedly contains an external pointer.", call. = FALSE)
  }
  out
}

.jb_mcmc_chain_to_matrix <- function(ch) {
  if (is.matrix(ch) || (!is.null(dim(ch)) && length(dim(ch)) == 2L)) {
    m <- unclass(ch)
    attr(m, "mcpar") <- NULL
    return(m)
  }
  if (is.atomic(ch) && is.numeric(ch)) {
    v <- as.numeric(ch)
    m <- matrix(v, ncol = 1L)
    if (!is.null(names(ch))) rownames(m) <- names(ch)
    return(m)
  }
  as.matrix(ch)
}

#' Extract a plain, pointer-free 3D numeric MCMC draws array `[iter, chain, param]`.
#'
#' Normalizes posterior draws from common R MCMC engines and containers without requiring
#' hard package imports (`rstan`, `coda`, `runjags`, `rjags`), strips all S3/S4 attributes
#' and C++ external pointers, sets clean dimnames `list(iterations, chains, parameters)`,
#' and asserts `!jaspNg::jasp_has_externalptr(arr)` so the result is guaranteed safe for
#' `jaspNg` CAS caching and serialization.
#'
#' Supported inputs:
#' - **3D numeric array `[iter, chain, param]`:** preserved and stripped of extraneous attributes.
#' - **2D numeric matrix:**
#'   - If `names(dimnames(fit))[2]` is `"chain"` / `"chains"`, OR `colnames(fit)` is `NULL`,
#'     OR all `colnames(fit)` match `"^chain[:_ -]?[0-9]+$"` (case-insensitive) and none appear
#'     in `pars`, the matrix is interpreted as `[iter, chain]` for a single parameter `"theta"`
#'     (`dim = c(nrow, ncol, 1)`).
#'   - Otherwise, when `dimnames(fit)[[2]]` provides parameter names, the matrix is interpreted
#'     as `[iter, param]` for a single chain (`dim = c(nrow, 1, ncol)`).
#' - **`stanfit` objects:** extracted via `as.array(fit, pars = pars)` (falling back to
#'   `as.array(fit)` + subsetting if needed).
#' - **`mcmc.list` objects:** each chain is coerced into a `[iter, param]` matrix and stacked
#'   into `[iter, chain, param]`.
#' - **`mcmc` objects:** coerced into a `[iter, param]` matrix and wrapped as a single chain
#'   `[iter, 1, param]`.
#' - **`runjags` objects:** delegates to `fit$mcmc`.
#' - **Plain lists:** delegates to `fit$mcmc`, `fit$samples`, or `fit$stanfit` when present;
#'   otherwise stacks a list of per-chain numeric matrices or vectors.
#' - **Plain numeric vector:** wrapped as `[length, 1, 1]` with parameter `"theta"`.
#'
#' @param fit MCMC fit object, `mcmc.list`, `mcmc`, `runjags`, `stanfit`, 3D array, 2D matrix,
#'   numeric vector, or list containing `$mcmc` / `$samples` / `$stanfit` / per-chain matrices.
#' @param pars Optional character vector of parameter names to retain (in requested order).
#'   Raises an informative error if none of the requested names match.
#' @return Plain base numeric 3D `array` with dimensions `[iter, chain, param]` and
#'   `dimnames` named `c("iterations", "chains", "parameters")`.
#' @export
jb_extract_draws_array <- function(fit, pars = NULL) {
  if (is.null(fit)) {
    stop("Cannot extract MCMC draws from NULL.", call. = FALSE)
  }

  # 1. stanfit objects (S4 or S3) via base::as.array() dispatch (no hard rstan import)
  if (inherits(fit, "stanfit")) {
    raw_dim <- if (!isS4(fit)) attr(fit, "dim", exact = TRUE) else NULL
    arr <- if (!isS4(fit) && is.numeric(fit) && length(raw_dim) == 3L) {
      unclass(fit)
    } else if (!is.null(pars)) {
      tryCatch(
        as.array(fit, pars = pars),
        error = function(e) as.array(fit)
      )
    } else {
      as.array(fit)
    }
    if (!is.array(arr) || length(dim(arr)) != 3L) {
      stop("`as.array()` on `stanfit` object did not return a 3D numeric array.", call. = FALSE)
    }
    return(.jb_finalize_draws_array(arr, pars = pars))
  }

  # 2. runjags objects -> delegate to fit$mcmc
  if (inherits(fit, "runjags")) {
    if (is.null(fit$mcmc)) {
      stop("`runjags` object does not contain an `$mcmc` component.", call. = FALSE)
    }
    return(jb_extract_draws_array(fit$mcmc, pars = pars))
  }

  # 3. coda mcmc.list objects -> stack each chain matrix into [iter, chain, param]
  if (inherits(fit, "mcmc.list")) {
    if (!is.list(fit) || length(fit) == 0L) {
      stop("`mcmc.list` object contains no chains.", call. = FALSE)
    }
    mats <- lapply(fit, function(ch) {
      m <- .jb_mcmc_chain_to_matrix(ch)
      if (!is.numeric(m)) stop("`mcmc.list` chains must be numeric.", call. = FALSE)
      m
    })
    names(mats) <- names(fit)
    arr <- .jb_stack_chain_list(mats, default_param = "theta")
    return(.jb_finalize_draws_array(arr, pars = pars, default_single_param = "theta"))
  }

  # 4. Single coda mcmc object -> wrap as single chain [iter, 1, param]
  if (inherits(fit, "mcmc")) {
    mat <- .jb_mcmc_chain_to_matrix(fit)
    if (!is.numeric(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
      stop("`mcmc` object must contain non-empty numeric draws.", call. = FALSE)
    }
    param_nms <- if (!is.null(colnames(mat))) {
      colnames(mat)
    } else if (ncol(mat) == 1L) {
      "theta"
    } else {
      paste0("param_", seq_len(ncol(mat)))
    }
    arr <- array(
      as.numeric(mat),
      dim = c(nrow(mat), 1L, ncol(mat)),
      dimnames = list(
        iterations = rownames(mat),
        chains     = "chain:1",
        parameters = param_nms
      )
    )
    return(.jb_finalize_draws_array(arr, pars = pars, default_single_param = "theta"))
  }

  # 5. 3D numeric array [iter, chain, param]
  if (is.array(fit) && length(dim(fit)) == 3L) {
    if (!is.numeric(fit)) {
      stop("3D draws array must be numeric.", call. = FALSE)
    }
    return(.jb_finalize_draws_array(fit, pars = pars))
  }

  # 6. 2D numeric matrix: [iter, param] (named columns) vs [iter, chain] (unnamed or chain-named)
  if (is.matrix(fit)) {
    if (!is.numeric(fit)) {
      stop("2D draws matrix must be numeric.", call. = FALSE)
    }
    if (nrow(fit) == 0L || ncol(fit) == 0L) {
      stop("2D draws matrix must have non-zero dimensions.", call. = FALSE)
    }
    dn <- dimnames(fit)
    dn_names <- names(dn)
    cn <- colnames(fit)
    explicit_chain_dim <- !is.null(dn_names) && length(dn_names) >= 2L &&
      !is.na(dn_names[2L]) && tolower(trimws(dn_names[2L])) %in% c("chain", "chains")
    has_col_names <- !is.null(cn) && any(!is.na(cn) & nzchar(trimws(cn)))
    pars_chr <- if (is.null(pars)) character(0) else as.character(pars)
    all_chain_labels <- has_col_names &&
      all(grepl("^chain[:_ -]?[0-9]+$", trimws(cn), ignore.case = TRUE)) &&
      !any(cn %in% pars_chr)

    if (explicit_chain_dim || !has_col_names || all_chain_labels) {
      arr <- array(
        as.numeric(fit),
        dim = c(nrow(fit), ncol(fit), 1L),
        dimnames = list(
          iterations = rownames(fit),
          chains     = if (has_col_names) cn else paste0("chain:", seq_len(ncol(fit))),
          parameters = "theta"
        )
      )
    } else {
      arr <- array(
        as.numeric(fit),
        dim = c(nrow(fit), 1L, ncol(fit)),
        dimnames = list(
          iterations = rownames(fit),
          chains     = "chain:1",
          parameters = cn
        )
      )
    }
    return(.jb_finalize_draws_array(arr, pars = pars, default_single_param = "theta"))
  }

  # 7. Plain list wrappers ($mcmc, $samples, $stanfit) or list of per-chain matrices/vectors
  if (is.list(fit)) {
    if (!is.null(fit$mcmc)) {
      return(jb_extract_draws_array(fit$mcmc, pars = pars))
    }
    if (!is.null(fit$samples)) {
      return(jb_extract_draws_array(fit$samples, pars = pars))
    }
    if (!is.null(fit$stanfit) && inherits(fit$stanfit, "stanfit")) {
      return(jb_extract_draws_array(fit$stanfit, pars = pars))
    }
    arr <- .jb_stack_chain_list(fit, default_param = "theta")
    return(.jb_finalize_draws_array(arr, pars = pars, default_single_param = "theta"))
  }

  # 8. Plain 1D numeric vector -> [iter, 1, 1]
  if (is.atomic(fit) && is.numeric(fit) && (is.null(dim(fit)) || length(dim(fit)) == 1L)) {
    v <- as.numeric(fit)
    if (length(v) == 0L) {
      stop("Numeric draws vector must be non-empty.", call. = FALSE)
    }
    arr <- array(
      v,
      dim = c(length(v), 1L, 1L),
      dimnames = list(
        iterations = names(fit),
        chains     = "chain:1",
        parameters = "theta"
      )
    )
    return(.jb_finalize_draws_array(arr, pars = pars, default_single_param = "theta"))
  }

  stop(
    sprintf("Unsupported MCMC draws object of class: %s.", paste(class(fit), collapse = ", ")),
    call. = FALSE
  )
}

# ---- Pure-R Vehtari et al. (2021) Split-Rhat, Bulk ESS, and Per-Chain ACF ----

.jb_split_chains <- function(mat) {
  n_iter <- nrow(mat)
  if (n_iter < 4L) {
    return(mat)
  }
  half <- as.integer(floor(n_iter / 2L))
  cbind(
    mat[seq_len(half), , drop = FALSE],
    mat[(n_iter - half + 1L):n_iter, , drop = FALSE]
  )
}

.jb_rank_normalize <- function(mat) {
  S <- length(mat)
  r <- rank(mat, ties.method = "average")
  z <- stats::qnorm((r - 0.375) / (S + 0.25))
  dim(z) <- dim(mat)
  z
}

.jb_rhat_basic <- function(mat) {
  n <- nrow(mat)
  m <- ncol(mat)
  if (n < 2L || m < 2L) return(NA_real_)
  chain_means <- colMeans(mat)
  chain_vars <- numeric(m)
  for (j in seq_len(m)) {
    v <- stats::var(mat[, j])
    chain_vars[j] <- if (is.finite(v)) v else NA_real_
  }
  if (any(is.na(chain_vars))) return(NA_real_)
  W <- mean(chain_vars)
  B <- n * stats::var(chain_means)
  if (!is.finite(W) || !is.finite(B)) return(NA_real_)
  if (W <= 0.0) {
    return(if (B <= 0.0) NA_real_ else Inf)
  }
  var_hat <- ((n - 1.0) / n) * W + (1.0 / n) * B
  sqrt(var_hat / W)
}

.jb_ess_basic <- function(mat, n_total = length(mat)) {
  n <- nrow(mat)
  m <- ncol(mat)
  S <- as.numeric(m) * as.numeric(n)
  n_cap <- as.numeric(n_total)
  if (n < 2L || m < 1L || n_cap < 4.0) return(NA_real_)

  chain_means <- colMeans(mat)
  chain_vars <- numeric(m)
  for (j in seq_len(m)) {
    v <- stats::var(mat[, j])
    chain_vars[j] <- if (is.finite(v)) v else NA_real_
  }
  if (any(is.na(chain_vars))) return(NA_real_)
  W <- mean(chain_vars)
  B <- if (m > 1L) n * stats::var(chain_means) else 0.0
  var_hat <- ((n - 1.0) / n) * W + (1.0 / n) * B
  if (!is.finite(var_hat) || var_hat <= 0.0) return(NA_real_)

  # Multi-chain pooled FFT biased autocovariance (Stan / Vehtari et al. 2021)
  n_fft <- stats::nextn(2L * n)
  acov_sum <- numeric(n)
  for (j in seq_len(m)) {
    xc <- mat[, j] - chain_means[j]
    fv <- stats::fft(c(xc, numeric(n_fft - n)))
    ac_j <- Re(stats::fft(fv * Conj(fv), inverse = TRUE))[seq_len(n)] / (n_fft * n)
    acov_sum <- acov_sum + ac_j
  }
  mean_acov <- acov_sum / m

  rho_hat <- 1.0 - (W - mean_acov) / var_hat
  rho_hat[1L] <- 1.0

  # Geyer's initial positive & initial monotone sequence on paired lags (2k, 2k+1)
  max_pairs <- as.integer(floor(n / 2L))
  p_sum <- 0.0
  prev_pair <- Inf
  if (max_pairs >= 1L) {
    for (k in seq_len(max_pairs)) {
      pk <- rho_hat[2L * k - 1L] + rho_hat[2L * k]
      if (!is.finite(pk) || pk <= 0.0) break
      if (pk > prev_pair) pk <- prev_pair
      prev_pair <- pk
      p_sum <- p_sum + pk
    }
  }

  tau_hat <- max(1.0 / n_cap, -1.0 + 2.0 * p_sum)
  ess <- S / tau_hat
  if (!is.finite(ess)) return(NA_real_)
  min(n_cap, max(1.0, ess))
}

.jb_chain_acf <- function(x, eff_max_lag) {
  n <- length(x)
  n_lags <- eff_max_lag + 1L
  if (n == 0L || any(!is.finite(x))) {
    return(rep(NA_real_, n_lags))
  }
  if (eff_max_lag == 0L) {
    return(1.0)
  }
  xc <- x - mean(x)
  denom <- sum(xc * xc)
  if (!is.finite(denom) || denom <= 0.0) {
    out <- rep(NA_real_, n_lags)
    out[1L] <- 1.0
    return(out)
  }
  n_fft <- stats::nextn(2L * n)
  fv <- stats::fft(c(xc, numeric(n_fft - n)))
  ac <- Re(stats::fft(fv * Conj(fv), inverse = TRUE))[seq_len(n_lags)] / n_fft
  out <- ac / denom
  out[1L] <- 1.0
  out
}

.jb_normalize_diagnostics_draws <- function(draws, param_name = "theta") {
  if (is.null(draws)) {
    stop("`draws` must not be NULL.", call. = FALSE)
  }
  pn <- if (is.null(param_name) || length(param_name) == 0L || is.na(param_name[1L]) || !nzchar(trimws(as.character(param_name)[1L]))) {
    "theta"
  } else {
    as.character(param_name)[1L]
  }

  # S3/S4 fit objects delegate directly to jb_extract_draws_array()
  if (inherits(draws, c("stanfit", "runjags", "mcmc.list", "mcmc"))) {
    return(jb_extract_draws_array(draws))
  }

  # 3D numeric array [iter, chain, param]
  if (is.array(draws) && length(dim(draws)) == 3L) {
    if (!is.numeric(draws)) {
      stop("3D `draws` array must be numeric.", call. = FALSE)
    }
    return(.jb_finalize_draws_array(draws, default_single_param = pn))
  }

  # 2D numeric matrix [iter, chain] -> single parameter `param_name`
  if (is.matrix(draws)) {
    if (!is.numeric(draws)) {
      stop("2D `draws` matrix must be numeric.", call. = FALSE)
    }
    if (nrow(draws) == 0L || ncol(draws) == 0L) {
      stop("2D `draws` matrix must have non-zero dimensions.", call. = FALSE)
    }
    arr <- array(
      as.numeric(draws),
      dim = c(nrow(draws), ncol(draws), 1L),
      dimnames = list(
        iterations = rownames(draws),
        chains     = colnames(draws),
        parameters = pn
      )
    )
    return(.jb_finalize_draws_array(arr, default_single_param = pn))
  }

  # List of per-chain numeric vectors or numeric matrices (or wrapper list with $mcmc/$samples)
  if (is.list(draws)) {
    if (!is.null(draws$mcmc) || !is.null(draws$samples) ||
        (!is.null(draws$stanfit) && inherits(draws$stanfit, "stanfit"))) {
      return(jb_extract_draws_array(draws))
    }
    arr <- .jb_stack_chain_list(draws, default_param = pn)
    return(.jb_finalize_draws_array(arr, default_single_param = pn))
  }

  # Plain numeric vector -> 1 chain, 1 parameter `param_name`
  if (is.atomic(draws) && is.numeric(draws) && (is.null(dim(draws)) || length(dim(draws)) == 1L)) {
    v <- as.numeric(draws)
    if (length(v) == 0L) {
      stop("Numeric `draws` vector must be non-empty.", call. = FALSE)
    }
    arr <- array(
      v,
      dim = c(length(v), 1L, 1L),
      dimnames = list(
        iterations = names(draws),
        chains     = "chain:1",
        parameters = pn
      )
    )
    return(.jb_finalize_draws_array(arr, default_single_param = pn))
  }

  stop(
    sprintf("Unsupported `draws` input of class: %s.", paste(class(draws), collapse = ", ")),
    call. = FALSE
  )
}

#' Compute pure-R Vehtari et al. (2021) MCMC convergence diagnostics, posterior summaries, and ACF.
#'
#' Computes rank-normalized folded split-\eqn{\hat{R}} (Vehtari et al., 2021), multi-chain
#' pooled-variogram bulk ESS via Geyer's initial positive/monotone sequence, Monte Carlo
#' standard error (`mcse = sd / sqrt(ess)`), posterior summaries (`mean`, `sd`, `median`,
#' `ci_lower`, `ci_upper` via `jb_hpd_interval()` or `jb_equal_tailed_interval()`), and
#' per-chain lag autocorrelations (`0..eff_max_lag`).
#'
#' **Edge-case semantics (consistent with Vehtari et al. 2021 / Stan `posterior`):**
#' - **Chain splitting:** When `n_iter >= 4L`, each chain is split into equal first and second
#'   halves (`floor(n_iter / 2)` draws each; the single middle draw is dropped when `n_iter` is
#'   odd). A single chain (`n_chains == 1L`) therefore still produces 2 half-chains for split-\eqn{\hat{R}}.
#' - **Constant / zero-variance draws:** When all draws across all chains are identical
#'   (zero total variance, `W == 0` and `B == 0`), `rhat`, `ess`, and `mcse` all return `NA_real_`
#'   (and per-chain `acf` is `1.0` at lag 0 and `NA_real_` at lags >= 1). When individual chains
#'   are stuck at *distinct* constant values (`W == 0` and `B > 0`), `rhat` returns `Inf` and
#'   `ess` is computed cleanly and clamped to `[1, n_total]`.
#' - **Insufficient draws:** When `n_iter < 4L`, chains are not split (`ess` and `mcse` return
#'   `NA_real_`; `rhat` returns `NA_real_` when `n_iter < 2L` or `n_chains < 2L`).
#' - **ESS clamping:** Finite bulk ESS values are clamped to `[1, n_iter * n_chains]`.
#'
#' @param draws Posterior draws as one of:
#'   - 3D numeric array `[iter, chain, param]` (respecting `dimnames`),
#'   - 2D numeric matrix `[iter, chain]` (treated as a single parameter named `param_name`),
#'   - list of per-chain numeric vectors (1 parameter across chains) or numeric matrices
#'     (identical parameter columns across chains),
#'   - plain numeric vector (1 chain, 1 parameter named `param_name`),
#'   - or an MCMC fit container supported by `jb_extract_draws_array()`.
#' @param ci_level Credible interval probability in `(0, 1)` (default `0.95`).
#' @param max_lag Maximum autocorrelation lag requested (default `30L`; clamped internally to
#'   `min(max_lag, n_iter - 1L)`).
#' @param interval_type Credible interval type: `"hpd"` (Chen-Shao shortest HPD via
#'   `jb_hpd_interval()`) or `"eti"` (equal-tailed via `jb_equal_tailed_interval()`).
#' @param param_name Parameter label used for single-parameter unnamed inputs (default `"theta"`).
#' @return Named list with two data frames (`stringsAsFactors = FALSE`):
#'   - `summary`: columns `parameter`, `mean`, `sd`, `median`, `ci_lower`, `ci_upper`,
#'     `rhat`, `ess`, `mcse`, `n_iter`, `n_chains`.
#'   - `acf`: columns `parameter`, `chain`, `lag`, `acf` for lags `0..eff_max_lag`.
#' @export
jb_mcmc_diagnostics <- function(draws,
                                ci_level = 0.95,
                                max_lag = 30L,
                                interval_type = c("hpd", "eti"),
                                param_name = "theta") {
  interval_type <- match.arg(interval_type)
  ci_lvl <- as.numeric(ci_level)[1L]
  if (!is.finite(ci_lvl) || ci_lvl <= 0.0 || ci_lvl >= 1.0) {
    stop("`ci_level` must be a finite number strictly between 0 and 1.", call. = FALSE)
  }
  mlag <- as.integer(max_lag)[1L]
  if (is.na(mlag) || mlag < 0L) {
    mlag <- 0L
  }

  arr <- .jb_normalize_diagnostics_draws(draws, param_name = param_name)
  d <- dim(arr)
  n_iter <- as.integer(d[1L])
  n_chains <- as.integer(d[2L])
  n_params <- as.integer(d[3L])
  n_total <- as.numeric(n_iter) * as.numeric(n_chains)
  param_nms <- dimnames(arr)[[3L]]

  eff_max_lag <- max(0L, min(mlag, n_iter - 1L))
  lags_seq <- seq.int(0L, eff_max_lag)
  n_lags <- length(lags_seq)

  s_mean <- numeric(n_params)
  s_sd <- numeric(n_params)
  s_median <- numeric(n_params)
  s_ci_lo <- numeric(n_params)
  s_ci_hi <- numeric(n_params)
  s_rhat <- rep(NA_real_, n_params)
  s_ess <- rep(NA_real_, n_params)
  s_mcse <- rep(NA_real_, n_params)

  n_acf_rows <- n_params * n_chains * n_lags
  acf_param <- character(n_acf_rows)
  acf_chain <- integer(n_acf_rows)
  acf_lag <- integer(n_acf_rows)
  acf_val <- numeric(n_acf_rows)
  acf_cursor <- 1L

  for (p in seq_len(n_params)) {
    mat <- matrix(arr[, , p], nrow = n_iter, ncol = n_chains)
    flat <- as.numeric(mat)
    fin <- flat[is.finite(flat)]

    if (length(fin) == 0L) {
      s_mean[p] <- NA_real_
      s_sd[p] <- NA_real_
      s_median[p] <- NA_real_
      s_ci_lo[p] <- NA_real_
      s_ci_hi[p] <- NA_real_
    } else {
      s_mean[p] <- mean(fin)
      s_sd[p] <- if (length(fin) > 1L) stats::sd(fin) else 0.0
      s_median[p] <- stats::median(fin)
      ci <- if (interval_type == "hpd") {
        jb_hpd_interval(fin, prob = ci_lvl)
      } else {
        jb_equal_tailed_interval(fin, prob = ci_lvl)
      }
      s_ci_lo[p] <- ci[1L]
      s_ci_hi[p] <- ci[2L]
    }

    # Convergence diagnostics require all draws for this parameter to be finite
    if (length(fin) == length(flat) && n_iter >= 2L) {
      is_const <- (min(flat) == max(flat))
      if (!is_const) {
        split_mat <- .jb_split_chains(mat)
        if (ncol(split_mat) >= 2L && nrow(split_mat) >= 2L) {
          z_bulk <- .jb_rank_normalize(split_mat)
          rh_bulk <- .jb_rhat_basic(z_bulk)
          folded <- abs(split_mat - stats::median(split_mat))
          rh_fold <- if (min(folded) == max(folded)) {
            NA_real_
          } else {
            .jb_rhat_basic(.jb_rank_normalize(folded))
          }
          if (!is.na(rh_bulk) || !is.na(rh_fold)) {
            s_rhat[p] <- max(rh_bulk, rh_fold, na.rm = TRUE)
          }
          if (n_iter >= 4L) {
            ess_val <- .jb_ess_basic(z_bulk, n_total = n_total)
            s_ess[p] <- ess_val
            if (is.finite(ess_val) && ess_val > 0.0 && is.finite(s_sd[p])) {
              s_mcse[p] <- s_sd[p] / sqrt(ess_val)
            }
          }
        }
      }
    }

    # Per-chain autocorrelation across lags 0..eff_max_lag
    p_nm <- param_nms[p]
    for (ci in seq_len(n_chains)) {
      ac_vals <- .jb_chain_acf(mat[, ci], eff_max_lag)
      idx <- acf_cursor:(acf_cursor + n_lags - 1L)
      acf_param[idx] <- p_nm
      acf_chain[idx] <- ci
      acf_lag[idx] <- lags_seq
      acf_val[idx] <- ac_vals
      acf_cursor <- acf_cursor + n_lags
    }
  }

  summary_df <- data.frame(
    parameter = param_nms,
    mean      = s_mean,
    sd        = s_sd,
    median    = s_median,
    ci_lower  = s_ci_lo,
    ci_upper  = s_ci_hi,
    rhat      = s_rhat,
    ess       = s_ess,
    mcse      = s_mcse,
    n_iter    = rep(n_iter, n_params),
    n_chains  = rep(n_chains, n_params),
    stringsAsFactors = FALSE
  )
  rownames(summary_df) <- NULL

  acf_df <- data.frame(
    parameter = acf_param,
    chain     = acf_chain,
    lag       = acf_lag,
    acf       = acf_val,
    stringsAsFactors = FALSE
  )
  rownames(acf_df) <- NULL

  list(summary = summary_df, acf = acf_df)
}
