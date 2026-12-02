validate_counts <- function(counts) {
  if (!is.matrix(counts) || !is.numeric(counts) || !all(dim(counts) > 0L))
    stop("counts must be a nonempty numeric matrix.")
  # Validate one column at a time to avoid several full-sized logical matrices.
  for (j in seq_len(ncol(counts))) {
    x <- counts[, j]
    if (anyNA(x) || any(!is.finite(x)) || any(x < 0) ||
        any(x != floor(x)) || any(x > .Machine$integer.max))
      stop("counts must contain finite, nonnegative integers within Stan's integer range.")
  }
  invisible(counts)
}

#' Calculate median-of-ratios size factors
#' @param dough Object with raw counts in \code{$data$counts}.
#' @return Positive size factors, one per sample.
#' @details Only guides positive in every sample contribute. An error is raised
#'   when none exist; no alternative normalization is silently substituted.
#' @export
compute_size_factors <- function(dough) {
  counts <- dough$data$counts
  validate_counts(counts)
  log_gm <- numeric(nrow(counts))
  for (j in seq_len(ncol(counts))) log_gm <- log_gm + log(counts[, j]) / ncol(counts)
  valid <- is.finite(log_gm)
  if (!any(valid)) stop("Size factors require at least one guide positive in every sample.")
  sf <- vapply(seq_len(ncol(counts)), function(j) {
    exp(stats::median(log(counts[valid, j]) - log_gm[valid]))
  }, numeric(1))
  if (any(!is.finite(sf) | sf <= 0)) stop("Invalid size factors.")
  stats::setNames(sf, colnames(counts))
}

#' Normalize counts using median-of-ratios size factors
#' @param dough Object with counts in \code{$data$counts}.
#' @return Matrix of normalized counts.
#' @export
normalize_counts <- function(dough) {
  sweep(dough$data$counts, 2, compute_size_factors(dough), "/")
}

check_samples <- function(samples) {
  if (!is.numeric(samples) || !length(samples) || any(!is.finite(samples)))
    stop("Posterior samples must be nonempty and finite.")
}

#' Compute the local false sign rate
#' @param samples Numeric posterior draws.
#' @return Minimum of posterior probabilities of a nonpositive and nonnegative effect.
#' @details Exact zeros count against either claimed sign. For a continuous
#'   posterior this agrees with the usual minimum sign probability.
#' @export
compute_lfsr <- function(samples) {
  check_samples(samples)
  min(mean(samples <= 0), mean(samples >= 0))
}

#' Compute posterior probability within a region of practical equivalence
#' @param mu_g Numeric effect draws.
#' @param mu_ntc Null-center draws, or a scalar center.
#' @param tau Nonnegative half-width draws, or a scalar half-width.
#' @return Posterior probability that the centered effect lies in the closed ROPE.
#' @export
compute_p_rope <- function(mu_g, mu_ntc, tau) {
  check_samples(mu_g)
  check_samples(mu_ntc)
  check_samples(tau)
  if (!length(mu_ntc) %in% c(1L, length(mu_g)) ||
      !length(tau) %in% c(1L, length(mu_g)) || any(tau < 0))
    stop("Null draws must be scalar or match effect draws; tau must be nonnegative.")
  mean(abs(mu_g - mu_ntc) <= tau)
}

#' Compute posterior ROPE and sign probabilities from CSV files
#' @param csv_files CmdStan CSV files, one per chain.
#' @param par_pattern Regular expression selecting CSV parameter names.
#' @param stan_variables CSV column names.
#' @param mu_ntc_col Optional null-center column.
#' @param tau_ntc_col Optional nonnegative ROPE half-width column.
#' @return Data frame with parameter names and posterior probabilities.
#' @details Warmup is excluded. p_rope is the closed-ROPE probability; p_rope.pos
#'   and p_rope.neg are probabilities of failing a positive or negative ROPE
#'   claim. lfsr.pos and lfsr.neg are probabilities of a nonpositive or
#'   nonnegative effect after subtracting mu_ntc_col when supplied. lfsr_zero
#'   is the minimum of P(effect <= 0) and P(effect >= 0) for the uncentered
#'   draws; lfsr_zero.pos and lfsr_zero.neg are these directional probabilities.
#'   Exact zeros count against either sign. Without mu_ntc_col, the existing
#'   and zero-centered LFSR columns are identical. Both are computed in the
#'   same CSV pass. Without a half-width, ROPE columns are NA, because
#'   a zero-width interval is not a useful discovery criterion for continuous effects.
#' @export
compute_lfsr_from_csv <- function(csv_files, par_pattern, stan_variables,
                                  mu_ntc_col = NULL, tau_ntc_col = NULL) {
  pars <- grep(par_pattern, stan_variables, value = TRUE)
  totals <- matrix(0, length(pars), 7L)
  n <- 0
  selected <- unique(c(pars, mu_ntc_col, tau_ntc_col))
  if (length(pars)) for (f in csv_files) {
    stream_csv(f, selected, function(chunk) {
      delta <- chunk[, pars, drop = FALSE]
      totals[, 6] <<- totals[, 6] + colSums(delta <= 0)
      totals[, 7] <<- totals[, 7] + colSums(delta >= 0)
      if (!is.null(mu_ntc_col)) delta <- delta - chunk[, mu_ntc_col]
      totals[, 1] <<- totals[, 1] + colSums(delta <= 0)
      totals[, 2] <<- totals[, 2] + colSums(delta >= 0)
      if (!is.null(tau_ntc_col)) {
        width <- chunk[, tau_ntc_col]
        if (any(width < 0)) stop("ROPE widths must be nonnegative.")
        totals[, 3] <<- totals[, 3] + colSums(abs(delta) <= width)
        totals[, 4] <<- totals[, 4] + colSums(delta <= width)
        totals[, 5] <<- totals[, 5] + colSums(delta >= -width)
      }
      n <<- n + nrow(chunk)
    })
  }
  if (length(pars) && n == 0) stop("No sampling draws found.")
  probs <- totals / n
  if (is.null(tau_ntc_col)) probs[, 3:5] <- NA_real_
  data.frame(variable = stan_names(pars), p_rope = probs[, 3],
             p_rope.pos = probs[, 4], p_rope.neg = probs[, 5],
             lfsr = pmin(probs[, 1], probs[, 2]),
             lfsr.pos = probs[, 1], lfsr.neg = probs[, 2],
             lfsr_zero = pmin(probs[, 6], probs[, 7]),
             lfsr_zero.pos = probs[, 6], lfsr_zero.neg = probs[, 7])
}
