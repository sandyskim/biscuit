#' Summarize posterior parameters
#'
#' @param dough dough object with \code{$fit}
#' @param fit_summary Data frame of posterior summaries with a variable column.
#' @param pars character vector of parameter names to summarize
#' @return Named list of annotated parameter summary tables.
#' @export
summarize_parameters <- function(dough, fit_summary,
                                 pars = c("mu", "beta1", "beta0", "phi", "eff", "mu_ntc", "tau_ntc")) {
  row_data <- dough$data$row_data
  genes_unique <- unique(row_data$gene[!row_data$sgRNA %in% dough$data$controls$guide])

  stats::setNames(lapply(pars, function(par) {
    summ <- fit_summary[grep(paste0("^", par, "\\["), fit_summary$variable), ]
    if (nrow(summ) == 0) {
      summ <- fit_summary[fit_summary$variable == par, ]
    }
    if (nrow(summ) == 0) return(NULL)
    if (all(grepl("[", summ$variable, fixed = TRUE))) {
      summ$index <- as.integer(gsub(".*\\[(\\d+)\\]$", "\\1", summ$variable))
    }
    else {
      summ$index <- 1
    }
    summ <- summ[order(summ$index), ]

    stat_cols <- grep("^lfsr|^p_rope", colnames(summ), value = TRUE)
    if (!par %in% c("mu", "beta1") && length(stat_cols)) {
      summ <- summ[, !colnames(summ) %in% stat_cols, drop = FALSE]
    }

    if (par %in% c("beta1", "beta0", "eff") ||
        (par == "phi" && any(grepl("[", summ$variable, fixed = TRUE)))) {
      summ$sgRNA <- row_data$sgRNA[summ$index]
      summ$gene <- row_data$gene[summ$index]
    }

    if (par == "mu") {
      summ$gene <- genes_unique[summ$index]
    }

    summ
  }), pars)
}

#' Extract selected posterior parameters
#' @param biscuit Fitted biscuit object with a saved posterior CSV path.
#' @param pars Parameter names or indexed names (for example mu or mu[2]).
#' @return Long data frame with draw, parameter, index, and value columns.
#' @details Only requested columns are parsed. The returned long data frame
#'   still requires memory proportional to the requested draws.
#' @export
extract_parameters <- function(biscuit, pars) {
  path <- biscuit$fit$posterior_path
  if (is.null(path) || !file.exists(path))
    stop("Saved posterior CSV not available; fit with save_samples = TRUE.")
  variables <- csv_header(path)$variables
  names_stan <- stan_names(variables)
  base <- sub("\\[.*$", "", names_stan)
  keep <- names_stan %in% pars | base %in% pars
  if (!length(pars) || !all(pars %in% c(names_stan, base)))
    stop("Requested posterior parameters not found.")
  selected <- variables[keep]
  chunks <- list()
  offset <- 0L
  stream_csv(path, selected, function(chunk) {
    nr <- nrow(chunk)
    chunks[[length(chunks) + 1L]] <<- data.frame(
      draw = rep(offset + seq_len(nr), times = ncol(chunk)),
      parameter = rep(base[keep], each = nr),
      index = rep(ifelse(grepl("\\[", names_stan[keep]),
                         sub(".*\\[([0-9]+)\\]$", "\\1", names_stan[keep]), "1"), each = nr),
      value = as.vector(chunk), stringsAsFactors = FALSE)
    offset <<- offset + nr
  })
  if (!length(chunks)) stop("No posterior draws found.")
  result <- do.call(rbind, chunks)
  result$index <- as.integer(result$index)
  result
}
