#' Generate model input data for the biscuit Stan model
#'
#' @param dough dough object with \code{$data}
#' @param pseudocount logical; whether to add a pseudocount of 1 to the count matrix
#' @return named list of input data for the biscuit Stan model
#' @export
generate_biscuit_input <- function(dough, pseudocount = TRUE) {
  validate_counts(dough$data$counts)
  if (length(pseudocount) != 1L || is.na(pseudocount) || !is.logical(pseudocount))
    stop("pseudocount must be TRUE or FALSE.")
  counts <- dough$data$counts
  row_data <- dough$data$row_data
  col_data <- dough$data$col_data
  controls <- dough$data$controls

  if (pseudocount) {
    if (any(counts >= .Machine$integer.max)) stop("Pseudocount exceeds Stan integer range.")
    counts <- counts + 1L
    message("Added pseudocount of 1 to counts matrix.")
  }

  sf <- compute_size_factors(dough)
  design <- as.integer(col_data$design == "treatment")
  if (!all(col_data$design %in% c("control", "treatment")) || length(unique(design)) != 2L)
    stop("Both control and treatment samples are required.")
  is_ntc <- as.integer(row_data$sgRNA %in% controls$guide)
  unique_genes <- unique(row_data$gene[is_ntc == 0L])
  n_genes <- length(unique_genes)
  if (!n_genes) stop("At least one targeting gene is required.")
  gene_ids <- match(row_data$gene, unique_genes)
  gene_ids[is_ntc == 1L] <- 1L # valid placeholder, never used for NTC effects
  if (anyNA(gene_ids)) stop("Missing targeting gene identifiers.")

  # Accumulate column vectors instead of allocating a normalized count matrix.
  control_cols <- which(design == 0L)
  total <- control_total <- numeric(nrow(counts))
  for (j in seq_len(ncol(counts))) {
    normalized <- counts[, j] / sf[j]
    total <- total + normalized
    if (design[j] == 0L) control_total <- control_total + normalized
  }
  mu_g <- log1p(total / ncol(counts))
  beta0_hat <- if (length(control_cols) == 1L) mu_g else
    log1p(control_total / length(control_cols))

  list(
    n_samples = length(design),
    n_guides = nrow(counts),
    n_genes = n_genes,
    guide_to_gene = gene_ids,
    y = counts,
    sf = sf,
    log_sf = log(sf),
    beta0_hat = beta0_hat,
    mu_g = mu_g,
    is_ntc = is_ntc,
    x = design
  )
}


#' Fit the biscuit Stan model
#'
#' @param dough dough object with data stored in \code{$data}
#' @param output_dir directory to save biscuit output files
#' @param filter logical; whether to filter counts before fitting
#' @param save_samples logical; whether to write a combined posterior CSV.
#'   Original chain CSVs and a restart checkpoint are always retained.
#' @param n_parallel_chains integer; number of chains to run in parallel
#' @param seed integer; seed for reproducibility
#' @param pseudocount logical; whether to add a pseudocount to the count matrix
#' @details Posterior summaries use temporary binary partitions alongside chain
#'   CSVs; allow additional disk space approximately equal to 8 bytes per saved
#'   scalar draw. Partitions are deleted on normal completion or an R error.
#'   An externally killed job may leave biscuit-summary-* directories.
#' @return biscuit object with \code{$data} and \code{$fit}
#' @export
fit_biscuit <- function(dough,
                        output_dir,
                        filter = TRUE,
                        save_samples = TRUE,
                        n_parallel_chains = 4,
                        seed = 13,
                        pseudocount = TRUE) {
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE))
    stop("Could not create output directory.")

  if (filter) {
    message("Filtering counts...")
    dough <- trim_dough(dough)
  }

  model_data <- knead_dough(dough, pseudocount)

  stan_file <- if (is.null(dough$data$controls)) {
    message("No non-targeting controls detected, using NTC-free model.")
    system.file("stan", "crispr_screen_no_ntcs.stan", package = "biscuit")
  } else {
    system.file("stan", "crispr_screen.stan", package = "biscuit")
  }

  if (!nzchar(stan_file)) stop("Installed Stan model not found.")
  # Compile a copy: installed package directories may be read-only.
  model_copy <- file.path(output_dir, basename(stan_file))
  if (!file.copy(stan_file, model_copy, overwrite = TRUE)) stop("Could not copy Stan model.")
  mod <- cmdstanr::cmdstan_model(model_copy)
  output_path <- file.path(normalizePath(output_dir), "biscuit_output")
  chain_path <- file.path(output_path, "chains")
  dir.create(chain_path, recursive = TRUE, showWarnings = FALSE)

  sink(file.path(output_dir, "biscuit.log"), split = TRUE)
  on.exit(sink(), add = TRUE)

  fit <- mod$sample(
    data = model_data,
    output_dir = chain_path,
    parallel_chains = n_parallel_chains,
    seed = seed,
    show_exceptions = FALSE,
    show_messages = TRUE
  )

  csv_files <- fit$output_files()
  fit_info <- list(model = fit$code(), model_data = model_data,
                   posterior_path = NULL, csv_files = csv_files)
  checkpoint <- file.path(output_path, "checkpoint.rds")
  saveRDS(list(data = dough$data, fit = fit_info), checkpoint)
  fit_info$diagnostics <- fit$diagnostic_summary()
  fit_info$runtime <- fit$time()
  saveRDS(list(data = dough$data, fit = fit_info), checkpoint)
  finish_biscuit(dough, fit_info, output_path, save_samples)
}

finish_biscuit <- function(dough, fit_info, output_path, save_samples) {
  csv_files <- fit_info$csv_files
  stan_variables <- csv_header(csv_files[1])$variables
  fit_summary <- summarize_csv(csv_files, stan_variables)
  has_ntcs <- all(c("mu_ntc", "tau_ntc") %in% stan_variables)
  lfsr_all <- rbind(
    compute_lfsr_from_csv(csv_files, "^mu\\.", stan_variables,
                          if (has_ntcs) "mu_ntc", if (has_ntcs) "tau_ntc"),
    compute_lfsr_from_csv(csv_files, "^beta1\\.", stan_variables)
  )
  fit_summary <- cbind(fit_summary,
    lfsr_all[match(fit_summary$variable, lfsr_all$variable), -1, drop = FALSE])
  rownames(fit_summary) <- NULL

  results = summarize_parameters(dough, fit_summary)

  # save outputs
  dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(fit_summary, file.path(output_path, "fit_summary.csv"))

  posterior_path <- NULL
  if (save_samples) {
    posterior_path <- file.path(output_path, "_posterior.csv")
    write_posterior_csv(csv_files, posterior_path)
  }

  fit_info$posterior_path <- posterior_path
  list(data = dough$data, fit = fit_info, results = results)
}

#' Restart posterior processing without repeating sampling
#' @param output_dir Output directory previously passed to fit_biscuit.
#' @param save_samples Whether to write the combined posterior CSV.
#' @return A fitted biscuit object.
#' @details Reads biscuit_output/checkpoint.rds and the original chain CSVs.
#'   Paths in the checkpoint refer to the original output location.
#' @export
resume_biscuit <- function(output_dir, save_samples = TRUE) {
  output_path <- file.path(output_dir, "biscuit_output")
  checkpoint <- file.path(output_path, "checkpoint.rds")
  if (!file.exists(checkpoint)) stop("No completed-sampling checkpoint found.")
  saved <- readRDS(checkpoint)
  if (!length(saved$fit$csv_files) || !all(file.exists(saved$fit$csv_files)))
    stop("Original chain CSV files are missing.")
  finish_biscuit(list(data = saved$data), saved$fit, output_path, save_samples)
}

#' Prepare model inputs
#' @inheritParams generate_biscuit_input
#' @return A list of Stan inputs.
#' @export
knead_dough <- function(dough, pseudocount = TRUE) {
  generate_biscuit_input(dough, pseudocount)
}

#' Fit the biscuit model
#' @inheritParams fit_biscuit
#' @return A fitted biscuit object.
#' @export
bake_biscuit <- function(dough, output_dir, filter = TRUE, save_samples = TRUE,
                         n_parallel_chains = 4, seed = 13, pseudocount = TRUE) {
  fit_biscuit(dough, output_dir, filter, save_samples, n_parallel_chains, seed, pseudocount)
}
