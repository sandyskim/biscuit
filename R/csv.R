# CmdStan names use dots in CSVs and brackets in posterior objects.
stan_names <- function(x) {
  indexed <- grepl("\\.[0-9]+$", x)
  x[indexed] <- sub("\\.([0-9.]+)$", "[\\1]", x[indexed])
  x[indexed] <- gsub("\\.", ",", x[indexed])
  x
}

csv_header <- function(path) {
  con <- file(path, "rt")
  on.exit(close(con))
  settings <- c(num_warmup = 0, save_warmup = 0, thin = 1)
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line)) stop("CSV header not found: ", path)
    if (!nzchar(trimws(line))) next
    if (!startsWith(line, "#")) break
    for (key in names(settings)) {
      pattern <- paste0("^#\\s*", key, "\\s*=\\s*([0-9]+).*$")
      if (grepl(pattern, line)) settings[key] <- as.numeric(sub(pattern, "\\1", line))
    }
  }
  list(variables = strsplit(line, ",", fixed = TRUE)[[1]],
       warmup = if (settings['save_warmup'] == 1) ceiling(settings['num_warmup'] / settings['thin']) else 0)
}

# Each callback sees at most chunk_size rows. Never retain an entire CSV as text.
stream_csv <- function(path, variables, callback, chunk_size = 256L, raw = FALSE) {
  header <- csv_header(path)
  indices <- match(variables, header$variables)
  if (anyNA(indices)) stop("Requested variables absent from CSV: ", path)
  # Bound parsing by total CSV width, including unselected columns.
  chunk_size <- max(1L, min(chunk_size, floor(1e6 / length(header$variables))))
  con <- file(path, "rt")
  on.exit(close(con))
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line)) stop("Missing CSV header.")
    if (nzchar(trimws(line)) && !startsWith(line, "#")) break
  }
  remaining <- header$warmup
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
    if (remaining > 0) {
      skip <- min(remaining, length(lines))
      lines <- lines[-seq_len(skip)]
      remaining <- remaining - skip
    }
    if (!length(lines)) next
    if (raw) {
      callback(lines)
    } else {
      # Avoid constructing a data frame with hundreds of thousands of columns.
      values <- scan(text = lines, what = double(), sep = ",", quiet = TRUE)
      if (length(values) != length(lines) * length(header$variables))
        stop("Posterior CSV row width does not match its header.")
      chunk <- matrix(values, ncol = length(header$variables), byrow = TRUE)
      chunk <- chunk[, indices, drop = FALSE]
      colnames(chunk) <- variables
      if (any(!is.finite(chunk))) stop("Nonfinite posterior draws in CSV.")
      callback(chunk)
    }
  }
  if (remaining > 0) stop("CSV ended before all saved warmup draws were read.")
  invisible(NULL)
}

write_posterior_csv <- function(files, path) {
  variables <- csv_header(files[1])$variables
  con <- file(path, "wt")
  on.exit(close(con))
  writeLines(paste(variables, collapse = ","), con)
  for (f in files) {
    if (!identical(csv_header(f)$variables, variables)) stop("CSV headers differ between chains.")
    stream_csv(f, character(), function(lines) writeLines(lines, con), raw = TRUE)
  }
}

# Transpose CSV draws to temporary binary partitions in one pass per chain.
# Disk use is roughly the numeric draw size; RAM is bounded by one row chunk
# and one variable batch. Chain/iteration axes are retained for diagnostics.
summarize_csv <- function(files, variables, batch_size = 1024L) {
  variables <- variables[!grepl("__$", variables) | variables == "lp__"]
  if (!length(variables)) stop("No model variables found.")
  batches <- split(seq_along(variables), ceiling(seq_along(variables) / batch_size))
  scratch <- tempfile("biscuit-summary-", tmpdir = dirname(files[1]))
  if (!dir.create(scratch)) stop("Could not create summary scratch directory.")
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  paths <- file.path(scratch, paste0(seq_along(batches), ".bin"))
  iterations <- integer(length(files))
  chunk_size <- max(1L, min(256L, floor(1e6 / length(variables))))
  for (chain in seq_along(files)) {
    stream_csv(files[chain], variables, function(chunk) {
      for (i in seq_along(batches)) {
        con <- file(paths[i], "ab")
        tryCatch(writeBin(as.vector(t(chunk[, batches[[i]], drop = FALSE])), con),
                 finally = close(con))
      }
      iterations[chain] <<- iterations[chain] + nrow(chunk)
    }, chunk_size = chunk_size)
  }
  if (any(iterations == 0L) || length(unique(iterations)) != 1L)
    stop("Chains must contain the same positive number of sampling draws.")
  summaries <- lapply(seq_along(batches), function(i) {
    batch <- batches[[i]]
    n <- length(batch) * sum(iterations)
    values <- readBin(paths[i], what = "double", n = n)
    if (length(values) != n) stop("Incomplete summary scratch file.")
    draws <- aperm(array(values, dim = c(length(batch), iterations[1], length(files))),
                   c(2, 3, 1))
    dimnames(draws) <- list(iteration = NULL, chain = NULL,
                           variable = stan_names(variables[batch]))
    as.data.frame(posterior::summarise_draws(posterior::as_draws_array(draws)))
  })
  do.call(rbind, summaries)
}
