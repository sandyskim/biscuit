fixture <- function(controls = c("g2", "g5")) {
  counts <- matrix(c(10,20,30,40,50,20,40,60,80,100), 5,
                   dimnames = list(paste0("g", 1:5), c("s1", "s2")))
  make_dough(counts, data.frame(guide = rownames(counts), gene = c("B","NTC","A","B","NTC")),
             data.frame(sample = colnames(counts), condition = c("z-control", "a-treatment")), controls)
}

test_that("control ordering, NTC indices and gene indices are explicit", {
  d <- fixture()
  expect_equal(as.character(d$data$col_data$design), c("control", "treatment"))
  expect_equal(d$data$controls$index, 4:5)
  x <- generate_biscuit_input(d, FALSE)
  expect_equal(x$guide_to_gene, c(1L,2L,1L,1L,1L))
  expect_equal(x$n_genes, 2L)
  expect_equal(x$log_sf, log(x$sf))
  expect_equal(x$x, c(0L,1L))
  expect_equal(x$mu_g, log1p(rowMeans(normalize_counts(d))))
  expect_null(fixture(character())$data$controls)
  expect_error(fixture("missing"), "controls")
  expect_error(fixture(paste0("g", 1:5)), "targeting")
})

test_that("counts and designs are validated", {
  d <- fixture()
  for (bad in c(-1, 0.5, NA, Inf, .Machine$integer.max + 1)) {
    d$data$counts[1, 1] <- bad
    expect_error(generate_biscuit_input(d), "counts")
  }
  d <- fixture()
  d$data$counts[,] <- 0
  expect_error(compute_size_factors(d), "positive in every sample")
  expect_error(trim_dough(fixture(), min_prop = 2), "thresholds")
})

test_that("filtering counts surviving guides and preserves NTCs", {
  d <- fixture()
  d$data$counts[1, ] <- 0
  expect_error(trim_dough(d, min_guides_per_gene = 2, verbose = FALSE), "all targeting")
  d <- fixture()
  f <- trim_dough(d, min_per_sample = 25, min_prop = 0.6,
                  min_guides_per_gene = 1, verbose = FALSE)
  expect_equal(f$data$row_data$sgRNA, c("g3", "g4", "g2", "g5"))
  expect_equal(f$data$controls$index, 3:4)
})

test_that("size factors match the dense reference", {
  d <- fixture()
  counts <- d$data$counts
  reference <- apply(counts, 2, function(x) exp(median(log(x) - rowMeans(log(counts)))))
  expect_equal(compute_size_factors(d), reference)
  d$data$counts[1,1] <- 0
  expect_true(all(is.finite(compute_size_factors(d))))
})

test_that("summary annotation handles a single indexed row and scalar precision", {
  d <- fixture()
  s <- data.frame(variable = c("mu[2]", "beta1[3]", "eff[4]", "phi"), mean = 1)
  r <- summarize_parameters(d, s)
  expect_equal(r$mu$gene, "A")
  expect_equal(r$beta1$sgRNA, "g4")
  expect_equal(r$eff$sgRNA, "g2")
  expect_false("sgRNA" %in% names(r$phi))
})

test_that("simulation supports empirical counts, zero effects and absent NTCs", {
  for (mode in c("fixed", "parametric", "empirical")) {
    args <- list(n_genes = 3, guides_per_gene = 2, n_ntc = 0,
                 p_effects = 0, effect_mode = mode)
    if (mode == "empirical") args$counts <- fixture()$data$counts
    d <- do.call(make_playdough, args)
    expect_equal(length(d$truth$tau), 3L)
    expect_true(all(d$truth$beta1 == 0))
    expect_null(d$data$controls)
    expect_equal(d$truth$precision, 1 / d$truth$alpha)
    expect_equal(generate_biscuit_input(d)$n_genes, 3L)
  }
  d <- make_playdough(3, 2, n_ntc = 3, p_effects = 1, counts = fixture()$data$counts)
  expect_equal(sum(generate_biscuit_input(d)$is_ntc), 3)
  expect_error(make_playdough(3,2,effect_mode="empirical"), "Counts")
})
