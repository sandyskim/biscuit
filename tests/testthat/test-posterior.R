write_fixture <- function(warmup = TRUE) {
  path <- tempfile(fileext = ".csv")
  writeLines(c("# num_warmup = 3", paste0("# save_warmup = ", as.integer(warmup)),
               "# thin = 2", "lp__,mu.1,beta1.1,mu_ntc,tau_ntc",
               if (warmup) c("0,99,99,0,1", "0,99,99,0,1"),
               "# Adaptation terminated", "0,-2,-2,0,1", "0,0,0,0,1",
               "0,1,1,0,1", "0,2,2,0,1", "# Elapsed Time: 1"), path)
  path
}

test_that("streaming excludes warmup and computes directional error probabilities", {
  f <- write_fixture()
  on.exit(unlink(f))
  vars <- biscuit:::csv_header(f)$variables
  r <- compute_lfsr_from_csv(f, "^mu\\.", vars, "mu_ntc", "tau_ntc")
  expect_equal(r$variable, "mu[1]")
  expect_equal(r$p_rope, 0.5)
  expect_equal(r$p_rope.pos, 0.75)
  expect_equal(r$p_rope.neg, 0.75)
  expect_equal(r$lfsr, 0.5)
  expect_equal(r$lfsr.pos, 0.5)
  expect_equal(r$lfsr.neg, 0.75)
  expect_equal(compute_lfsr(c(-2,0,1,2)), r$lfsr)
  expect_equal(compute_p_rope(c(-2,0,1,2),0,1), r$p_rope)
  expect_equal(compute_lfsr(0), 1)
  expect_error(compute_lfsr(numeric()), "nonempty")
  expect_error(compute_p_rope(1:3,1:2,1), "match")
  expect_error(compute_p_rope(1:3,0,-1), "nonnegative")
  expect_true(is.na(compute_lfsr_from_csv(f,"^mu\\.",vars)$p_rope))
  expect_equal(nrow(compute_lfsr_from_csv(f,"absent",vars)),0)
})

test_that("streaming export and selective extraction preserve samples", {
  f <- write_fixture()
  out <- tempfile(fileext = ".csv")
  on.exit(unlink(c(f,out)))
  biscuit:::write_posterior_csv(c(f,f), out)
  b <- list(fit = list(posterior_path = out))
  d <- extract_parameters(b, "mu")
  expect_equal(d$value, rep(c(-2,0,1,2), 2))
  expect_equal(d$draw, 1:8)
  expect_equal(unique(d$index), 1L)
  expect_error(extract_parameters(b, "absent"), "not found")
  chunks <- list()
  biscuit:::stream_csv(f,"mu.1",function(x) chunks[[length(chunks)+1L]] <<- x, chunk_size=1L)
  expect_equal(unlist(lapply(chunks, as.numeric)), c(-2,0,1,2))
})

test_that("all exported functions exist", {
  ns <- asNamespace("biscuit")
  expect_true(all(vapply(getNamespaceExports(ns), exists, logical(1), envir = ns, inherits = FALSE)))
})

test_that("batched CmdStanR summaries agree with all-variable summaries", {
  f <- tempfile(fileext = '.csv')
  on.exit(unlink(f))
  set.seed(13)
  writeLines(c('# stan_version_major = 2','# stan_version_minor = 37',
    '# stan_version_patch = 0','# model = fixture','# method = sample',
    '# num_samples = 100','# num_warmup = 0','# save_warmup = 0','# thin = 1',
    '# algorithm = hmc','# engine = nuts','# max_depth = 10','# metric = diag_e','# id = 1',
    'lp__,accept_stat__,stepsize__,treedepth__,n_leapfrog__,divergent__,energy__,mu.1,beta1.1,z_mu.1'), f)
  write.table(cbind(rnorm(100),1,0.1,2,3,0,1,rnorm(100),rnorm(100),rnorm(100)),
              f, append=TRUE, sep=',',row.names=FALSE,col.names=FALSE)
  f2 <- tempfile(fileext='.csv')
  on.exit(unlink(f2), add=TRUE)
  lines <- readLines(f)
  writeLines(c(lines[1:16], rev(lines[-(1:16)])), f2)
  files <- c(f,f2)
  draws <- cmdstanr::read_cmdstan_csv(files,format='draws_array')$post_warmup_draws
  expected <- as.data.frame(posterior::summarise_draws(draws))
  actual <- biscuit:::summarize_csv(files,biscuit:::csv_header(f)$variables,batch_size=1)
  rownames(actual) <- rownames(expected) <- NULL
  expect_equal(actual,expected)

  output <- tempfile()
  dir.create(file.path(output, 'biscuit_output'), recursive=TRUE)
  on.exit(unlink(output, recursive=TRUE), add=TRUE)
  d <- make_playdough(1,1,n_ntc=0)
  saveRDS(list(data=d$data, fit=list(csv_files=files)),
          file.path(output,'biscuit_output','checkpoint.rds'))
  resumed <- resume_biscuit(output, save_samples=TRUE)
  expect_equal(resumed$results$mu$mean, actual$mean[actual$variable == 'mu[1]'])
  expect_equal(nrow(extract_parameters(resumed,'mu')),200)
  expect_equal(resumed$results$mu$lfsr_zero, resumed$results$mu$lfsr)
  expect_true(is.na(resumed$results$mu$p_rope))
  expect_null(resume_biscuit(output, save_samples=FALSE)$fit$posterior_path)
  saved_summary <- read.csv(file.path(output,'biscuit_output','fit_summary.csv'))
  expect_true('z_mu[1]' %in% saved_summary$variable)
  expect_false('summary_mode' %in% names(formals(fit_biscuit)))
})


test_that("adjusted and zero-centered LFSR use distinct centers in the same pass", {
  f <- tempfile(fileext = '.csv')
  on.exit(unlink(f))
  writeLines(c('mu.1,beta1.1,mu_ntc,tau_ntc',
    '0,-4,1.5,0.5','1,-3,1.5,0.5','2,-2,1.5,0.5','3,-1,1.5,0.5'),f)
  vars <- biscuit:::csv_header(f)$variables
  adjusted <- compute_lfsr_from_csv(c(f,f), '^mu', vars, 'mu_ntc','tau_ntc')
  adjusted <- adjusted[adjusted$variable == 'mu[1]',]
  expect_equal(adjusted$lfsr,0.5)
  expect_equal(adjusted$lfsr.pos,0.5)
  expect_equal(adjusted$lfsr.neg,0.5)
  expect_equal(adjusted$lfsr_zero,0.25)
  expect_equal(adjusted$lfsr_zero.pos,0.25)
  expect_equal(adjusted$lfsr_zero.neg,1)
  expect_equal(adjusted$lfsr_zero,compute_lfsr(0:3))
  zero <- compute_lfsr_from_csv(f,'^beta1',vars)
  expect_equal(zero$lfsr,zero$lfsr_zero)
  expect_equal(zero$lfsr.pos,zero$lfsr_zero.pos)
  expect_equal(zero$lfsr.neg,zero$lfsr_zero.neg)
  expect_equal(zero$lfsr_zero,0)
})

test_that("ROPE and LFSR columns propagate to gene and guide results only", {
  d <- list(data=list(row_data=data.frame(sgRNA='g1',gene='A'),controls=NULL))
  s <- data.frame(variable=c('mu[1]','beta1[1]','beta0[1]'),mean=0,
    p_rope=c(.3,.4,NA),p_rope.pos=c(.4,.5,NA),p_rope.neg=c(.9,.9,NA),
    lfsr_zero=c(.1,.2,NA),lfsr_zero.pos=c(.1,.2,NA),lfsr_zero.neg=c(.9,.8,NA))
  result <- summarize_parameters(d,s)
  expect_equal(result$mu$lfsr_zero,.1)
  expect_equal(result$beta1$lfsr_zero,.2)
  expect_false('lfsr_zero' %in% names(result$beta0))
  expect_equal(result$mu$p_rope,.3)
  expect_equal(result$beta1$p_rope,.4)
  expect_false(any(c('p_rope','p_rope.pos','p_rope.neg') %in% names(result$beta0)))
})
