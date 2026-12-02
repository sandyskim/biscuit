test_that('historically named plots use only summaries with exact intervals', {
  b <- list(results=list(
    mu=data.frame(gene='A',mean=2,q5=.5,q95=4,p_rope=.01),
    beta1=data.frame(gene=c('A','B','A'),sgRNA=c('g1','other','g3'),
      mean=c(1,9,3),q5=c(0,8,2),q95=c(2,10,5)),
    eff=data.frame(gene=c('A','B','A'),sgRNA=c('g1','other','g3'),
      mean=c(.8,1,1.2),q5=c(.4,.9,.7),q95=c(1.1,1.1,1.8))))
  before <- serialize(b,NULL)
  testthat::local_mocked_bindings(extract_parameters=function(...) stop('Draw extraction forbidden'),
                                 .package='biscuit')
  plots <- list(plot_eff_violin_gene(b,'A'),plot_mu_beta1(b,'A'),plot_mu_beta1_density(b,'A'))
  expect_setequal(as.character(plots[[1]]$data$sgRNA),c('g1','g3'))
  expect_equal(plots[[1]]$data$mean,c(.8,1.2))
  expect_equal(plots[[1]]$data$q5,c(.4,.7))
  expect_equal(plots[[1]]$data$q95,c(1.1,1.8))
  expect_equal(plots[[2]]$data$mean,c(2,1,3))
  expect_equal(plots[[2]]$layers[[2]]$data$q5,.5)
  expect_equal(plots[[2]]$layers[[2]]$data$q95,4)
  expect_equal(plots[[3]]$data$mean,c(1,3,2))
  expect_equal(plots[[3]]$data$q95,c(2,5,4))
  for (p in plots) {
    expect_no_error(ggplot2::ggplot_build(p))
    expect_identical(p$theme$legend.position,'bottom')
  }
  expect_identical(serialize(b,NULL),before)
  expect_error(plot_mu_beta1(b,'A',2),'threshold')
  b$results$mu$p_rope <- NA_real_
  expect_no_error(ggplot2::ggplot_build(plot_mu_beta1(b,'A')))
  for (f in list(plot_eff_violin_gene,plot_mu_beta1,plot_mu_beta1_density)) {
    expect_error(f(b,'missing'),'not found')
    expect_error(f(b,c('A','B')),'gene_name')
  }
  b$results$eff$q5 <- NULL
  expect_error(plot_eff_violin_gene(b,'A'),'required columns')
})
