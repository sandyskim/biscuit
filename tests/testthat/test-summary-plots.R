plot_fixture <- function() {
  list(results = list(
    mu = data.frame(gene = c('A','B','C'), mean = c(-2,0,3),
      q5 = c(-3,-1,2), q95 = c(-1,1,4), p_rope = c(0,.9,.01)),
    beta1 = data.frame(gene = c('A','A','C','C','NTC','NTC'),
      sgRNA = c('g1','g2','g3','g4','n1','n2'), mean = c(-2,-1,3,4,0,.1),
      q5 = c(-3,-2,2,3,-1,-.9), q95 = c(-1,0,4,5,1,1.1))),
    data = list(controls = data.frame(guide = c('n1','n2'))))
}

test_that('summary plots render without posterior files and do not alter results', {
  b <- plot_fixture()
  before <- serialize(b,NULL)
  plots <- list(plot_gene_rope(b), plot_gene_effect_intervals(b),
                plot_guide_effect_density(b), plot_gene_guide_intervals(b,'C'))
  for (p in plots) {
    expect_s3_class(p,'ggplot')
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_identical(serialize(b,NULL),before)
})

test_that('ROPE plotting uses an explicit floor and correct effect units', {
  b <- plot_fixture()
  p <- plot_gene_rope(b,probability_floor=1/4000,label_genes='A',highlight_genes='C')
  expect_equal(p$data$mean,b$results$mu$mean/log(2))
  expect_equal(p$data$rope_score[1],log10(4000))
  expect_equal(plot_gene_rope(b,scale='ln')$data$mean,b$results$mu$mean)
  expect_error(plot_gene_rope(b,probability_floor=0),'probability_floor')
  expect_error(plot_gene_rope(b,label_genes='absent'),'not found')
  expect_error(plot_gene_rope(b,p_rope_threshold=2),'p_rope_threshold')
  b$results$mu$p_rope[] <- NA_real_
  expect_error(plot_gene_rope(b),'No ROPE')
  p <- plot_gene_effect_intervals(b,n_each=10)
  expect_equal(nrow(p$data),3)
  expect_true(all(p$data$rope_group=='ROPE unavailable'))
})

test_that('interval selection and transformations preserve credible bounds', {
  b <- plot_fixture()
  p <- plot_gene_effect_intervals(b,n_each=1)
  expect_setequal(as.character(p$data$gene),c('A','C'))
  expect_equal(p$data$q5,c(2,-3)/log(2))
  expect_error(plot_gene_effect_intervals(b,n_each=.5),'positive integer')
  p <- plot_gene_guide_intervals(b,'C')
  expect_equal(p$data$mean,c(3,4,3)/log(2))
  expect_equal(p$data$q95,c(4,5,4)/log(2))
  expect_equal(as.character(p$data$effect_type),c('Guide','Guide','Gene'))
  expect_error(plot_gene_guide_intervals(b,'missing'),'not found')
  b$results$mu$q5 <- NULL
  expect_error(plot_gene_effect_intervals(b),'required columns')
})

test_that('guide distributions identify NTCs and support NTC-free fits', {
  b <- plot_fixture()
  p <- plot_guide_effect_density(b)
  expect_equal(sum(p$data$guide_type=='NTC guides'),2)
  b$data$controls <- NULL
  expect_true(all(plot_guide_effect_density(b)$data$guide_type=='Targeting guides'))
  b$data$controls <- data.frame(guide='n1')
  expect_error(plot_guide_effect_density(b),'at least two')
})
