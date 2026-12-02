# Run from the package root after installing this version of biscuit.
# Uses bundled summaries; no Stan sampling is performed.
library(biscuit)
rmarkdown::render('vignettes/introduction.Rmd',
  output_format = rmarkdown::github_document(html_preview = FALSE),
  output_file = 'introduction.md', quiet = TRUE)
rmarkdown::render('vignettes/introduction.Rmd', quiet = TRUE)
rmarkdown::render('README.Rmd', quiet = TRUE)
