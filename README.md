
<!-- README.md is generated from README.Rmd. Please edit that file -->

# biscuit

<!-- badges: start -->
<!-- badges: end -->
<p align="left">

<img src="man/figures/biscuit_logo.png" width="150"/>

</p>

`biscuit` is an R package for analyzing CRISPR screens utilizing a
Bayesian hierarchical inference model.

## Installation

`biscuit` requires `cmdstanr` to perform inference. To install
`cmdstanr` and `cmdstan`,

``` r
install.packages("cmdstanr", repos = c("https://mc-stan.org/r-packages/", getOption("repos")))

library(cmdstanr)

install_cmdstan(cores = 2)
```

To install `biscuit`,

``` r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github("sandyskim/biscuit")
```

## Usage

We provide a full tutorial that demonstrates how to use `biscuit` with
an example data set in the introductory
[vignette](vignettes/introduction.Rmd). You can also read the [vignette
with executed output and figures](vignettes/introduction.md) or download
its [standalone HTML version](vignettes/introduction.html).

## Primary evidence for hits: `p_rope`

**Use `p_rope` as Biscuit’s primary significance measure for
prioritizing hits when NTC-calibrated ROPE probabilities are
available.** Smaller values indicate less posterior support for a
practically null effect. For example, `p_rope < 0.05` selects genes with
less than 5% posterior probability inside the NTC-calibrated region of
practical equivalence. Assess these probabilities alongside effect
sizes, credible intervals, and sampling diagnostics.

``` r
genes <- fit$results$mu
hits <- genes[!is.na(genes$p_rope) & genes$p_rope < 0.05, ]
hits <- hits[order(hits$p_rope, -abs(hits$mean)), ]
```

`p_rope` is a posterior probability, **not a p-value or an adjusted
p-value**; this per-gene threshold is not a guarantee of frequentist FDR
control. It is unavailable without a defined ROPE width. In that case,
inspect effect sizes, credible intervals, and sign probabilities without
treating them as equivalent to ROPE evidence. An estimated zero across
finite draws does not imply certainty.

## Supporting evidence: posterior sign probabilities

Use LFSR to assess confidence in the **direction** of an effect,
alongside `p_rope`; it does not assess whether an effect is practically
negligible.

Gene results (`fit$results$mu`) include both:

- `lfsr`: minimum sign-error probability after subtracting each draw’s
  inferred NTC mean (`mu_ntc`), when NTCs are present.
- `lfsr_zero`: minimum sign-error probability relative to zero, without
  NTC centering: `min(P(effect <= 0), P(effect >= 0))`.

The `.pos` and `.neg` suffixes report the error probability for a
claimed positive or negative sign, respectively. Exact-zero draws count
against both signs. Without NTC centering the two definitions agree.
Guide results (`fit$results$beta1`) retain their existing zero-centered
`lfsr`, so their new `lfsr_zero` columns are equal to the existing LFSR
columns.

`p_rope` is the posterior probability inside the NTC-calibrated region
of practical equivalence (ROPE), not a p-value. It is unavailable when
no ROPE width is defined. Zero estimated probabilities across finite
draws do not imply certainty.

## Memory and saved files

Posterior summaries include all model variables, processed in bounded
batches. Original chain CSVs and a checkpoint are retained in
`biscuit_output/`. Temporary summary partitions require additional disk
space. Use `resume_biscuit(output_dir, save_samples = FALSE)` to restart
postprocessing without sampling again or writing a duplicate merged
posterior CSV.

The independent summary-only plots are `plot_gene_rope()`,
`plot_gene_effect_intervals()`, `plot_guide_effect_density()`, and
`plot_gene_guide_intervals(fit, gene_name)`. They do not load posterior
draws.

The historical functions `plot_eff_violin_gene()`, `plot_mu_beta1()`,
and `plot_mu_beta1_density()` also use summaries only. They now show
means and 90% credible intervals rather than posterior density shapes;
their names and arguments are retained for compatibility. The efficiency
plot requires `results$eff`; effect plots retain the natural-log scale.
