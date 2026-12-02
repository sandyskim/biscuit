Introduction to biscuit
================

This tutorial displays results from the completed REGNASE run using
bundled posterior summaries. Installation and MCMC sampling commands are
shown but not executed when building this document. The data
preparation, summary output, and four plots below are executed; no chain
CSVs are required.

``` r
library(biscuit)
```

## Installation

`biscuit` is an R package that utilizes a Bayesian hierarchical
inference model to analyze high-throughput CRISPR screen data. It
performs inference using Stan via the `cmdstanr` interface.

To install `cmdstanr` (and `cmdstan`):

``` r
# we recommend running this in a fresh R session or restarting your current session
install.packages("cmdstanr", repos = c('https://stan-dev.r-universe.dev', getOption("repos")))

library(cmdstanr)
install_cmdstan(cores = 2) # number of cores to use for installation
```

To install `biscuit`:

``` r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github("sandyskim/biscuit")
library(biscuit)
```

## Using `biscuit`

The `biscuit` workflow:

1.  **Load and bundle data into a `dough` object**  
    Organize raw counts, guide-to-gene mapping, and sample design into a
    single structured object.

2.  **Filter and preprocess the `dough` object**  
    Remove low-count guides and genes with few guides.

3.  **Fit the `biscuit` model**  
    Apply the hierarchical Bayesian model to infer guide- and gene-level
    effects.

4.  **Explore posterior estimates**  
    After fitting the model, summarize the guide- and gene-level
    posterior distributions, which provide both effect size estimates
    and uncertainty, and significant hits. Additionally, `biscuit`
    provides plotting functions to visualize these results.

To demonstrate how to use `biscuit`, we provide an example using the
data from Regnase-1 screen \[1\].

### Load and bundle data into a `dough` object

First, load in the data from the Regnase-1 screen:

``` r
data(regnase)
```

To create a `dough` object, you need:

- **Raw sequencing counts**: a matrix or data frame with `n_guides` rows
  and `n_samples` columns.
- **Guide-to-gene mapping**: a matrix or data frame with `n_guides` rows
  and two columns, containing the guide names and corresponding gene
  names.
- **Sample-to-condition mapping**: a matrix or data frame with
  `n_samples` rows and two columns, containing the sample names, which
  match the column names of the counts, and the corresponding
  experimental condition. There must be exactly two conditions, e.g.,
  *control* and *treatment*, with the first sample being a control
  sample.
- *(Optional)* **Non-targeting controls**: a list of guide names
  corresponding to non-targeting controls. If your screen includes
  non-targeting controls, we strongly recommend including them, as they
  improve inference.

To make a `dough` object, we call the function `make_dough()`:

``` r
dough_obj <- make_dough(
  counts = regnase$counts,
  guide_to_gene = regnase$guide_to_gene,
  sample_design = regnase$sample_design,
  controls = regnase$controls
)
```

`make_dough()` returns a `dough` object with `$data`, which contains the
input data (counts, guide-to-gene mapping, sample design, and if
applicable, names of the non-targeting controls), to prepare for quality
control, model fitting and eventual downstream analysis.

### Filter and preprocess the `dough` object

Now that the data is organized in a `dough` object, we can filter the
data before fitting the model.

`trim_dough()` applies the following rules to **targeting guides**:

1.  **Remove all-zero guides**: a guide must have a positive total count
    across samples.
2.  **Require sufficient counts in enough samples**: by default, a guide
    must have at least 10 counts in at least `ceiling(0.2 * n_samples)`
    samples. The threshold is checked separately in each sample, not
    against a sum across a subset of samples.
3.  **Require enough surviving guides per gene**: after the count
    filters, a gene must have at least two surviving targeting guides.
    Otherwise, its remaining guides are removed.

Guides identified as **non-targeting controls (NTCs)** are preserved
regardless of these thresholds, including all-zero NTCs. They do not
contribute to the minimum number of targeting guides per gene. Filtering
stops with an error if no targeting guides remain.

The example uses the default thresholds, matching the completed run
shown below. With four samples, `ceiling(0.2 * 4) = 1`: a targeting
guide needs at least 10 counts in at least one sample, and its gene
needs at least two surviving guides. Set `min_per_sample = 1` for a more
permissive filter.

``` r
dough_obj <- trim_dough(
  dough_obj,
  min_per_sample = 10, 
  min_prop = 0.2, 
  min_guides_per_gene = 2, 
  verbose = TRUE
)
#> Filtering finished!
#> Guides: 19102 -> 19018
#> Genes:  3018 -> 3018
#> Non-targeting controls preserved: 1000
```

To use the default count threshold instead, call `trim_dough(dough_obj)`
on an unfiltered object. Alternatively,
`bake_biscuit(..., filter = TRUE)` applies `trim_dough()` with its
defaults before preparing the model data and adding any pseudocount.
After filtering as above, use `filter = FALSE` when fitting, as shown
below, to avoid applying the stricter default filter again.

### Fit the `biscuit` model

Once the `dough` object is prepared, it is ready to fit the model.

First, specify a directory for chain CSVs, the checkpoint, and posterior
summaries. A merged `_posterior.csv` is additionally written when
`save_samples = TRUE`:

``` r
output_dir <- getwd() # edit to your preferred directory
```

To fit the model, we call the function `bake_biscuit()`. `biscuit` uses
a Bayesian hierarchical model to infer guide-level and gene-level
effects from CRISPR screen data.

Note: `biscuit` performs statistical inference using MCMC sampling,
which can be computationally intensive. Depending on your computational
resources, fitting the model on this data set may take *up to an hour or
more*.

``` r
biscuit_fit <- bake_biscuit(
  dough_obj,
  output_dir,
  filter = FALSE,
  save_samples = FALSE,
  n_parallel_chains = 4,
  seed=13,
  pseudocount=TRUE)
```

Once the model is finished fitting, `bake_biscuit()` converts the
original `dough` object into a `biscuit` object, which contains the
original input data from `dough$data` under `$data` and sampling file
paths, diagnostics, and run time under `$fit`.

### Load the completed example

For the displayed results, load the compact summary object shipped with
Biscuit. It contains gene, guide effect, and guide efficiency summary
tables, NTC annotations, and run metadata; it is not a complete fitted
object and cannot be used for posterior-draw plots or to resume
sampling. To explore your own analysis, keep your `biscuit_fit` from the
fitting step instead of loading this example.

``` r
biscuit_fit <- readRDS(system.file(
  "extdata", "regnase-summary.rds", package = "biscuit"
))
```

These summaries come from four chains with 1,000 warmup and 1,000
retained iterations per chain, seed 13, `adapt_delta = 0.95`, and
pseudocounts enabled. The run used the default filtering above. It
completed on November 30, 2026; rendering this tutorial does not repeat
sampling. Probability column names were updated to the current API
without changing their values.

``` r
knitr::kable(data.frame(
  Guides = nrow(biscuit_fit$results$beta1),
  Genes = nrow(biscuit_fit$results$mu),
  NTCs = nrow(biscuit_fit$data$controls),
  Retained_draws = 4000,
  Genes_below_ROPE_0.05 = sum(biscuit_fit$results$mu$p_rope < 0.05)
))
```

| Guides | Genes | NTCs | Retained_draws | Genes_below_ROPE_0.05 |
|-------:|------:|-----:|---------------:|----------------------:|
|  19018 |  3017 | 1000 |           4000 |                   232 |

### Explore posterior estimates

Use **`p_rope` as the primary significance measure for hit
prioritization** when NTC-calibrated ROPE probabilities are available. A
smaller `p_rope` means less support for a practically null effect. Use
`lfsr` and `lfsr_zero` as supporting evidence about direction, and
review effect sizes, credible intervals, and sampling diagnostics. A
cutoff such as `p_rope < 0.05` is a posterior criterion, not a p-value
threshold or a guarantee of frequentist FDR control.

#### Summarizing posterior estimates

`biscuit` computes a summary table of the posterior for the model’s
parameters of interest:

- `mu`: gene-level effects
- `beta1`: guide-level effects
- `beta0`: baseline guide-level expression (intercept)
- `phi`: guide-level negative-binomial precision (inverse
  overdispersion)
- `eff`: within-gene mean-one guide efficiencies

For each parameter, the summary table reports the **mean**, **median**,
**standard deviation**, and **5% and 95% quantiles**. In addition, the
**local false sign rate** is calculated for `beta1` and `mu`, providing
supporting evidence about directional confidence.

Fitting already computes these summaries; access them directly without
repeating posterior processing:

``` r
# Summaries are already available in biscuit_fit$results.

# view the summary of beta1 (guide-level effects)
knitr::kable(head(biscuit_fit$results$beta1[,
  c("sgRNA", "gene", "mean", "q5", "q95", "p_rope", "lfsr", "lfsr_zero")]), digits = 3)
```

|        | sgRNA     | gene    |  mean |    q5 |   q95 | p_rope | lfsr | lfsr_zero |
|:-------|:----------|:--------|------:|------:|------:|-------:|-----:|----------:|
| 104152 | Zc3h12a_1 | Zc3h12a | 6.421 | 5.614 | 7.175 |     NA |    0 |         0 |
| 104153 | Zc3h12a_3 | Zc3h12a | 6.346 | 5.485 | 7.145 |     NA |    0 |         0 |
| 104154 | Zc3h12a_2 | Zc3h12a | 6.079 | 5.166 | 6.938 |     NA |    0 |         0 |
| 104155 | Zc3h12a_6 | Zc3h12a | 4.922 | 3.736 | 6.048 |     NA |    0 |         0 |
| 104156 | Zc3h12a_4 | Zc3h12a | 4.255 | 3.187 | 5.232 |     NA |    0 |         0 |
| 104157 | Zc3h12a_5 | Zc3h12a | 4.863 | 4.009 | 5.750 |     NA |    0 |         0 |

``` r

# view the summary of mu (gene-level effects)
knitr::kable(head(biscuit_fit$results$mu[,
  c("gene", "mean", "q5", "q95", "p_rope", "lfsr", "lfsr_zero")]), digits = 3)
```

|        | gene    |  mean |     q5 |   q95 | p_rope |  lfsr | lfsr_zero |
|:-------|:--------|------:|-------:|------:|-------:|------:|----------:|
| 101135 | Zc3h12a | 5.413 |  4.926 | 5.883 |  0.000 | 0.000 |     0.000 |
| 101136 | Tet1    | 0.594 | -0.095 | 1.227 |  0.459 | 0.279 |     0.113 |
| 101137 | Chst11  | 0.959 |  0.296 | 1.496 |  0.200 | 0.051 |     0.010 |
| 101138 | Loxl4   | 0.770 |  0.059 | 1.415 |  0.396 | 0.138 |     0.026 |
| 101139 | Akr1b3  | 0.742 |  0.063 | 1.362 |  0.414 | 0.136 |     0.029 |
| 101140 | Chst5   | 1.023 |  0.442 | 1.550 |  0.150 | 0.023 |     0.004 |

After posterior draws are summarized, the `biscuit` object stores the
summaries under `$results`.

#### Visualizing results without loading posterior draws

The four functions below use the summary tables in `biscuit_fit$results`
and the fitted object’s non-targeting control (NTC) annotations. They do
not read posterior CSV files or create a matrix of posterior draws, so
they also work when the model was fitted with `save_samples = FALSE`.
Load the package with `library(biscuit)`; there is no need to source
`visualization.R` separately. Each function returns an independent
`ggplot` object.

Effects are displayed on the **log2 scale** by default. Set
`scale = "ln"` to use the model’s natural-log scale. This conversion
does not change the stored results. Points show posterior means;
interval plots use `q5` and `q95` to show **90% equal-tailed credible
intervals**.

##### Gene effects and ROPE probabilities

`plot_gene_rope()` compares each gene’s posterior mean effect with
`-log10(p_rope)`. Here, `p_rope` is the posterior probability of falling
within the NTC-calibrated region of practical equivalence (ROPE),
bounded by `mu_ntc - tau_ntc` and `mu_ntc + tau_ntc` in each posterior
draw. A smaller probability means less posterior support for this
practical-null region. It is not a p-value, and a per-gene cutoff does
not by itself guarantee frequentist false discovery rate control.

``` r
p_rope <- plot_gene_rope(
  biscuit_fit,
  p_rope_threshold = 0.05,
  label_genes = c("Zc3h12a"),
  highlight_genes = c("Zc3h12a"),
  probability_floor = 1 / 4000
)
p_rope
```

<img src="figures/introduction-gene-rope-1.png" width="100%" />

The dashed horizontal line marks the probability threshold. By default,
`label_genes = NULL` labels the six largest absolute mean effects; use
`label_genes = character(0)` to omit labels. Requested genes must be
present in the plotted results.

The default `probability_floor = 1e-4` keeps empirical zero
probabilities finite on the display. This is a plotting convention, not
a probability estimate or a statement of certainty. For a fit with 4,000
retained draws, for example, you may choose
`probability_floor = 1 / 4000`. This changes only the displayed height.
Genes with unavailable ROPE probabilities are omitted with a warning; if
all are unavailable (for example, without NTC calibration), use the
interval plots instead.

ROPE probability and local false sign rate (LFSR) answer different
questions. The summary column `lfsr` measures uncertainty about the sign
of the gene effect relative to `mu_ntc` when NTCs are available;
`lfsr_zero` measures it relative to zero. Guide-level LFSRs use zero.
Neither column is the y-axis of `plot_gene_rope()`.

##### Credible intervals for the largest gene effects

``` r
p_genes <- plot_gene_effect_intervals(
  biscuit_fit,
  n_each = 6,
  p_rope_threshold = 0.05
)
p_genes
```

<img src="figures/introduction-gene-intervals-1.png" width="100%" />

This selects up to six highest and six lowest posterior mean effects,
removing duplicates for smaller screens. Selection is by effect size,
not by ROPE probability or significance. Colors indicate whether the
ROPE probability is below the chosen threshold. Genes without that
probability remain visible in a separate legend category.

##### Guide effect distributions

``` r
p_guides <- plot_guide_effect_density(biscuit_fit)
p_guides
```

<img src="figures/introduction-guide-density-1.png" width="100%" />

This compares the distribution of guide posterior means for targeting
and NTC guides. It is **not a density of posterior draws** and does not
display each guide’s uncertainty. Each group’s density has area one,
regardless of how many guides it contains. Without NTCs, only targeting
guides are shown; each plotted group needs at least two guides.

##### One gene and its individual guides

``` r
p_gene_guides <- plot_gene_guide_intervals(
  biscuit_fit,
  gene_name = "Zc3h12a"
)
p_gene_guides
```

<img src="figures/introduction-gene-guide-intervals-1.png" width="100%" />

This shows the gene mean and its guides’ means alongside their 90%
credible intervals. The dashed vertical line marks the gene mean. The
gene effect is efficiency-normalized, so individual guide effects need
not equal it. Replace `"Zc3h12a"` with a gene present in your fitted
summaries.

##### Customize and save individual plots

Use ordinary `ggplot2` layers to customize any returned plot, and pass
the plot explicitly to `ggsave()` to save each figure independently.

``` r
p_gene_guides <- p_gene_guides +
  ggplot2::labs(title = "REGNASE-1: gene and guide effects") +
  ggplot2::theme(legend.position = "top")

figure_dir <- file.path(output_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

ggplot2::ggsave(file.path(figure_dir, "gene-rope.png"),
                plot = p_rope, width = 8, height = 5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "gene-intervals.pdf"),
                plot = p_genes, width = 8, height = 6)
ggplot2::ggsave(file.path(figure_dir, "guide-density.png"),
                plot = p_guides, width = 8, height = 5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "gene-guide-intervals.pdf"),
                plot = p_gene_guides, width = 8, height = 6)
```

##### Additional summary interval plots

These functions retain their historical names for compatibility, but now
use summary tables only. They do not draw violins or estimate posterior
densities. All intervals are 90% equal-tailed credible intervals. The
two effect plots retain the natural-log scale; efficiency stays on its
original scale.

``` r
plot_eff_violin_gene(biscuit_fit, "Zc3h12a")
```

<img src="figures/introduction-efficiency-intervals-1.png" width="100%" />

This uses `results$eff` to show each guide’s mean efficiency and
interval. The reference line marks efficiency one.

``` r
plot_mu_beta1(biscuit_fit, "Zc3h12a")
```

<img src="figures/introduction-gene-interval-guide-means-1.png" width="100%" />

This shows the gene’s mean and interval alongside guide means. Guide
uncertainty is not displayed in this version.

``` r
plot_mu_beta1_density(biscuit_fit, "Zc3h12a")
```

<img src="figures/introduction-gene-guide-summary-intervals-1.png" width="100%" />

This shows both gene and guide intervals. It is equivalent to
`plot_gene_guide_intervals(biscuit_fit, "Zc3h12a", scale = "ln")`. All
seven plotting functions work without saved posterior draws.

## Conclusion

`biscuit` provides a robust workflow for analysis of CRISPR screens,
combining Bayesian inference and intuitive visualizations to identify
significant hits and quantify uncertainty at both the gene and guide
levels.

## References

\[1\] Wei J, Long L, Zheng W, Dhungana Y, Lim SA, Guy C, Wang Y, Wang
Y-D, Qian C, Xu B, et al.  
*Targeting REGNASE-1 programs long-lived effector T cells for cancer
therapy.*  
Nature. 2019;576(7787):471-476. <doi:10.1038/s41586-019-1821-z>
