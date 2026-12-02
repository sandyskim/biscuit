#' Plot guide efficiency means and credible intervals for one gene
#' @param biscuit Biscuit object with annotated summary tables in \code{$results}.
#' @param gene_name Target gene identifier.
#' @return A ggplot object.
#' @details Uses mean, q5, and q95 from the eff summary to display 90 percent
#'   equal-tailed credible intervals on the original efficiency scale.
#'   The historical function name is retained; no violins or draws are used.
#' @export
plot_eff_violin_gene <- function(biscuit, gene_name) {
  x <- plot_summary_data(biscuit, "eff", c("gene", "sgRNA", "mean", "q5", "q95"), "ln")
  x <- plot_target_guides(x, gene_name)
  x$sgRNA <- factor(x$sgRNA, levels = rev(sort(x$sgRNA)))
  ggplot2::ggplot(x, ggplot2::aes(mean, sgRNA)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "#A6AFBA") +
    ggplot2::geom_segment(ggplot2::aes(x = q5, xend = q95, yend = sgRNA),
                          color = "#126D82", linewidth = 1) +
    ggplot2::geom_point(color = "#126D82", size = 2.5) + summary_plot_theme() +
    ggplot2::labs(x = "Guide efficiency (within-gene mean one)", y = NULL,
      title = paste0(gene_name, ": guide efficiencies"),
      subtitle = "Posterior means and 90% credible intervals; reference at one")
}

#' Plot a gene credible interval alongside guide means
#' @inheritParams plot_eff_violin_gene
#' @param p_rope_threshold ROPE probability threshold for highlighting the gene.
#' @return A ggplot object.
#' @details Uses summary tables only. Displays the gene mean and 90 percent
#'   equal-tailed credible interval, with guide means on separate rows.
#'   Guide uncertainty is not displayed. Effects retain the natural-log scale.
#' @export
plot_mu_beta1 <- function(biscuit, gene_name, p_rope_threshold = 0.05) {
  g <- plot_summary_data(biscuit, "mu", c("gene", "mean", "q5", "q95", "p_rope"), "ln")
  v <- plot_summary_data(biscuit, "beta1", c("gene", "sgRNA", "mean"), "ln")
  v <- plot_target_guides(v, gene_name)
  g <- g[!is.na(g$gene) & g$gene == gene_name, , drop = FALSE]
  if (nrow(g) != 1L) stop("Target gene not found or ambiguous.")
  group <- plot_rope_group(g$p_rope, p_rope_threshold)
  color <- c("Other genes" = "#AAB2BC", "Below ROPE threshold" = "#126D82",
             "ROPE unavailable" = "#69737D")[[as.character(group)]]
  x <- data.frame(mean = c(g$mean, v$mean),
    effect_type = c("Gene", rep("Guide", nrow(v))),
    row = factor(seq_len(nrow(v) + 1L), levels = rev(seq_len(nrow(v) + 1L))))
  labels <- stats::setNames(c("Gene effect", as.character(v$sgRNA)), seq_len(nrow(x)))
  interval <- x[1L, , drop = FALSE]
  interval$q5 <- g$q5
  interval$q95 <- g$q95
  ggplot2::ggplot(x, ggplot2::aes(mean, row, color = effect_type)) +
    ggplot2::geom_vline(xintercept = g$mean, linetype = "dashed", color = "#A6AFBA") +
    ggplot2::geom_segment(data = interval,
      ggplot2::aes(x = q5, xend = q95, yend = row), linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(shape = effect_type), size = 2.5) +
    ggplot2::scale_color_manual(values = c(Gene = color, Guide = "#C86B23")) +
    ggplot2::scale_shape_manual(values = c(Gene = 18, Guide = 16)) +
    ggplot2::scale_y_discrete(labels = labels) + summary_plot_theme() +
    ggplot2::labs(x = "Effect (ln scale)", y = NULL,
      title = paste0(gene_name, ": gene interval and guide means"),
      subtitle = "Gene: 90% credible interval; guides: means only",
      caption = paste0(as.character(group), "; ROPE probability threshold: ", p_rope_threshold))
}

#' Plot gene and guide means with credible intervals
#' @inheritParams plot_eff_violin_gene
#' @return A ggplot object.
#' @details Summary-only equivalent of \code{plot_gene_guide_intervals} with
#'   \code{scale = "ln"}. The historical name is retained; no density is
#'   estimated. Displays 90 percent equal-tailed credible intervals.
#' @export
plot_mu_beta1_density <- function(biscuit, gene_name) {
  plot_gene_guide_intervals(biscuit, gene_name, scale = "ln")
}

plot_target_guides <- function(x, gene_name) {
  if (length(gene_name) != 1L || is.na(gene_name)) stop("Supply one gene_name.")
  x <- x[!is.na(x$gene) & x$gene == gene_name, , drop = FALSE]
  if (!nrow(x)) stop("Target gene not found in guide summaries.")
  if (anyNA(x$sgRNA) || anyDuplicated(x$sgRNA))
    stop("Guide identifiers must be nonmissing and unique.")
  x
}

# Summary-only plots: no posterior CSVs or draw matrices are loaded.
plot_summary_data <- function(biscuit, parameter, columns, scale) {
  x <- biscuit$results[[parameter]]
  if (is.null(x) || !nrow(x) || !all(columns %in% names(x)))
    stop("Missing ", parameter, " results or required columns: ", paste(columns, collapse = ", "))
  x <- as.data.frame(x[, columns, drop = FALSE])
  numeric_columns <- intersect(c("mean", "q5", "q95"), columns)
  if (any(vapply(x[numeric_columns], function(z) !is.numeric(z) || any(!is.finite(z)), logical(1))))
    stop("Effect summaries must be finite numeric values.")
  if (all(c("q5", "q95") %in% columns) && any(x$q5 > x$q95))
    stop("Lower interval bounds must not exceed upper bounds.")
  divisor <- if (scale == "log2") log(2) else 1
  x[numeric_columns] <- lapply(x[numeric_columns], function(z) z / divisor)
  x
}

plot_rope_group <- function(probability, threshold) {
  if (length(threshold) != 1L || !is.finite(threshold) || threshold <= 0 || threshold >= 1)
    stop("p_rope_threshold must be between zero and one.")
  if (!is.numeric(probability) || any(!is.na(probability) &
      (!is.finite(probability) | probability < 0 | probability > 1)))
    stop("ROPE probabilities must be between zero and one, or NA.")
  factor(ifelse(is.na(probability), "ROPE unavailable",
                ifelse(probability < threshold, "Below ROPE threshold", "Other genes")),
         levels = c("Other genes", "Below ROPE threshold", "ROPE unavailable"))
}

summary_plot_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom", legend.title = ggplot2::element_blank())
}

summary_rope_colors <- function() {
  ggplot2::scale_color_manual(values = c("Other genes" = "#AAB2BC",
    "Below ROPE threshold" = "#126D82", "ROPE unavailable" = "#69737D"))
}

#' Plot gene effects against posterior ROPE probability
#' @param biscuit Fitted Biscuit object with annotated tables in \code{$results}.
#' @param p_rope_threshold Posterior ROPE probability threshold for highlighting.
#' @param scale Effect scale: \code{"log2"} (default) or \code{"ln"} for the
#'   model's natural-log scale. Stored results are never modified.
#' @param probability_floor Positive display floor for ROPE probabilities. Set
#'   to \code{1 / number_of_posterior_draws} if desired; the default is a display
#'   convention, not an estimate of Monte Carlo resolution.
#' @param label_genes Character vector of genes to label; NULL labels the six
#'   largest absolute effects. Use character(0) for no labels.
#' @param highlight_genes Optional gene names to highlight in orange.
#' @return An independent ggplot object, customizable with ordinary ggplot layers.
#' @details Uses summary tables only. The y-axis is not a p-value. Empirical zero
#'   probability is displayed at the floor and does not imply certainty. Rows
#'   without ROPE probabilities are omitted with a warning; if none are available,
#'   an error is raised. This can occur for fits without NTC calibration.
#' @export
plot_gene_rope <- function(biscuit, p_rope_threshold = 0.05,
                           scale = c("log2", "ln"), probability_floor = 1e-4,
                           label_genes = NULL, highlight_genes = character()) {
  scale <- match.arg(scale)
  if (length(probability_floor) != 1L || !is.finite(probability_floor) ||
      probability_floor <= 0 || probability_floor >= 1)
    stop("probability_floor must be between zero and one.")
  x <- plot_summary_data(biscuit, "mu", c("gene", "mean", "p_rope"), scale)
  x$rope_group <- plot_rope_group(x$p_rope, p_rope_threshold)
  if (!any(!is.na(x$p_rope))) stop("No ROPE probabilities available for this fit.")
  if (anyNA(x$p_rope)) warning("Genes with unavailable ROPE probabilities are omitted.")
  x <- x[!is.na(x$p_rope), , drop = FALSE]
  if (is.null(label_genes)) label_genes <- head(x$gene[order(-abs(x$mean))], 6L)
  if (!all(c(label_genes, highlight_genes) %in% x$gene))
    stop("Requested label/highlight gene not found among plotted genes.")
  x$rope_score <- -log10(pmax(x$p_rope, probability_floor))
  ggplot2::ggplot(x, ggplot2::aes(mean, rope_score)) +
    ggplot2::geom_hline(yintercept = -log10(p_rope_threshold), linetype = "dashed", color = "#A6AFBA") +
    ggplot2::geom_vline(xintercept = 0, color = "#D6DCE2") +
    ggplot2::geom_point(ggplot2::aes(color = rope_group), alpha = 0.7, size = 1.4) +
    ggplot2::geom_point(data = x[x$gene %in% highlight_genes, , drop = FALSE],
                       shape = 21, fill = "#C86B23", color = "#713B16", size = 3) +
    ggrepel::geom_text_repel(data = x[x$gene %in% label_genes, , drop = FALSE],
      ggplot2::aes(label = gene), seed = 13, max.overlaps = Inf, size = 3.3) +
    summary_rope_colors() + summary_plot_theme() +
    ggplot2::labs(title = "Gene effects and practical-null probability",
      subtitle = sprintf("%d genes; %d below ROPE probability %.3g", nrow(x),
                         sum(x$p_rope < p_rope_threshold), p_rope_threshold),
      x = paste0("Posterior mean gene effect (", scale, " scale)"),
      y = "-log10(ROPE probability)",
      caption = sprintf("Display floor: %.3g. ROPE probability is not a p-value; empirical zero is not certainty.", probability_floor))
}

#' Plot credible intervals for genes with the largest effects
#' @inheritParams plot_gene_rope
#' @param n_each Positive integer: number of highest and lowest posterior means
#'   to select, deduplicating when the fit has fewer than 2 * n_each genes.
#' @return An independent ggplot object.
#' @details Selects by posterior mean, not significance or ROPE rank. The q5 and
#'   q95 summary columns supply 90 percent equal-tailed credible intervals.
#'   Missing ROPE probabilities remain visible as a separate legend category.
#' @export
plot_gene_effect_intervals <- function(biscuit, n_each = 6L,
                                       p_rope_threshold = 0.05, scale = c("log2", "ln")) {
  scale <- match.arg(scale)
  if (length(n_each) != 1L || !is.finite(n_each) || n_each < 1 || n_each != floor(n_each))
    stop("n_each must be a positive integer.")
  x <- plot_summary_data(biscuit, "mu", c("gene", "mean", "q5", "q95", "p_rope"), scale)
  if (anyNA(x$gene) || anyDuplicated(x$gene)) stop("Gene identifiers must be nonmissing and unique.")
  x$rope_group <- plot_rope_group(x$p_rope, p_rope_threshold)
  selected <- unique(c(head(order(-x$mean), n_each), head(order(x$mean), n_each)))
  x <- x[selected, , drop = FALSE]
  x$gene <- factor(x$gene, levels = x$gene[order(x$mean)])
  ggplot2::ggplot(x, ggplot2::aes(mean, gene, color = rope_group)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#A6AFBA") +
    ggplot2::geom_segment(ggplot2::aes(x = q5, xend = q95, yend = gene), linewidth = 1) +
    ggplot2::geom_point(size = 2.5) + summary_rope_colors() + summary_plot_theme() +
    ggplot2::labs(title = "Largest gene effects in either direction",
      subtitle = sprintf("Up to %d highest and lowest means; 90%% credible intervals", n_each),
      x = paste0("Gene effect (", scale, " scale)"), y = NULL,
      caption = sprintf("Highlight threshold: posterior ROPE probability < %.3g", p_rope_threshold))
}

#' Compare guide effect distributions with non-targeting controls
#' @inheritParams plot_gene_rope
#' @return An independent ggplot object.
#' @details Plots densities across guide posterior means, not posterior draw
#'   densities. Each group integrates to one regardless of guide count. If NTCs
#'   are absent, only targeting guides are plotted. Each present group must
#'   contain at least two guides for density estimation.
#' @export
plot_guide_effect_density <- function(biscuit, scale = c("log2", "ln")) {
  scale <- match.arg(scale)
  x <- plot_summary_data(biscuit, "beta1", c("sgRNA", "mean"), scale)
  x$guide_type <- ifelse(x$sgRNA %in% biscuit$data$controls$guide, "NTC guides", "Targeting guides")
  if (any(table(x$guide_type) < 2L)) stop("Each plotted group needs at least two guides for density estimation.")
  palette <- c("Targeting guides" = "#126D82", "NTC guides" = "#C86B23")
  ggplot2::ggplot(x, ggplot2::aes(mean, color = guide_type, fill = guide_type)) +
    ggplot2::geom_density(alpha = 0.15, linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#A6AFBA") +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_fill_manual(values = palette) + summary_plot_theme() +
    ggplot2::labs(title = "Guide effect distributions",
      subtitle = "Distribution across posterior means; each density has area one",
      x = paste0("Posterior mean guide effect (", scale, " scale)"), y = "Density")
}

#' Plot one gene effect alongside its individual guide effects
#' @inheritParams plot_gene_rope
#' @param gene_name One target gene identifier present in the gene and guide summaries.
#' @return An independent ggplot object.
#' @details Uses means and q5/q95 columns from summary tables to display 90 percent
#'   credible intervals. The gene effect is efficiency-normalized; individual
#'   guide effects need not equal it. No saved posterior draws are required.
#' @export
plot_gene_guide_intervals <- function(biscuit, gene_name, scale = c("log2", "ln")) {
  scale <- match.arg(scale)
  if (length(gene_name) != 1L || is.na(gene_name)) stop("Supply one gene_name.")
  g <- plot_summary_data(biscuit, "mu", c("gene", "mean", "q5", "q95"), scale)
  v <- plot_summary_data(biscuit, "beta1", c("gene", "sgRNA", "mean", "q5", "q95"), scale)
  g <- g[!is.na(g$gene) & g$gene == gene_name, , drop = FALSE]
  v <- v[!is.na(v$gene) & v$gene == gene_name, , drop = FALSE]
  if (nrow(g) != 1L || !nrow(v)) stop("Target gene not found or ambiguous in gene/guide summaries.")
  if (anyNA(v$sgRNA) || anyDuplicated(v$sgRNA)) stop("Guide identifiers must be nonmissing and unique.")
  # Separate plotting identifiers prevent collisions with a guide named 'Gene effect'.
  x <- data.frame(mean = c(v$mean, g$mean), q5 = c(v$q5, g$q5), q95 = c(v$q95, g$q95),
                  effect_type = c(rep("Guide", nrow(v)), "Gene"),
                  effect_row = factor(seq_len(nrow(v) + 1L),
                    levels = c(nrow(v) + 1L, rev(order(v$sgRNA)))))
  labels <- stats::setNames(c(as.character(v$sgRNA), "Gene effect"), seq_len(nrow(x)))
  ggplot2::ggplot(x, ggplot2::aes(mean, effect_row, color = effect_type)) +
    ggplot2::geom_vline(xintercept = g$mean, linetype = "dashed", color = "#C86B23") +
    ggplot2::geom_segment(ggplot2::aes(x = q5, xend = q95, yend = effect_row), linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(shape = effect_type), size = 3) +
    ggplot2::scale_color_manual(values = c("Guide" = "#126D82", "Gene" = "#C86B23")) +
    ggplot2::scale_shape_manual(values = c("Guide" = 16, "Gene" = 18)) +
    ggplot2::scale_y_discrete(labels = labels) + summary_plot_theme() +
    ggplot2::labs(title = paste0(gene_name, ": gene and individual guides"),
      subtitle = "Posterior means and 90% credible intervals",
      x = paste0("Effect (", scale, " scale)"), y = NULL)
}
