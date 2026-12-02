#' Bundled CRISPR screen datasets
#'
#' Original example screen objects distributed with Biscuit.
#' @format Each object is a list with counts (guide by sample matrix),
#'   guide_to_gene (two-column mapping), sample_design (two-column design),
#'   and, where available, controls (non-targeting guide identifiers).
#' @details The \code{regnase} object contains the REGNASE-1 CRISPR-Cas9
#'   screen in OT-I T cells described by Wei et al. (2019).
#'   Dataset identifiers retain the names supplied in the original
#'   package. For the other datasets, study provenance and experimental contrasts
#'   should be verified before reuse; their documentation describes the stored structure only.
#' @source For \code{regnase}: Wei, J., Long, L., Zheng, W., et al. (2019).
#'   Targeting Regnase-1 programs long-lived effector T cells for cancer therapy.
#'   Nature, 576(7787), 471-476. doi:10.1038/s41586-019-1821-z
#' @aliases regnase
#' @aliases tko_DLD1
#' @aliases tzelepis_human
#' @aliases tko_HeLa
#' @aliases tzelepis_mouse
#' @aliases wang
#' @aliases horlbeck_hCRISPRa_v2_K562
#' @aliases tko_RPE1
#' @aliases tko_GBM
#' @aliases horlbeck_hCRISPRi_v2_K562
#' @aliases tko_HCT116_1
#' @aliases chafe
#' @aliases toledo
#' @aliases tko_HCT116_2
"tko_DLD1"
