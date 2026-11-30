#' Checks and audits phenotypic and genomic datasets prior to fitting GBLUP models
#'
#' @description Implements checks and basic exploratory data analysis on
#' phenotypic and genomic datasets to ensure they are suitable for
#' downstream GBLUP model fits using the \code{gblup.asreml} function.
#' Mismatches within and between datasets are reported to help detect
#' inconsistencies, but they are not corrected as with the \code{pre.gblup} function.
#'
#' The required objects can be constructed
#' in other routines, libraries, or custom code. This function will ensure
#' that all attributes and elements are suitable for use with
#' \code{gblup.asreml}.
#'
#' @param pheno.data A mandatory data frame with all relevant columns (phenotypic
#'   response, factors and covariates) to be used with \code{gblup.asreml} (default =
#'   \code{NULL}).
#' @param indiv A mandatory character string of the name of the column in
#'   \code{pheno.data} that identifies individuals (genotypes)
#'   (default = \code{NULL}).
#' @param resp An optional character string of the name of the numeric variable in
#'   \code{pheno.data} that identifies the response variable (default = \code{NULL}).
#' @param Kinv An optional list of matrices representing the \strong{inverse} of
#'   the genomic relationship matrix \eqn{Kinv}. The matrices must
#'   be in sparse form (default = \code{NULL}).
#' @param geno.data An optional matrix with SNP data of form \eqn{n \times p},
#'   with \eqn{n} individuals and \eqn{p} markers. Individual and marker names
#'   are assigned to \code{rownames} and \code{colnames}, respectively. SNP data
#'   is coded as: 0, 1, 2, and \code{NA} (default = \code{NULL}).
#' @param map.data An optional data frame with the marker names, chromosomes,
#'   and positions. Variable names \strong{must} be: "marker", "chrom", and "pos"
#'   (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @return A list containing information and summary
#'   statistics for the phenotypic, relationship and molecular data.
#'
#' \itemize{
#'   \item \code{trial.stats}: Summary statistics for the response variable.
#'   \item \code{gen.stats}: Summary statistics for each genotype.
#'   \item \code{n.genotypes}: Total number of genotypes to be used in downstream analyses.
#'   \item \code{Kinv.condition}: Provides information on the condition of the \eqn{Kinv} matrix.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' library(ASRgenomics)
#'
#' # Prepare Apple datasets (simple run).
#' gblup.data <- pre.gblup(
#'   pheno.data = pheno.apple,
#'   indiv = "INDIV", geno.data = geno.apple)
#'
#' # Audit data frames and matrices prior to fitting GBLUP models.
#' audit <- audit.gblup(
#'   pheno.data = gblup.data$pheno.data,
#'   indiv = "INDIV", resp = "WT_HB",
#'   Kinv = gblup.data$Kinv, geno.data = gblup.data$geno.data)
#' audit$trial.stats
#' audit$gen.stats
#' audit$n.genotypes
#' audit$Kinv.condition
#' }
audit.gblup <- function(
  pheno.data = NULL,
  indiv = NULL,
  resp = NULL,
  Kinv = NULL,
  geno.data = NULL,
  map.data = NULL,
  message = TRUE
) {
  audit.call <- sys.call()
  audit.call[[1]] <- str2lang("ASRgwas:::audit.generic")
  audit.call$Q <- NULL
  audit.call$caller <- "gblup"
  eval(audit.call)
}
