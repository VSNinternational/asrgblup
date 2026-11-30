#' Checks and prepares phenotypic and genomic datasets prior to fitting GBLUP models
#'
#' @description This function checks, corrects and matches the phenotypic and
#'   genomic data to prepare the required data frames for downstream GBLUP analyses using
#'   \code{gblup.asreml}. If not provided, the matrices \eqn{K} and \eqn{Kinv}
#'   will be automatically generated. The condition of the \eqn{Kinv} matrices
#'   is also returned.
#'
#' @param pheno.data A mandatory data frame with all relevant columns (phenotypic
#'   response, factors and covariates) to be used with \code{gblup.asreml}
#'   (default = \code{NULL}).
#' @param indiv A mandatory character string of the name of the column in
#'   \code{pheno.data} that identifies individuals (genotypes) (default = \code{NULL}).
#' @param geno.data An optional matrix with SNP data of form \eqn{n \times p},
#'   with \eqn{n} individuals and \eqn{p} markers. Individual and marker names
#'   are assigned to \code{rownames} and \code{colnames}, respectively. SNP data
#'   must be coded as: 0, 1, 2, and \code{NA} (default = \code{NULL}).
#' @param map.data An optional data frame with the marker names, chromosomes,
#'   and positions. Variable names \strong{must} be: "marker", "chrom", and "pos"
#'   (default = \code{NULL}).
#' @param rename.markers If \code{TRUE}, mathematical operators found in the
#'   markers' names will be replaced with the character "_" (default =
#'   \code{TRUE}).
#' @param K An optional symmetric matrix representing the genomic relationship
#'   or kinship matrix \eqn{\boldsymbol{K}}. The matrix must be in full form with
#'   size \eqn{n \times n}, with \eqn{n} individuals (genotypes). Genotypes names
#'   must be assigned to \code{rownames} and \code{colnames}. If not provided, they will be
#'   obtained from \code{geno.data} (default = \code{NULL}).
#' @param return A character vector specifying what elements to return. Options are:
#'   \code{"pheno.data"}, \code{"Kinv"}, \code{"K"}, \code{"geno.data"},
#'   and \code{"map.data"} (default = \code{c("pheno.data", "Kinv")}, both elements required
#'   by \code{gblup.asreml}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#' @param ... Further arguments to be called from \pkg{ASRgenomics}.
#'   Run the command \code{pre.gblup()} for a list of all possible arguments
#'   and their default values. These arguments are called from functions:
#'   \link[ASRgenomics]{qc.filtering}, \link[ASRgenomics]{snp.pruning},
#'   \link[ASRgenomics]{G.matrix}, \link[ASRgenomics]{G.tuneup},
#'   \link[ASRgenomics]{kinship.diagnostics}, \link[ASRgenomics]{G.inverse},
#'   \link[ASRgenomics]{kinship.pca}, and \link[ASRgenomics]{snp.pca},
#'   all available in the package \pkg{ASRgenomics}.
#'
#' @details
#'
#' A summary of the workflow considered in \code{pre.gblup} is presented below:
#' \itemize{
#'   \item 1: Renames markers (if required).
#'   \item 2: Organizes variables/columns in \code{pheno.data} (if necessary).
#'   \item 3: Sorts provided data alphanumerically based on genotypes/individuals names.
#'   \item 4: Pre-matches \code{pheno.data} and \code{geno.data} if the latter was provided.
#'   \item 5: Runs \link[ASRgenomics]{qc.filtering} on \code{geno.data} to obtain a filtered marker matrix.
#'   \item 6: Rounds genotypic values in \code{geno.data} (if decimals are present), as required by \link[ASRgenomics]{G.matrix}.
#'   \item 7: Obtain the \eqn{K} matrix using the function \link[ASRgenomics]{G.matrix}, or uses the one provided by the user.
#'   \item 8: Runs \link[ASRgenomics]{G.tuneup} on the \eqn{\boldsymbol{K}} matrix with blending, bending, and aligning (if requested by the user).
#'   \item 9: Performs diagnostics on the \eqn{\boldsymbol{K}} matrix using \link[ASRgenomics]{kinship.diagnostics}.
#'   \item 10: Repeats the matching process on all datasets after the \eqn{\boldsymbol{K}} matrix quality control.
#'   \item 11: Reorders all matrices based on \code{levels(pheno.data[[indiv]])}.
#'   \item 12: Obtains the inverse of the kinship matrix (\eqn{\boldsymbol{Kinv}}) using \link[ASRgenomics]{G.inverse}.
#'   \item 13: If \eqn{\boldsymbol{Kinv}} is ill-conditioned (changes are cumulative) then:
#'    \itemize{
#'       \item 13.1: Runs \link[ASRgenomics]{G.tuneup} on the \eqn{\boldsymbol{K}} matrix with a blending of 0.05 using an identity matrix.
#'       If the inverse \eqn{\boldsymbol{Kinv}} is still ill-conditioned then go to 13.2; otherwise go to 14.
#'       \item 13.2: Runs \link[ASRgenomics]{G.tuneup} on the \eqn{\boldsymbol{K}} matrix again, but this time with a blending of 0.10 using an identity matrix.
#'       If the inverse is still ill-conditioned then stop; otherwise go to 14.
#'     }
#'   \item 14: Returns requested objects.
#' }
#'
#' Most of the default values for the arguments in this function are the same as those used in
#' \pkg{ASRgenomics}. However, some values have been adjusted for improved implementation and
#' better stability in the GBLUP model fitting. The default values for GBLUP are: \code{ncp = 20},
#' \code{maf = 0.05}, \code{marker.callrate = 0.2}, \code{ind.callrate = 0.2}, \code{clean.diagonal
#' = TRUE}, \code{clean.duplicate = TRUE}, \code{diagonal.thr.large = 1.8}, and
#' \code{diagonal.thr.small = 0.2}. The defaults can be modified using the ellipsis argument
#' (\code{...}), which may be required to identify the optimal analytical approach.
#'
#' @return A list with the requested data frames and matrices to be used in
#'   downstream GBLUP model fits.
#'
#' \itemize{
#'   \item \code{pheno.data}: A verified phenotypic data frame with all relevant columns (and rows) to be used with \code{gblup.asreml}.
#'   \item \code{map.data}: A verified (or generated) data frame with the marker names, chromosomes, and positions.
#'   \item \code{geno.data}: A filtered and verified matrix with marker data.
#'   \item \code{K}: A verified and tuned-up \eqn{K} matrix (or list of matrices).
#'   \item \code{Kinv}: A verified and tuned-up inverse of the \eqn{K} matrix (or list of matrices) in sparse form (ready to be used by \code{asreml}).
#' }
#'
#' @export pre.gblup
#'
#' @examples
#' \dontrun{
#' library(ASRgenomics)
#'
#' # Check additional arguments from ASRgenomics (parsed with ...).
#' pre.gblup()
#'
#' # Prepare Apple datasets (simple run).
#' gblup.data <- pre.gblup(
#'   pheno.data = pheno.apple,
#'   indiv = "INDIV", geno.data = geno.apple)
#'
#' # Prepare Apple datasets (additional filters/procedures).
#' gblup.data <- pre.gblup(
#'   pheno.data = pheno.apple,
#'   indiv = "INDIV", geno.data = geno.apple,
#'   maf = 0.05, marker.callrate = 0.9, ind.callrate = 0.9,
#'   heterozygosity = 0.9, Fis = 0.6,
#'   clean.diagonal = FALSE, clean.duplicate = FALSE,
#'   blend = TRUE, pblend = 0.05, impute = TRUE,
#'   return = c("pheno.data", "K", "Kinv", "geno.data"))
#'
#' # List of output elements.
#' ls(gblup.data)
#' gblup.data$geno.data[1:5,1:5]
#' gblup.data$K$INDIV[1:5, 1:5]
#' head(gblup.data$Kinv$INDIV)
#' }
pre.gblup <- function(
  pheno.data = NULL,
  indiv = NULL,
  geno.data = NULL,
  map.data = NULL,
  rename.markers = TRUE,
  K = NULL,
  return = c("pheno.data", "Kinv"),
  message = TRUE,
  ...
) {
  if (
    is.null(indiv) &
      is.null(geno.data) &
      is.null(map.data) &
      is.null(pheno.data)
  ) {
    return(asrgen.args())
  }
  ellipsis <- list(...)
  if (is.null(ellipsis$maf)) {
    ellipsis$maf <- 0.05
  }
  if (is.null(ellipsis$marker.callrate)) {
    ellipsis$marker.callrate <- 0.20
  }
  if (is.null(ellipsis$ind.callrate)) {
    ellipsis$ind.callrate <- 0.20
  }
  if (is.null(ellipsis$impute)) {
    ellipsis$impute <- TRUE
  }
  if (is.null(ellipsis$clean.duplicate)) {
    ellipsis$clean.duplicate <- TRUE
  }
  if (is.null(ellipsis$clean.diagonal)) {
    ellipsis$clean.diagonal <- TRUE
  }
  if (is.null(ellipsis$diagonal.thr.large)) {
    ellipsis$diagonal.thr.large <- 3.2
  }
  if (is.null(ellipsis$diagonal.thr.small)) {
    ellipsis$diagonal.thr.small <- 0.5
  }
  if (is.null(ellipsis$rcn.thr)) {
    ellipsis$rcn.thr <- 1e-8
  }
  if (is.null(ellipsis$pruning.thr)) {
    ellipsis$pruning.thr <- FALSE
  }
  structure(
    ASRgwas:::pre.generic(
      pheno.data = pheno.data,
      indiv = indiv,
      resp = NULL,
      weights = NULL,
      geno.data = geno.data,
      map.data = map.data,
      rename.markers = rename.markers,
      K = K,
      return = unique(c("pheno.data", "Kinv", return)),
      message = message,
      caller = "gblup",
      ellipsis = ellipsis,
      Q.method = "none"
    )[unique(c("pheno.data", "Kinv", return))],
    class = "pre.gblup"
  )
}
