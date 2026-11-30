#' Fits flexible GBLUP models using \code{asreml}
#'
#' @description Main function of the \pkg{ASRgblup} library that fits Genomic
#'   Best Liner Unbiased Prediction (GBLUP) models using \pkg{asreml}.
#'
#' @param pheno.data A mandatory data frame with all relevant columns
#'   (phenotypic response, factors and covariates) to be used (default =
#'   \code{NULL}).
#' @param resp A mandatory character string of the name of the numeric variable
#'   in \code{pheno.data} that identifies the response variable (default =
#'   \code{NULL}).
#' @param gen A mandatory character vector with the names of the columns in
#'   \code{pheno.data} that identifies the genotypes for the "genetic" part of
#'   the model (default = \code{NULL}).
#' @param Kinv A mandatory list of matrices representing the \strong{inverse} of
#'   the genomic relationship matrix \eqn{\boldsymbol{Kinv}}. The matrices must be in sparse
#'   form (default = \code{NULL}).
#' @param cov A character vector with the names of the numeric variables in
#'   \code{pheno.data} to be considered as covariates in the GBLUP model
#'   (default = \code{NULL}).
#' @param fixedf A character vector with the names of the factors in
#'   \code{pheno.data} to be considered as fixed effects in the GBLUP model.
#'   Interactions/nesting can be added as \code{"factor1:factor2"} (default =
#'   \code{NULL}).
#' @param randomf A character vector with the names of the factors in
#'   \code{pheno.data} to be considered as random effects in the GBLUP model.
#'   Interactions/nesting can be added as \code{"factor1:factor2"}. Interactions
#'   with \code{gen} factor can also be added here (\emph{e.g.},
#'   \code{"gen:factor"}). Genotypes should be added to the argument \code{gen},
#'   not to \code{randomf} (default = \code{NULL}).
#' @param weights A character string of the name of the numeric variable in
#'   \code{pheno.data} that identifies the weights of each adjusted mean
#'   (\emph{i.e.}, prediction) (default = \code{NULL}).
#' @param residual A character string of the name of the variable in
#'   \code{pheno.data} to be used as a conditional factor for specifying a
#'   heterogeneous residual structure according to the levels of this factor.
#'   The data frame \code{pheno.data} will be internally ordered by this factor
#'   (default = \code{NULL}).
#' @param family A character string indicating the probability distribution of
#'   the response \code{resp}. Options are: \code{"gaussian"} and
#'   \code{"binomial"} (default = \code{"gaussian"}).
#' @param dispersion A numeric value of the dispersion parameter (used if
#'   \code{family = "binomial"}) (default = \code{1}).
#' @param total A character string of the name of the numeric variable in
#'   \code{pheno.data} that identifies the total counts (if \code{family =
#'   "binomial"}). If \code{NULL}, the count is taken as 1 (default =
#'   \code{NULL}).
#' @param workspace Specifies the workspace to be used by the \code{asreml}
#'   function (default = \code{"1Gb"}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @details
#'
#' Some important considerations are outlined below.
#'
#' The factors passed to \code{gen} are considered random, as are the ones
#' passed via \code{randomf}. The arguments are separated internally so it is clear which
#' ones should be on the numerator (\code{gen}) and denominator (\code{gen +
#' randomf}) of the heritability (or repeatability) formula. Interactions with
#' \code{gen} factors should be included in \code{randomf}. No interactions
#' between \code{gen} factors are allowed.
#'
#' If there is more than one type of genetic effect to be modeled (associated
#' with different genomic matrices), the column with genotype identification in
#' \code{pheno.data} should be copied with a different name so there is one for
#' each genetic effect considered.
#'
#' If relationship matrices are associated with \code{gen} factors, they should
#' be included in the model using \code{Kinv}. The names of objects in
#' \code{Kinv} \strong{must} match the values passed to \code{gen}. For example,
#' to model additive and
#' dominance effects, the following code can be used: \code{gen = c("genA",
#' "genD")}, where \code{"genA"} and \code{"genD"} are different columns in
#' data frame
#' \code{pheno.data} with genotype identifiers; and \code{Kinv = list("genA" =
#' Kinv1, "genD" = Kinv2)}, where \code{Kinv1} and \code{Kinv2} are inverse
#' matrices in sparse form. If a factor is passed to \code{gen} but not to
#' \code{Kinv}, it is regarded as having independent levels (\emph{i.e.},
#' \code{id/idv} variance structure). Also, all factors passed to \code{Kinv}
#' \strong{must} be present in \code{gen}.
#'
#' Row and column names of matrices are checked for matching between and within lists, and
#' between datasets. In the case of the sparse form \code{Kinv}, attribute names
#' \code{rowNames} and \code{colNames} are used to perform this verification.
#'
#' Any number of fixed (factors and covariates) and random effects can be
#' passed, but only single trait analysis has been implemented in this library.
#'
#' Missing values in \code{resp} and \code{weights} are allowed. For
#' \code{resp}, \code{ASReml-R} will keep them, but for \code{weights},
#' corresponding observations (rows) are eliminated prior to the function call.
#'
#' @return A list of class \code{gblup.asreml} with several outputs from a GBLUP
#'   model fit:
#'
#' \itemize{
#'   \item \code{aov}: The ANOVA table of the fitted model.
#'   \item \code{call}: An object of class \code{call} with the code used to
#'       fit \code{mod} in \pkg{asreml}.
#'   \item \code{gebv}: A list of data frames with the BLUPs for each
#'   \code{gen} factor provided. It contains the solutions, standard errors and
#'   reliabilities (\eqn{1 - (std.error(BLUP)^2) / \sigma^2_g}), and if the
#'   genotype effect was extrapolated (\emph{i.e.}, predicted without phenotypic
#'   data).
#'   \item \code{heritability}: The estimated heritability value based on the
#'      \code{h2.vc} and \code{h2.pev} definitions.
#'   \item \code{mod}: The \pkg{asreml} object for the fitted model with the
#'   provided data.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' library(ASRgenomics)
#'
#' # Prepare Apple datasets (additional filters/procedures).
#' gblup.data <- pre.gblup(
#'   pheno.data = pheno.apple,
#'   indiv = "INDIV", geno.data = geno.apple,
#'   maf = 0.05, marker.callrate = 0.9, ind.callrate = 0.9,
#'   heterozygosity = 0.9, Fis = 0.6,
#'   clean.diagonal = FALSE, clean.duplicate = FALSE,
#'   blend = TRUE, pblend = 0.05, impute = TRUE,
#'   return = c("pheno.data", "K", "Kinv"))
#'
#' # Fit GBLUP model.
#' gblupA <- gblup.asreml(
#'   pheno.data = gblup.data$pheno.data,
#'   resp = "WT_HB", gen = "INDIV",
#'   Kinv = gblup.data$Kinv)
#'
#' # Summary of the object.
#' summary(gblupA)
#' # Check the model call.
#' gblupA$call
#' # Check the heritability/repeatability.
#' gblupA$heritability
#' # Check the ANOVA table.
#' gblupA$aov
#' # Check the GEBV from first Kinv.
#' head(gblupA$gebv$`vm(INDIV, gblup.data$Kinv$INDIV)`, 10)
#' # Obtain residual plot.
#' plot(gblupA)
#' }
gblup.asreml <- function(
  pheno.data = NULL,
  resp = NULL,
  gen = NULL,
  Kinv = NULL,
  cov = NULL,
  fixedf = NULL,
  randomf = NULL,
  residual = NULL,
  weights = NULL,
  family = c("gaussian", "binomial"),
  dispersion = 1,
  total = NULL,
  workspace = "1Gb",
  message = TRUE
) {
  gblup.call <- sys.call()
  gblup.call[[1]] <- str2lang("gwas.asreml")
  gblup.call$mod <- NULL
  gblup.call$Q <- NULL
  gblup.call$npc <- NULL
  gblup.call$geno.data <- NULL
  gblup.call$map.data <- NULL
  gblup.call$pvalue.thr <- 0.05
  gblup.call$bonferroni <- TRUE
  gblup.call$P3D <- TRUE
  gblup.call$maxiter.update <- 2L
  gblup.call$inverse.update <- -1L
  gblup.call$threads <- 1
  gblup.call$obj.parallel <- NULL
  attributes(gblup.call$resp)$caller <- "gblup"
  if (is.null(gen) || is.null(Kinv)) {
    stop("Please, provide at least one `gen` and `Kinv`.")
  }
  mod_gblup <- eval(gblup.call)
  if (!is.null(mod_gblup$error)) {
    return(mod_gblup$error)
  }
  gencomps <- summary(mod_gblup$mod)$varcomp
  gen_idx <- sapply(gen, function(g) {
    grep(pattern = paste0("vm(", g), x = rownames(gencomps), fixed = TRUE)
  }) |>
    unlist() |>
    unique() |>
    sort()
  gencomps <- gencomps[gen_idx, ]
  gebv <- .blup(mod_gblup$mod, terms = rownames(gencomps), tidy = TRUE)
  gebv <- lapply(gebv, function(bv) bv[, !colnames(bv) == "z.ratio"])
  gebv <- lapply(gebv, function(bv) {
    colnames(bv)[1] <- "level"
    bv
  })
  gebv <- lapply(rownames(gencomps), function(vc) {
    cbind(
      gebv[[vc]],
      reliability = 1 - gebv[[vc]][, "std.error"]^2 / gencomps[vc, "component"]
    )
  })
  geno_with_pheno <- mod_gblup$mod$mf |>
    subset(select = c(gen, resp)) |>
    na.omit() |>
    _[[gen[1]]] |>
    as.character() |>
    unique()
  gebv <- lapply(gebv, function(bv) {
    bv$extrap <- !as.character(bv$level) %in% geno_with_pheno
    bv
  })
  names(gebv) <- rownames(gencomps)
  mod_gblup$gebv <- gebv
  class(mod_gblup$gebv) <- c("blup.asreml", "list")
  structure(
    mod_gblup,
    class = c("gblup.asreml", "list")
  )
}
