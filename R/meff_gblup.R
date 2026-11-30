#' Calculates marker effects from Genomic Estimated Breeding Values (GEBVs)
#'
#' @description Calculates marker effects from provided GEBVs. This function
#'   translates the results from a GBLUP to be equivalent to an SNP-BLUP
#'   analysis by calculating the marker effects of a provided marker data
#'   matrix.
#'
#' @param effects.data A mandatory \code{data.frame} with at least two columns with names
#'   defined in arguments \code{gen} and \code{effect} that identify the
#'   individuals' names and BLUPs, respectively. The column corresponding to
#'   \code{gen} must match the \code{rownames} of \code{geno.data} (default =
#'   \code{NULL}).
#' @param gen A mandatory character vector with the names of the columns in \code{effects.data}
#'   that identifies the genotypes for the "genetic" part of the model
#'   (default = \code{NULL}).
#' @param effect A mandatory character string of the name of the numeric variable in
#'   \code{effects.data} that identifies the values for the effects
#'   (default = \code{NULL}).
#' @param geno.data A mandatory matrix with SNP data of form \eqn{n \times p},
#'   with \eqn{n} individuals and \eqn{p} markers. Individual and marker names
#'   are assigned to \code{rownames} and \code{colnames}, respectively. SNP data
#'   is coded as: 0, 1, 2 (default = \code{NULL}).
#' @param metrics If \code{TRUE}, metrics related to the markers are calculated
#'   and reported (default = \code{TRUE}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @details
#'
#' This approach is usually faster than fitting a SNP-BLUP model directly in
#' \code{asreml} for the same data. The provided matrix with SNP data
#' \code{geno.data} does not need to have the same markers than originally used
#' to fit the GBLUP model, but it \strong{must} contain all the individuals.
#' Missing values in the marker matrix will cause failure.
#'
#' @return A data frame with information for each marker with the following
#'   columns:
#'
#' \itemize{
#'   \item \code{solution}: The marker effects estimated from the GEBVs.
#'   \item \code{maf}: The minor allele frequency (range 0~1).
#'   \item \code{callrate}: The rate of non-missing values (range 0~100).
#'   \item \code{fis}: The inbreeding Fis value calculated as:
#'    \eqn{|1 - (Ho/He)|} (range 0~1).
#' }
#'
#' @export meff.gblup
#'
#' @seealso \code{\link{gblup.asreml}}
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
#'   return = c("geno.data")
#' )
#'
#' # Fit GBLUP model.
#' gblupA <- gblup.asreml(
#'   pheno.data = gblup.data$pheno.data,
#'   resp = "WT_HB", gen = "INDIV",
#'   Kinv = gblup.data$Kinv
#' )
#'
#' # Estimate marker effects based on the marker matrix and GEBVs.
#' gebv <- gblupA$gebv$`vm(INDIV, gblup.data$Kinv$INDIV)`
#' marker_effects <- meff.gblup(
#'   effects.data = gebv,
#'   gen = "level",
#'   effect = "solution",
#'   geno.data = gblup.data$geno.data
#' )
#' head(marker_effects)
#' }
meff.gblup <-
  function(
    effects.data = NULL,
    gen = NULL,
    effect = NULL,
    geno.data = NULL,
    metrics = TRUE,
    message = TRUE
  ) {
    .argument_class(effects.data, .class = c("matrix", "data.frame", "NULL"))
    .argument_class(gen, .class = c("character"))
    .argument_class(effect, .class = c("character"))
    .argument_class(geno.data, .class = "matrix")
    .argument_class(metrics, .class = "logical")
    n_mark <- ncol(geno.data)
    n_gen <- nrow(geno.data)
    if (message) {
      message("Calculating marker effects based on `", effect, "`.")
      message(
        "Estimating ",
        n_mark,
        " markers effect based on ",
        n_gen,
        " genotypes."
      )
    }
    if (metrics) {
      maf <- ASRgenomics:::maf(M = geno.data) |> round(4)
      callrate <- ASRgenomics:::callrate(M = geno.data, margin = "col") |>
        round(4)
      fis <- ASRgenomics:::Fis(M = geno.data) |>
        abs() |>
        round(4)
    } else {
      maf <- callrate <- fis <- NULL
    }
    if (is.null(colnames(geno.data))) {
      stop(
        "Attribute `colnames` of marker matrix must be provided.",
        call. = FALSE
      )
    }
    if (any(is.na(geno.data))) {
      stop("Missing values not allowed in marker matrix.")
    }
    if (!all(c(gen, effect) %in% colnames(effects.data))) {
      stop(
        "Arguments `gen` and `effect` must be columns of `effects.data`.",
        call. = FALSE
      )
    }
    if (message && ncol(geno.data) > 50000) {
      message("Initiating calculations, this might take a while.")
    }
    tmp_blup <- effects.data[[effect]] |> as.matrix()
    rownames(tmp_blup) <- effects.data[[gen]]
    if (!identical(rownames(geno.data), rownames(tmp_blup))) {
      stop(
        "`rownames(geno.data)` and `effects.data[, ",
        gen,
        "]` must be identical.",
        call. = FALSE
      )
    }
    tmp_meff <- blup2meff(geno.data, tmp_blup, message)
    if (metrics) {
      tmp_meff <- cbind.data.frame(tmp_meff, maf, callrate, fis)
    }
    structure(
      .Data = tmp_meff
    )
  }
#' Function to calculates marker effects from GEBVs
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#'   individuals and \eqn{p} markers. Individual and marker names are assigned
#'   to \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#'   0, 1, 2 (default = \code{NULL}).
#' @param blup A matrix with BLUP values (\emph{i.e.}, GEBV) of form \eqn{n \times 1},
#'   with \eqn{n} individuals. Individual names are assigned to
#'   \code{rownames} of this matrix (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @return A single-column matrix with marker effects.
#'
#' @keywords internal
blup2meff <- function(M = NULL, blup = NULL, message = TRUE) {
  meff <-
    switch(
      deparse(nrow(M) > ncol(M)),
      "TRUE" = {
        ginvtMM <- t(M) %*% M
        ginvtMM <- ASRtools:::moore_penrose(ginvtMM)
        meff <- ginvtMM %*% t(M) %*% blup
        rownames(meff) <- colnames(M)
        meff
      },
      "FALSE" = {
        ginvMtM <- M %*% t(M)
        ginvMtM <- ASRtools:::moore_penrose(ginvMtM)
        meff <- t(blup) %*% ginvMtM
        meff <- meff %*% M
        t(meff)
      }
    )
  colnames(meff)[1] <- "solution"
  structure(
    .Data = meff
  )
}
