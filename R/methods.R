#' Generates diagnostics plots for a \code{gblup.asreml} object
#'
#' @param x An object obtained with \code{gblup.asreml} (default =
#'   \code{NULL}).
#' @param ... Further arguments to be passed to \code{plot.gblup.asreml}.
#'
#' @return An invisible list of \pkg{ggplot2} objects.
#'
#' @method plot gblup.asreml
#'
#' @export
#' @keywords internal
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
#'   return = c("pheno.data", "K", "Kinv")
#' )
#'
#' # Fit GBLUP model.
#' gblupA <- gblup.asreml(
#'   pheno.data = gblup.data$pheno.data,
#'   resp = "WT_HB", gen = "INDIV",
#'   Kinv = gblup.data$Kinv
#' )
#'
#' # Obtain residual plot.
#' plot(gblupA)
#' }
plot.gblup.asreml <- function(x = NULL, ...) {
  .argument_class(x, .class = "gblup.asreml")
  plot(x$mod, ...)
}
#' Gets coefficients of a \code{gblup.asreml} object
#'
#' @param object An object obtained with \code{gblup.asreml}.
#' @param ... Further arguments to be passed to \code{coef.gblup.asreml}.
#'
#' @export
#' @keywords internal
#' @method coef gblup.asreml
coef.gblup.asreml <- function(object, ...) {
  .argument_class(object, .class = "gblup.asreml")
  coef(object$mod, ...)
}
#' Gets fitted values of a \code{gblup.asreml} object
#'
#' @param object An object obtained with \code{gblup.asreml}.
#' @param ... Further arguments to be passed to \code{fitted.gblup.asreml}.
#'
#' @export
#' @keywords internal
#' @method fitted gblup.asreml
fitted.gblup.asreml <- function(object, ...) {
  .argument_class(object, .class = "gblup.asreml")
  fitted(object$mod, ...)
}
#' Gets residuals of a \code{gblup.asreml} object
#'
#' @param object An object obtained with \code{gblup.asreml}
#' @param ... Further arguments to be passed to \code{residuals.gblup.asreml}.
#'
#' @seealso \code{\link{gblup.asreml}}
#'
#' @export
#' @keywords internal
#' @method residuals gblup.asreml
residuals.gblup.asreml <- function(object, ...) {
  .argument_class(object, .class = "gblup.asreml")
  residuals(object$mod, ...)
}
#' Summary method for a \code{gblup.asreml} object
#'
#' This is a \code{summary} method for class \code{gblup.asreml}.
#'
#' @param object An object obtained with \code{gblup.asreml}.
#' @param ... Further arguments to be passed to \code{summary.gblup.asreml}.
#'
#' @return A list with a summary of a \code{gblup.asreml} object.
#'
#' @seealso \code{\link{gblup.asreml}}
#'
#' @method summary gblup.asreml
#' @keywords internal
#' @export
summary.gblup.asreml <- function(
  object,
  ...
) {
  ## Check object.
  .argument_class(.data = object, .class = "gblup.asreml")
  tmpgebv <- lapply(object$gebv, copy)
  gebv <-
    lapply(tmpgebv, function(gv) gv[order(gv$solution, decreasing = TRUE), ])
  gebv <- lapply(gebv, function(gv) {
    capture.output(print(as.data.table(gv), 5, digits = 5))
  })
  structure(
    list(
      call = object$mod$call,
      heritability = object$heritability,
      varcomp = summary(object$mod)$varcomp,
      aov = as.data.frame(object$aov$Wald),
      gebv = gebv
    ),
    class = "summary.gblup.asreml"
  )
}
#' @method print gblup.asreml
#' @export
print.gblup.asreml <- function(
  x,
  ...
) {
  .argument_class(x, .class = "gblup.asreml")
  ## Get colouring strings.
  set_colour()
  preambleTxt <- paste0(
    paste0(
      opener,
      "ASReml-based Genomic-BLUP object ['gblup.asreml'].\n\n",
      closer
    ),
    paste0(opener, "Call:\n", closer),
    " ",
    paste0(deparse(x$mod$call), collapse = "\n"),
    "\n\n",
    paste0(opener, "Common functions:\n", closer),
    " summary()\t gets the summary of fit\n",
    " plot()\t\t plots diagnostic graphs\n",
    " fitted()\t gets fitted values\n",
    " residuals()\t gets the residuals\n\n",
    paste0(opener, "Notes:\n", closer),
    " For more functions see help('ASRgblup-package').\n"
  )
  ## Add preamble.
  cat(preambleTxt)
}
#' @method print summary.gblup.asreml
#'
#' @export
print.summary.gblup.asreml <- function(
  x,
  ...
) {
  ## Get colouring strings.
  set_colour()
  ## The call.
  cat(paste0(
    paste0(opener, "Call:\n", closer),
    " ",
    paste0(deparse(x$call), collapse = "\n"),
    "\n\n"
  ))
  cat(paste0(opener, "Analysis of Variance:\n", closer))
  print(as.data.frame(x$aov))
  cat("\n")
  cat(paste0(opener, "Variance components:\n", closer))
  print(x$varcomp)
  cat("\n")
  cat(paste0(opener, "Heritability (variance components):\n", closer))
  knitr::kable(
    list(x$heritability$h2.vc),
    format = "simple",
    align = "r",
    digits = 4
  ) |>
    cat()
  cat("\n\n")
  cat(paste0(opener, "Heritability (prediction error variance):\n", closer))
  knitr::kable(
    list(x$heritability$h2.pev),
    format = "simple",
    align = "r",
    digits = 4
  ) |>
    cat()
  cat("\n\n")
  cat(paste0(opener, "Ordered GEBVs head/tail:\n", closer))
  lapply(x$gebv, function(gv) {
    writeLines(gv)
    cat("\n")
    invisible()
  })
  ## Notes.
  cat(paste0(opener, "Notes:\n", closer))
  cat("For further information run 'summary()' on '$mod'.\n", sep = "")
}
#' @method print pre.gblup
#'
#' @export
print.pre.gblup <- function(x, ...) {
  set_colour()
  lapply(1:length(x), function(i) {
    if (names(x)[i] %in% c("K", "Kinv")) {
      cat(
        "   |- ",
        names(x)[i],
        " [",
        paste0(dim(x[[i]][[1]]), collapse = " x "),
        "] (",
        paste0(class(x[[i]][[1]]), collapse = "/"),
        ")\n",
        sep = ""
      )
    } else {
      cat(
        "   |- ",
        names(x)[i],
        " [",
        paste0(dim(x[[i]]), collapse = " x "),
        "] (",
        paste0(class(x[[i]]), collapse = "/"),
        ")\n",
        sep = ""
      )
    }
    invisible()
  })
  cat(paste0(opener, "Pre-processed data object.\n", closer))
}
