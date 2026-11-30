#' @keywords internal
"_PACKAGE"
#' @aliases ASRgblup
#'
## usethis namespace: start
#' @import ASRgenomics
#' @import ASRtools
#' @import ASRgwas
#' @import ggplot2
#' @import data.table
#' @importFrom methods formalArgs getFunction is
#' @importFrom stats as.formula coef complete.cases cor fitted na.exclude na.omit residuals lm sd
#' @importFrom utils capture.output combn packageVersion
## usethis namespace: end
NULL
utils::globalVariables(
  c(
    "..na.prone.vars",
    "..var_",
    "as.formula",
    "capture.output",
    "closer",
    "coef",
    "combn",
    "complete.cases",
    "cor",
    "fitted",
    "formalArgs",
    "getFunction",
    "is",
    "na.exclude",
    "na.omit",
    "opener",
    "packageVersion",
    "residuals",
    "mod_train"
  )
)
