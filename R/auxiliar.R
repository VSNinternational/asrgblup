#' Create colouring strings
#'
#' @param envir The name of the environment on which to assign the colouring
#' strings to (default = \code{parent.frame()}).
#'
#' @return Returns objects with colouring string.
#' @keywords internal
set_colour <- function(envir = parent.frame()) {
  ## Get value to be used.
  if (FALSE) {
    opener <- "\033[34m"
    closer <- "\033[39m"
  } else {
    opener <- closer <- ""
  }
  ## Assign to use in function.
  assign("opener", opener, envir = envir)
  assign("closer", closer, envir = envir)
}
