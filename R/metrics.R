#' Mean Squared Error
#' @keywords internal
mse <- function(observed = NULL, predicted = NULL) {
  mean((observed - predicted)^2, na.rm = TRUE)
}
#' Root Mean Squared Error
#' @keywords internal
rmse <- function(observed = NULL, predicted = NULL) {
  sqrt(mse(observed, predicted))
}
#' Root Mean Squared Percentage Error
#' @keywords internal
rmsep <- function(observed = NULL, predicted = NULL) {
  100 * rmse(observed, predicted) / mean(observed, na.rm = TRUE)
}
#' Mean Prediction Error Variance
#' @keywords internal
mpev <- function(std.error = NULL) {
  mean((std.error)^2, na.rm = TRUE)
}
#' Unbiasedness
#' @keywords internal
unbiasedness <- function(observed = NULL, predicted = NULL) {
  lm(formula = observed ~ predicted)$coefficients[2]
}
#' Predictive ability.
#' @keywords internal
pa <- function(observed = NULL, predicted = NULL) {
  cor(observed, predicted, use = "pairwise.complete.obs")
}
#' Mean Absolute Error
#' @keywords internal
mae <- function(observed = NULL, predicted = NULL) {
  mean(abs(observed - predicted), na.rm = TRUE)
}
#' Mean Absolute Percentage Error
#' @keywords internal
maep <- function(observed = NULL, predicted = NULL) {
  100 * mae(observed, predicted) / mean(observed, na.rm = TRUE)
}
#' Empirical R-squared
#' @keywords internal
r2emp <- function(observed = NULL, predicted = NULL) {
  ss_res <- sum((observed - predicted)^2, na.rm = TRUE)
  ss_tot <- sum((observed - mean(observed, na.rm = TRUE))^2, na.rm = TRUE)
  1 - (ss_res / ss_tot)
}
