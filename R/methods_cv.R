#' @method summary validate.model
#' @export
summary.validate.model <- function(object, ...) {
  if (any(c("sample.kfold", "sample.loocv") %in% class(object))) {
    cat(
      "Cross-replicate metrics of cross-validation (",
      attributes(object)$reps,
      " rep(s) x ",
      attributes(object)$folds,
      " fold(s))\n",
      sep = ""
    )
  }
  if ("sample.rrs" %in% class(object)) {
    cat(
      "Cross-replicate metrics of cross-validation (",
      attributes(object)$reps,
      " rep(s) ~ ",
      attributes(object)$ptrain * 100,
      "% on train set)\n",
      sep = ""
    )
  }
  cbind.data.frame(
    mean = sapply(object, mean, na.rm = TRUE),
    sd = sapply(object, sd, na.rm = TRUE),
    sem = sapply(object, function(x) {
      sd(x, na.rm = TRUE) / sqrt(length(x))
    })
  ) |>
    list() |>
    knitr::kable(format = "simple", align = "r", digits = 4, ...) |>
    cat()
  if (
    failures <- object[, c(2, 4, 5, 6, 7, 8)] |>
      apply(1, sum) |>
      is.na() |>
      sum()
  ) {
    cat("\n\nNote: a total of ", failures, " run(s) failed. \n", sep = "")
  }
}
#' @export
#' @method summary sample.kfold
summary.sample.kfold <- function(object, ...) {
  cat(
    "K-fold cross-validation indices (",
    attributes(object)$reps,
    " rep(s) x ",
    attributes(object)$folds,
    " fold(s))\n",
    sep = ""
  )
  cat("\nNumber of records per replication and fold.\n")
  by_rep_table <- lapply(object, sapply, sapply, length) |> lapply(t)
  for (i in seq_along(object)) {
    cat("\nReplication", i)
    print(knitr::kable(
      as.data.frame(by_rep_table[[i]]),
      format = "simple",
      align = "r",
      ...
    ))
  }
  invisible()
}
#' @export
#' @method summary sample.rrs
summary.sample.rrs <- function(object, ...) {
  cat(
    "Repeated Random Sampling indices (",
    attributes(object)$reps,
    " rep(s) & ~",
    attributes(object)$ptrain * 100,
    "% on train set)\n",
    sep = ""
  )
  cat("\nNumber of records per replication.\n")
  by_rep_table <- lapply(object, sapply, sapply, length) |> lapply(t)
  by_rep_table <- do.call(rbind, args = by_rep_table)
  rownames(by_rep_table) <- names(object)
  cat(knitr::kable(list(by_rep_table), format = "simple", align = "r", ...))
}
#' @export
#' @method summary sample.loocv
summary.sample.loocv <- function(object, ...) {
  cat(
    "Leave-One-Out cross-validation (",
    attributes(object)$folds,
    " fold(s))\n",
    sep = ""
  )
  cat("\nNumber of records per fold\n")
  by_rep_table <- lapply(object, sapply, sapply, length) |>
    lapply(t) |>
    _[[1]]
  rm_consec_dups <- function(dframe) {
    len <- nrow(dframe)
    keep <- c(TRUE, !apply(dframe[-1, ] == dframe[-len, ], 1, all))
    dframe[keep, , drop = FALSE]
  }
  no_dups_table <- rm_consec_dups(by_rep_table)
  last_row <- by_rep_table[nrow(by_rep_table), , drop = FALSE]
  if (nrow(no_dups_table) == 1) {
    no_dups_table <- rbind.data.frame(
      no_dups_table,
      Fold_x = c(" ...", " ..."),
      last_row
    )
  }
  cat(knitr::kable(list(no_dups_table), format = "simple", align = "r", ...))
  if (nrow(no_dups_table) < nrow(by_rep_table)) {
    cat("\n\nNote: consecutive duplicates omitted for clean printing.")
  }
}
#' @method summary blup.asreml
#' @keywords internal
#' @exportS3Method
summary.blup.asreml <- function(object, ...) {
  for (lst in names(object)) {
    cat("Coefficients for", lst, "\n")
    if (ncol(object[[lst]]) > 3) {
      minframe <- as.data.table(object[[lst]], keep.rownames = FALSE)
    } else {
      minframe <- as.data.table(object[[lst]], keep.rownames = "coefficients")
    }
    capture.output(print(minframe, 5))[-2] |>
      writeLines()
    cat("\n")
  }
}
