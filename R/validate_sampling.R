#' Generates training and validation sets for cross-validation of a fitted PBLUP or GBLUP model
#'
#' @description Generates random sets to be used for different cross-validation (cv)
#' methods (or schemes) for a fitted PBLUP or GBLUP model. These models can be fitted
#' using a pedigree- or genomic-based relationship matrix. The cv options available
#' are: 1) k-fold (kfold), 2) repeated random sampling (rrs), and 3) leave-one-out (loocv).
#'
#' @param data A data frame to collect the relevant factor to
#'   sample for training and validation sets (default = \code{NULL}).
#' @param type A character string with the type of cross-validation method
#'  to be used. Options available are: k-fold (\code{"kfold"}), repeated random
#'  sampling (\code{"rrs"}), and leave-one-out (\code{"loocv"})
#'  (default = \code{"kfold"}).
#' @param factor A character string in \code{data} from which the values will be used
#'  in the sampling process. Only present values will be considered, levels without
#'  records will be dropped (default = \code{NULL}).
#' @param reps A positive integer with the number of sampling replicates to perform
#'  (default = \code{1}).
#' @param folds A positive integer with the number of folds within replicates to perform
#'  (default = \code{5}).
#' @param ptrain A number (ranging between 0 and 1) specifying the proportion of
#'  samples to be assigned into the training set under \code{"rss"} (default = \code{0.50}).
#' @param seed An integer to be used as the seed for reproducibility (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @details
#'
#' The three cross-validation methods available separate (or split) the data
#' into a training and a validation set, but their approaches differ. The data is
#' re-split as many times as indicated in the argument \code{reps}.
#' And if several folds are requested, these can be split according to a given
#' unique number (\emph{e.g.}, genotype) or to another relevant factor (\emph{e.g.}, family).
#'
#' For \code{kfold}, the data is split into \eqn{k} folds of (approximately) equal size.
#' Later, a given fold is used (sequentially) as a validation set while the other
#' folds are used as training set. The process is repeated over all folds.
#'
#' For \code{rrs}, the data is split into just two folds, which can be of equal or
#' different sizes. Here, one of the sets is used for training while the other is
#' used for validation. The proportion to be assigned as training needs
#' to be specified using \code{ptrain}. Only if \code{ptrain = 0.5} this method is
#' equivalent to using \code{kfold}
#' with \eqn{k = 1}, that splits into two sets of (approximately) equal size.
#'
#' For \code{loocv}, the data is split into as many folds as observations. Here,
#' each of the \code{n} individual samples is removed sequentially from the data
#' (validation set), and the rest, \code{n-1} observations, are used as the training
#' set. Note that this scheme is equivalent to using \code{kfold} with \eqn{k = n}.
#'
#' @return A list with as many elements as replicates requested, and each contains
#' indices to identify training and validation sets.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' library(ASRgenomics)
#'
#' # Prepare Apple datasets (additional filters/procedures).
#' gblup.data <- pre.gblup(
#'   pheno.data = pheno.apple,
#'   indiv = "INDIV", geno.data = geno.apple,
#'   maf = 0.05, marker.callrate = 0.9, ind.callrate = 0.9,
#'   heterozygosity = 0.9,
#'   clean.diagonal = FALSE, clean.duplicate = FALSE,
#'   blend = TRUE, pblend = 0.05, impute = TRUE,
#'   return = c("pheno.data", "K", "Kinv"))
#'
#' # Sample with k-fold.
#' sample.kfold <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "kfold",
#'   factor = "INDIV", reps = 10, folds = 5, seed = 123)
#' summary(sample.kfold)
#'
#' # Sample with Repeated Random Sampling (rrs).
#' sample.rrs <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "rrs",
#'   factor = "INDIV", reps = 20, ptrain = 0.8, seed = 123)
#' summary(sample.rrs)
#'
#' # Sample with Leave-one-out (loocv)
#' sample.loocv <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "loocv",
#'   factor = "INDIV", seed = 123)
#' summary(sample.loocv)
#' }
validate.sampling <- function(
  data = NULL,
  type = c("kfold", "rrs", "loocv"),
  factor = NULL,
  reps = 1L,
  folds = 5L,
  ptrain = 0.50,
  seed = NULL,
  message = TRUE
) {
  .argument_class(.data = data, .class = c("data.frame", "tibble"))
  .variable_class(
    .data = data,
    .mandatory = TRUE,
    .variable = factor,
    .class = "factor",
    .class.action = "stop"
  )
  .argument_class(.data = seed, .class = c("NULL", "numeric", "integer"))
  type <- match.arg(type)
  if ((type %in% c("kfold", "loocv")) && !is.null(ptrain) && message) {
    message(
      "The argument `ptrain` is not used in k-fold or loocv. It is ignored."
    )
  }
  if ((type %in% c("rrs", "loocv")) && !is.null(folds) && message) {
    message("The argument `folds` is not used in rrs or loocv. It is ignored.")
  }
  if ((type %in% c("loocv")) && !is.null(reps) && message) {
    if (reps > 1) {
      message("The argument `reps` is fixed to 1 in loocv. It is ignored.")
    }
  }
  if (data[[factor]] |> as.character() |> duplicated() |> any()) {
    warning(
      "The sampling factor '",
      factor,
      "' has more than one record per level.",
      call. = FALSE
    )
  }
  if (type == "kfold") {
    result <- kfold_engine(
      data = data,
      factor = factor,
      reps = reps,
      folds = folds,
      seed = seed
    )
  }
  if (type == "rrs") {
    result <- rrs_engine(
      data = data,
      factor = factor,
      reps = reps,
      ptrain = ptrain,
      seed = seed
    )
  }
  if (type == "loocv") {
    result <- kfold_engine(
      data = data,
      factor = factor,
      reps = 1,
      folds = data[[factor]] |> unique() |> length(),
      seed = seed
    )
    attr(result, "class") <- c("sample.loocv", "list")
  }
  result
}
#' Generates train and validation sets for model validation using k-fold
#'
#' Applies the k-fold train-test split of the data. Different folds might
#' have different number of records depending on column \code{factor}.
#' This function is also useful for loocv method.
#'
#' @param data A data frame to collect the relevant factor to
#'   sample for training and validation sets (default = \code{NULL}).
#' @param factor A character string in \code{data} from which the values will be used
#'  in the sampling process. Only present values will be used, levels without
#'  information will be dropped (default = \code{NULL}).
#' @param folds A positive integer with the number of folds within replicates to perform
#'  (default = \code{NULL}).
#' @param reps A positive integer with the number of sampling replicates to perform
#'  (default = \code{NULL}).
#' @param seed An integer to be used as seed for reproducibility (default = \code{NULL}).
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' kfold_engine(
#'   data = head(ASRtriala::pheno.wheat, 21),
#'   factor = "gen",
#'   folds = 3,
#'   reps = 2,
#'   seed = NULL
#' )
#' }
kfold_engine <- function(
  data = NULL,
  factor = NULL,
  reps = NULL,
  folds = NULL,
  seed = NULL
) {
  if (factor %in% names(data) == FALSE) {
    stop(
      "The variable `",
      factor,
      "` provided in the formula is not in the data.",
      call. = FALSE
    )
  }
  .argument_class(.data = reps, .class = c("numeric", "integer"))
  .argument_class(.data = folds, .class = c("numeric", "integer"))
  if (folds < 1) {
    stop("The number of `folds` must be greater than 0.", call. = FALSE)
  }
  if (reps < 1) {
    stop("The number of `reps` must be greater than 0.", call. = FALSE)
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  fold_list <- vector(mode = "list", length = folds)
  ids <- data[[factor]] |> as.character() |> unique()
  if (folds > length(ids)) {
    stop(
      "The number of levels in `factor` must be greater than the number of folds.",
      call. = FALSE
    )
  }
  replicates_list <- vector(mode = "list", length = reps)
  for (r in seq_len(reps)) {
    global_fold_index <- rep(1:folds, length.out = length(ids))
    if (reps > 1) {
      global_fold_index <- global_fold_index |> sample(length(ids))
    }
    for (fi in seq_len(folds)) {
      into_train <- data[[factor]] %in% ids[global_fold_index != fi]
      fold_list[[fi]] <-
        list(
          training = into_train |> which(),
          validation = (!into_train) |> which()
        )
    }
    names(replicates_list) <- paste0("Rep_", seq_len(reps))
    names(fold_list) <- paste0("Fold_", seq_len(folds))
    replicates_list[[r]] <- fold_list
  }
  structure(
    replicates_list,
    class = c("sample.kfold", "list"),
    factor = factor,
    reps = reps,
    folds = folds,
    seed = seed
  )
}
#' Generates train and validation sets for model validation using rrs
#'
#' Applies repeated random sampling (rrs) based on a proportion of the dataset
#' assigned to training set repeated for a given number of replicates.
#'
#' @param data A data frame to collect the relevant factor to
#'   sample for training and validation sets (default = \code{NULL}).
#' @param factor A character string in \code{data} from which the values will be used
#'  in the sampling process. Only present values will be used, levels without
#'  information will be dropped (default = \code{NULL}).
#' @param reps A positive integer with the number of sampling replicates to perform
#'  (default = \code{NULL}).
#' @param ptrain A number (ranging between 0 and 1) specifying the proportion of
#'  samples to be assigned into the training set (default = \code{NULL}).
#' @param seed An integer to be used as seed for reproducibility (default = \code{NULL}).
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' rrs_engine(
#'   data = head(ASRtriala::pheno.wheat, 21),
#'   factor = "gen",
#'   ptrain = .8,
#'   reps = 2,
#'   seed = NULL
#' )
#' }
rrs_engine <- function(
  data = NULL,
  factor = NULL,
  reps = NULL,
  ptrain = NULL,
  seed = NULL
) {
  if (factor %in% names(data) == FALSE) {
    stop(
      "The variable `",
      factor,
      "` provided in the formula is not in the data.",
      call. = FALSE
    )
  }
  .argument_class(.data = ptrain, .class = "numeric")
  .argument_class(.data = reps, .class = "numeric")
  if (ptrain <= 0 || ptrain >= 1) {
    stop(
      "The value passed to `ptrain` should be between 0 and 1.",
      call. = FALSE
    )
  }
  if (reps < 1) {
    stop("The number of reps must be greater than 0.", call. = FALSE)
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  ids <- unique(data[[factor]])
  fold_list <- vector(mode = "list", length = 1)
  replicates_list <- vector(mode = "list", length = reps)
  for (r in seq_len(reps)) {
    global_train_index <-
      sample(
        length(ids),
        size = ceiling(length(ids) * ptrain),
        replace = FALSE
      ) |>
      sort()
    into_train <- data[[factor]] %in% ids[global_train_index]
    fold_list[[1]] <- list(
      training = into_train |> which(),
      validation = (!into_train) |> which()
    )
    names(fold_list) <- paste0("unique_fold")
    replicates_list[[r]] <- fold_list
  }
  names(replicates_list) <- paste0("Rep_", seq_len(reps))
  structure(
    replicates_list,
    class = c("sample.rrs", "list"),
    factor = factor,
    reps = reps,
    folds = 1,
    ptrain = ptrain,
    seed = seed
  )
}
