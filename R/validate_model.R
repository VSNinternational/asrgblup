#' Calculates validation metrics based on a fitted PBLUP or GBLUP model
#'
#' @description Function that calculates fitting metrics (goodness-of-fit
#' statistics) to evaluate the performance of a given fitted PBLUP or GBLUP model
#' (objects of class \code{asreml}). These models can be fitted
#' using a pedigree- or genomic-based relationship matrix. The calculations
#' provided in this function are part of a process of cross-validation of these
#' models.
#'
#' @param mod An object of class \code{asreml} that is the reference
#'   fitted GBLUP model (default = \code{NULL}).
#' @param object An object of class \code{sample} obtained from the function
#'   \link{validate.sampling} with details of training and validation sets
#'   (default = \code{NULL}).
#' @param factor An optional character string indicating the classifying
#'   variable used to generate the training and validation sets. This term must
#'   correspond to one of the factors found in \code{names(mod$mf)} (default =
#'   \code{NULL}).
#' @param term An optional character string indicating the name of the model
#'   term associated with \code{factor} in the model. This term must corresponds
#'   to one of those found in \code{names(mod$vparameters)} (default = \code{NULL}).
#' @param heritability A formula to calculate the desired expression of heritability.
#'   This formula must be equivalent to the argument \code{xform} used in the
#'   function \link[asreml]{vpredict} from \code{asreml} (default = \code{NULL}).
#' @param fail A character string indicating the behavior in case a fitted model
#'   fails to converge. Options are: \code{"soft"}, where the function will
#'   return \code{NA}s for the metrics of the failed model fit; or \code{"hard"},
#'   where the function will stop at the first model failure (default = \code{"soft"}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#' @param ... Further arguments to be passed to \link[asreml]{asreml} and
#'   \link[asreml]{predict.asreml}.
#'
#' @details
#'
#' The reported metrics (goodness-of-fit statistics) are presented as the mean
#' calculated for each replicate. For example under k-fold, if a replicate is
#' composed of 5 folds, the only value considered is the mean of these 5 folds. If
#' there are 10 replicates, then a total of 10 records (means) will be considered for
#' the reported metrics.
#'
#' The calculation of the metrics considers the estimated breeding values (\eqn{a_i})
#' against the phenotypic response (\eqn{ym_i}) provided in the fitted model for the same
#' individual. The heritability and accuracy are calculated only
#' if the heritability formula is provided. Otherwise, they are reported as \code{NA}.
#'
#' The predictive ability (pa) corresponds to the correlation between the phenotypic
#' response and the estimated breeding value. For the accuracy, which is interpreted
#' as the correlation between the true and predicted breeding value, its calculation
#' is based on the mean predictive ability (pa) and the mean heritability
#' across replicates. This definition is an approximation, as the true values are
#' not known.
#'
#' The metric of root mean square error, mean absolute error, empirical R-square and bias,
#' are commonly used to assess models that compare predicted values against estimated values.
#' In this case the \eqn{a_i} is only a portion of the total phenotypic response
#' \eqn{ym_i}; therefore, these expressions need to be considered with care.
#'
#' The mean prediction error variance is based on the standard errors of the
#' estimated breeding values, and this measure is proportional to the inverse of
#' the average reliability.
#'
#' Heritability (formula as input, for example):
#' \deqn{h^2 = \sigma_{a}^{2} / (\sigma_{a}^{2} + \sigma_{e}^{2})}
#' where \eqn{\sigma_{a}^{2}} and \eqn{\sigma_{e}^{2}} are the estimated
#' additive and residual variance, respectively.
#'
#' Predictive Ability: \deqn{pa = corr(ym_{i}, a_i)}
#'
#' Accuracy: \deqn{acc = pa / \sqrt{h^2}}
#'
#' Root Mean Squared Error: \deqn{rmse = \sqrt{\frac{1}{n} \sum_{i=1}^{n} (ym_{i} - a_{i})^{2}}}
#'
#' Mean Absolute Error: \deqn{mae = \frac{1}{n} \sum_{i=1}^{n} |ym_{i} - a_{i}|}
#'
#' Empirical R-squared: \deqn{r_{emp}^2 = 1 - \frac{\sum_{i=1}^{n} (ym_{i} - a_{i})^{2}}{\sum_{i=1}^{n} (ym_{i} - \bar{y})^{2}}}
#'
#' Bias: \deqn{ym_{i} = \beta_{0} + \beta_{1} a_{i} + e_{i}} where \eqn{\beta_{1}} is the bias.
#'
#' Mean Prediction Error Variance: \deqn{mpev = \frac{1}{n} \sum_{i=1}^{n} se(a_{i})^{2}}
#' where \eqn{se(a_{i})} is the standard error of the prediction.
#'
#' @returns
#'
#' The following are the list of metrics returned.
#'
#' \itemize{
#'   \item \code{h2: Heritability}
#'   \item \code{pa: Predictive Ability}
#'   \item \code{acc: Accuracy}
#'   \item \code{rmse: Root Mean Squared Error}
#'   \item \code{mae: Mean Absolute Error}
#'   \item \code{bias: Bias}
#'   \item \code{mpev: Mean Prediction Error Variance}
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
#' # k-fold
#' # Sample with k-fold.
#' sample.kfold <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "kfold",
#'   factor = "INDIV", reps = 10, folds = 5, seed = 123)
#' # Evaluating k-fold.
#' metrics.kfold <- validate.model(
#'   mod = gblupA$mod, object = sample.kfold,
#'   heritability = ~V1/(V1 + V2))
#' summary(metrics.kfold)
#'
#' # RRS
#' # Sample with Repeated Random Sampling (rrs).
#' sample.rrs <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "rrs",
#'   factor = "INDIV", reps = 20, ptrain = 0.8, seed = 123)
#' # Evaluating rrs
#' metrics.rrs <- validate.model(
#'   mod = gblupA$mod, object = sample.rrs,
#'   heritability = ~V1/(V1 + V2))
#' summary(metrics.rrs)
#'
#' # LOOCV
#' # Sample with Leave-one-out (loocv)
#' sample.loocv <- validate.sampling(
#'   data = gblup.data$pheno.data, type = "loocv",
#'   factor = "INDIV", seed = 123)
#' # Evaluate LOOCV
#' metrics.loocv <- validate.model(
#'   mod = gblupA$mod, object = sample.loocv,
#'   heritability = ~V1/(V1 + V2))
#' }
validate.model <- function(
  mod = NULL,
  object = NULL,
  factor = NULL,
  term = NULL,
  heritability = NULL,
  fail = c("soft", "hard"),
  message = TRUE,
  ...
) {
  if (!requireNamespace("asreml", quietly = TRUE)) {
    stop("The package asreml is not loaded.")
  }
  .argument_class(mod, "asreml")
  .argument_class(object, c("sample.kfold", "sample.rrs", "list"))
  .argument_class(message, "logical")
  .argument_class(heritability, c("formula", "NULL"))
  .argument_class(factor, c("character", "NULL"))
  .argument_class(term, c("character", "NULL"))
  fail <- match.arg(fail)
  n_on_object <- lapply(object[[1]][[1]], length) |> unlist() |> sum()
  n_on_model <- mod$mf |> nrow()
  if (n_on_object != n_on_model) {
    mod_name <- mod |> substitute() |> deparse()
    object_name <- object |> substitute() |> deparse()
    stop(
      "The number of records in ",
      mod_name,
      "$mf and ",
      object_name,
      " does not match; adjust ",
      object_name,
      " accordingly.",
      call. = FALSE
    )
  }
  rm(n_on_object, n_on_model)
  if (!is.null(factor)) {
    index_variable <- factor
    if (message) message("Using factor `", factor, "` as classifying variable.")
  } else if (!is.null(attr(object, "factor"))) {
    index_variable <- attr(object, "factor")
    if (message) {
      message(
        "Using factor `",
        attr(object, "factor"),
        "` as classifying variable."
      )
    }
  } else {
    stop("No indexing factor provided.")
  }
  if (!index_variable %in% names(mod$mf)) {
    stop("Variable '", factor, "' must be present in mod$mf.")
  }
  if (mod$mf[[index_variable]] |> as.character() |> duplicated() |> any()) {
    stop(
      "The sampling factor '",
      index_variable,
      "' should not have more than one record per level."
    )
  }
  vpars <- names(mod$vparameters)
  if (!is.null(term)) {
    index_term <- term
    if (message) message("Using term `", term, "` as classifying term.")
  } else {
    index_term <-
      vpars[grep(pattern = paste0("vm(", index_variable), vpars, fixed = TRUE)]
    if (message) message("Using term `", index_term, "` as classifying term.")
  }
  if (!index_term %in% vpars) {
    stop("Term '", term, "' must be present in `mod$vparameters`.")
  }
  switch(
    length(index_term) |> deparse(),
    "0L" = stop(
      "No coefficient associated with '",
      index_variable,
      "' found in provided model.",
      call. = FALSE
    ),
    "1L" = NULL,
    stop(
      "Unable to find a unique random effect associated with '",
      index_variable,
      "'.",
      call. = FALSE
    )
  )
  original_trace <- asreml::asreml.options()$trace
  switch(
    message |> deparse(),
    "TRUE" = asreml::asreml.options(trace = TRUE),
    "FALSE" = asreml::asreml.options(trace = FALSE)
  )
  internal_call <- mod$call
  internal_call$data <- str2lang("datum")
  traits <- attributes(mod$mf)$traits$lhs
  if (is.null(internal_call$na.action)) {
    internal_call$na.action <- str2lang(
      "na.method(y = 'include', x = 'include')"
    )
  }
  internal_call$G.param <- str2lang("mod$G.param")
  internal_call$R.param <- str2lang("mod$R.param")
  internal_call$`...` <- str2lang("...")
  reps <- vector(mode = "list", length = attributes(object)$reps)
  folds <- vector(mode = "list", length = attributes(object)$folds)
  rep_log <- vector(
    mode = "list",
    length = attributes(object)$reps
  )
  fold_log <- vector(
    mode = "list",
    length = attributes(object)$folds
  )
  names(rep_log) <- names(reps) <- names(object)
  names(fold_log) <- names(folds) <- names(object[[1]])
  for (rp in 1:attributes(object)$reps) {
    cur_sample <- object[[rp]]
    for (fd in 1:attributes(object)$folds) {
      datum <- data.frame(mod$mf)
      val_levels <- datum[cur_sample[[fd]]$validation, index_variable]
      observed <- datum[cur_sample[[fd]]$validation, traits]
      names(observed) <- datum[cur_sample[[fd]]$validation, index_variable]
      datum[cur_sample[[fd]]$validation, traits] <- NA
      if (message) {
        message(paste0("Evaluating replicate ", rp, ", fold ", fd, "."))
      }
      cur_log <- .try_asreml(
        x = "mod_train",
        paste0(deparse(internal_call), collapse = ""),
        message = message
      )
      if (is.null(cur_log$error)) {
        predicted <- .blup(mod_train, terms = index_term)[[1]]
        predicted <- predicted[predicted[[index_term]] %in% val_levels, ]
        names(predicted)[names(predicted) == "solution"] <- "predicted"
        observed <- observed[as.character(predicted[[index_term]])]
        switch(
          class(heritability),
          "formula" = tmp_herit <-
            asreml::vpredict(mod_train, heritability)$Estimate |> as.numeric(),
          "NULL" = tmp_herit <- NA
        )
        folds[[fd]] <-
          cbind.data.frame(predicted, observed, h2 = tmp_herit)
        if (exists("mod_train", inherits = FALSE)) {
          rm(mod_train, inherits = FALSE)
        }
        if (exists("tmp_herit", inherits = FALSE)) {
          rm(tmp_herit, inherits = FALSE)
        }
      } else {
        if (fail == "hard") {
          stop(
            "Stopping at the first model failure (fold ",
            fd,
            " rep ",
            rp,
            "). To return results anyway set `fail = 'soft'`.\n",
            cur_log$error,
            call. = FALSE
          )
        } else if (fail == "soft") {
          warning(
            "The model in fold ",
            fd,
            " of rep ",
            rp,
            " failed to be fitted, returning NA its metrics.",
            call. = FALSE
          )
        }
        folds[[fd]] <- NULL
      }
      fold_log[[fd]] <- cur_log
    }
    if (length(folds) > 0) {
      combined_frame <- do.call(rbind, folds)
      h2 <- mean(unique(combined_frame$h2), na.rm = TRUE)
      pa <- pa(combined_frame$observed, combined_frame$predicted)
      acc <- pa / sqrt(h2)
      rmse <- rmse(combined_frame$observed, combined_frame$predicted)
      mae <- mae(combined_frame$observed, combined_frame$predicted)
      r2emp <- r2emp(combined_frame$observed, combined_frame$predicted)
      bias <-
        unbiasedness(combined_frame$observed, combined_frame$predicted)
      mpev <- mpev(combined_frame$std.error)
      tmp_metrics <- data.frame(
        h2 = h2,
        pa = pa,
        acc = acc,
        rmse = rmse,
        mae = mae,
        r2emp = r2emp,
        bias = bias,
        mpev = mpev
      )
      reps[[rp]] <- tmp_metrics
    } else {
      reps[[rp]] <- data.frame(
        h2 = NA,
        pa = NA,
        acc = NA,
        rmse = NA,
        mae = NA,
        r2emp = NA,
        bias = NA,
        mpev = NA
      )
    }
    rep_log[[rp]] <- fold_log
  }
  reps <- do.call(rbind, reps)
  asreml::asreml.options(trace = original_trace)
  structure(
    .Data = reps,
    class = c("validate.model", class(object), "data.frame"),
    reps = attributes(object)$reps,
    folds = attributes(object)$folds,
    train = attributes(object)$train,
    log = rep_log
  )
}
