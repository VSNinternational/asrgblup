library(asreml)
harvey.phen <<- asreml::harvey
harvey.ai <<- asreml::ainverse(asreml::harvey.ped)
test_that("validate.model works", {
  suppressWarnings(
    adg0.asr <- asreml(
      fixed = y3 ~ 1,
      random = ~ vm(Calf, harvey.ai) + Line,
      residual = ~ idv(units),
      data = harvey.phen
    )
  )
  sampleKfold <- validate.sampling(
    data = harvey.phen,
    type = "kfold",
    factor = "Calf",
    folds = 8,
    reps = 3
  )
  expect_no_error(
    kfold_val <- validate.model(
      mod = adg0.asr,
      factor = "Calf",
      object = sampleKfold,
      heritability = ~ V2 / (V2 + V3),
      message = FALSE
    )
  )
  expect_no_condition(summary(kfold_val))
  expect_s3_class(kfold_val, "list")
  expect_equal(nrow(kfold_val), 3)
  expect_equal(ncol(kfold_val), 8)
  expect_equal(class(kfold_val$acc), "numeric")
  expect_no_error(
    validate.model(
      mod = adg0.asr,
      object = sampleKfold,
      factor = "Calf",
      term = "vm(Calf, harvey.ai)",
      heritability = ~ V2 / (V2 + V3),
      message = FALSE
    )
  )
  sampleRRS <- validate.sampling(
    data = harvey.phen,
    type = "rrs",
    factor = "Calf",
    reps = 20,
    ptrain = 0.9
  )
  expect_no_error(rrs_val <- validate.model(adg0.asr, factor = "Calf", sampleRRS, message = FALSE))
  expect_no_condition(summary(rrs_val))
  expect_s3_class(rrs_val, "list")
  expect_equal(nrow(rrs_val), 20)
  expect_equal(ncol(rrs_val), 8)
  expect_equal(unique(rrs_val$acc), NaN)
})
test_that("traps work", {
  harvey.phen <<- asreml::harvey
  harvey.ai <<- ainverse(harvey.ped)
  suppressWarnings(
    adg0.asr <- asreml(
      fixed = y3 ~ 1,
      random = ~ vm(Calf, harvey.ai) + Line,
      residual = ~ idv(units),
      data = harvey.phen
    )
  )
  sampleRRS <- validate.sampling(
    data = harvey.phen,
    type = "rrs",
    factor = "Calf",
    reps = 20,
    ptrain = 0.1,
    seed = 1
  )
  expect_error(validate.model(
    adg0.asr,
    sampleRRS,
    factor = "Calf",
    fail = "hard",
    message = FALSE
  ))
  expect_no_error(suppressWarnings(
    validate.model(
      adg0.asr,
      sampleRRS,
      factor = "Calf",
      fail = "soft",
      message = FALSE
    )
  ))
  sampleRRS <- validate.sampling(
    data = harvey.phen,
    type = "rrs",
    factor = "Calf",
    reps = 20,
    ptrain = 0.01,
    seed = 1
  )
  expect_no_error(all_fail <- suppressWarnings(
    validate.model(
      adg0.asr,
      sampleRRS,
      factor = "Calf",
      fail = "soft",
      message = FALSE
    )
  ))
  expect_true(all(is.na(do.call(rbind, all_fail))))
  expect_no_condition(summary(all_fail))
  sampleRRS <- validate.sampling(
    data = harvey.phen,
    type = "rrs",
    factor = "Calf",
    reps = 20,
    ptrain = .8,
    seed = 1
  )
  expect_no_error(validate.model(adg0.asr, sampleRRS, factor = "Calf", message = FALSE))
  expect_error(validate.model(
    mod = sampleRRS,
    object = sampleRRS,
    factor = "Calf",
    message = FALSE
  ))
  expect_error(validate.model(
    mod = adg0.asr,
    object = adg0.asr,
    factor = "Calf",
    message = FALSE
  ))
  expect_error(validate.model(
    mod = adg0.asr,
    object = sampleRRS,
    factor = "Wrong",
    message = FALSE
  ))
  expect_error(
    validate.model(
      mod = adg0.asr,
      object = sampleRRS,
      factor = "Calf",
      term = "Wrong",
      message = FALSE
    )
  )
  expect_error(
    validate.model(
      mod = adg0.asr,
      object = sampleRRS,
      factor = "Calf",
      heritability = ~ V10 / (V2 + V3),
      message = FALSE
    )
  )
  expect_error(
    validate.model(
      mod = adg0.asr,
      object = sampleRRS,
      factor = "Calf",
      fail = "Wrong",
      message = FALSE
    )
  )
  expect_error(validate.model(
    mod = adg0.asr,
    factor = "Calf",
    object = sampleRRS,
    message = "FALSE"
  ))
})
