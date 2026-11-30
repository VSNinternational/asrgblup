harvey <- asreml::harvey
test_that("validate.sampling traps work", {
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "rrs",
      factor = "Calf1",
      ptrain = 0.8,
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "rrs",
      factor = "Calf",
      ptrain = "0.8",
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "rrs",
      factor = Calf,
      ptrain = 0.8,
      reps = "2")
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "kfold",
      factor = Calf,
      folds = 4, reps = "2")
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "kfold",
      factor = Calf,
      folds = 4, reps = -2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "kfold",
      factor = "Calf",
      folds = "4",
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "kfold",
      factor = "Calf",
      folds = "4",
      reps = -2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = "rrs",
      factor = "Calf",
      ptrain = 0,
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = as.matrix(harvey),
      type = "kfold",
      factor = "Calf",
      folds = "4",
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      type = 1,
      factor = "Calf",
      folds = 4,
      reps = 2)
  )
  expect_error(
    rs_samples <- validate.sampling(
      data = harvey,
      factor = "Calf",
      seed = "1")
  )
})
test_that("simple call to validate.sampling works", {
  expect_no_error(
    validate.sampling(
      data = harvey,
      type = "rrs",
      factor = "Calf",
      ptrain = 0.8,
      reps = 2)
  )
  expect_no_error(
    test_kfold <- validate.sampling(
      data = harvey,
      type = "kfold",
      factor = "Calf",
      folds = 4,
      reps = 2)
  )
  expect_equal(length(test_kfold), 2)
  expect_equal(length(test_kfold[[1]]), 4)
  expect_equal(names(test_kfold[[1]][[1]]), c("training", "validation"))
})
