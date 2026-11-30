library(asreml)
library(ASRgwas)
asreml.options(trace = FALSE)
## Some data preparation can happen outside of the test_that() function.
## Sometimes you have to use double assignment (<<-) so it can be found
## by calls that are inside the test_that() function.
set.seed(123)
all_markers <- colnames(geno.apricot)
sample_markers <- sample(all_markers, 1000)
new_marker <- all_markers[all_markers %in% sample_markers]
suppressWarnings(gwas.data <<- pre.gblup(
  pheno.data = pheno.apricot,
  indiv = "Ind",
  geno.data = geno.apricot[,new_marker],
  map.data = map.apricot[map.apricot$marker %in% new_marker,],
  maf = 0.05, heterozygosity = 0.9, Fis = 0.5,
  marker.callrate = 0.40, impute = TRUE,
  return = c("pheno.data", "geno.data", "map.data", "Kinv"),
  message = FALSE
))
gwas.data$pheno.data$binom <- rbinom(nrow(gwas.data$pheno.data), 1, 0.5)
gwas.data$pheno.data$binom_error <- rbinom(nrow(gwas.data$pheno.data), 2, 0.5)
gwas.data$pheno.data <<- gwas.data$pheno.data
####################################
test_that("test traps on gblup.asreml", {
  gwas.data_Kinv_Ind2 <- gwas.data$Kinv
  names(gwas.data_Kinv_Ind2) <- "Ind2"
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = c("Ind","Ind"),
      fixedf = "Lots",
      residual = "Lots",
      Kinv = gwas.data$Kinv,
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      randomf = "Ind",
      fixedf = "Lots",
      residual = "Lots",
      Kinv = gwas.data$Kinv,
      workspace = "2Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = as.matrix(gwas.data$pheno.data),
      resp = "Sucrose",
      gen = "Ind",
      Kinv = gwas.data$Kinv,
      cov = NULL,
      fixedf = "Lots",
      randomf = NULL,
      residual = "Lots",
      weights = NULL,
      family = "gaussian",
      dispersion = 1,
      total = NULL,
      workspace = "1Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      family = "binomial",
      gen = "Ind",
      fixedf = NULL,
      randomf = NULL,
      Kinv = gwas.data$Kinv,
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      fixedf = NULL,
      randomf = NULL,
      residual = "Lots",
      Kinv = gwas.data_Kinv_Ind2,
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      fixedf = "Lots",
      residual = "Lots",
      Kinv = list(gwas.data$Kinv$Ind[-1,]),
      workspace = "2Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      Kinv = list(gwas.data$Kinv$Ind[1:3,]),
      cov = NULL,
      fixedf = "Lots",
      randomf = NULL,
      residual = "Lots",
      weights = NULL,
      family = "gaussian",
      dispersion = 1,
      total = NULL,
      workspace = "1Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      fixedf = "Lots",
      residual = "Lots",
      Kinv = gwas.data$Kinv,
      weights = "Lots",
      family = "gaussian",
      workspace = "2Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      fixedf = "Lots",
      residual = "Lots",
      weights = "Glucose",
      Kinv = gwas.data$Kinv,
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "binom_error",
      total = NULL,
      gen = "Ind",
      Kinv = gwas.data$Kinv,
      family = "binomial",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      Kinv = gwas.data$Kinv,
      fixedf = "Lots",
      randomf = NULL,
      residual = c("Lots", "Years"),
      weights = NULL,
      family = "gaussian",
      dispersion = 1,
      total = NULL,
      workspace = "1Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = "Sucrose",
      gen = "Ind",
      Kinv = gwas.data$Kinv,
      cov = NULL,
      fixedf = "Lots",
      randomf = NULL,
      residual = "Lots",
      weights = c("Lots", "Years"),
      family = "gaussian",
      dispersion = 1,
      total = NULL,
      workspace = "1Gb",
      message = FALSE
    )
  )
  expect_error(
    gblup.asreml(
      pheno.data = gwas.data$pheno.data,
      resp = c("Sucrose", "Glucose"),
      gen = "Ind",
      Kinv = gwas.data$Kinv,
      cov = NULL,
      fixedf = "Lots",
      randomf = NULL,
      residual = "Lots",
      weights = NULL,
      family = "gaussian",
      dispersion = 1,
      total = NULL,
      workspace = "1Gb",
      message = FALSE
    )
  )
})
test_that("data matching in gblup.asreml", {
  expect_warning(
    gblup.data <<- pre.gblup(
      pheno.data = pheno.apricot, indiv = "Ind", resp = "Sucrose",
      geno.data = geno.apricot, map.data = map.apricot,
      maf = 0.05, heterozygosity = 0.9, Fis = 0.5,
      marker.callrate = 0.40, impute = TRUE, return = c("geno.data"),
      message = FALSE
    )
  )
  gblup.data$geno.data <- gblup.data$geno.data[-1, ]
  K <- ASRgenomics::G.matrix(gblup.data$geno.data)
  K <- ASRgenomics::G.tuneup(K$G, bend = TRUE)
  Kinv_tmp <<- ASRgenomics::G.inverse(K$Gb, sparseform = TRUE)
  Kinv_tmp <<- list(Ind = Kinv_tmp$Ginv.sparse)
  expect_error(
    gblupA <- gblup.asreml(
      pheno.data = gblup.data$pheno.data,
      resp = "Sucrose",
      fixed = "Years",
      random = "Years:Lots",
      gen = "Ind",
      residual = "Lots",
      Kinv = Kinv_tmp,
      message = TRUE
    )
  )
  gblup.data$pheno.data <- gblup.data$pheno.data[-(1:3), ]
  gblup.data$pheno.data <- droplevels(gblup.data$pheno.data)
  expect_no_error(
    gblupA <- gblup.asreml(
      pheno.data = gblup.data$pheno.data,
      resp = "Sucrose",
      fixed = "Years",
      random = "Years:Lots",
      gen = "Ind",
      residual = "Lots",
      Kinv = gblup.data$Kinv,
      message = TRUE
    )
  )
})
