p <- read.csv(test_path("testdata", "Sea_Bass_Pheno_Dup.csv"), header = TRUE,na.strings='NA')
head(p)
str(p)
p$X.individual <- as.factor(p$X.individual)
g <- read.csv(test_path("testdata", "Sea_Bass_SNPs.csv"), header = TRUE,na.strings='NA', sep = ";")
head(g)[1:10]
unique(unlist(g[2:1111]))
g[2:1111][g[2:1111] == 5] <- NA
ge <- g[, c(2:1111)]
ge <- data.matrix(ge)
row.names(ge) <- g$X.individual
str(ge)
ge[1:10, 1:10]
preSB <<- pre.gblup( pheno.data = p,
                     indiv = "X.individual",
                     geno.data = ge,
                     blend = TRUE,
                     return = c("Kinv", "geno.data", "pheno.data"))
KINV <<- readRDS(test_path("testdata", "KINV.RDS"))
suppressWarnings(
  preA <<- pre.gblup(
    pheno.data = ASRgwas::pheno.apricot,
    indiv = "Ind",
    geno.data = ASRgwas::geno.apricot,
    map.data = ASRgwas::map.apricot,
    by.chrom = TRUE,
    pruning.thr = 0.95,
    return = c("geno.data", "Kinv", "pheno.data", "map.data"))
)
test_that("audit GBLUP works", {
  ## Ok
  expect_error(
    audit.gblup(
      pheno.data = preSB$pheno.data,
      indiv = "X.individual",
      resp = "DGC_fasting",
      Kinv = preSB$Kinv,
      geno.data = preSB$geno.data
    )
  )
  ## pheno.data: Incorrect phenotypic dataframe
  expect_error(
    audit.gblup(
      pheno.data = preA$beno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = KINV,
      map.data = preA$map.apricot,
      geno.data = preA$geno.data,
      message = FALSE
    )
  )
  ## indiv:  Incorrect indiv column
  expect_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "ID",
      Kinv = KINV,
      map.data = preA$map.apricot,
      geno.data = preA$geno.data,
      message = FALSE
    )
  )
  ## resp: Incorrect response column
  expect_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucre",
      indiv = "Ind",
      Kinv = KINV,
      map.data = preA$map.apricot,
      geno.data = preA$geno.data,
      message = FALSE
    )
  )
  ## Kinv:  as a list
  expect_no_warning(
    expect_no_error(
      audit.gblup(
        pheno.data = preA$pheno.data,
        resp = "Sucrose",
        indiv = "Ind",
        Kinv = preA$Kinv,
      )
    )
  )
  ## Kinv:  as two list.
  expect_no_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = list(K = KINV, K2 = KINV),
      geno.data = preA$geno.data
    )
  )
  ## Kinv:  as two list.
  expect_no_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = KINV,
    )
  )
  ## map.data
  expect_no_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = KINV,
      map.data = preA$map.apricot,
    )
  )
  ## map.data names are not matching
  expect_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = KINV,
      map.data = ASRgwas::map.apricot,
      geno.data = preA$geno.data
    )
  )
  ## message
  expect_no_message(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      indiv = "Ind",
      Kinv = KINV,
      map.data = preA$map.apricot,
      message = FALSE
    )
  )
  expect_error(
    audit.gblup(
      pheno.data = preA$pheno.data,
      resp = "Sucrose",
      Kinv = KINV,
      geno.data = preA$geno.data
    )
  )
})
