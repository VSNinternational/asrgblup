test_that("pre GBLUP works", {
  expect_error(
    pre.gblup(
      pheno.data = pheno.apricot,
      indiv = "Ind")
  )
  expect_warning(
    expect_no_error(
     pre.gblup(
      pheno.data = ASRgwas::pheno.apricot,
      indiv = "Ind",
      geno.data = ASRgwas::geno.apricot,
      return = "geno.data")
  ))
  expect_warning(
    gblup.data <<- pre.gblup(
      pheno.data = ASRgwas::pheno.apricot,
      indiv = "Ind",
      geno.data = ASRgwas::geno.apricot,
      return = c("geno.data", "map.data", "K", "Kinv"))
  )
  expect_equal(
    length(gblup.data), 5
  )
  expect_warning(
    pre.gblup(
      pheno.data = ASRgwas::pheno.apricot,
      indiv = "Ind",
      K = gblup.data$K$Ind,
      return = c("Kinv"))
  )
  expect_no_error(
    pre.gblup()
  )
  expect_error(
    pre.gblup(
      pheno.data = ASRgwas::pheno.apricot, indiv = "Ind",
      geno.data = ASRgwas::geno.apricot,
      map.data = ASRgwas::map.apricot,
      maf = 0.05, marker.callrate = 0.40, pruning.thr = 0.95, by.chrom = TRUE,
      clean.diagonal = FALSE, impute = TRUE)
  )
  expect_warning(
    pre.gblup(
      pheno.data = ASRgwas::pheno.apricot, indiv = "Ind",
      geno.data = ASRgwas::geno.apricot,
      map.data = ASRgwas::map.apricot,
      maf = 0.05, marker.callrate = 0.40, pruning.thr = 0.95, by.chrom = TRUE,
      clean.diagonal = TRUE
    )
  )
  expect_error(
    pre.gblup(
      pheno.data = as.matrix(ASRgwas::pheno.apricot), indiv = "Ind",
      geno.data = ASRgwas::geno.apricot,
      map.data = ASRgwas::map.apricot,
      maf = 0.05, marker.callrate = 0.40, pruning.thr = 0.95, by.chrom = TRUE,
      clean.diagonal = TRUE
    )
  )
})
test_that("conditional removal works", {
  pheno.apricot1 <- ASRgwas::pheno.apricot
  geno.apricot1 <- ASRgwas::geno.apricot
  pheno.apricot1$Sucrose[1:10] <- NA
  expect_no_error(
    suppressWarnings(
      test_pre <- pre.gblup(
        pheno.data = pheno.apricot1,
        indiv = "Ind",
        geno.data = geno.apricot1,
        return = c("pheno.data", "geno.data")
      )
    )
  )
  expect_equal(
    nlevels(test_pre$pheno.data$Ind), (nlevels(pheno.apricot1$Ind) - 56)
  )
  expect_equal(
    nrow(test_pre$geno.data), nrow(geno.apricot1) -57 -1
  )
})
