preA <- suppressWarnings(pre.gblup(
  pheno.data = ASRgwas::pheno.apricot,
  indiv = "Ind",
  geno.data = ASRgwas::geno.apricot,
  map.data = ASRgwas::map.apricot,
  by.chrom = TRUE,
  pruning.thr = 0.95,
  return = c("geno.data", "Kinv", "pheno.data", "map.data")))
 modA <- ASRgblup::gblup.asreml(
   pheno.data = preA$pheno.data,
   resp = "Sucrose",
   gen = "Ind",
   Kinv = preA$Kinv)
test_that("print gblup asreml works", {
  expect_output(
    print(
      modA
    )
  )
})
