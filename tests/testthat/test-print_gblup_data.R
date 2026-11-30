preA <<- suppressWarnings(pre.gblup(
  pheno.data = ASRgwas::pheno.apricot,
  indiv = "Ind",
  geno.data = ASRgwas::geno.apricot,
  map.data = ASRgwas::map.apricot,
  by.chrom = TRUE,
  pruning.thr = 0.95,
  return = c("geno.data", "Kinv", "pheno.data", "map.data")))
test_that("print gblup data works", {
  expect_output(
    print(
      preA
    )
  )
})
