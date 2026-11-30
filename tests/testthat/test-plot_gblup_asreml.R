preA <<- suppressWarnings(pre.gblup(
  pheno.data = ASRgwas::pheno.apricot,
  indiv = "Ind",
  geno.data = geno.apricot,
  map.data = map.apricot,
  by.chrom = TRUE,
  pruning.thr = 0.95,
  return = c("geno.data", "Kinv", "pheno.data", "map.data")))
modA <<- ASRgblup::gblup.asreml(
  pheno.data = preA$pheno.data,
  resp = "Sucrose",
  gen = "Ind",
  Kinv = preA$Kinv)
test_that("plot gblup asreml works", {
  tmp_plot <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp_plot)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_type(
    plot(modA),
    "list"
  )
})
