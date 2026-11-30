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
preSB <<- suppressWarnings(pre.gblup( pheno.data = p,
                    indiv = "X.individual",
                    geno.data = ge,
                    blend = TRUE,
                    return = c("Kinv", "geno.data", "pheno.data")))
KINV <<- readRDS(test_path("testdata", "KINV.RDS"))
preA <<- suppressWarnings(pre.gblup(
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
modSB <- ASRgblup::gblup.asreml(
  pheno.data = preSB$pheno.data,
  resp = "DGC_fasting",
  gen = "X.individual",
  Kinv = preSB$Kinv)
test_that("fitted gblup asreml works", {
  expect_no_error(
    ASRgblup:::fitted.gblup.asreml(
      modA
    )
  )
  expect_no_warning(
    ASRgblup:::fitted.gblup.asreml(
      modSB
    )
  )
})
