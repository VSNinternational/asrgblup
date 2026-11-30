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
modSB <- ASRgblup::gblup.asreml(
   pheno.data = preSB$pheno.data,
   resp = "DGC_fasting",
   gen = "X.individual",
   Kinv = preSB$Kinv)
test_that("residuals gblup asreml works", {
  expect_vector(
    residuals(
      modSB
    )
  )
})
