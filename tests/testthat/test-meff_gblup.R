p <- read.csv(
  test_path("testdata", "Sea_Bass_Pheno_Dup.csv"),
  header = TRUE,
  na.strings = 'NA'
)
head(p)
str(p)
p$X.individual <- as.factor(p$X.individual)
g <- read.csv(
  test_path("testdata", "Sea_Bass_SNPs.csv"),
  header = TRUE,
  na.strings = 'NA',
  sep = ";"
)
head(g)[1:10]
unique(unlist(g[2:1111]))
g[2:1111][g[2:1111] == 5] <- NA
ge <- g[, c(2:1111)]
ge <- data.matrix(ge)
row.names(ge) <- g$X.individual
str(ge)
ge[1:10, 1:10]
preSB <<- suppressWarnings(pre.gblup(
  pheno.data = p,
  indiv = "X.individual",
  geno.data = ge,
  blend = TRUE,
  return = c("Kinv", "geno.data", "pheno.data")
))
preA <<- suppressWarnings(pre.gblup(
  pheno.data = pheno.apricot,
  indiv = "Ind",
  geno.data = geno.apricot,
  map.data = map.apricot,
  by.chrom = TRUE,
  pruning.thr = 0.95,
  return = c("geno.data", "Kinv", "pheno.data", "map.data")
))
modA <- gblup.asreml(
  pheno.data = preA$pheno.data,
  resp = "Sucrose",
  gen = "Ind",
  Kinv = preA$Kinv
)
modSB <- gblup.asreml(
  pheno.data = preSB$pheno.data,
  resp = "DGC_fasting",
  gen = "X.individual",
  Kinv = preSB$Kinv
)
blupA <- read.csv(test_path("testdata", "blupA.csv"), header = TRUE)
test_that("meff gblup works", {
  ## OK
  expect_no_error(
    meff.gblup(
      effects.data = modA$gebv[[1]],
      gen = "level",
      effect = "solution",
      geno.data  = preA$geno.data
    )
  )
  ## Ok
  expect_no_message(
    meff.gblup(
      effects.data = modSB$gebv[[1]],
      gen = "level",
      effect = "solution",
      geno.data  = preSB$geno.data,
      message = FALSE
    )
  )
  colnames(blupA) <- c("level", "solution")
  levels <- intersect(blupA$level, rownames(preA$geno.data))
  blupA <- blupA[blupA$level %in% levels,]
  preA$geno.data <- preA$geno.data[levels,]
  ## blups and geno.data
  expect_no_error(
    meff.gblup(
      effects.data = blupA,
      gen = "level",
      effect = "solution",
      geno.data = preA$geno.data
    )
  )
 expect_no_error(
   meff.gblup(
     effects.data = blupA,
     gen = "level",
     effect = "solution",
     geno.data = preA$geno.data,
     metrics = FALSE
   )
 )
  ## message
  expect_no_error(
    meff.gblup(
      effects.data = blupA,
      gen = "level",
      effect = "solution",
      geno.data = preA$geno.data,
      message = FALSE
    )
  )
})
