# ASRgblup <img src="man/figures/logo.png" align="right" height="40" alt="ASRgblup logo" />

<!-- badges: start -->
[![R](https://img.shields.io/badge/R-%3E%3D%204.3.0-blue.svg)](https://www.r-project.org/)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![GitHub release](https://img.shields.io/github/v/release/VSNinternational/asrgblup?include_prereleases&sort=semver)](https://github.com/VSNinternational/asrgblup/releases)
<!-- badges: end -->

**Flexible Genomic-BLUP (GBLUP) models using ASReml-R**

## Description

`ASRgblup` is an R package designed to fit and evaluate Genomic Best Linear
Unbiased Prediction (GBLUP) models using the modelling flexibility available in
[**ASReml-R**](https://vsni.co.uk/software/asreml-r). This library assists with
preparing phenotypic data and genomic matrices and verifying that they are
adequate for GBLUP; fitting the animal model and reporting genomic estimated
breeding values (GEBVs); and, after the fit, estimating marker effects and
validating the model through cross-validation.

The models can include any number of covariates, fixed and/or random effects,
and heterogeneous error variances. Raw, replicated or adjusted (and weighted)
phenotypic data are accepted, and responses can follow a Gaussian or binomial
distribution.

Main features:

- Data preparation, quality control and genomic relationship matrix construction
  via `pre.gblup()`.
- Dataset auditing for user-built objects via `audit.gblup()`.
- GBLUP model fitting via `gblup.asreml()`, with support for multiple genomic
  terms (e.g. additive and dominant), Gaussian and binomial responses, and
  weights.
- Marker effect estimation (SNP-BLUP equivalent) from GEBVs via `meff.gblup()`.

Additional features (assessment and validation):

- Model summaries, residual diagnostic plots and the usual extractors via
  `summary()`, `plot()`, `coef()`, `fitted()` and `residuals()`.
- Cross-validation sampling (K-fold, repeated random sampling and leave-one-out)
  via `validate.sampling()`.
- Goodness-of-fit metrics (heritability, predictive ability, accuracy, RMSE,
  MAE, bias and mean PEV) for each validation scheme via `validate.model()`.

## Installation

You can install `ASRgblup` from [GitHub](https://github.com/) with:

``` r
# install.packages("remotes")
remotes::install_url("https://github.com/VSNinternational/asrgblup/releases/latest/download/ASRgblup_latest.tar.gz")
```

### Dependencies

`ASRgblup` depends on **R (>= 4.3.0)** and on the following packages:
`data.table`, `ggplot2`, `methods`,
[`ASRgenomics`](https://github.com/VSNinternational/asrgenomics/releases/latest/download/ASRgenomics_latest.tar.gz) (>= 1.1.5),
[`ASRtools`](https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz), and
[`ASRgwas`](https://github.com/VSNinternational/asrgwas/releases/latest/download/ASRgwas_latest.tar.gz).

> **Note on ASReml-R:** model fitting relies on
> [**asreml**](https://vsni.co.uk/software/asreml-r), a commercial package
> available from VSN International. A valid licence is required. Install it
> separately before using `gblup.asreml()` or `validate.model()`.

## Loading the package

Once installed, load the package as usual:

``` r
library(asreml)
library(ASRgblup)
```

A quick check that the package is ready:

``` r
?ASRgblup
ls("package:ASRgblup")
```

## Overview

`ASRgblup` organises the GBLUP workflow into four stages:

1. **Prepare** — quality-control and match phenotypic and genomic datasets, and build the genomic relationship matrix, with `pre.gblup()`.
2. **Fit** — fit the GBLUP animal model with `gblup.asreml()`.
3. **Predict** — estimate marker effects for genomic prediction of untested genotypes with `meff.gblup()`.
4. **Validate** — assess the predictive performance of the model with `validate.sampling()` and `validate.model()`.

The model fitted is

$$\mathbf{y} = \mathbf{1}\mu + \mathbf{X}\boldsymbol{\beta} + \mathbf{Z_1}\mathbf{u} + \mathbf{Z_2}\mathbf{a} + \mathbf{e}$$

where $\boldsymbol{\beta}$ are the fixed design effects, $\mathbf{u} \sim N(\mathbf{0}, \sigma^2_u\mathbf{I})$
the random design effects, $\mathbf{a} \sim N(\mathbf{0}, \sigma^2_A\mathbf{G_A})$
the additive genomic effects (breeding values) with $\mathbf{G_A}$ the genomic
relationship matrix (GRM), and $\mathbf{e}$ the residuals.

### 1. Input data

`ASRgblup` works with two main objects (and an optional map).

The **phenotypic data frame** `pheno.data` must contain at least one column
identifying the individuals (genotypes) and one numeric column with the response
variable. Additional fixed effects, random effects, covariates and weights can
be included as extra columns. Individuals can have one or several (replicated)
records.

The **genotype matrix** `geno.data` must be a numeric matrix with **individuals
on the rows** and **SNP markers on the columns**. Row names hold the individual
identifiers and column names hold the marker identifiers. Allele dosages are
encoded as **`0`**, **`1`**, and **`2`**, with **`NA`** for missing calls.
Alternatively, a genomic relationship matrix can be supplied directly via the
`K` argument of `pre.gblup()`.

The optional **genomic map** `map.data` is a `data.frame` with the marker names,
chromosomes and positions. If not provided, a dummy map is generated internally.

The examples below use the apple dataset from
[Kumar *et al.* (2015)](https://doi.org/10.1534/g3.115.021105) — 247 clones
evaluated for fruit quality traits and genotyped with 2,828 SNPs — shipped with
`ASRgenomics`, and the apricot dataset from
[Nsibi *et al.* (2020)](https://doi.org/10.1534/g3.120.401437) shipped with
`ASRgwas`.

``` r
# Example datasets from ASRgenomics and ASRgwas
data(pheno.apple, package = "ASRgenomics")   # phenotypic data frame (247 clones)
data(geno.apple, package = "ASRgenomics")    # genotype matrix (247 clones × 2,828 SNPs)
data(pheno.apricot, package = "ASRgwas")     # phenotypic data frame (replicated records)
data(geno.apricot, package = "ASRgwas")      # genotype matrix (60,991 SNPs)
data(map.apricot, package = "ASRgwas")       # genomic map
```

### 2. Preparing data with `pre.gblup()`

`pre.gblup()` is the data preparation step. It filters the marker matrix
(via `ASRgenomics::qc.filtering()`), obtains the genomic relationship matrix
**K** (VanRaden or Yang for additive; Vitezica or Su for dominant
relationships), runs diagnostics and tune-up on it, matches it against the
phenotypic data, and returns its inverse **Kinv** in sparse form, ready for
`gblup.asreml()`. If **Kinv** is ill-conditioned, blending with an identity
matrix is applied automatically.

``` r
# Simple run with default QC filters.
pre.apple <- pre.gblup(
  pheno.data = pheno.apple, indiv = "INDIV",
  geno.data  = geno.apple)
```

Additional quality-control filters and matrix options are passed via `...` to
`ASRgenomics`. Run `pre.gblup()` with no arguments to see the full list:

``` r
# List all accepted arguments.
pre.gblup()
```

A more complete call applying marker filtering and blending:

``` r
pre.apple <- pre.gblup(
  pheno.data = pheno.apple, indiv = "INDIV",
  geno.data  = geno.apple,
  # QC options forwarded to ASRgenomics
  maf = 0.05, marker.callrate = 0.90, ind.callrate = 0.90,
  heterozygosity = 0.90, Fis = 0.60,
  clean.diagonal = FALSE, clean.duplicate = FALSE,
  blend = TRUE, pblend = 0.05, impute = FALSE,
  return = c("pheno.data", "K", "Kinv", "geno.data"))

# Inspect returned objects
ls(pre.apple)

# Genomic relationship matrix and its inverse (sparse form)
pre.apple$K$INDIV[1:5, 1:5]
head(pre.apple$Kinv$INDIV)
```

`pre.gblup()` returns a named list with the components requested in `return`,
among `pheno.data`, `geno.data`, `map.data`, `K`, and `Kinv` (by default
`pheno.data` and `Kinv`).

Alternatively, `audit.gblup()` can be used when the user has already built the
required objects externally (e.g. an expanded **Kinv** including untested
individuals) and simply wants to verify that they are suitable for
`gblup.asreml()`:

``` r
audit.gblup(
  pheno.data = pre.apple$pheno.data, indiv = "INDIV", resp = "WT_HB",
  Kinv = pre.apple$Kinv, geno.data = pre.apple$geno.data)
```

### 3. Fitting GBLUP models with `gblup.asreml()`

`gblup.asreml()` is the main function of `ASRgblup`. It fits the animal model
in ASReml-R using the inverse of the genomic relationship matrix, and can
include covariates (`cov`), fixed (`fixedf`) and random (`randomf`) effects,
heterogeneous residuals (`residual`), weights (`weights`), and a binomial
response (`family = "binomial"`).

#### 3.a. Basic GBLUP model

``` r
gblupA <- gblup.asreml(
  pheno.data = pre.apple$pheno.data,
  resp       = "WT_HB",
  gen        = "INDIV",
  Kinv       = pre.apple$Kinv)

# Model call, ANOVA, variance components, heritability and GEBVs
summary(gblupA)

# Residual diagnostic plots
plot(gblupA)

# Full table of GEBVs
gblupA$gebv$`vm(INDIV, pre.apple$Kinv$INDIV)`
```

`gblup.asreml()` returns a list of class `gblup.asreml` with the components
`call`, `aov`, `gebv`, `heritability`, and `mod` (the full `asreml` object).
Each `gebv` data frame includes the estimates, standard errors, reliabilities,
and an `extrap` column indicating whether the GEBV comes from individuals with
phenotypic records or was extrapolated through genomic relationships.

#### 3.b. Replicated records and heterogeneous residuals

Raw or replicated data can be used directly. In the apricot dataset each
genotype was measured in (mostly) three lots, which are included as a fixed
effect and as the grouping factor for heterogeneous residual variances:

``` r
pre.apricot <- pre.gblup(
  pheno.data = pheno.apricot, indiv = "Ind",
  geno.data  = geno.apricot, map.data = map.apricot,
  method = "VanRaden",
  maf = 0.05, marker.callrate = 0.40, ind.callrate = 0.40,
  heterozygosity = 0.80, Fis = 0.98,
  blend = TRUE, pblend = 0.05, impute = TRUE,
  return = c("pheno.data", "geno.data", "Kinv"))

gblupApricot <- gblup.asreml(
  pheno.data = pre.apricot$pheno.data,
  resp       = "Sucrose",
  gen        = "Ind",
  fixedf     = "Lots",
  residual   = "Lots",
  Kinv       = pre.apricot$Kinv)

summary(gblupApricot)
```

#### 3.c. Additive and dominant effects

Several genomic terms can be fitted at once by passing a vector of factors to
`gen` and a named list of inverses to `Kinv`. Use the same QC parameters in
both `pre.gblup()` runs so that both matrices have the same dimensions.

``` r
pheno.apple$INDA <- pheno.apple$INDIV
pheno.apple$INDD <- pheno.apple$INDIV

# Additive (VanRaden) and dominant (Vitezica) matrices
pre.A <- pre.gblup(pheno.data = pheno.apple, indiv = "INDA",
  geno.data = geno.apple, method = "VanRaden",
  maf = 0.05, blend = TRUE, pblend = 0.05, impute = TRUE)
  
pre.D <- pre.gblup(pheno.data = pheno.apple, indiv = "INDD",
  geno.data = geno.apple, method = "Vitezica",
  maf = 0.05, blend = TRUE, pblend = 0.05, impute = TRUE)

Klist <- list(INDA = pre.A$Kinv$INDA, INDD = pre.D$Kinv$INDD)

gblupAD <- gblup.asreml(
  pheno.data = pre.A$pheno.data,
  resp       = "JUI_HB",
  gen        = c("INDA", "INDD"),
  Kinv       = Klist)

summary(gblupAD)
```

When adjusted means are used as the response instead of raw data, weights
(e.g. the inverse of their prediction error variances) can be supplied through
the `weights` argument to reduce the loss of information.

### 4. Predicting untested genotypes with `meff.gblup()`

GEBVs of untested genotypes can be obtained either by refitting the model with
an expanded **Kinv** (checked with `audit.gblup()`), or, without refitting, by
back-solving marker effects from the fitted GEBVs. `meff.gblup()` implements
the latter, producing results equivalent to a SNP-BLUP analysis:

``` r
gebvs <- gblupA$gebv$`vm(INDIV, pre.apple$Kinv$INDIV)`

marker_effects <- meff.gblup(
  effects.data = gebvs,
  gen          = "level",
  effect       = "solution",
  geno.data    = pre.apple$geno.data)

head(marker_effects)
```

The output reports the effect of each marker together with its minor allele
frequency, call rate and inbreeding (Fis). Multiplying a new marker matrix by
these effects provides the genomic predictions of untested individuals.

### 5. Cross-validation with `validate.sampling()` and `validate.model()`

`validate.sampling()` splits the phenotypic data into training and validation
sets using K-fold (`"kfold"`), repeated random sampling (`"rrs"`) or
leave-one-out (`"loocv"`). The `factor` argument ensures all records of a given
level (e.g. a genotype or family) always fall in the same set.

``` r
# 10 replicates of 5-fold cross-validation
sample.kfold <- validate.sampling(
  data   = pre.apple$pheno.data,
  type   = "kfold",
  factor = "INDIV",
  reps   = 10,
  folds  = 5,
  seed   = 123)

summary(sample.kfold)
```

`validate.model()` refits the `asreml` model on each training set and computes
the goodness-of-fit metrics on the validation sets: heritability (`h2`, if an
expression is given), predictive ability (`pa`), accuracy (`acc`), root mean
squared error (`rmse`), mean absolute error (`mae`), `bias`, and mean
prediction error variance (`mpev`).

``` r
metrics.kfold <- validate.model(
  mod          = gblupA$mod,
  object       = sample.kfold,
  heritability = ~V1/(V1 + V2))

summary(metrics.kfold)
```

The same workflow applies to the other schemes, for example a repeated random
sampling with 80% of the records in the training set:

``` r
sample.rrs <- validate.sampling(
  data = pre.apple$pheno.data, type = "rrs", factor = "INDIV",
  reps = 20, ptrain = 0.8, seed = 123)

metrics.rrs <- validate.model(
  mod = gblupA$mod, object = sample.rrs,
  heritability = ~V1/(V1 + V2))

summary(metrics.rrs)
```

## Bibliography

**Cullis B.R., Smith A.B. and Coombes N.E.** (2006). *On the design of early
generation variety trials with correlated data.* Journal of Agricultural,
Biological, and Environmental Statistics 11(4):381–393.
doi:[10.1198/108571106X154443](https://doi.org/10.1198/108571106X154443)

**Kumar S., Molloy C., Muñoz P., Daetwyler H., Chagné D. and Volz R.** (2015).
*Genome-enabled estimates of additive and nonadditive genetic variances and
prediction of apple phenotypes across environments.* G3 Genes, Genomes, Genetics
5(12):2711–2718.
doi:[10.1534/g3.115.021105](https://doi.org/10.1534/g3.115.021105)

**Nsibi M., Gouble B., Bureau S., Flutre T., Sauvage C., Audergon J.M., Regnard J.L.** (2020).
*Adoption and optimization of genomic selection to sustain breeding for Apricot fruit quality.*
G3 Genes, Genomes, Genetics 10(12):4513–4529.
doi:[10.1534/g3.120.401437](https://doi.org/10.1534/g3.120.401437)

**VanRaden P.M.** (2008). *Efficient methods to compute genomic predictions*. J Dairy Sci
91(11):4414–4423. doi:[10.3168/jds.2007-0980](https://doi.org/10.3168/jds.2007-0980)

**Vitezica Z.G., Varona L. and Legarra A.** (2013). *On the additive and dominant
variance and covariance of individuals within the genomic selection scope.*
Genetics 195(4):1223–1230.
doi:[10.1534/genetics.113.155176](https://doi.org/10.1534/genetics.113.155176)

## Citation

If you use `ASRgblup` in your research, please cite it as:

> Gezan, S.A., Galli, G., and Poupon, V. (2026). *ASRgblup: An R package to fit flexible GBLUP models*. Version 1.0.0. VSN International, Hemel Hempstead, United Kingdom.

A BibTeX entry can be obtained at any time from R with:

``` r
citation("ASRgblup")
```

## Contact

Maintained by the VSN International team. For questions, bug reports or
feature requests, please open an issue on GitHub or contact:

- **General support** — [support@vsni.co.uk](mailto:support@vsni.co.uk)

## License

`ASRgblup` is released under the [MIT License](LICENSE.md).
Copyright © 2024 VSN International.
