# ==============================================================================
# Bivariate mixture twin model with unknown zygosity: sample size, kurtosis and
# varying ACE
# Author: Madelief Kuijper
# contact: m.i.kuijper@vu.nl
# ==============================================================================
# READ THIS FIRST
# ==============================================================================
#
# ------------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
# ------------------------------------------------------------------------------
# It is the bivariate counterpart of the univariate simulations. Two correlated
# phenotypes are simulated for MZ and DZ twin pairs under a known Cholesky ACE
# model, and each data set is analysed twice:
#
#   unknown zygosity  a two-component normal finite mixture model. Every pair
#                     contributes to both an MZ-shaped and a DZ-shaped
#                     likelihood, weighted by the mixing proportion pMZ.
#   known zygosity    the standard two-group bivariate ACE model of Maes'
#                     twoACEvc script, using the true zygosity labels.
#
# Saved per replication: standardised A, C and E for each of the two traits from
# both models, plus the genetic, shared and unique environmental correlations
# between the traits (rA, rC, rE) from both models. That is 18 numbers.
#
# Three blocks:
#
#   Block 1  sample size    6 conditions, from 5000 down to 100 MZ pairs
#                           (and the same number of DZ pairs)
#   Block 2  kurtosis      11 conditions, kurtosis imposed on the twin
#                           difference of trait A at 250 MZ + 250 DZ pairs
#   Block 3  varying ACE   13 conditions, different true ACE values for the two
#                           traits at 250 MZ + 250 DZ pairs
#
# ------------------------------------------------------------------------------
# HOW TO RUN
# ------------------------------------------------------------------------------
# 1. Edit the CONFIGURATION block (OUT_DIR, N_REP, EXTRA_TRIES).
# 2. Run the sections in order. Section 1 defines the functions all three blocks
#    need, including the label and value helpers taken from Maes' miFunctions.
# 3. Each block is independent after that and can be run on its own.
#
# RUNTIME: block 1 alone is 6 conditions x N_REP replications x 2 bivariate
# models with mxTryHard(25), and its largest condition has 10,000 pairs. This is
# days of compute. Set N_REP to a small number for a test run first, and
# consider running one block, or even one condition, per R session.
#
# ------------------------------------------------------------------------------
# OUTPUT (written to OUT_DIR)
# ------------------------------------------------------------------------------
#   probMZ_N_bi_260217 / probDZ_N_bi_260217      per-pair posteriors, block 1
#   data_N_bi_260217                             replication-level results
#   simulation_N<n>_bi_nov24.csv                 one file per sample size
#   matrixN_bi_nov24                             summary, block 1
#   probMZ_kurt_bi_nov24 / probDZ_kurt_bi_nov24  per-pair posteriors, block 2
#   data_kurt_bi_nov24                           replication-level results
#   simulation_c<k>_bi_nov24.csv                 one file per kurtosis value
#   matrixkurt_bi_nov24 / matrixdifkurt_bi_nov24 summaries, block 2
#   probMZ_ACE_bi_260209.rds / probDZ_ACE_bi_260209.rds
#   data_ACE_bi_260209.rds                       replication-level results
#   matrixACE_bi_nov24.txt                       summary, block 3
#   BI_ACE_overview_by_condition.pdf             final figure
#
# ------------------------------------------------------------------------------
# SOURCES OF THE MODEL CODE
# ------------------------------------------------------------------------------
# The bivariate ACE model and the label and value helper functions come from
# Hermine Maes' course material:
#   twoACEvc:     https://static1.squarespace.com/static/58b2481a9f7456906a3b9600/t/5bd10719eef1a18f8a4e98b5/1540425500219/twoACEvc.pdf
#   miFunctions:  https://static1.squarespace.com/static/58b2481a9f7456906a3b9600/t/5a8d1941ec212d14535a3fab/1519196481368/miFunctions.pdf
#
# ------------------------------------------------------------------------------
# REFERENCES
# ------------------------------------------------------------------------------
# Model
#   Neale, M. C. (2003). A finite mixture distribution model for data collected
#     from twins. Twin Research, 6(3), 235-239.
#     https://doi.org/10.1375/136905203765693898
#   Benyamin, B., Deary, I. J., & Visscher, P. M. (2006). Precision and bias of
#     a normal finite mixture distribution model to analyze twin data when
#     zygosity is unknown. Behavior Genetics, 36(6), 935-946.
#     https://doi.org/10.1007/s10519-006-9086-3
#     (source of the kurtosis transformation used in block 2)
#   Neale, M. C., & Maes, H. H. M. (2004). Methodology for Genetic Studies of
#     Twins and Families. Dordrecht: Kluwer. (Cholesky ACE decomposition and the
#     genetic and environmental correlations rA, rC, rE)
#   Cornish, E. A., & Fisher, R. A. (1938). Moments and cumulants in the
#     specification of distributions. Revue de l'Institut International de
#     Statistique, 5(4), 307-320. (the expansion behind Kurtfun)
#
# Software
#   Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
#     Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., &
#     Boker, S. M. (2016). OpenMx 2.0: Extended structural equation and
#     statistical modeling. Psychometrika, 81(2), 535-549.
#     https://doi.org/10.1007/s11336-014-9435-8
#   Venables, W. N., & Ripley, B. D. (2002). Modern Applied Statistics with S
#     (4th ed.). New York: Springer. (MASS::mvrnorm, used to simulate the data)
#   Wickham, H., et al. (2019). Welcome to the tidyverse. Journal of Open Source
#     Software, 4(43), 1686. (dplyr, tidyr, ggplot2, purrr, stringr, tibble)
#
# Associated manuscript
#   Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the
#   Normal Finite-Mixture-Distribution Twin Model.
#   Preprint: https://doi.org/10.31234/osf.io/rkxgp_v1
#   Correspondence: Bruno Sauce (b.sauce@vu.nl)
#
# Requirements: R >= 4.0, OpenMx >= 2.19, plus the packages loaded below.
# ==============================================================================


# ==============================================================================
# START OF SCRIPT
# ==============================================================================


# ------------------------------------------------------------------------------
# 0. SETUP
# ------------------------------------------------------------------------------

rm(list = ls(all = TRUE))

library(OpenMx)
library(psych)
library(mvtnorm)
library(MASS)
library(moments)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(janitor)
library(purrr)
library(rcompanion)
library(tibble)

# ---- CONFIGURATION -----------------------------------------------------------

# Working directory. All output of this script is written here.
OUT_DIR <-#own wd

# Replications per condition. Original: 1000.
N_REP <- 1000

# Retries per model fit. Original: 25.
EXTRA_TRIES <- 25

# Sample sizes for block 1: number of MZ pairs, with the same number of DZ
# pairs, so the total is twice this.
NLIST <- c(5000, 2500, 1000, 500, 250, 100)

setwd(OUT_DIR)
set.seed(2222)

# ---- end configuration -------------------------------------------------------


# ------------------------------------------------------------------------------
# 1. FUNCTIONS
# ------------------------------------------------------------------------------

# ---- Kurtosis ----------------------------------------------------------------

# Introduce kurtosis into any (normal) distribution, following Benyamin et al.
# (2006). This transformation is a Cornish-Fisher expansion.
#   x is the individual value from the normal distribution to be transformed
#   c is the coefficient for the desired degree of kurtosis; the kurtosis that
#     it implies depends on the value of c and is not equal to c
Kurtfun <- function(x, c) {
  y <- x + (c / 24) * (x^3 - 3 * x)
  return(y)
}

# Map transformed twin difference scores back onto the individual twin scores
# (Benyamin et al., 2006). Because the kurtosis is imposed on the twin
# difference rather than on the twin scores themselves, the new kurtotic
# differences have to be translated back into scores for twin 1 and twin 2.
#   y  is twin 1 or twin 2
#   D  is the original twin difference score
#   DT is the new twin difference score to base the back transformation on, so
#      here the kurtotic difference produced by Kurtfun
# Modified from Benyamin et al. (2006): guards for D == 0 and for NA are added
# to avoid division errors. The original formula is simply yT = y * DT / D.
twinT <- function(y, D, DT) {
  out <- numeric(length(y))

  # case 1: D is nonzero, so the ratio is safe to compute
  idx_ok <- !is.na(D) & D != 0
  out[idx_ok] <- y[idx_ok] * (DT[idx_ok] / D[idx_ok])

  # case 2: D == 0, and with Kurtfun that means DT == 0 too, so define the
  # result as 0
  idx_zero <- !is.na(D) & D == 0
  out[idx_zero] <- 0

  # case 3: D is NA, so the result is NA
  idx_na <- is.na(D)
  out[idx_na] <- NA

  out
}

# ---- Data simulation ---------------------------------------------------------

# Simulate twin data under an ACE model, univariate or bivariate. Only the
# bivariate branch is used in this script.
#   Nmz, Ndz          number of MZ and DZ pairs
#   A1, C1, E1        variance components of phenotype 1
#   A2, C2, E2        variance components of phenotype 2 (bivariate only)
#   rA, rC, rE        cross-phenotype correlations (bivariate only)
#   univariate        TRUE for one phenotype, FALSE for two
# The bivariate branch returns columns phA1, phB1, phA2, phB2 and zygosity,
# where A and B are the two traits and 1 and 2 are the two twins.
simACE <- function(Nmz, Ndz,
                   A1, C1, E1,
                   A2 = NULL, C2 = NULL, E2 = NULL,
                   rA = NULL, rC = NULL, rE = NULL,
                   univariate = FALSE) {

  if (univariate) {

    # ---- univariate ACE ------------------------------------------------------
    var_total <- A1 + C1 + E1
    a <- sqrt(A1)
    c <- sqrt(C1)
    e <- sqrt(E1)

    # Variance components
    SA  <- a^2
    SC  <- c^2
    SE  <- e^2
    SPh <- SA + SC + SE

    # Covariances
    cov_MZ <- SA + SC
    cov_DZ <- 0.5 * SA + SC

    # Twin covariance matrices
    SMZ <- matrix(base::c(SPh,    cov_MZ,
                          cov_MZ, SPh), nrow = 2)
    SDZ <- matrix(base::c(SPh,    cov_DZ,
                          cov_DZ, SPh), nrow = 2)

    # Simulate data
    mph   <- base::c(0, 0)
    mzdat <- MASS::mvrnorm(Nmz, mu = mph, Sigma = SMZ)
    dzdat <- MASS::mvrnorm(Ndz, mu = mph, Sigma = SDZ)

    mz_df <- data.frame(var_T1 = mzdat[, 1], var_T2 = mzdat[, 2], zygosity = "MZ")
    dz_df <- data.frame(var_T1 = dzdat[, 1], var_T2 = dzdat[, 2], zygosity = "DZ")
    dat   <- rbind(mz_df, dz_df)

    return(as.data.frame(dat))

  } else {

    # ---- bivariate ACE -------------------------------------------------------
    if (is.null(A2) | is.null(C2) | is.null(E2) |
        is.null(rA) | is.null(rC) | is.null(rE)) {
      stop("For bivariate model, A2, C2, E2, rA, rC, and rE must be specified.")
    }

    RA <- matrix(base::c(1, rA, rA, 1), 2)
    RC <- matrix(base::c(1, rC, rC, 1), 2)
    RE <- matrix(base::c(1, rE, rE, 1), 2)
    RD <- matrix(0, 2, 2)

    a <- diag(sqrt(base::c(A1, A2)))
    c <- diag(sqrt(base::c(C1, C2)))
    e <- diag(sqrt(base::c(E1, E2)))
    d <- diag(base::c(0, 0))

    SA <- a %*% RA %*% t(a)
    SC <- c %*% RC %*% t(c)
    SE <- e %*% RE %*% t(e)
    SD <- d %*% RD %*% t(d)

    SPh <- SA + SC + SD + SE

    SMZ <- SDZ <- matrix(0, 4, 4)
    SMZ[1:2, 1:2] <- SDZ[1:2, 1:2] <- SPh
    SMZ[3:4, 3:4] <- SDZ[3:4, 3:4] <- SPh
    SMZ[1:2, 3:4] <- SMZ[3:4, 1:2] <- SA + SC + SD
    SDZ[1:2, 3:4] <- SDZ[3:4, 1:2] <- 0.5 * SA + SC + 0.25 * SD

    sph <- diag(4)
    mph <- rep(0, 4)
    SMZ <- sph %*% SMZ %*% sph
    SDZ <- sph %*% SDZ %*% sph

    mzdat <- MASS::mvrnorm(Nmz, mu = mph, Sigma = SMZ)
    dzdat <- MASS::mvrnorm(Ndz, mu = mph, Sigma = SDZ)

    # Build as data.frame to preserve types
    dat <- rbind(
      data.frame(phA1 = mzdat[, 1], phB1 = mzdat[, 2],
                 phA2 = mzdat[, 3], phB2 = mzdat[, 4], zygosity = "MZ"),
      data.frame(phA1 = dzdat[, 1], phB1 = dzdat[, 2],
                 phA2 = dzdat[, 3], phB2 = dzdat[, 4], zygosity = "DZ")
    )

    return(as.data.frame(dat))
  }
}

# Quick visual check that the simulated data look sensible:
# dat_bi <- simACE(Nmz = 250, Ndz = 250, A1 = .5, A2 = .5, C1 = .25, C2 = .25,
#                  E1 = .25, E2 = .25, rA = .7, rC = .7, rE = .7,
#                  univariate = FALSE)

# ---- Label helpers from Maes' miFunctions ------------------------------------
# These build the parameter label vectors that the known-zygosity model uses,
# for example labLower("VA", 2) gives VA11, VA21, VA22.

labLower  <- function(lab, nv) { paste(lab, rev(nv + 1 - sequence(1:nv)), rep(1:nv, nv:1), sep = "") }
labSdiag  <- function(lab, nv) { paste(lab, rev(nv + 1 - sequence(1:(nv - 1))), rep(1:(nv - 1), (nv - 1):1), sep = "") }
labOdiag  <- function(lab, nv) { paste(lab, c(rev(nv + 1 - sequence(1:(nv - 1))), rep(1:(nv - 1), (nv - 1):1)), c(rep(1:(nv - 1), (nv - 1):1), rev(nv + 1 - sequence(1:(nv - 1)))), sep = "") }
labFullSq <- function(lab, nv) { paste(lab, 1:nv, rep(1:nv, each = nv), sep = "") }
labDiag   <- function(lab, nv) { paste(lab, 1:nv, 1:nv, sep = "") }
labSymm   <- function(lab, nv) { paste(lab, rev(nv + 1 - sequence(1:nv)), rep(1:nv, nv:1), sep = "") }
labFull   <- function(lab, nr, nc) { paste(lab, 1:nr, rep(1:nc, each = nr), sep = "") }
labFullR  <- function(lab, nr, nc) { paste(lab, rep(1:nr, each = nc), 1:nc, sep = "") }
labVect   <- function(lab, nv) { paste(lab, 1:nv, sep = "") }
labVars   <- function(lab, vars) { paste(lab, vars, sep = "") }
labTh     <- function(lab, vars, nth) { paste(paste("t", 1:nth, lab, sep = ""), rep(vars, each = nth), sep = "") }

# ---- Value helpers from Maes' miFunctions ------------------------------------
# These build the start value matrices.

valDiag <- function(valD, dim) {
  valF <- diag(valD, dim, dim)   # values for diagonal of covariance matrix
  valF
}

valDiagO <- function(valD, valOD, dim) {
  valF <- diag(valD, dim, dim)             # values for diagonal
  valF[lower.tri(valF)] <- valOD           # values below the diagonal
  valF[upper.tri(valF)] <- valOD           # values above the diagonal
  valF
}

valDiagLU <- function(valD, valLD, valUD, dim) {
  valF <- diag(valD, dim, dim)             # values for diagonal
  valF[lower.tri(valF)] <- valLD           # values below the diagonal
  valF[upper.tri(valF)] <- valUD           # values above the diagonal
  valF
}


# ==============================================================================
# 2. BLOCK 1: SAMPLE SIZE
# ==============================================================================
# Equal numbers of MZ and DZ pairs, A = .50, C = .25, E = .25 for both traits,
# rA = rC = rE = .70, no kurtosis. NLIST holds the number of MZ pairs; the total
# number of pairs is twice that.
# ==============================================================================

# Variables saved per replication: standardised components for trait 1, then
# trait 2, then the three cross-trait correlations, each from both models.
columns <- c("A1 unknown", "C1 unknown", "E1 unknown",
             "A1 known",   "C1 known",   "E1 known",
             "A2 unknown", "C2 unknown", "E2 unknown",
             "A2 known",   "C2 known",   "E2 known",
             "rA unknown", "rC unknown", "rE unknown",
             "rA known",   "rC known",   "rE known")

# One row per replication, one column per saved variable.
TestdfN <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(TestdfN) <- columns

# Storage for the per-condition data frames and the posterior probabilities.
TestN  <- list()
likMZN <- list()
likDZN <- list()

Nlist <- NLIST

for (j in Nlist) {
  for (i in 1:nrow(TestdfN)) {

    start_time <- Sys.time()

    # ---- simulate ------------------------------------------------------------
    dat <- simACE(Nmz = j, Ndz = j,
                  A1 = .5, A2 = .5, C1 = .25, C2 = .25, E1 = .25, E2 = .25,
                  rA = .7, rC = .7, rE = .7, univariate = FALSE)

    # the known-zygosity model below expects (0 = MZ, 1 = DZ) and drop the
    # character column, which OpenMx does not accept in raw data.
    dat$zyg      <- ifelse(dat$zygosity == "MZ", 0, 1)
    dat$zygosity <- NULL

    nv  <- 2        # number of variables
    ntv <- nv * 2   # number of total variables
    selVars <- c("phA1", "phB1", "phA2", "phB2")

    # ---- unknown zygosity: mixture model -------------------------------------
    # The two submodels are called MZcorrect and DZcorrect because the
    # specification derives from Neale's (2003) zygosity misclassification
    # script. Here both receive the full sample and pMZ decides how much weight
    # each carries:
    #   L_i = pMZ * L(y_i | MZ covariance) + (1 - pMZ) * L(y_i | DZ covariance)
    # mxFitFunctionML(vector = TRUE) returns the per-row likelihoods that this
    # mixture needs.
    twinACEModel2 <- mxModel(
      "twinACE2",

      # Proportion of MZ pairs in the sample; free = TRUE means it is estimated.
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      # Expected mean vector: one mean per trait, equated over the two twins.
      mxMatrix("Full", nrow = 1, ncol = 4, free = TRUE, values = c(0, 0, 0, 0),
               labels = c("m1", "m2", "m1", "m2"), name = "expMean"),

      # Matrices X, Y and Z hold the a, c and e Cholesky path coefficients.
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.6, .0, .4), label = c("a11", "a21", "a22"), name = "X"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.5, .0, .3), label = c("c11", "c21", "c22"), name = "Y"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.8, 0, .8),  label = c("e11", "e21", "e22"), name = "Z"),

      # A, C and E variance component matrices.
      mxAlgebra(X %*% t(X), name = "A"),
      mxAlgebra(Y %*% t(Y), name = "C"),
      mxAlgebra(Z %*% t(Z), name = "E"),

      # Expected covariance matrix for MZ twins.
      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      # Expected covariance matrix for DZ twins.
      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovMZ", "twinACE2.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovDZ", "twinACE2.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE2.pMZmat * MZcorrect.fitfunction +
                             twinACE2.pDZmat * DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit2 <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)

    Au11 <- twinACEFit2$A$result[1, 1]
    Au12 <- twinACEFit2$A$result[1, 2]
    Au22 <- twinACEFit2$A$result[2, 2]
    Cu11 <- twinACEFit2$C$result[1, 1]
    Cu12 <- twinACEFit2$C$result[1, 2]
    Cu22 <- twinACEFit2$C$result[2, 2]
    Eu11 <- twinACEFit2$E$result[1, 1]
    Eu12 <- twinACEFit2$E$result[1, 2]
    Eu22 <- twinACEFit2$E$result[2, 2]

    totu1 <- Au11 + Cu11 + Eu11
    totu2 <- Au22 + Cu22 + Eu22

    # Standardised components per trait.
    AuS11 <- Au11 / totu1
    CuS11 <- Cu11 / totu1
    EuS11 <- Eu11 / totu1
    AuS22 <- Au22 / totu2
    CuS22 <- Cu22 / totu2
    EuS22 <- Eu22 / totu2

    # Cross-trait correlations rA, rC and rE.
    AuS12 <- Au12 / sqrt(Au11 * Au22)
    CuS12 <- Cu12 / sqrt(Cu11 * Cu22)
    EuS12 <- Eu12 / sqrt(Eu11 * Eu22)

    # ---- posterior probability of MZ / DZ membership per pair ----------------
    lldz_ <- twinACEFit2$output$algebras$DZcorrect.fitfunction   # lldz
    llmz_ <- twinACEFit2$output$algebras$MZcorrect.fitfunction   # llmz

    pmix <- as.numeric(twinACEFit2$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
    postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

    likMZN <- append(likMZN, list(postpmz_))
    likDZN <- append(likDZN, list(postpdz_))

    # ---- known zygosity: standard bivariate ACE model ------------------------
    # Select data for analysis.
    mzData <- subset(dat, zyg == 0, selVars)
    dzData <- subset(dat, zyg == 1, selVars)

    vars <- c("phA", "phB")   # list of variable names
    nv   <- 2                 # number of variables
    ntv  <- nv * 2            # number of total variables
    selVars <- paste(vars, c(rep(1, nv), rep(2, nv)), sep = "")

    # Start values.
    svMe <- c(0, 0)   # means
    svPa <- .5        # path coefficient a
    svPc <- .25       # path coefficient c
    svPe <- .25       # path coefficient e
    vars <- c("phA", "phB")

    # ---- PREPARE MODEL ----
    # Expected means.
    meanG <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                      values = svMe, labels = labVars("mean", vars), name = "meanG")

    # Variance components.
    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPa, nv), lbound = .001, ubound = .99999,
                     label = labLower("VA", nv), name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPc, nv), lbound = .001, ubound = .99999,
                     label = labLower("VC", nv), name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPe, nv), lbound = .001, ubound = .99999,
                     label = labLower("VE", nv), name = "VE")

    # Expected variance / covariance matrices for MZ and DZ twins.
    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    # Data objects for the two groups.
    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    # Expectation objects for the two groups.
    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meanG",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meanG",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    # Model objects for the two groups.
    pars    <- list(meanG, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    # Standardisation.
    matI  <- mxMatrix(type = "Iden", nrow = nv, ncol = nv, name = "I")
    invSD <- mxAlgebra(expression = solve(sqrt(I * V)), name = "iSD")

    # Genetic and environmental correlations.
    corA <- mxAlgebra(expression = solve(sqrt(I * VA)) %&% VA, name = "rA")   # cov2cor()
    corC <- mxAlgebra(expression = solve(sqrt(I * VC)) %&% VC, name = "rC")
    corE <- mxAlgebra(expression = solve(sqrt(I * VE)) %&% VE, name = "rE")

    # Unstandardised and standardised variance components.
    rowUS <- rep("US", nv)
    colUS <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estUS <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "US", dimnames = list(rowUS, colUS))

    # Confidence intervals. Not computed here: mxTryHard is called without
    # intervals = TRUE, so this request costs nothing.
    odd   <- seq(1 + 3*nv, 2*3*nv, nv)
    even  <- seq(2 + 3*nv, 2*3*nv, nv)
    ciACE <- mxCI(c("US[1,odd]", "US[2,odd]", "US[2,even]"))

    calc     <- list(matI, invSD, corA, corC, corE, estUS, ciACE)
    modelACE <- mxModel("twoACEvc", pars, modelMZ, modelDZ, multi, calc)

    # ---- RUN MODEL ----
    twinACEFit1 <- mxTryHard(modelACE, extraTries = EXTRA_TRIES)
    sumACE      <- summary(twinACEFit1)

    twinACEFit1$output

    # Free parameters in order: mean, mean, then VA, VC and VE lower triangles.
    Ak11 <- as.numeric(twinACEFit1$output$estimate[3])
    Ak12 <- as.numeric(twinACEFit1$output$estimate[4])
    Ak22 <- as.numeric(twinACEFit1$output$estimate[5])

    Ck11 <- as.numeric(twinACEFit1$output$estimate[6])
    Ck12 <- as.numeric(twinACEFit1$output$estimate[7])
    Ck22 <- as.numeric(twinACEFit1$output$estimate[8])

    Ek11 <- as.numeric(twinACEFit1$output$estimate[9])
    Ek12 <- as.numeric(twinACEFit1$output$estimate[10])
    Ek22 <- as.numeric(twinACEFit1$output$estimate[11])

    totk1 <- Ak11 + Ck11 + Ek11
    totk2 <- Ak22 + Ck22 + Ek22

    AkS11 <- Ak11 / totk1
    CkS11 <- Ck11 / totk1
    EkS11 <- Ek11 / totk1

    AkS22 <- Ak22 / totk2
    CkS22 <- Ck22 / totk2
    EkS22 <- Ek22 / totk2

    AkS12 <- Ak12 / sqrt(Ak11 * Ak22)
    CkS12 <- Ck12 / sqrt(Ck11 * Ck22)
    EkS12 <- Ek12 / sqrt(Ek11 * Ek22)

    # ---- store this replication ---------------------------------------------
    TestdfN[i, ] <- c(AuS11, CuS11, EuS11, AkS11, CkS11, EkS11,
                      AuS22, CuS22, EuS22, AkS22, CkS22, EkS22,
                      AuS12, CuS12, EuS12, AkS12, CkS12, EkS12)

    print(j)
    print(i)
    end_time <- Sys.time()
    print(end_time - start_time)
  }
  TestN <- append(TestN, list(TestdfN))
}

# ---- Save block 1 ------------------------------------------------------------

saveRDS(likMZN, file = "probMZ_N_bi_260217")
saveRDS(likDZN, file = "probDZ_N_bi_260217")
saveRDS(TestN,  file = "data_N_bi_260217")

# Mean and SD of every column, per condition.
meansN <- sapply(TestN, function(x) apply(x, 2, mean))
sdsN   <- sapply(TestN, function(x) apply(x, 2, sd))
sdsN   <- t(sdsN)
meansN <- t(meansN)
colnames(sdsN)   <- paste0(colnames(sdsN),   " SD")
colnames(meansN) <- paste0(colnames(meansN), " means")
matrixN <- cbind(meansN, sdsN)
rownames(matrixN) <- paste0("N ", 2 * Nlist)   # total number of PAIRS

# Write one file per condition, and keep a copy of each matrix in the workspace.
# Note: the file name uses Nlist[i] while the object name uses 2 * Nlist[i].
for (i in seq_along(TestN)) {
  mat_df    <- data.frame(TestN[[i]])
  file_name <- paste0("simulation_", "N", 2*Nlist[i], "_bi_nov24.csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- TestN[[i]]
  obj_name <- paste0("simulation_", "N", 2 * Nlist[i])
  assign(obj_name, mat_obj)
}

write.table(matrixN, "matrixN_bi_nov24", row.names = TRUE, col.names = TRUE)

matrixN_df <- read.table("matrixN_bi_nov24",
                         header    = TRUE,   # because col.names = TRUE was used
                         row.names = 1)      # because row.names = TRUE was used


# ---- Block 1 histograms ------------------------------------------------------

# All 18 columns of every condition, in one window per condition.
par(mfrow = c(3, 6))

for (i in seq_along(TestN)) {

  df <- TestN[[i]]

  for (col_name in names(df)) {
    hist(df[[col_name]],
         main = paste("Histogram of", col_name, "in Dataframe", i),
         xlab = col_name, ylab = "Frequency",
         col = "lightblue", border = "black")
  }
}

# The same, with the sample size in the title. df_labels is 2 * Nlist, i.e. the
# total number of pairs per condition.
par(mfrow = c(3, 6))

df_labels <- c("N10000", "N5000", "N2000", "N1000", "N500", "N200")

for (i in seq_along(TestN)) {

  df       <- TestN[[i]]
  df_label <- df_labels[i]

  for (col_name in names(df)) {
    hist(df[[col_name]],
         main = paste(df_label, "-", col_name),
         xlab = col_name, ylab = "Frequency",
         col = "lightblue", border = "black")
  }

  # New window for the next condition.
  if (i < length(TestN)) {
    dev.new()
    par(mfrow = c(3, 6))
  }
}

par(mfrow = c(1, 1))


# ==============================================================================
# 3. BLOCK 2: KURTOSIS
# ==============================================================================
# 250 MZ + 250 DZ pairs throughout, A = C = E as before, rA = rC = rE = .70.
# Kurtosis is imposed on the within-pair difference score of trait A (phA1
# minus phA2) following Benyamin et al. (2006), and the trait-A twin scores are
# rescaled back from the modified difference. Trait B is left untouched.
# c is the transformation parameter, not the realised excess kurtosis.
# for a more extensive investiagtion of the role of kurtosis look at script "bi_kurt_clean"
# ==============================================================================

# list of different c values
clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)

columns <- c("A1 unknown", "C1 unknown", "E1 unknown",
             "A1 known",   "C1 known",   "E1 known",
             "A2 unknown", "C2 unknown", "E2 unknown",
             "A2 known",   "C2 known",   "E2 known",
             "rA unknown", "rC unknown", "rE unknown",
             "rA known",   "rC known",   "rE known")

Testdfkurt <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfkurt) <- columns

Testkurt  <- list()
likMZkurt <- list()
likDZkurt <- list()

for (j in clist) {
  for (i in 1:nrow(Testdfkurt)) {

    start_time <- Sys.time()

    # ---- simulate ----------------------------------------------------------
    dat <- simACE(Nmz = 250, Ndz = 250,
                  A1 = .5, A2 = .5, C1 = .25, C2 = .25, E1 = .25, E2 = .25,
                  rA = .7, rC = .7, rE = .7, univariate = FALSE)

    dat$zyg      <- ifelse(dat$zygosity == "MZ", 0, 1)
    dat$zygosity <- NULL

    nv  <- 2
    ntv <- nv * 2
    selVars <- c("phA1", "phB1", "phA2", "phB2")

    # ---- impose kurtosis on the twin difference of trait A ------------------
    zyg    <- dat$zyg
    Tdiff  <- dat$phA1 - dat$phA2
    TdiffT <- Kurtfun(Tdiff, j)
    phA1   <- twinT(dat$phA1, Tdiff, TdiffT)
    phA2   <- twinT(dat$phA2, Tdiff, TdiffT)
    phB1   <- dat$phB1
    phB2   <- dat$phB2

    dat <- as.data.frame(cbind(phA1, phB1, phA2, phB2, zyg))

    # ---- unknown zygosity: mixture model ------------------------------------
    twinACEModel2 <- mxModel(
      "twinACE2",

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      mxMatrix("Full", nrow = 1, ncol = 4, free = TRUE, values = c(0, 0, 0, 0),
               labels = c("m1", "m2", "m1", "m2"), name = "expMean"),

      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.6, .0, .4), label = c("a11", "a21", "a22"), name = "X"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.5, .0, .3), label = c("c11", "c21", "c22"), name = "Y"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.8, 0, .8),  label = c("e11", "e21", "e22"), name = "Z"),

      mxAlgebra(X %*% t(X), name = "A"),
      mxAlgebra(Y %*% t(Y), name = "C"),
      mxAlgebra(Z %*% t(Z), name = "E"),

      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovMZ", "twinACE2.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovDZ", "twinACE2.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE2.pMZmat * MZcorrect.fitfunction +
                             twinACE2.pDZmat * DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit2 <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)

    Au11 <- twinACEFit2$A$result[1, 1]
    Au12 <- twinACEFit2$A$result[1, 2]
    Au22 <- twinACEFit2$A$result[2, 2]
    Cu11 <- twinACEFit2$C$result[1, 1]
    Cu12 <- twinACEFit2$C$result[1, 2]
    Cu22 <- twinACEFit2$C$result[2, 2]
    Eu11 <- twinACEFit2$E$result[1, 1]
    Eu12 <- twinACEFit2$E$result[1, 2]
    Eu22 <- twinACEFit2$E$result[2, 2]

    totu1 <- Au11 + Cu11 + Eu11
    totu2 <- Au22 + Cu22 + Eu22

    AuS11 <- Au11 / totu1
    CuS11 <- Cu11 / totu1
    EuS11 <- Eu11 / totu1
    AuS22 <- Au22 / totu2
    CuS22 <- Cu22 / totu2
    EuS22 <- Eu22 / totu2

    AuS12 <- Au12 / sqrt(Au11 * Au22)
    CuS12 <- Cu12 / sqrt(Cu11 * Cu22)
    EuS12 <- Eu12 / sqrt(Eu11 * Eu22)

    # ---- posterior probability of MZ / DZ membership per pair ---------------
    lldz_ <- twinACEFit2$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit2$output$algebras$MZcorrect.fitfunction

    pmix <- as.numeric(twinACEFit2$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_
    postpdz_ <- plldz_ / pllmzdz_

    likMZkurt <- append(likMZkurt, list(postpmz_))
    likDZkurt <- append(likDZkurt, list(postpdz_))

    # ---- known zygosity: standard bivariate ACE model ------------------------
    mzData <- subset(dat, zyg == 0, selVars)
    dzData <- subset(dat, zyg == 1, selVars)

    vars <- c("phA", "phB")
    nv   <- 2
    ntv  <- nv * 2
    selVars <- paste(vars, c(rep(1, nv), rep(2, nv)), sep = "")

    svMe <- c(0, 0)
    svPa <- .5
    svPc <- .25
    svPe <- .25
    vars <- c("phA", "phB")

    # ---- PREPARE MODEL ----
    meanG <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                      values = svMe, labels = labVars("mean", vars), name = "meanG")

    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPa, nv), lbound = .001, ubound = .99999,
                     label = labLower("VA", nv), name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPc, nv), lbound = .001, ubound = .99999,
                     label = labLower("VC", nv), name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = valDiag(svPe, nv), lbound = .001, ubound = .99999,
                     label = labLower("VE", nv), name = "VE")

    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meanG",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meanG",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    pars    <- list(meanG, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    matI  <- mxMatrix(type = "Iden", nrow = nv, ncol = nv, name = "I")
    invSD <- mxAlgebra(expression = solve(sqrt(I * V)), name = "iSD")

    corA <- mxAlgebra(expression = solve(sqrt(I * VA)) %&% VA, name = "rA")
    corC <- mxAlgebra(expression = solve(sqrt(I * VC)) %&% VC, name = "rC")
    corE <- mxAlgebra(expression = solve(sqrt(I * VE)) %&% VE, name = "rE")

    rowUS <- rep("US", nv)
    colUS <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estUS <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "US", dimnames = list(rowUS, colUS))

    odd   <- seq(1 + 3*nv, 2*3*nv, nv)
    even  <- seq(2 + 3*nv, 2*3*nv, nv)
    ciACE <- mxCI(c("US[1,odd]", "US[2,odd]", "US[2,even]"))

    calc     <- list(matI, invSD, corA, corC, corE, estUS, ciACE)
    modelACE <- mxModel("twoACEvc", pars, modelMZ, modelDZ, multi, calc)

    # ---- RUN MODEL ----
    twinACEFit1 <- mxTryHard(modelACE, extraTries = EXTRA_TRIES)
    sumACE      <- summary(twinACEFit1)

    twinACEFit1$output

    Ak11 <- as.numeric(twinACEFit1$output$estimate[3])
    Ak12 <- as.numeric(twinACEFit1$output$estimate[4])
    Ak22 <- as.numeric(twinACEFit1$output$estimate[5])

    Ck11 <- as.numeric(twinACEFit1$output$estimate[6])
    Ck12 <- as.numeric(twinACEFit1$output$estimate[7])
    Ck22 <- as.numeric(twinACEFit1$output$estimate[8])

    Ek11 <- as.numeric(twinACEFit1$output$estimate[9])
    Ek12 <- as.numeric(twinACEFit1$output$estimate[10])
    Ek22 <- as.numeric(twinACEFit1$output$estimate[11])

    totk1 <- Ak11 + Ck11 + Ek11
    totk2 <- Ak22 + Ck22 + Ek22

    AkS11 <- Ak11 / totk1
    CkS11 <- Ck11 / totk1
    EkS11 <- Ek11 / totk1

    AkS22 <- Ak22 / totk2
    CkS22 <- Ck22 / totk2
    EkS22 <- Ek22 / totk2

    AkS12 <- Ak12 / sqrt(Ak11 * Ak22)
    CkS12 <- Ck12 / sqrt(Ck11 * Ck22)
    EkS12 <- Ek12 / sqrt(Ek11 * Ek22)

    # ---- store this replication --------------------------------------------
    Testdfkurt[i, ] <- c(AuS11, CuS11, EuS11, AkS11, CkS11, EkS11,
                         AuS22, CuS22, EuS22, AkS22, CkS22, EkS22,
                         AuS12, CuS12, EuS12, AkS12, CkS12, EkS12)

    print(j)
    print(i)
    end_time <- Sys.time()
    print(end_time - start_time)
  }
  Testkurt <- append(Testkurt, list(Testdfkurt))
}

# ---- Save block 2 ------------------------------------------------------------

saveRDS(likMZkurt, file = "probMZ_kurt_bi_nov24")
saveRDS(likDZkurt, file = "probDZ_kurt_bi_nov24")
saveRDS(Testkurt,  file = "data_kurt_bi_nov24")
Testkurt <- readRDS("data_kurt_bi_nov24")

#  klist is the realised excess kurtosis for each c, used only for labelling.
clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)

# ---- Summarise block 2 -------------------------------------------------------
# Mean and SD of every column, per condition.
meanskurt <- sapply(Testkurt, function(x) apply(x, 2, mean))
sdskurt   <- sapply(Testkurt, function(x) apply(x, 2, sd))
sdskurt   <- t(sdskurt)
meanskurt <- t(meanskurt)
colnames(sdskurt)   <- paste0(colnames(sdskurt),   " SD")
colnames(meanskurt) <- paste0(colnames(meanskurt), " means")
matrixkurt <- cbind(meanskurt, sdskurt)
rownames(matrixkurt) <- paste0("c", klist)


# ---- Difference of unknown minus known, per condition -----------------------
# One data frame per condition with nine difference columns.
difkurt <- lapply(Testkurt, function(df) {
  data.frame(
    `dif A1` = df$`A1 unknown` - df$`A1 known`,
    `dif C1` = df$`C1 unknown` - df$`C1 known`,
    `dif E1` = df$`E1 unknown` - df$`E1 known`,
    `dif A2` = df$`A2 unknown` - df$`A2 known`,
    `dif C2` = df$`C2 unknown` - df$`C2 known`,
    `dif E2` = df$`E2 unknown` - df$`E2 known`,
    `dif rA` = df$`rA unknown` - df$`rA known`,
    `dif rC` = df$`rC unknown` - df$`rC known`,
    `dif rE` = df$`rE unknown` - df$`rE known`
  )
})

# Mean and SD of every difference column, per condition.
meansdifkurt <- sapply(difkurt, function(x) apply(x, 2, mean))
sdsdifkurt   <- sapply(difkurt, function(x) apply(x, 2, sd))
sdsdifkurt   <- t(sdsdifkurt)
meansdifkurt <- t(meansdifkurt)
colnames(sdsdifkurt)   <- paste0(colnames(sdsdifkurt),   " SD")
colnames(meansdifkurt) <- paste0(colnames(meansdifkurt), " means")
matrixdifkurt <- cbind(meansdifkurt, sdsdifkurt)
rownames(matrixdifkurt) <- paste0("c", klist)


write.table(matrixdifkurt, "matrixdifkurt_bi_nov24",
            row.names = TRUE, col.names = TRUE)

# Save one file per condition, and keep a copy of each matrix in the workspace.
for (i in seq_along(Testkurt)) {
  mat_df    <- data.frame(Testkurt[[i]])
  file_name <- paste0("simulation_", "c", klist[i], "_bi_nov24.csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- Testkurt[[i]]
  obj_name <- paste0("simulation_", "c", klist[i])
  assign(obj_name, mat_obj)
}

write.table(matrixkurt, "matrixkurt_bi_nov24", row.names = TRUE, col.names = TRUE)

# The first file is produced by the univariate script, not by this one; you can ignore here if not needed
matrixcdif_sept24 <- read.table("matrixcdif_sept24", header = TRUE)
matrixbikurt      <- read.table("matrixkurt_bi_nov24",    header = TRUE)
matrixdifbikurt   <- read.table("matrixdifkurt_bi_nov24", header = TRUE)


# ==============================================================================
# 4. BLOCK 3: VARYING ACE
# ==============================================================================
# 250 MZ + 250 DZ pairs throughout, no kurtosis, but the true ACE values for
# the two traits vary condition by condition. rA = rC = rE = .70 in all
# conditions.
# ==============================================================================

nSims   <- N_REP
N_fixed <- 250   # Nmz and Ndz each (total pairs = 2 * N_fixed)

columns <- c("A1 unknown", "C1 unknown", "E1 unknown",
             "A1 known",   "C1 known",   "E1 known",
             "A2 unknown", "C2 unknown", "E2 unknown",
             "A2 known",   "C2 known",   "E2 known",
             "rA unknown", "rC unknown", "rE unknown",
             "rA known",   "rC known",   "rE known")

# ---- ACE CONDITIONS ---------------------------------------------------------
# Each row is A1, C1, E1, A2, C2, E2 for one condition.
var1  <- c(.10, .45, .45, .20, .40, .40)
var2  <- c(.20, .40, .40, .30, .35, .35)
var3  <- c(.30, .35, .35, .40, .30, .30)
var4  <- c(.40, .30, .30, .50, .25, .25)
var5  <- c(.50, .25, .25, .60, .20, .20)
var6  <- c(.60, .20, .20, .70, .15, .15)
var7  <- c(.70, .15, .15, .80, .10, .10)
var8  <- c(.80, .10, .10, .90, .05, .05)
var9  <- c(.90, .05, .05, .10, .45, .45)

var10 <- c(.50, .00, .50, .45, .10, .45)
var11 <- c(.45, .10, .45, .40, .20, .40)
var12 <- c(.40, .20, .40, .60, .05, .35)
var13 <- c(.60, .05, .35, .90, .05, .05)

variancecomp <- matrix(
  c(var1, var2, var3, var4, var5, var6, var7,
    var8, var9, var10, var11, var12, var13),
  ncol = 6, byrow = TRUE
)
colnames(variancecomp) <- c("A1", "C1", "E1", "A2", "C2", "E2")

# Human-readable label per condition, used to name rows in the summary and to
# label the panels of the final figure.
# ACE_labels <- apply(variancecomp, 1, function(x)
#   sprintf("A%.2f_C%.2f_E%.2f", x[1], x[2], x[3]))
ACE_labels <- apply(
  variancecomp, 1,
  function(x) sprintf(
    "A1%.2f_C1%.2f_E1%.2f_A2%.2f_C2%.2f_E2%.2f",
    x["A1"], x["C1"], x["E1"],
    x["A2"], x["C2"], x["E2"]
  )
)

TestACE   <- vector("list", nrow(variancecomp))
likMZ_ACE <- vector("list", nrow(variancecomp))
likDZ_ACE <- vector("list", nrow(variancecomp))


# ---- MAIN LOOP over ACE conditions, then simulations ------------------------

for (j in seq_len(nrow(variancecomp))) {

  Aj1 <- variancecomp[j, "A1"]
  Cj1 <- variancecomp[j, "C1"]
  Ej1 <- variancecomp[j, "E1"]
  Aj2 <- variancecomp[j, "A2"]
  Cj2 <- variancecomp[j, "C2"]
  Ej2 <- variancecomp[j, "E2"]

  # Per-condition results.
  Testdf <- data.frame(matrix(nrow = nSims, ncol = length(columns)))
  colnames(Testdf) <- columns

  # Per-condition posterior lists.
  likMZ_cond <- vector("list", nSims)
  likDZ_cond <- vector("list", nSims)

  for (i in seq_len(nSims)) {

    start_time <- Sys.time()

    # ---- simulate --------------------------------------------------------
    dat <- simACE(
      Nmz = N_fixed, Ndz = N_fixed,
      A1 = Aj1, A2 = Aj2,
      C1 = Cj1, C2 = Cj2,
      E1 = Ej1, E2 = Ej2,
      rA = .7, rC = .7, rE = .7,
      univariate = FALSE
    )

    dat$zyg      <- ifelse(dat$zygosity == "MZ", 0, 1)
    dat$zygosity <- NULL

    # ---- unknown zygosity: mixture model ---------------------------------
    selVars_unk <- c("phA1", "phB1", "phA2", "phB2")

    twinACEModel2 <- mxModel(
      "twinACE2",

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      mxMatrix("Full", nrow = 1, ncol = 4, free = TRUE, values = c(0, 0, 0, 0),
               labels = c("m1", "m2", "m1", "m2"), name = "expMean"),

      # Cholesky paths.
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.6, .0, .4), label = c("a11", "a21", "a22"), name = "X"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.5, .0, .3), label = c("c11", "c21", "c22"), name = "Y"),
      mxMatrix("Lower", nrow = 2, ncol = 2, free = c(TRUE, TRUE, TRUE),
               values = c(.8, 0, .8),  label = c("e11", "e21", "e22"), name = "Z"),

      mxAlgebra(X %*% t(X), name = "A"),
      mxAlgebra(Y %*% t(Y), name = "C"),
      mxAlgebra(Z %*% t(Z), name = "E"),

      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovMZ", "twinACE2.expMean", selVars_unk),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dat, type = "raw"),
              mxExpectationNormal("twinACE2.expCovDZ", "twinACE2.expMean", selVars_unk),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(
        -2 * sum(log(twinACE2.pMZmat * MZcorrect.fitfunction +
                     twinACE2.pDZmat * DZcorrect.fitfunction)),
        name = "twin"
      ),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit2 <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)

    # Extract A / C / E matrices.
    Au11 <- twinACEFit2$A$result[1, 1]; Au12 <- twinACEFit2$A$result[1, 2]; Au22 <- twinACEFit2$A$result[2, 2]
    Cu11 <- twinACEFit2$C$result[1, 1]; Cu12 <- twinACEFit2$C$result[1, 2]; Cu22 <- twinACEFit2$C$result[2, 2]
    Eu11 <- twinACEFit2$E$result[1, 1]; Eu12 <- twinACEFit2$E$result[1, 2]; Eu22 <- twinACEFit2$E$result[2, 2]

    totu1 <- Au11 + Cu11 + Eu11
    totu2 <- Au22 + Cu22 + Eu22

    AuS11 <- Au11 / totu1; CuS11 <- Cu11 / totu1; EuS11 <- Eu11 / totu1
    AuS22 <- Au22 / totu2; CuS22 <- Cu22 / totu2; EuS22 <- Eu22 / totu2

    AuS12 <- Au12 / sqrt(Au11 * Au22)
    CuS12 <- Cu12 / sqrt(Cu11 * Cu22)
    EuS12 <- Eu12 / sqrt(Eu11 * Eu22)

    # Posterior probability of MZ / DZ membership per pair.
    lldz_ <- twinACEFit2$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit2$output$algebras$MZcorrect.fitfunction
    pmix  <- as.numeric(twinACEFit2$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_
    postpdz_ <- plldz_ / pllmzdz_

    likMZ_cond[[i]] <- postpmz_
    likDZ_cond[[i]] <- postpdz_

    # ---- known zygosity: standard bivariate ACE model --------------------
    mzData <- subset(dat, zyg == 0, selVars_unk)
    dzData <- subset(dat, zyg == 1, selVars_unk)

    vars <- c("phA", "phB")
    nv   <- 2
    ntv  <- nv * 2
    selVars_kn <- paste(vars, c(rep(1, nv), rep(2, nv)), sep = "")

    # Start values.
    svMe <- c(0, 0)
    svPa <- .5
    svPc <- .25
    svPe <- .25

    meanG <- mxMatrix("Full", nrow = 1, ncol = ntv, free = TRUE, values = svMe,
                      labels = labVars("mean", vars), name = "meanG")

    covA <- mxMatrix("Symm", nrow = nv, ncol = nv, free = TRUE, values = valDiag(svPa, nv),
                     lbound = .001, ubound = .99999, label = labLower("VA", nv), name = "VA")
    covC <- mxMatrix("Symm", nrow = nv, ncol = nv, free = TRUE, values = valDiag(svPc, nv),
                     lbound = .001, ubound = .99999, label = labLower("VC", nv), name = "VC")
    covE <- mxMatrix("Symm", nrow = nv, ncol = nv, free = TRUE, values = valDiag(svPe, nv),
                     lbound = .001, ubound = .99999, label = labLower("VE", nv), name = "VE")

    covP     <- mxAlgebra(VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(VA + VC,      name = "cMZ")
    covDZ    <- mxAlgebra(0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(rbind(cbind(V,      cMZ),
                                cbind(t(cMZ), V)),   name = "expCovMZ")
    expCovDZ <- mxAlgebra(rbind(cbind(V,      cDZ),
                                cbind(t(cDZ), V)),   name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meanG",
                                 dimnames = selVars_kn)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meanG",
                                 dimnames = selVars_kn)
    funML <- mxFitFunctionML()

    pars    <- list(meanG, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    # Correlations and standardised components.
    matI  <- mxMatrix("Iden", nrow = nv, ncol = nv, name = "I")
    invSD <- mxAlgebra(solve(sqrt(I * V)), name = "iSD")

    corA <- mxAlgebra(solve(sqrt(I * VA)) %&% VA, name = "rA")
    corC <- mxAlgebra(solve(sqrt(I * VC)) %&% VC, name = "rC")
    corE <- mxAlgebra(solve(sqrt(I * VE)) %&% VE, name = "rE")

    rowUS <- rep("US", nv)
    colUS <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estUS <- mxAlgebra(cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "US", dimnames = list(rowUS, colUS))

    odd   <- seq(1 + 3*nv, 2*3*nv, nv)
    even  <- seq(2 + 3*nv, 2*3*nv, nv)
    ciACE <- mxCI(c("US[1,odd]", "US[2,odd]", "US[2,even]"))

    calc     <- list(matI, invSD, corA, corC, corE, estUS, ciACE)
    modelACE <- mxModel("twoACEvc", pars, modelMZ, modelDZ, multi, calc)

    twinACEFit1 <- mxTryHard(modelACE, extraTries = EXTRA_TRIES)

    # Free parameters in order: mean, mean, then VA, VC and VE lower triangles.
    Ak11 <- as.numeric(twinACEFit1$output$estimate[3])
    Ak12 <- as.numeric(twinACEFit1$output$estimate[4])
    Ak22 <- as.numeric(twinACEFit1$output$estimate[5])

    Ck11 <- as.numeric(twinACEFit1$output$estimate[6])
    Ck12 <- as.numeric(twinACEFit1$output$estimate[7])
    Ck22 <- as.numeric(twinACEFit1$output$estimate[8])

    Ek11 <- as.numeric(twinACEFit1$output$estimate[9])
    Ek12 <- as.numeric(twinACEFit1$output$estimate[10])
    Ek22 <- as.numeric(twinACEFit1$output$estimate[11])

    totk1 <- Ak11 + Ck11 + Ek11
    totk2 <- Ak22 + Ck22 + Ek22

    AkS11 <- Ak11 / totk1; CkS11 <- Ck11 / totk1; EkS11 <- Ek11 / totk1
    AkS22 <- Ak22 / totk2; CkS22 <- Ck22 / totk2; EkS22 <- Ek22 / totk2

    AkS12 <- Ak12 / sqrt(Ak11 * Ak22)
    CkS12 <- Ck12 / sqrt(Ck11 * Ck22)
    EkS12 <- Ek12 / sqrt(Ek11 * Ek22)

    # ---- store this replication -----------------------------------------
    Testdf[i, ] <- c(
      AuS11, CuS11, EuS11, AkS11, CkS11, EkS11,
      AuS22, CuS22, EuS22, AkS22, CkS22, EkS22,
      AuS12, CuS12, EuS12, AkS12, CkS12, EkS12
    )

    if (i %% 5 == 0) {
      cat(
        "\nCondition:", ACE_labels[j],
        "Sim:", i,
        "Elapsed:", round(as.numeric(Sys.time() - start_time, units = "secs"), 2),
        "sec\n"
      )
    }
  }

  TestACE[[j]]   <- Testdf
  likMZ_ACE[[j]] <- likMZ_cond
  likDZ_ACE[[j]] <- likDZ_cond
}

# ---- Save block 3 -----------------------------------------------------------


saveRDS(likMZ_ACE, file = "probMZ_ACE_bi_260209.rds")
saveRDS(likDZ_ACE, file = "probDZ_ACE_bi_260209.rds")
saveRDS(TestACE,   file = "data_ACE_bi_260209.rds")

# ---- Summary matrix, means and SDs per condition -----------------------------
meansACE <- sapply(TestACE, function(x) apply(x, 2, mean, na.rm = TRUE))
sdsACE   <- sapply(TestACE, function(x) apply(x, 2, sd,   na.rm = TRUE))

meansACE <- t(meansACE)
sdsACE   <- t(sdsACE)

colnames(meansACE) <- paste0(colnames(meansACE), " means")
colnames(sdsACE)   <- paste0(colnames(sdsACE),   " SD")

matrixACE <- cbind(meansACE, sdsACE)
rownames(matrixACE) <- ACE_labels

rownames(matrixACE)

write.table(matrixACE, "matrixACE_bi_nov24.txt",
            row.names = TRUE, col.names = TRUE)

# ---- Optional: save each condition as a CSV ---------------------------------
# for (j in seq_along(TestACE)) {
#   file_name <- paste0("simulation_", ACE_labels[j], "_N", 2 * N_fixed,
#                       "_bi_260217.csv")
#   write.table(TestACE[[j]], file_name, row.names = FALSE, sep = ",")
# }

# ---- Optional: histograms ---------------------------------------------------
par(mfrow = c(3, 6))
for (j in seq_along(TestACE)) {
  df <- TestACE[[j]]
  for (col_name in names(df)) {
    hist(df[[col_name]],
         main = paste(ACE_labels[j], "-", col_name),
         xlab = col_name, ylab = "Frequency",
         col = "lightblue", border = "black")
  }
  if (j < length(TestACE)) {
    dev.new()
    par(mfrow = c(3, 6))
  }
}
par(mfrow = c(1, 1))


# ==============================================================================
# 5. FINAL FIGURE: OVERVIEW BY CONDITION
# ==============================================================================
# The matrixACE summary reshaped to long format and plotted as one panel per
# ACE condition, with mean +/-1 SD points for A1, C1, E1, A2, C2, E2 and the
# three correlations, coloured by whether zygosity was known.
# ==============================================================================

## ---- packages ----
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(purrr)

## ---- matrixACE -> tidy data ----
df_long <- as.data.frame(matrixACE) %>%
  tibble::rownames_to_column("condition") %>%
  pivot_longer(
    cols      = -condition,
    names_to  = "colname",
    values_to = "value"
  ) %>%
  # Parse names like "A1 unknown means" or "rE known SD".
  extract(
    col    = colname,
    into   = c("param", "status", "stat"),
    regex  = "^(r?[ACE][12]?)\\s+(unknown|known)\\s+(means|SD)$",
    remove = TRUE
  ) %>%
  mutate(
    stat   = if_else(stat == "means", "mean", stat),
    status = factor(status, levels = c("unknown", "known")),
    # Ordering for plotting.
    param  = factor(
      param,
      levels = c("A1", "C1", "E1", "A2", "C2", "E2", "rA", "rC", "rE")
    )
  ) %>%
  # Wide again: one row per condition x param x status with mean and SD columns.
  pivot_wider(
    names_from  = stat,
    values_from = value
  )

## ---- plotting function for one condition ----
plot_one_condition <- function(cond, dat = df_long) {

  d <- dat %>% filter(condition == cond)

  ggplot(d, aes(x = param, y = mean, color = status)) +
    geom_point(position = position_dodge(width = 0.35), size = 2.2) +
    geom_errorbar(
      aes(ymin = mean - SD, ymax = mean + SD),
      width    = 0.15,
      position = position_dodge(width = 0.35)
    ) +
    coord_cartesian(ylim = c(0, 1)) +   # remove or adjust if needed
    labs(
      title = cond,
      x     = NULL,
      y     = "Mean (+/- SD)",
      color = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title  = element_text(size = 10)
    )
}

## ---- one plot per condition ----
conds <- unique(df_long$condition)

plots <- map(conds, plot_one_condition)
names(plots) <- conds

## Print each in turn.
walk(plots, print)


# ---- All conditions in one figure -------------------------------------------

df_long <- as.data.frame(matrixACE) %>%
  tibble::rownames_to_column("condition") %>%
  pivot_longer(cols = -condition, names_to = "colname", values_to = "value") %>%
  extract(
    col    = colname,
    into   = c("param", "status", "stat"),
    regex  = "^(r?[ACE][12]?)\\s+(unknown|known)\\s+(means|SD)$",
    remove = TRUE
  ) %>%
  mutate(
    stat   = if_else(stat == "means", "mean", stat),
    status = factor(status, levels = c("unknown", "known")),
    param  = factor(param, levels = c("A1", "C1", "E1", "A2", "C2", "E2",
                                      "rA", "rC", "rE"))
  ) %>%
  pivot_wider(names_from = stat, values_from = value)

df_long <- df_long %>%
  mutate(condition = as.character(condition)) %>%   # in case condition is a factor
  tidyr::extract(
    condition,
    into   = c("A1_t", "C1_t", "E1_t", "A2_t", "C2_t", "E2_t"),
    regex  = "^A1(\\d\\.\\d+)_C1(\\d\\.\\d+)_E1(\\d\\.\\d+)_A2(\\d\\.\\d+)_C2(\\d\\.\\d+)_E2(\\d\\.\\d+)$",
    remove = FALSE
  ) %>%
  mutate(
    condition_label = paste0(
      "Trait 1: A=", A1_t, " C=", C1_t, " E=", E1_t, "\n",
      "Trait 2: A=", A2_t, " C=", C2_t, " E=", E2_t
    ),
    # Keep the facet order the same as the original row order.
    condition_label = factor(condition_label, levels = unique(condition_label))
  )

p_overview <- ggplot(df_long, aes(x = param, y = mean, color = status)) +
  geom_point(position = position_dodge(width = 0.35), size = 1.7) +
  geom_errorbar(
    aes(ymin = mean - SD, ymax = mean + SD),
    width    = 0.15,
    position = position_dodge(width = 0.35)
  ) +
  coord_cartesian(ylim = c(0, 1)) +   # remove or adjust if you don't want fixed limits
  facet_wrap(~ condition_label, ncol = 4) +
  labs(x = NULL, y = "Mean (+/- SD)", color = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text  = element_text(size = 8)
  )

p_overview

ggsave(
  filename = "BI_ACE_overview_by_condition.pdf",
  plot     = p_overview,
  width    = 16,
  height   = 10,
  units    = "in"
)

# ==============================================================================
# End of script
# ==============================================================================
