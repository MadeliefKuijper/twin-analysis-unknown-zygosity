# ==============================================================================
# Bivariate mixture twin model: kurtosis imposed on one or both traits
# Madelief Kuijper
# contact: m.i.kuijper@vu.nl
# ==============================================================================
# ------------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
# ------------------------------------------------------------------------------
# Two correlated phenotypes A and B are simulated for MZ and DZ twin pairs
# under a known bivariate ACE model. Kurtosis is then imposed on the
# within-pair difference score in two ways:
#
#   A_only    kurtosis on the difference of trait A only, trait B untouched
#   A_and_B   kurtosis on the difference of both traits
#
# Each combination of condition (2) and c value (11) is analysed twice: once
# with the mixture model that treats zygosity as unknown (MDM), and once with
# the standard bivariate ACE model that uses the true zygosity labels (CTD).
# Standardised A, C and E per trait, the three cross-trait correlations, and
# the per-pair posterior MZ / DZ probabilities are recorded per replication.
#
# The result of every (condition, c) combination is written to its own .rds
# file, so an interrupted run can be resumed by skipping the combinations that
# already have a file. The second half of the script reads those files back in
# and produces a summary table and a diff plot.
#
# ------------------------------------------------------------------------------
# HOW TO RUN
# ------------------------------------------------------------------------------
# 1. Edit the CONFIGURATION block (SAVE_DIR, N_REP, EXTRA_TRIES).
# 2. Run top to bottom. Section 1 defines the functions the loop needs,
#    including the label and value helpers taken from Maes' miFunctions.
# 3. The plotting section at the end reads back what the loop wrote to
#    SAVE_DIR, so the two halves can be run independently.
#
# RUNTIME: 2 conditions x 11 c values x N_REP replications x 2 bivariate model
# fits with mxTryHard(25) each. At N_REP = 1000 this is 44,000 fits, days of
# compute. Set N_REP to a small number for a test run first, and consider
# running one c value per R session.
#
# ------------------------------------------------------------------------------
# OUTPUT (all written to SAVE_DIR)
# ------------------------------------------------------------------------------
#   data_kurt_bi_<cond_tag>_c<k>_251210_1000.rds     replication-level results
#   probMZ_kurt_bi_<cond_tag>_c<k>_251210_1000.rds   per-pair posterior P(MZ)
#   probDZ_kurt_bi_<cond_tag>_c<k>_251210_1000.rds   per-pair posterior P(DZ)
#   ACE_summary_MDM_vs_CTD_by_c.csv                  summary table
#
# cond_tag is "Aonly" or "AandB", k is the c value with its own sign and dot.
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
#     (source of the kurtosis transformation)
#   Neale, M. C., & Maes, H. H. M. (2004). Methodology for Genetic Studies of
#     Twins and Families. Dordrecht: Kluwer. (Cholesky ACE decomposition and
#     the genetic and environmental correlations rA, rC, rE)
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
#     (4th ed.). New York: Springer. (MASS::mvrnorm)
#   Wickham, H., et al. (2019). Welcome to the tidyverse. Journal of Open
#     Source Software, 4(43), 1686. (dplyr, tidyr, ggplot2, purrr, stringr,
#     tibble)
#
# Associated manuscript
#   Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the
#   Normal Finite-Mixture-Distribution Twin Model.
#   Preprint: https://doi.org/10.31234/osf.io/rkxgp_v1
#   Correspondence: Bruno Sauce (b.sauce@vu.nl)
#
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
set.seed(2222)

library(OpenMx)
library(psych)
library(mvtnorm)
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

# Folder where the loop writes one .rds per (condition, c value) combination,
# and where the plotting section later reads them back from. Created if it does
# not exist. Note the trailing slash: paths are pasted directly onto it.
SAVE_DIR <- "wd"# put own wd
  
# Replications per condition. Original: 1000.
N_REP <- 1000

# Retries per model fit. Original: 25.
EXTRA_TRIES <- 25

# ---- end configuration -------------------------------------------------------

if (!dir.exists(SAVE_DIR)) dir.create(SAVE_DIR, recursive = TRUE)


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
# 2. MAIN SIMULATION LOOP
# ==============================================================================
# 250 MZ + 250 DZ pairs throughout; A = .50, C = .25, E = .25 for both traits;
# rA = rC = rE = .70. Each combination of condition (A_only vs A_and_B) and c
# value is written to its own .rds so a partial run can be resumed.
# ==============================================================================

clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)

# Variables saved per replication: standardised A, C and E for each of the two
# traits from both models, plus the three cross-trait correlations from both
# models.
columns <- c(
  "A1 unknown", "C1 unknown", "E1 unknown", "A1 known", "C1 known", "E1 known",
  "A2 unknown", "C2 unknown", "E2 unknown", "A2 known", "C2 known", "E2 known",
  "rA unknown", "rC unknown", "rE unknown", "rA known", "rC known", "rE known"
)

nsim <- N_REP

# Empty data frames, reused for each c value.
Testdfkurt      <- data.frame(matrix(nrow = nsim, ncol = length(columns)))
Testdfkurt_both <- data.frame(matrix(nrow = nsim, ncol = length(columns)))
colnames(Testdfkurt)      <- columns
colnames(Testdfkurt_both) <- columns

# Conditions: 1 = kurtosis on trait A only, 2 = on both traits.
conditions <- c("A_only", "A_and_B")
nCond      <- length(conditions)

# Timer start.
start_time <- Sys.time()

for (k in seq_along(conditions)) {          # outer loop over condition
  cond <- conditions[k]                     # "A_only" or "A_and_B"

  for (j_index in seq_along(clist)) {       # middle loop over c values
    j <- clist[j_index]

    cat("\n--- New combo: cond =", cond, ", c =", j, " ---\n")

    # Clear the result matrices for this (cond, c) combination.
    Testdfkurt[, ]      <- NA
    Testdfkurt_both[, ] <- NA

    # Likelihood containers for this (cond, c) combination.
    likMZ_current <- vector("list", nsim)
    likDZ_current <- vector("list", nsim)

    for (i in 1:nsim) {                     # inner loop over replications

      # ---- simulate data --------------------------------------------------
      dat <- simACE(
        Nmz = 250, Ndz = 250,
        A1 = .5, A2 = .5,
        C1 = .25, C2 = .25,
        E1 = .25, E2 = .25,
        rA = .7, rC = .7, rE = .7,
        univariate = FALSE
      )

      nv      <- 2       # number of variables
      ntv     <- nv * 2  # number of total variables
      selVars <- c("phA1", "phB1", "phA2", "phB2")

      # ---- induce kurtosis ------------------------------------------------
      zyg <- dat$zygosity

      # Trait A always gets kurtosis: impose it on the within-pair difference
      # of trait A and map back onto the two twin scores.
      Tdiff  <- dat$phA1 - dat$phA2
      TdiffT <- Kurtfun(Tdiff, j)
      phA1   <- twinT(dat$phA1, Tdiff, TdiffT)
      phA2   <- twinT(dat$phA2, Tdiff, TdiffT)

      if (cond == "A_and_B") {
        # Also impose kurtosis on the within-pair difference of trait B.
        TdiffB  <- dat$phB1 - dat$phB2
        TdiffBT <- Kurtfun(TdiffB, j)
        phB1    <- twinT(dat$phB1, TdiffB, TdiffBT)
        phB2    <- twinT(dat$phB2, TdiffB, TdiffBT)
      } else {
        # Baseline: trait B untouched.
        phB1 <- dat$phB1
        phB2 <- dat$phB2
      }

      # ---- build clean data sets ------------------------------------------

      # 1) mixture model data: only the numeric phenotypes, no zyg column
      dat_mix <- data.frame(
        phA1 = as.numeric(phA1),
        phB1 = as.numeric(phB1),
        phA2 = as.numeric(phA2),
        phB2 = as.numeric(phB2)
      )

      # 2) known-zygosity data: phenotypes plus numeric zyg (0 = MZ, 1 = DZ)
      zyg <- ifelse(zyg == "MZ", 0L, 1L)
      dat_known <- data.frame(
        phA1 = as.numeric(phA1),
        phB1 = as.numeric(phB1),
        phA2 = as.numeric(phA2),
        phB2 = as.numeric(phB2),
        zyg  = zyg
      )

      # ---- MDM: mixture model, zygosity unknown ---------------------------
      # The two submodels are called MZcorrect and DZcorrect because the
      # specification derives from Neale's (2003) zygosity misclassification
      # script. Here both receive the full sample and pMZ decides how much
      # weight each carries:
      #   L_i = pMZ * L(y_i | MZ covariance) + (1 - pMZ) * L(y_i | DZ covariance)
      # mxFitFunctionML(vector = TRUE) returns the per-row likelihoods that
      # this mixture needs.
      twinACEModel2 <- mxModel(
        "twinACE2",

        # Proportion of MZ pairs in the sample; free = TRUE means it is
        # estimated.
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
                mxData(dat_mix, type = "raw"),
                mxExpectationNormal("twinACE2.expCovMZ", "twinACE2.expMean", selVars),
                mxFitFunctionML(vector = TRUE)),

        mxModel("DZcorrect",
                mxData(dat_mix, type = "raw"),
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

      # ---- posterior probability of MZ / DZ membership per pair -----------
      lldz_ <- twinACEFit2$output$algebras$DZcorrect.fitfunction   # lldz
      llmz_ <- twinACEFit2$output$algebras$MZcorrect.fitfunction   # llmz

      pmix <- as.numeric(twinACEFit2$pMZmat$values)

      pllmz_   <- pmix * llmz_
      plldz_   <- (1 - pmix) * lldz_
      pllmzdz_ <- pllmz_ + plldz_

      postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
      postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

      # Store the posteriors for this (cond, c) combination.
      likMZ_current[[i]] <- postpmz_
      likDZ_current[[i]] <- postpdz_

      # Kept as reference: an earlier version accumulated the posteriors in two
      # separate global lists per condition.
      # if (cond == "A_only") {
      #   likMZkurt      <- append(likMZkurt,      list(postpmz_))
      #   likDZkurt      <- append(likDZkurt,      list(postpdz_))
      # } else {
      #   likMZkurt_both <- append(likMZkurt_both, list(postpmz_))
      #   likDZkurt_both <- append(likDZkurt_both, list(postpdz_))
      # }

      # ---- CTD: standard bivariate ACE model, zygosity known --------------
      # Select data for analysis.
      mzData <- subset(dat_known, zyg == 0, selVars)
      dzData <- subset(dat_known, zyg == 1, selVars)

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

      # ---- store this replication -----------------------------------------
      row_vec <- c(
        AuS11, CuS11, EuS11, AkS11, CkS11, EkS11,
        AuS22, CuS22, EuS22, AkS22, CkS22, EkS22,
        AuS12, CuS12, EuS12, AkS12, CkS12, EkS12
      )

      if (cond == "A_only") {
        Testdfkurt[i, ]      <- row_vec
      } else {
        Testdfkurt_both[i, ] <- row_vec
      }

      # ---- progress tracker (every 5 sims) --------------------------------
      if (i %% 5 == 0) {
        cat("Progress:", i, "/", nsim, "\n")
        cat("Progress j (c index):", j_index, "/", length(clist), "\n")
        cat("Progress k (condition):", k, "/", nCond, "\n")
        end_time <- Sys.time()
        print(end_time - start_time)
      }

    } # end i loop

    # ---- SAVE FOR THIS (cond, c) COMBINATION ------------------------------
    if (cond == "A_only") {
      df_out   <- Testdfkurt
      cond_tag <- "Aonly"
    } else {
      df_out   <- Testdfkurt_both
      cond_tag <- "AandB"
    }

    base_tag <- paste0("bi_", cond_tag, "_c", j, "_251210_1000")

    # ACE and correlations.
    saveRDS(df_out,
            file = file.path(SAVE_DIR, paste0("data_kurt_",   base_tag, ".rds")))
    # Per-pair posteriors.
    saveRDS(likMZ_current,
            file = file.path(SAVE_DIR, paste0("probMZ_kurt_", base_tag, ".rds")))
    saveRDS(likDZ_current,
            file = file.path(SAVE_DIR, paste0("probDZ_kurt_", base_tag, ".rds")))

    cat("Saved files for cond =", cond, "c =", j, "\n")

    # Free memory before the next combination.
    rm(likMZ_current, likDZ_current)
    gc()

  } # end j loop

} # end k loop


# ==============================================================================
# 3. RELOAD AND SUMMARISE
# ==============================================================================
# Reads the per-condition .rds files back in and produces a summary table with
# MDM, CTD and MDM minus CTD means and SDs per c value.
# ==============================================================================

# klist would be the realised excess kurtosis per c, but it is not used further in this script.
clist <- c(-2, -1, -.75, -.5, -0.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)

save_dir <- SAVE_DIR

# 1) Find all saved data files.
files <- list.files(save_dir, pattern = "^data_kurt_bi_.*\\.rds$",
                    full.names = TRUE)

stopifnot(length(files) > 0)

# Helper: parse the condition and c value out of a filename.
parse_meta <- function(path) {
  fn <- basename(path)

  cond <- case_when(
    str_detect(fn, "_Aonly_") ~ "A_only",
    str_detect(fn, "_AandB_") ~ "A_and_B",
    TRUE                      ~ NA_character_
  )

  c_val <- str_match(fn, "_c(-?\\d*\\.?\\d+)")[, 2] |> as.numeric()

  tibble(file = path, condition = cond, c = c_val)
}

meta <- map_dfr(files, parse_meta) %>%
  filter(!is.na(condition), !is.na(c))

# 2) Read each data frame and compute the summaries.
summarise_one <- function(file, condition, c) {

  df <- readRDS(file)

  # Keep only the trait 1 ACE columns.
  needed  <- c("A1 unknown", "C1 unknown", "E1 unknown",
               "A1 known",   "C1 known",   "E1 known")
  missing <- setdiff(needed, names(df))
  if (length(missing) > 0) {
    stop("Missing columns in ", basename(file), ": ",
         paste(missing, collapse = ", "))
  }

  df2 <- df %>%
    transmute(
      MDM_A  = `A1 unknown`, MDM_C = `C1 unknown`, MDM_E = `E1 unknown`,
      CTD_A  = `A1 known`,   CTD_C = `C1 known`,   CTD_E = `E1 known`,
      Diff_A = MDM_A - CTD_A,
      Diff_C = MDM_C - CTD_C,
      Diff_E = MDM_E - CTD_E
    )

  tibble(
    condition = condition,
    c         = c,

    CTD_mean_A = mean(df2$CTD_A, na.rm = TRUE),
    CTD_mean_C = mean(df2$CTD_C, na.rm = TRUE),
    CTD_mean_E = mean(df2$CTD_E, na.rm = TRUE),
    CTD_sd_A   = sd  (df2$CTD_A, na.rm = TRUE),
    CTD_sd_C   = sd  (df2$CTD_C, na.rm = TRUE),
    CTD_sd_E   = sd  (df2$CTD_E, na.rm = TRUE),

    MDM_mean_A = mean(df2$MDM_A, na.rm = TRUE),
    MDM_mean_C = mean(df2$MDM_C, na.rm = TRUE),
    MDM_mean_E = mean(df2$MDM_E, na.rm = TRUE),
    MDM_sd_A   = sd  (df2$MDM_A, na.rm = TRUE),
    MDM_sd_C   = sd  (df2$MDM_C, na.rm = TRUE),
    MDM_sd_E   = sd  (df2$MDM_E, na.rm = TRUE),

    Diff_mean_A = mean(df2$Diff_A, na.rm = TRUE),
    Diff_mean_C = mean(df2$Diff_C, na.rm = TRUE),
    Diff_mean_E = mean(df2$Diff_E, na.rm = TRUE),
    Diff_sd_A   = sd  (df2$Diff_A, na.rm = TRUE),
    Diff_sd_C   = sd  (df2$Diff_C, na.rm = TRUE),
    Diff_sd_E   = sd  (df2$Diff_E, na.rm = TRUE)
  )
}

summary_long <- pmap_dfr(meta, summarise_one) %>%
  arrange(c, condition)

# 3) Both conditions in one row per c.
summary_wide <- summary_long %>%
  mutate(condition = recode(condition,
                            "A_only"  = "oneTraitKurt",
                            "A_and_B" = "bothTraitsKurt")) %>%
  pivot_wider(
    id_cols     = c,
    names_from  = condition,
    values_from = -c
  ) %>%
  arrange(c)

summary_wide

# Save the summary. The .rds version is left commented out as in the original.
write.csv(summary_wide,
          file.path(save_dir, "ACE_summary_MDM_vs_CTD_by_c.csv"),
          row.names = FALSE)
# saveRDS(summary_wide,
#         file.path(save_dir, "ACE_summary_MDM_vs_CTD_by_c.rds"))


# ==============================================================================
# 4. DIFF PLOT (MDM MINUS CTD BY c, ONE PANEL PER CONDITION)
# ==============================================================================


# Properly reshaped: one row per (condition, c, component) with mean and sd.
#make sure you do not have package MASS loaded, else select wont work
diff_long <- summary_long %>%
  select(condition, c,
         Diff_mean_A, Diff_sd_A,
         Diff_mean_C, Diff_sd_C,
         Diff_mean_E, Diff_sd_E) %>%
  pivot_longer(
    cols          = starts_with("Diff_"),
    names_to      = c("what", "stat", "component"),
    names_pattern = "(Diff)_(mean|sd)_(A|C|E)",
    values_to     = "val"
  ) %>%
  select(-what) %>%
  pivot_wider(names_from = stat, values_from = val) %>%
  mutate(
    condition = recode(condition,
                       "A_only"  = "One trait kurtosis",
                       "A_and_B" = "Both traits kurtosis"),
    ymin = mean - sd,
    ymax = mean + sd
  )

ggplot(diff_long, aes(x = c, y = mean, colour = component, fill = component)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = ymin, ymax = ymax), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  facet_wrap(~ condition, ncol = 1) +
  labs(
    x      = "Kurtosis value (c)",
    y      = "Mean difference (MDM - CTD)",
    colour = "Component",
    fill   = "Component"
  ) +
  theme_classic()

# ==============================================================================
# End of script
# ==============================================================================
