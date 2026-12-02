# ==============================================================================
# Simulation study: normal finite mixture ACE model (zygosity unknown)
# versus the standard ACE model (zygosity known)
# ==============================================================================
# Author: Madelief Kuijper
# Contact: m.i.kuijper@vu.nl
# ------------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
# ------------------------------------------------------------------------------
# Each simulated data set is analysed twice:
#
#   Model 1 "unknown zygosity": normal finite mixture model (Neale, 2003).
#           Every pair contributes to both an MZ-shaped and a DZ-shaped
#           likelihood, weighted by the mixing proportion pMZ.
#   Model 2 "known zygosity":   standard two-group ACE model using the true
#           zygosity labels. This is the benchmark.
#
# Four studies are run in sequence, each varying one design factor:
#
#   Study 1  N      sample size                 4 conditions   (Nlist)
#   Study 2  var    true A / C / E values       9 conditions   (variancecomp)
#   Study 3  kurt   kurtosis of the phenotype  11 conditions   (clist)
#   Study 4  prop   MZ : DZ ratio               9 conditions   (propMZDZ)
#
# Per replication the script stores the standardised A, C and E from both
# models, plus the per-pair posterior probabilities of MZ / DZ membership from
# the mixture model.
#
# ------------------------------------------------------------------------------
# HOW TO RUN
# ------------------------------------------------------------------------------
# 1. Edit the CONFIGURATION block below (SIM_DIR, TAG, N_REP).
# 2. Source the whole file, or run one study block at a time. The four study
#    blocks are independent apart from the shared objects created in section 1
#    (columns, Kurtfun, twinT).
#
# RUNTIME: 33 conditions x 1000 replications x 2 models, each fitted with
# mxTryHard(extraTries = 20). This is tens of thousands of model fits and takes
# days on one core. Set N_REP to a small number for a test run first.
#
# ------------------------------------------------------------------------------
# OUTPUT (all written to SIM_DIR)
# ------------------------------------------------------------------------------
#   simulation_<condition>_<TAG>.csv   replication-level estimates per condition
#   matrix<study>_<TAG>                per-study summary (means and SDs)
#   data_<study>_<TAG>                 list of the per-condition data frames
#   probMZ_<study>_<TAG>               per-pair posterior P(MZ), one entry / rep
#   probDZ_<study>_<TAG>               per-pair posterior P(DZ), one entry / rep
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
#     (source of the kurtosis manipulation used in Study 3)
#
# Software
#   Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
#     Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., &
#     Boker, S. M. (2016). OpenMx 2.0: Extended structural equation and
#     statistical modeling. Psychometrika, 81(2), 535-549.
#     https://doi.org/10.1007/s11336-014-9435-8
#   Bates, T. C., Maes, H., & Neale, M. C. (2019). umx: Twin and path-based
#     structural equation modeling in R. Twin Research and Human Genetics,
#     22(1), 27-41. https://doi.org/10.1017/thg.2019.2
#     (umx_make_TwinData, used for data generation)
#
# Associated manuscript
#   Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the
#   Normal Finite-Mixture-Distribution Twin Model.
#   Preprint: https://doi.org/10.31234/osf.io/rkxgp_v1
#   Correspondence: Bruno Sauce (b.sauce@vu.nl)
#
# Requirements: R >= 4.0, OpenMx >= 2.19, umx >= 4.0
# ==============================================================================


rm(list = ls(all = TRUE))

library(OpenMx)
library(umx)


# ------------------------------------------------------------------------------
# CONFIGURATION
# ------------------------------------------------------------------------------

# Working directory. All output of this script is written here.
SIM_DIR     <- #change to your WD

# Suffix on every output file name. example: 260826
TAG   <- "monthyearday"

# Replications per condition. Original: 1000.
N_REP <- 1000

# Retries per model fit. Original: 20.
EXTRA_TRIES <- 20

setwd(SIM_DIR)
set.seed(2222)


# ==============================================================================
# 1. FUNCTIONS AND OBJECTS SHARED BY ALL FOUR STUDIES
# ==============================================================================

# ---- Kurtosis ----------------------------------------------------------------

# Introduce kurtosis into a variable (Benyamin et al., 2006).
# y = x + (c/24) * (x^3 - 3x). The term (x^3 - 3x) is the third Hermite
# polynomial, so c drives the fourth order term of the expansion: positive c
# gives heavier tails, negative c lighter tails. The realised excess kurtosis of
# y is not equal to c.
Kurtfun <- function(x, c) {
  y <- x + (c / 24) * (x^3 - 3 * x)
  return(y)
}

# Map a kurtosis modified twin difference score back onto the twin scores
# (Benyamin et al., 2006). y is the original twin score, D the original
# within-pair difference, DT the modified within-pair difference.
twinT <- function(y, D, DT) {
  yT <- y * DT / D
  return(yT)
}

# ---- Columns of the result data frames ---------------------------------------

# "unknown" = mixture model (Model 1), "known" = standard ACE model (Model 2).
# All six values are standardised, so each triplet sums to 1.
columns <- c("A unknown", "C unknown", "E unknown",
             "A known",   "C known",   "E known")


# ==============================================================================
# 2. STUDY 1: SAMPLE SIZE
# ==============================================================================
# Equal numbers of MZ and DZ pairs, A = .50, C = .25, E = .25, no kurtosis.
# Nlist holds the number of MZ pairs; the total number of pairs is twice that.
# ==============================================================================

# Empty data frame: one row per replication, one column per saved variable.
TestdfN <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(TestdfN) <- columns

# Storage for the per-condition data frames and the posterior probabilities.
TestN  <- list()
likMZN <- list()
likDZN <- list()

# Sample sizes (number of MZ pairs per condition).
Nlist <- c(300, 200, 100, 50)

# The loop below simulates data, estimates the variance components with the
# mixture distribution model (Neale, 2003), then estimates them again with a
# standard ACE decomposition using the known zygosity, and stores both.

for (j in Nlist) {
  for (i in 1:nrow(TestdfN)) {

    start_time <- Sys.time()

    # ---- Simulate ------------------------------------------------------------
    df <- umx_make_TwinData(nMZpairs = j, AA = .50, CC = .25, EE = .25)

    # Data for the known zygosity model.
    mzData <- subset(df, zygosity == "MZ")
    dzData <- subset(df, zygosity == "DZ")

    # Data for the mixture model: zygosity dropped, columns renamed.
    dataMZ <- subset(df, select = -zygosity)
    selVars <- c("T1", "T2")
    names(dataMZ) <- selVars

    # ---- Model 1: mixture distribution model, zygosity unknown ---------------
    # The two submodels are called MZcorrect and DZcorrect because the
    # specification comes from Neale's (2003) zygosity misclassification script,
    # where they held the correctly and incorrectly classified pairs. Here both
    # receive the full sample and pMZ decides how much weight each carries:
    #   L_i = pMZ * L(y_i | MZ covariance) + (1 - pMZ) * L(y_i | DZ covariance)
    # mxFitFunctionML(vector = TRUE) returns the per-row likelihoods needed for
    # that mixture.
    twinACEModel1 <- mxModel(
      "twinACE",

      # Proportion of MZ pairs in the sample; free = TRUE means it is estimated.
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      # Expected mean vector, equated over the two twins.
      mxMatrix("Full", nrow = 1, ncol = 2, free = TRUE, values = 20,
               labels = "mean", name = "expMean"),

      # Matrices X, Y and Z hold the a, c and e path coefficients.
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "a", name = "X"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "c", name = "Y"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .1, ubound = 10, label = "e", name = "Z"),

      # A, C and E variance components.
      mxAlgebra(X * t(X), name = "A"),
      mxAlgebra(Y * t(Y), name = "C"),
      mxAlgebra(Z * t(Z), name = "E"),

      # Expected covariance matrix for MZ twins.
      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      # Expected covariance matrix for DZ twins.
      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovMZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovDZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE.pMZmat %x% MZcorrect.fitfunction +
                             twinACE.pDZmat %x% DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit1 <- mxTryHard(twinACEModel1, extraTries = EXTRA_TRIES)
    sumACEfit1  <- summary(twinACEFit1)

    # Raw and standardised components from the mixture model.
    Au <- twinACEFit1$A$result[1, 1]
    Cu <- twinACEFit1$C$result[1, 1]
    Eu <- twinACEFit1$E$result[1, 1]

    totu <- Au + Cu + Eu

    Au_s <- Au / totu
    Cu_s <- Cu / totu
    Eu_s <- Eu / totu

    print(i)
    print(j)

    # ---- Posterior probability of MZ / DZ membership per pair ----------------
    # lldz_ and llmz_ are the per-pair likelihoods of the two components.
    lldz_ <- twinACEFit1$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit1$output$algebras$MZcorrect.fitfunction

    pmix <- as.numeric(twinACEFit1$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
    postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

    likMZN <- append(likMZN, list(postpmz_))
    likDZN <- append(likDZN, list(postpdz_))

    # ---- Model 2: standard ACE model, zygosity known -------------------------
    # Start values.
    svVA <- .5
    svVC <- .25
    svVE <- .25
    svMe <- 1

    nv  <- 1        # number of variables in the analysis: just twinvar
    ntv <- nv * 2   # number of total variables

    selVars <- c("var_T1", "var_T2")

    # Expected means.
    meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                          values = svMe, labels = c("mean", "mean"),
                          name = "meantrait")

    # Variance components.
    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVA, label = "VA11", name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVC, label = "VC11", name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVE, label = "VE11", name = "VE")

    # Expected variance / covariance matrices for MZ and DZ twins.
    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meantrait",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meantrait",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    pars    <- list(meantrait, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    # Raw and standardised components in one algebra.
    rowVC <- rep("VarComp", nv)
    colVC <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estVC <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "VarComp", dimnames = list(rowVC, colVC))

    # Confidence intervals are requested but not computed: mxTryHard is called
    # without intervals = TRUE, so this line costs nothing.
    ciACE <- mxCI("VarComp[1,1:6]")

    twinACEModel2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                             estVC, ciACE)
    twinACEfit2   <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)
    sumACEfit2    <- summary(twinACEfit2)

    Ak <- twinACEfit2$VA$values[1, 1]
    Ck <- twinACEfit2$VC$values[1, 1]
    Ek <- twinACEfit2$VE$values[1, 1]

    totk <- Ak + Ck + Ek

    Ak_s <- Ak / totk
    Ck_s <- Ck / totk
    Ek_s <- Ek / totk

    # ---- Store this replication ---------------------------------------------
    TestdfN[i, ] <- c(Au_s, Cu_s, Eu_s, Ak_s, Ck_s, Ek_s)

    end_time <- Sys.time()
    print(end_time - start_time)
  }
  TestN <- append(TestN, list(TestdfN))
}

# ---- Save Study 1 ------------------------------------------------------------

saveRDS(likMZN, file = paste0("probMZ_N_", TAG))
saveRDS(likDZN, file = paste0("probDZ_N_", TAG))
saveRDS(TestN,  file = paste0("data_N_", TAG))

# load with:
# test <- readRDS("probDZ_N_sept24")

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

for (i in seq_along(TestN)) {
  mat_df    <- data.frame(TestN[[i]])
  file_name <- paste0("simulation_N", 2 * Nlist[i], "_", TAG, ".csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- TestN[[i]]
  obj_name <- paste0("simulation_N", 2 * Nlist[i])
  assign(obj_name, mat_obj)
}

write.csv(matrixN, paste0("matrixN_", TAG, ".csv"), row.names = TRUE)



# ==============================================================================
# 3. STUDY 2: TRUE VARIANCE COMPONENTS
# ==============================================================================
# The MZ : DZ ratio and the sample size are held constant (250 MZ + 250 DZ
# pairs) while A rises from .10 to .90 and C and E split the remainder equally.
# ==============================================================================

Testdfvar <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfvar) <- columns

Testvar  <- list()
likMZvar <- list()
likDZvar <- list()

# The nine sets of variance components.
var1 <- c(.10, .45, .45)
var2 <- c(.20, .40, .40)
var3 <- c(.30, .35, .35)
var4 <- c(.40, .30, .30)
var5 <- c(.50, .25, .25)
var6 <- c(.60, .20, .20)
var7 <- c(.70, .15, .15)
var8 <- c(.80, .10, .10)
var9 <- c(.90, .05, .05)

variancecomp <- matrix(c(var1, var2, var3, var4, var5,
                         var6, var7, var8, var9),
                       ncol = 3, byrow = TRUE)
colnames(variancecomp) <- c("A", "C", "E")

for (j in 1:nrow(variancecomp)) {

  x <- variancecomp[j, 1]   # true A
  y <- variancecomp[j, 2]   # true C
  z <- variancecomp[j, 3]   # true E

  for (i in 1:nrow(Testdfvar)) {

    # ---- Simulate ------------------------------------------------------------
    df <- umx_make_TwinData(nMZpairs = 250, AA = x, CC = y, EE = z)

    mzData <- subset(df, zygosity == "MZ")
    dzData <- subset(df, zygosity == "DZ")

    dataMZ <- subset(df, select = -zygosity)
    selVars <- c("T1", "T2")
    names(dataMZ) <- selVars

    # ---- Model 1: mixture distribution model, zygosity unknown ---------------
    twinACEModel1 <- mxModel(
      "twinACE",

      # Proportion of MZ pairs in the sample; free = TRUE means it is estimated.
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      mxMatrix("Full", nrow = 1, ncol = 2, free = TRUE, values = 20,
               labels = "mean", name = "expMean"),

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "a", name = "X"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "c", name = "Y"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .1, ubound = 10, label = "e", name = "Z"),

      mxAlgebra(X * t(X), name = "A"),
      mxAlgebra(Y * t(Y), name = "C"),
      mxAlgebra(Z * t(Z), name = "E"),

      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovMZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovDZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE.pMZmat %x% MZcorrect.fitfunction +
                             twinACE.pDZmat %x% DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit1 <- mxTryHard(twinACEModel1, extraTries = EXTRA_TRIES)
    sumACEfit1  <- summary(twinACEFit1)

    Au <- twinACEFit1$A$result[1, 1]
    Cu <- twinACEFit1$C$result[1, 1]
    Eu <- twinACEFit1$E$result[1, 1]

    totu <- Au + Cu + Eu

    Au_s <- Au / totu
    Cu_s <- Cu / totu
    Eu_s <- Eu / totu

    print(i)
    print(j)

    # ---- Posterior probability of MZ / DZ membership per pair ----------------
    lldz_ <- twinACEFit1$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit1$output$algebras$MZcorrect.fitfunction

    pmix <- as.numeric(twinACEFit1$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
    postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

    likMZvar <- append(likMZvar, list(postpmz_))
    likDZvar <- append(likDZvar, list(postpdz_))

    # ---- Model 2: standard ACE model, zygosity known -------------------------
    svVA <- .5
    svVC <- .25
    svVE <- .25
    svMe <- 1

    nv  <- 1        # number of variables in the analysis: just twinvar
    ntv <- nv * 2   # number of total variables

    selVars <- c("var_T1", "var_T2")

    meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                          values = svMe, labels = c("mean", "mean"),
                          name = "meantrait")

    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVA, label = "VA11", name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVC, label = "VC11", name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVE, label = "VE11", name = "VE")

    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meantrait",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meantrait",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    pars    <- list(meantrait, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    rowVC <- rep("VarComp", nv)
    colVC <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estVC <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "VarComp", dimnames = list(rowVC, colVC))

    ciACE <- mxCI("VarComp[1,1:6]")

    twinACEModel2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                             estVC, ciACE)
    twinACEfit2   <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)
    sumACEfit2    <- summary(twinACEfit2)

    Ak <- twinACEfit2$VA$values[1, 1]
    Ck <- twinACEfit2$VC$values[1, 1]
    Ek <- twinACEfit2$VE$values[1, 1]

    totk <- Ak + Ck + Ek

    Ak_s <- Ak / totk
    Ck_s <- Ck / totk
    Ek_s <- Ek / totk

    # ---- Store this replication ---------------------------------------------
    Testdfvar[i, ] <- c(Au_s, Cu_s, Eu_s, Ak_s, Ck_s, Ek_s)
  }
  Testvar <- append(Testvar, list(Testdfvar))
}

# ---- Save Study 2 ------------------------------------------------------------

saveRDS(likMZvar, file = paste0("probMZ_var_", TAG))
saveRDS(likDZvar, file = paste0("probDZ_var_", TAG))
saveRDS(Testvar,  file = paste0("data_var_", TAG))

varlist  <- 1:9
meansvar <- sapply(Testvar, function(x) apply(x, 2, mean))
sdsvar   <- sapply(Testvar, function(x) apply(x, 2, sd))
sdsvar   <- t(sdsvar)
meansvar <- t(meansvar)
colnames(sdsvar)   <- paste0(colnames(sdsvar),   " SD")
colnames(meansvar) <- paste0(colnames(meansvar), " means")
matrixvar <- cbind(meansvar, sdsvar)
rownames(matrixvar) <- paste0("var ", varlist)

for (i in seq_along(Testvar)) {
  mat_df    <- data.frame(Testvar[[i]])
  file_name <- paste0("simulation_var", varlist[i], "_", TAG, ".csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- Testvar[[i]]
  obj_name <- paste0("simulation_var", varlist[i], "_", TAG)
  assign(obj_name, mat_obj)
}
write.csv(matrixvar, paste0("matrixvar_", TAG, ".csv"),
            row.names = TRUE, col.names = TRUE)


# ==============================================================================
# 4. STUDY 3: KURTOSIS
# ==============================================================================
# Sample size and variance components are held constant (250 MZ + 250 DZ pairs,
# A = .50, C = .25, E = .25). Kurtosis is imposed on the within-pair difference
# score following Benyamin et al. (2006), and the twin scores are rescaled back
# from the modified difference. c is the transformation parameter, not the
# realised excess kurtosis.
# ==============================================================================

clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)

# Identical to `columns`; kept because the original used a separate object here.
columns1 <- c("A unknown", "C unknown", "E unknown",
              "A known",   "C known",   "E known")

Testdfc <- data.frame(matrix(nrow = N_REP, ncol = length(columns1)))
colnames(Testdfc) <- columns1

Testc     <- list()
likMZkurt <- list()
likDZkurt <- list()

for (j in clist) {
  for (i in 1:nrow(Testdfc)) {

    # ---- Simulate and manipulate kurtosis ------------------------------------
    df <- umx_make_TwinData(nMZpairs = 250, AA = .50, CC = .25, EE = .25)

    zygosity <- df$zygosity
    Tdiff    <- df$var_T1 - df$var_T2
    TdiffT   <- Kurtfun(Tdiff, j)
    var_T1   <- twinT(df$var_T1, Tdiff, TdiffT)
    var_T2   <- twinT(df$var_T2, Tdiff, TdiffT)

    #   df <- as.data.frame(cbind(var_T1, var_T2, zygosity))
    # cbind() on a numeric / character mix returns a character matrix, so the
    # phenotypes would reach OpenMx as text; if zygosity is a factor, cbind()
    # turns it into integer codes and the subset below matches no rows.
    # data.frame() keeps each column in its own type.
    df <- data.frame(var_T1   = var_T1,
                     var_T2   = var_T2,
                     zygosity = as.character(zygosity),
                     stringsAsFactors = FALSE)

    mzData <- subset(df, zygosity == "MZ")
    dzData <- subset(df, zygosity == "DZ")

    dataMZ <- subset(df, select = -zygosity)
    selVars <- c("T1", "T2")
    names(dataMZ) <- selVars

    # ---- Model 1: mixture distribution model, zygosity unknown ---------------
    twinACEModel1 <- mxModel(
      "twinACE",

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .5,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      mxMatrix("Full", nrow = 1, ncol = 2, free = TRUE, values = 20,
               labels = "mean", name = "expMean"),

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "a", name = "X"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "c", name = "Y"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .1, ubound = 10, label = "e", name = "Z"),

      mxAlgebra(X * t(X), name = "A"),
      mxAlgebra(Y * t(Y), name = "C"),
      mxAlgebra(Z * t(Z), name = "E"),

      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovMZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovDZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE.pMZmat %x% MZcorrect.fitfunction +
                             twinACE.pDZmat %x% DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit1 <- mxTryHard(twinACEModel1, extraTries = EXTRA_TRIES)
    sumACEfit1  <- summary(twinACEFit1)

    Au <- twinACEFit1$A$result[1, 1]
    Cu <- twinACEFit1$C$result[1, 1]
    Eu <- twinACEFit1$E$result[1, 1]

    totu <- Au + Cu + Eu

    Au_s <- Au / totu
    Cu_s <- Cu / totu
    Eu_s <- Eu / totu

    print(i)
    print(j)

    # ---- Posterior probability of MZ / DZ membership per pair ----------------
    lldz_ <- twinACEFit1$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit1$output$algebras$MZcorrect.fitfunction

    pmix <- as.numeric(twinACEFit1$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
    postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

    likMZkurt <- append(likMZkurt, list(postpmz_))
    likDZkurt <- append(likDZkurt, list(postpdz_))

    # ---- Model 2: standard ACE model, zygosity known -------------------------
    svVA <- .5
    svVC <- .25
    svVE <- .25
    svMe <- 1

    nv  <- 1        # number of variables in the analysis: just twinvar
    ntv <- nv * 2   # number of total variables

    selVars <- c("var_T1", "var_T2")

    meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                          values = svMe, labels = c("mean", "mean"),
                          name = "meantrait")

    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVA, label = "VA11", name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVC, label = "VC11", name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVE, label = "VE11", name = "VE")

    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meantrait",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meantrait",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    pars    <- list(meantrait, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    rowVC <- rep("VarComp", nv)
    colVC <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estVC <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "VarComp", dimnames = list(rowVC, colVC))

    ciACE <- mxCI("VarComp[1,1:6]")

    twinACEModel2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                             estVC, ciACE)
    twinACEfit2   <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)
    sumACEfit2    <- summary(twinACEfit2)

    Ak <- twinACEfit2$VA$values[1, 1]
    Ck <- twinACEfit2$VC$values[1, 1]
    Ek <- twinACEfit2$VE$values[1, 1]

    totk <- Ak + Ck + Ek

    Ak_s <- Ak / totk
    Ck_s <- Ck / totk
    Ek_s <- Ek / totk

    # ---- Store this replication ---------------------------------------------
    Testdfc[i, ] <- c(Au_s, Cu_s, Eu_s, Ak_s, Ck_s, Ek_s)
  }
  Testc <- append(Testc, list(Testdfc))
}

# ---- Save Study 3 ------------------------------------------------------------

meansc <- sapply(Testc, function(x) apply(x, 2, mean))
sdsc   <- sapply(Testc, function(x) apply(x, 2, sd))
sdsc   <- t(sdsc)
meansc <- t(meansc)
colnames(sdsc)   <- paste0(colnames(sdsc),   " SD")
colnames(meansc) <- paste0(colnames(meansc), " means")
matrixc <- cbind(meansc, sdsc)
rownames(matrixc) <- paste0("c ", clist)

for (i in seq_along(Testc)) {
  mat_df    <- data.frame(Testc[[i]])
  file_name <- paste0("simulation_c", clist[i], "_", TAG, ".csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- Testc[[i]]
  obj_name <- paste0("simulation_c", clist[i])
  assign(obj_name, mat_obj)
}
write.csv(matrixc, paste0("matrixc_", TAG, ".csv"), row.names = TRUE)

saveRDS(likMZkurt, file = paste0("probMZ_kurt_", TAG))
saveRDS(likDZkurt, file = paste0("probDZ_kurt_", TAG))
saveRDS(Testc,     file = paste0("data_kurt_", TAG))


# ==============================================================================
# 5. STUDY 4: MZ : DZ PROPORTION
# ==============================================================================
# Variance components (A = .50, C = .25, E = .25) and the total sample size
# (500 pairs) are held constant, no kurtosis, while the MZ share runs from .10
# to .90. The start value of pMZ is the true proportion in that condition.
# ==============================================================================

Testdfprop <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfprop) <- columns

Testprop  <- list()
likMZprop <- list()
likDZprop <- list()

# Number of MZ and DZ pairs per condition.
prop1 <- c(50,  450)
prop2 <- c(100, 400)
prop3 <- c(150, 350)
prop4 <- c(200, 300)
prop5 <- c(250, 250)
prop6 <- c(300, 200)
prop7 <- c(350, 150)
prop8 <- c(400, 100)
prop9 <- c(450,  50)

propMZDZ <- matrix(c(prop1, prop2, prop3, prop4, prop5,
                     prop6, prop7, prop8, prop9),
                   ncol = 2, byrow = TRUE)
colnames(propMZDZ) <- c("MZ prop", "DZ prop")

for (j in 1:nrow(propMZDZ)) {

  x <- propMZDZ[j, 1]   # number of MZ pairs
  y <- propMZDZ[j, 2]   # number of DZ pairs
  N <- x + y            # total number of pairs
  z <- x / N            # true proportion MZ, used as start value for pMZ

  for (i in 1:nrow(Testdfprop)) {

    # ---- Simulate ------------------------------------------------------------
    df <- umx_make_TwinData(nMZpairs = x, nDZpairs = y,
                            AA = .50, CC = .25, EE = .25)

    mzData <- subset(df, zygosity == "MZ")
    dzData <- subset(df, zygosity == "DZ")

    dataMZ <- subset(df, select = -zygosity)
    selVars <- c("T1", "T2")
    names(dataMZ) <- selVars

    # ---- Model 1: mixture distribution model, zygosity unknown ---------------
    twinACEModel1 <- mxModel(
      "twinACE",

      # Note the start value: z, the true MZ proportion in this condition.
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = z,
               lbound = .00001, ubound = .99999, name = "pMZmat"),
      mxAlgebra(1 - pMZmat, name = "pDZmat"),

      mxMatrix("Full", nrow = 1, ncol = 2, free = TRUE, values = 20,
               labels = "mean", name = "expMean"),

      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "a", name = "X"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .01, label = "c", name = "Y"),
      mxMatrix("Full", nrow = 1, ncol = 1, free = TRUE, values = .6,
               lbound = .1, ubound = 10, label = "e", name = "Z"),

      mxAlgebra(X * t(X), name = "A"),
      mxAlgebra(Y * t(Y), name = "C"),
      mxAlgebra(Z * t(Z), name = "E"),

      mxAlgebra(rbind(cbind(A + C + E, A + C),
                      cbind(A + C,     A + C + E)), name = "expCovMZ"),

      mxAlgebra(rbind(cbind(A + C + E,    .5 %x% A + C),
                      cbind(.5 %x% A + C, A + C + E)), name = "expCovDZ"),

      mxModel("MZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovMZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxModel("DZcorrect",
              mxData(dataMZ, type = "raw"),
              mxExpectationNormal("twinACE.expCovDZ", "twinACE.expMean", selVars),
              mxFitFunctionML(vector = TRUE)),

      mxAlgebra(-2 * sum(log(twinACE.pMZmat %x% MZcorrect.fitfunction +
                             twinACE.pDZmat %x% DZcorrect.fitfunction)),
                name = "twin"),
      mxFitFunctionAlgebra("twin")
    )

    twinACEFit1 <- mxTryHard(twinACEModel1, extraTries = EXTRA_TRIES)
    sumACEfit1  <- summary(twinACEFit1)

    Au <- twinACEFit1$A$result[1, 1]
    Cu <- twinACEFit1$C$result[1, 1]
    Eu <- twinACEFit1$E$result[1, 1]

    totu <- Au + Cu + Eu

    Au_s <- Au / totu
    Cu_s <- Cu / totu
    Eu_s <- Eu / totu

    print(i)
    print(j)

    # ---- Posterior probability of MZ / DZ membership per pair ----------------
    lldz_ <- twinACEFit1$output$algebras$DZcorrect.fitfunction
    llmz_ <- twinACEFit1$output$algebras$MZcorrect.fitfunction

    pmix <- as.numeric(twinACEFit1$pMZmat$values)

    pllmz_   <- pmix * llmz_
    plldz_   <- (1 - pmix) * lldz_
    pllmzdz_ <- pllmz_ + plldz_

    postpmz_ <- pllmz_ / pllmzdz_   # posterior P(MZ)
    postpdz_ <- plldz_ / pllmzdz_   # posterior P(DZ)

    likMZprop <- append(likMZprop, list(postpmz_))
    likDZprop <- append(likDZprop, list(postpdz_))

    # ---- Model 2: standard ACE model, zygosity known -------------------------
    svVA <- .5
    svVC <- .25
    svVE <- .25
    svMe <- 1

    nv  <- 1        # number of variables in the analysis: just twinvar
    ntv <- nv * 2   # number of total variables

    selVars <- c("var_T1", "var_T2")

    meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                          values = svMe, labels = c("mean", "mean"),
                          name = "meantrait")

    covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVA, label = "VA11", name = "VA")
    covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVC, label = "VC11", name = "VC")
    covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                     values = svVE, label = "VE11", name = "VE")

    covP     <- mxAlgebra(expression = VA + VC + VE, name = "V")
    covMZ    <- mxAlgebra(expression = VA + VC, name = "cMZ")
    covDZ    <- mxAlgebra(expression = 0.5 %x% VA + VC, name = "cDZ")
    expCovMZ <- mxAlgebra(expression = rbind(cbind(V, cMZ), cbind(t(cMZ), V)),
                          name = "expCovMZ")
    expCovDZ <- mxAlgebra(expression = rbind(cbind(V, cDZ), cbind(t(cDZ), V)),
                          name = "expCovDZ")

    dataMZ <- mxData(observed = mzData, type = "raw")
    dataDZ <- mxData(observed = dzData, type = "raw")

    expMZ <- mxExpectationNormal(covariance = "expCovMZ", means = "meantrait",
                                 dimnames = selVars)
    expDZ <- mxExpectationNormal(covariance = "expCovDZ", means = "meantrait",
                                 dimnames = selVars)
    funML <- mxFitFunctionML()

    pars    <- list(meantrait, covA, covC, covE, covP)
    modelMZ <- mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name = "MZ")
    modelDZ <- mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name = "DZ")
    multi   <- mxFitFunctionMultigroup(c("MZ", "DZ"))

    rowVC <- rep("VarComp", nv)
    colVC <- rep(c("VA", "VC", "VE", "SA", "SC", "SE"), each = nv)
    estVC <- mxAlgebra(expression = cbind(VA, VC, VE, VA/V, VC/V, VE/V),
                       name = "VarComp", dimnames = list(rowVC, colVC))

    ciACE <- mxCI("VarComp[1,1:6]")

    twinACEModel2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                             estVC, ciACE)
    twinACEfit2   <- mxTryHard(twinACEModel2, extraTries = EXTRA_TRIES)
    sumACEfit2    <- summary(twinACEfit2)

    Ak <- twinACEfit2$VA$values[1, 1]
    Ck <- twinACEfit2$VC$values[1, 1]
    Ek <- twinACEfit2$VE$values[1, 1]

    totk <- Ak + Ck + Ek

    Ak_s <- Ak / totk
    Ck_s <- Ck / totk
    Ek_s <- Ek / totk

    # ---- Store this replication ---------------------------------------------
    Testdfprop[i, ] <- c(Au_s, Cu_s, Eu_s, Ak_s, Ck_s, Ek_s)
  }
  Testprop <- append(Testprop, list(Testdfprop))
}

# ---- Save Study 4 ------------------------------------------------------------

proplist  <- 1:9
meansprop <- sapply(Testprop, function(x) apply(x, 2, mean))
sdsprop   <- sapply(Testprop, function(x) apply(x, 2, sd))
sdsprop   <- t(sdsprop)
meansprop <- t(meansprop)
colnames(sdsprop)   <- paste0(colnames(sdsprop),   " SD")
colnames(meansprop) <- paste0(colnames(meansprop), " means")
matrixprop <- cbind(meansprop, sdsprop)
rownames(matrixprop) <- paste0("prop ", proplist)

for (i in seq_along(Testprop)) {
  mat_df    <- data.frame(Testprop[[i]])
  file_name <- paste0("simulation_prop", proplist[i], "_", TAG, ".csv")
  write.csv(mat_df, file_name, row.names = FALSE)

  mat_obj  <- Testprop[[i]]
  obj_name <- paste0("simulation_prop", proplist[i], "_", TAG)
  assign(obj_name, mat_obj)
}
write.csv(matrixprop, paste0("matrixprop_", TAG, ".csv"),
            row.names = TRUE, col.names = TRUE)

saveRDS(likMZprop, file = paste0("probMZ_prop_", TAG))
saveRDS(likDZprop, file = paste0("probDZ_prop_", TAG))
saveRDS(Testprop,  file = paste0("data_prop_", TAG))

# ==============================================================================
# End of script
# ==============================================================================
