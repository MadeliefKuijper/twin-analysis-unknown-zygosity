# ==============================================================================
# Kurtosis in the mixture twin model for unknown zygosity
# Madelief Kuijper
# contact: m.i.kuijper@vu.nl
# ==============================================================================
# ==============================================================================
# WHAT THIS SCRIPT DOES
# ------------------------------------------------------------------------------
# It tests different ways of introducing and interpreting kurtosis in the
# mixture distribution twin model (MDM) for unknown zygosity, compared with the
# classical twin design (CTD) that uses known zygosity.
#
#   Step 1  Simulate twin data under different ACE values and see how kurtosis
#           in the marginal twin scores and in the twin difference score behaves
#           when kurtosis is imposed on the difference score.
#   Step 2  Simulate under different ACE values and impose kurtosis in three
#           ways: on one twin score, on both twin scores, and on the difference
#           score. Record what happens to the kurtosis of the difference score.
#   Step 3  As step 2, but also fit MDM and CTD before and after each way of
#           imposing kurtosis, so parameter estimates can be compared.
#   Step 4  Fit MDM and CTD on the raw data, then after imposing kurtosis on the
#           twin difference, then after Blom normalising the marginal twin
#           scores. This shows whether normalisation repairs the bias.
#
# Steps 1 and 2 are cheap (no model fitting). Steps 3 and 4 fit 8 and 6 OpenMx
# models per replication respectively, each with mxTryHard(extraTries = 20).
#
# ------------------------------------------------------------------------------
# HOW TO RUN
# ------------------------------------------------------------------------------
# 1. Edit the CONFIGURATION block (output directories, N_REP, NMZ / NDZ).
# 2. Run the sections in order. Sections 0 to 2 define the paths, functions and
#    condition grids that all later sections use.
# 3. Steps 1 and 2 share one 30-row condition grid; steps 3 and 4 redefine
#    `variancecomp` with their own 13-row grid. If you run step 3 or 4 on its
#    own, run its own grid definition first.
#
# RUNTIME: step 1 is 30 x 11 x N_REP simulations of 2000 pairs. Steps 3 and 4
# are 13 x 11 x N_REP replications with 8 respectively 6 model fits each, which
# is days of compute. Set N_REP to a small number for a test run first. Steps 3
# and 4 write one .rds per (variance condition, c value), so an interrupted run
# can be resumed by skipping the conditions that already have a file.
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
#     (source of the kurtosis transformation and of the back transformation)
#   Neale, M. C., & Maes, H. H. M. (2004). Methodology for Genetic Studies of
#     Twins and Families. Dordrecht: Kluwer. (classical ACE model)
#
# Transformations
#   Cornish, E. A., & Fisher, R. A. (1938). Moments and cumulants in the
#     specification of distributions. Revue de l'Institut International de
#     Statistique, 5(4), 307-320. (the expansion behind Kurtfun)
#   Blom, G. (1958). Statistical Estimates and Transformed Beta Variables.
#     New York: Wiley. (the rank based normalising transformation)
#
# Software
#   Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
#     Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., &
#     Boker, S. M. (2016). OpenMx 2.0: Extended structural equation and
#     statistical modeling. Psychometrika, 81(2), 535-549.
#     https://doi.org/10.1007/s11336-014-9435-8
#   Komsta, L., & Novomestky, F. moments: Moments, Cumulants, Skewness, Kurtosis
#     and Related Tests. R package. (moments::kurtosis)
#   Mangiafico, S. rcompanion: Functions to Support Extension Education Program
#     Evaluation. R package. (rcompanion::blom)
#   Wickham, H., et al. (2019). Welcome to the tidyverse. Journal of Open Source
#     Software, 4(43), 1686. (dplyr, tidyr, ggplot2, purrr, tibble, stringr)
#   Firke, S. janitor: Simple Tools for Examining and Cleaning Dirty Data.
#     R package. (janitor::clean_names)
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

# Working directory. The .csv and .png output of steps 1 and 2 goes here.
OUT_DIR <- "own wd"

# Steps 3 and 4 write one .rds per condition into these folders. They are
# created if they do not exist. Note the trailing slash: the file names are
# pasted directly onto these strings.
STEP3_SAVE_DIR <- #put wd, smart to keep for step 3 and step 4 seperate folder
STEP4_SAVE_DIR <- #put wd, smart to keep for step 3 and step 4 seperate folder


# Folders the per-condition .rds files are read back from. In the original run
# these were copies of the save folders, kept so the originals stayed untouched.
STEP3_RELOAD_DIR <-  #put wd, smart to keep for step 3 and step 4 seperate folder
STEP4_RELOAD_DIR <-  #put wd, smart to keep for step 3 and step 4 seperate folder

# Folder for the final aggregated results of steps 3 and 4.
FINAL_DIR <-  # "own wd"

# Replications per condition. Original: 1000.
N_REP <- 1000

# Number of MZ and DZ pairs per simulated data set. Original: 1000 each.
NMZ <- 1000
NDZ <- 1000

# Retries per model fit in steps 3 and 4. Original: 20.
EXTRA_TRIES <- 20

# timestamp, change to what is your time
dat<- "yymmdd"

setwd(OUT_DIR)

# ---- end configuration -------------------------------------------------------


# ------------------------------------------------------------------------------
# 1. FUNCTIONS
# ------------------------------------------------------------------------------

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

# Simulate twin data under an ACE model, univariate or bivariate.
#   Nmz, Ndz          number of MZ and DZ pairs
#   A1, C1, E1        variance components of phenotype 1
#   A2, C2, E2        variance components of phenotype 2 (bivariate only)
#   rA, rC, rE        cross-phenotype correlations (bivariate only)
#   univariate        TRUE for one phenotype, FALSE for two
# Returns a data frame in wide format with a zygosity column.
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
dat_uni <- simACE(Nmz = 1000, Ndz = 1000, A1 = 0.5, C1 = 0.3, E1 = 0.2,
                   univariate = TRUE)
head(dat_uni)

# ------------------------------------------------------------------------------
# 2. CONDITION GRIDS FOR STEPS 1 AND 2
# ------------------------------------------------------------------------------

# Variables saved per replication in step 1.
columns <- c("A", "C", "E", "c", "kurt twin 1", "kurt twin 2",
             "dif kurt bf", "dif kurt af")

# ---- Variance component conditions -------------------------------------------
# Thirty sets of true A, C and E: nine with A dominant, nine with C dominant,
# nine with E dominant, and three boundary cases with one component at zero.

# A-dominant
var1  <- c(.10, .45, .45)
var2  <- c(.20, .40, .40)
var3  <- c(.30, .35, .35)
var4  <- c(.40, .30, .30)
var5  <- c(.50, .25, .25)
var6  <- c(.60, .20, .20)
var7  <- c(.70, .15, .15)
var8  <- c(.80, .10, .10)
var9  <- c(.90, .05, .05)

# C-dominant
var10 <- c(.45, .10, .45)
var11 <- c(.40, .20, .40)
var12 <- c(.35, .30, .35)
var13 <- c(.30, .40, .30)
var14 <- c(.25, .50, .25)
var15 <- c(.20, .60, .20)
var16 <- c(.15, .70, .15)
var17 <- c(.10, .80, .10)
var18 <- c(.05, .90, .05)

# E-dominant
var19 <- c(.45, .45, .10)
var20 <- c(.40, .40, .20)
var21 <- c(.35, .35, .30)
var22 <- c(.30, .30, .40)
var23 <- c(.25, .25, .50)
var24 <- c(.20, .20, .60)
var25 <- c(.15, .15, .70)
var26 <- c(.10, .10, .80)
var27 <- c(.05, .05, .90)

# Boundary / stress-test cases
var28 <- c(.50, .00, .50)
var29 <- c(.00, .50, .50)
var30 <- c(.50, .50, .00)

variancecomp <- matrix(
  c(var1,  var2,  var3,  var4,  var5,  var6,  var7,  var8,  var9,
    var10, var11, var12, var13, var14, var15, var16, var17, var18,
    var19, var20, var21, var22, var23, var24, var25, var26, var27,
    var28, var29, var30),
  ncol = 3,
  byrow = TRUE
)
colnames(variancecomp) <- c("A", "C", "E")

# ---- Kurtosis conditions -----------------------------------------------------
# clist holds the imposed c values (the Cornish-Fisher coefficient).
# klist holds the excess kurtosis each c actually produces, in the same order.
# klist is a fixed lookup used for labelling; update it if clist changes.
clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)


# ==============================================================================
# 3. STEP 1
# ==============================================================================
# Simulate twin distributions under different ACE values, impose kurtosis on the
# twin difference score, map it back onto the twin scores, and record how the
# kurtosis of the marginal twin scores and of the twin difference changes.
# ==============================================================================

# One row per replication, one column per saved variable.
kurtcheck1 <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(kurtcheck1) <- columns

# Storage for the per-condition data frames.
listktest1 <- list()

for (j in 1:nrow(variancecomp)) {

  x <- variancecomp[j, 1]   # true A
  y <- variancecomp[j, 2]   # true C
  z <- variancecomp[j, 3]   # true E

  for (k in clist) {
    for (i in 1:nrow(kurtcheck1)) {

      start_time <- Sys.time()

      # ---- simulate ---------------------------------------------------------
      df <- simACE(Nmz = NMZ, Ndz = NDZ, A1 = x, C1 = y, E1 = z,
                   univariate = TRUE)
      zygosity <- df$zygosity

      # ---- impose kurtosis on the twin difference ---------------------------
      Tdiff  <- df$var_T1 - df$var_T2
      kbf    <- kurtosis(Tdiff)          # raw kurtosis before
      kbfe   <- kbf - 3                  # excess kurtosis before
      TdiffT <- Kurtfun(Tdiff, k)
      kaf    <- kurtosis(TdiffT)         # raw kurtosis after
      kafe   <- kaf - 3                  # excess kurtosis after

      # ---- map back onto the twin scores ------------------------------------
      var_T1 <- twinT(df$var_T1, Tdiff, TdiffT)
      var_T2 <- twinT(df$var_T2, Tdiff, TdiffT)

      # kurtosis of the marginal twin scores, computed on the numeric vectors
      twin1k  <- kurtosis(var_T1); twin1ke <- twin1k - 3
      twin2k  <- kurtosis(var_T2); twin2ke <- twin2k - 3

      df_back <- data.frame(var_T1 = var_T1,
                            var_T2 = var_T2,
                            zygosity = zygosity)

      # ---- store this replication -------------------------------------------
      kurtcheck1[i, ] <- c(x, y, z, k, twin1ke, twin2ke, kbfe, kafe)

      print(i)
      print(j)
      end_time <- Sys.time()
      print(end_time - start_time)
    }
    listktest1 <- append(listktest1, list(kurtcheck1))
  }
}

# ---- Summarise step 1 --------------------------------------------------------
# Mean and SD of every column, per condition.
meanskcheck1 <- sapply(listktest1, function(x) apply(x, 2, mean))
sdskcheck1   <- sapply(listktest1, function(x) apply(x, 2, sd))
sdskcheck1   <- t(sdskcheck1)
meanskcheck1 <- t(meanskcheck1)
colnames(sdskcheck1)   <- paste0(colnames(sdskcheck1),   " SD")
colnames(meanskcheck1) <- paste0(colnames(meanskcheck1), " means")
matrixkcheck1 <- round(cbind(meanskcheck1, sdskcheck1), 3)

# Add the realised excess kurtosis belonging to each imposed c. The conditions
# run c within variance condition, so klist repeats once per variance condition.
kurt_trans    <- rep(klist, times = 30)
matrixkcheck1 <- cbind(matrixkcheck1, kurt_trans)

# Drop the SD columns of A, C, E and c: those are constants within a condition.
matrixk1 <- matrixkcheck1[, -c(9:12)]

# Rows where no kurtosis was imposed (c == 0), i.e. the baseline.
subset_c01 <- matrixk1[abs(matrixk1[, "c means"] - 0.00) < .Machine$double.eps, ]

subset_c01 <- subset_c01[, c(1, 2, 3, 5, 6, 7, 11)]
colnames(subset_c01) <- c("A", "C", "E",
                          "kurtosis twin 1", "kurtosis twin 2",
                          "kurtosis twin difference", "SD kurt twin diff")

write.csv(matrixk1, paste0("kurtsim_step1_", dat, ".csv"),   row.names = FALSE)
write.csv(subset_c01, paste0("kurtsim_step1_c01_", dat, ".csv"), row.names = FALSE)


# ------------------------------------------------------------------------------
# 3a. STEP 1 FIGURES
# ------------------------------------------------------------------------------

# ---- Tidy the summaries ------------------------------------------------------
df_means <- as.data.frame(meanskcheck1) %>%
  dplyr::rename(
    A       = `A means`,
    C       = `C means`,
    E       = `E means`,
    c       = `c means`,
    t1      = `kurt twin 1 means`,
    t2      = `kurt twin 2 means`,
    diff_bf = `dif kurt bf means`,
    diff_af = `dif kurt af means`
  ) %>%
  mutate(ACE = sprintf("A=%.2f, C=%.2f, E=%.2f", A, C, E))

df_sds <- as.data.frame(sdskcheck1) %>%
  dplyr::rename(
    A_sd       = `A SD`,
    C_sd       = `C SD`,
    E_sd       = `E SD`,
    c_sd       = `c SD`,
    t1_sd      = `kurt twin 1 SD`,
    t2_sd      = `kurt twin 2 SD`,
    diff_bf_sd = `dif kurt bf SD`,
    diff_af_sd = `dif kurt af SD`
  )

df <- dplyr::bind_cols(df_means, df_sds %>% dplyr::select(dplyr::ends_with("_sd")))

# ---- Twin difference and marginal twins in one figure ------------------------

# Twin difference: before versus after the transformation.
df_diff_plot <- df %>%
  select(ACE, c, diff_bf, diff_af) %>%
  pivot_longer(cols = c(diff_bf, diff_af),
               names_to = "curve", values_to = "excess_kurt") %>%
  mutate(curve = recode(curve, diff_bf = "Diff: Before", diff_af = "Diff: After"),
         Panel = "Twin-difference")

# Marginal twin scores.
df_twin_plot <- df %>%
  select(ACE, c, t1, t2) %>%
  pivot_longer(cols = c(t1, t2),
               names_to = "curve", values_to = "excess_kurt") %>%
  mutate(curve = recode(curve, t1 = "Twin 1", t2 = "Twin 2"),
         Panel = "Marginal twins")

df_combined <- bind_rows(df_diff_plot, df_twin_plot)

p_combined <- ggplot(df_combined, aes(x = c, y = excess_kurt, color = curve)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line() +
  facet_grid(Panel ~ ACE, scales = "free_y") +
  labs(
    title = "Excess kurtosis vs imposed c",
    x     = "Imposed c (Cornish-Fisher coefficient)",
    y     = "Excess kurtosis",
    color = "Curve"
  ) +
  theme_bw() +
  theme(strip.text.y = element_text(angle = 0))

p_combined

ggsave("step1_kurt.png", p_combined, width = 11, height = 7, dpi = 300)


# ---- Effect of A, C and E on the kurtosis of the twin difference -------------
# Baseline rows only (c == 0), three panels: varying A, varying C, varying E.

y <- subset_c01[, "kurtosis twin difference"]

# Common y-axis across the three panels.
ylim_common <- range(y, na.rm = TRUE)

par(mfrow = c(1, 3),      # 1 row, 3 columns
    mar   = c(4, 4, 3, 1) # margins
)

# Panel 1: varying A (rows 1 to 9)
plot(
  subset_c01[1:9, "A"],
  subset_c01[1:9, "kurtosis twin difference"],
  type = "b",
  pch  = 16,
  xlab = "A",
  ylab = "Kurtosis twin difference",
  ylim = ylim_common,
  main = "Varying A (C = E)"
)
abline(h = 0, lty = 2)

# Panel 2: varying C (rows 10 to 18)
plot(
  subset_c01[10:18, "C"],
  subset_c01[10:18, "kurtosis twin difference"],
  type = "b",
  pch  = 16,
  xlab = "C",
  ylab = "Kurtosis twin difference",
  ylim = ylim_common,
  main = "Varying C (A = E)"
)
abline(h = 0, lty = 2)

# Panel 3: varying E (rows 19 to 27)
plot(
  subset_c01[19:27, "E"],
  subset_c01[19:27, "kurtosis twin difference"],
  type = "b",
  pch  = 16,
  xlab = "E",
  ylab = "Kurtosis twin difference",
  ylim = ylim_common,
  main = "Varying E (A = C)"
)
abline(h = 0, lty = 2)

dev.copy(pdf, "kurtosis_twin_difference_panels_step2.pdf")
dev.off()


# ==============================================================================
# 4. STEP 2
# ==============================================================================
# Impose kurtosis in three different ways and see what each does to the kurtosis
# of the twin difference score:
#   1  kurtosis imposed on one twin score only
#   2  kurtosis imposed on both twin scores
#   3  kurtosis imposed on the twin difference score, then mapped back
# No models are fitted in this step.
# ==============================================================================

# An earlier, denser grid of c values and the excess kurtosis each produced.
# Kept for reference; the shorter grid below is the one that was used.
# clist <- c(
#   -4.299, -3.826, -3.354, -2.882, -2.409,
#   -1.937, -1.541, -1.238, -0.994, -0.790,
#   -0.615, -0.461, -0.324, -0.200, -0.087,
#    0.017,  0.114,  0.204,  0.289,  0.369,
#    0.446,  0.518,  0.587,  0.653,  0.716,
#    0.777,  0.836,  0.893,  0.948,  1.001,
#    1.053
# )
# klist <- c(
#   -1.145539, -1.184029, -1.181304, -1.147183, -1.086972,
#   -1.004279, -0.907393, -0.801314, -0.690787, -0.579312,
#   -0.469191, -0.363522, -0.263223, -0.168070, -0.078699,
#    0.004426,  0.081065,  0.151407,  0.216004,  0.275586,
#    0.330988,  0.382973,  0.432149,  0.479021,  0.524004,
#    0.567435,  0.609573,  0.650633,  0.690790,  0.730184,
#    0.768932
# )

clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)

# Variables saved per replication.
#   bf = before any transformation
#   1  = kurtosis on twin 1 only
#   2  = kurtosis on both twins
#   3  = kurtosis on the twin difference
columns <- c("A", "C", "E", "imposed c",
             "kurt twin1 bf", "kurt twin2 bf", "kurt twin dif bf",
             "kurt twin1 1",  "kurt twin2 1",  "kurt twin dif 1",
             "kurt twin1 2",  "kurt twin2 2",  "kurt twin dif 2",
             "kurt twin1 3",  "kurt twin2 3",  "kurt twin dif 3")

kurtcheck2 <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(kurtcheck2) <- columns

listktest2 <- list()

for (j in 1:nrow(variancecomp)) {

  x <- variancecomp[j, 1]   # true A
  y <- variancecomp[j, 2]   # true C
  z <- variancecomp[j, 3]   # true E

  for (k in clist) {
    for (i in 1:nrow(kurtcheck2)) {

      start_time <- Sys.time()

      # ---- simulate ---------------------------------------------------------
      df <- simACE(Nmz = NMZ, Ndz = NDZ, A1 = x, C1 = y, E1 = z,
                   univariate = TRUE)
      zygosity <- df$zygosity

      # ---- before: kurtosis of the marginal and difference scores -----------
      twin1k0 <- kurtosis(df$var_T1); twin1ke0 <- twin1k0 - 3
      twin2k0 <- kurtosis(df$var_T2); twin2ke0 <- twin2k0 - 3
      Tdiff0  <- df$var_T1 - df$var_T2
      kbf0    <- kurtosis(Tdiff0);    kbfe0    <- kbf0 - 3

      # ---- 1: kurtosis imposed on one twin score ----------------------------
      var_T11 <- Kurtfun(df$var_T1, k)
      var_T21 <- df$var_T2
      Tdiff1  <- var_T11 - var_T21
      kaf1    <- kurtosis(Tdiff1);    kafe1    <- kaf1 - 3
      twin1k1 <- kurtosis(var_T11);   twin1ke1 <- twin1k1 - 3
      twin2k1 <- kurtosis(var_T21);   twin2ke1 <- twin2k1 - 3

      # built with data.frame() rather than cbind() so the columns keep their type
      df1 <- data.frame(
        var_T11  = var_T11,
        var_T21  = var_T21,
        zygosity = zygosity,
        stringsAsFactors = FALSE
      )

      # ---- 2: kurtosis imposed on both twin scores --------------------------
      var_T12 <- Kurtfun(df$var_T1, k)
      var_T22 <- Kurtfun(df$var_T2, k)
      Tdiff2  <- var_T12 - var_T22
      kaf2    <- kurtosis(Tdiff2);    kafe2    <- kaf2 - 3
      twin1k2 <- kurtosis(var_T12);   twin1ke2 <- twin1k2 - 3
      twin2k2 <- kurtosis(var_T22);   twin2ke2 <- twin2k2 - 3

      df2 <- data.frame(
        var_T12  = var_T12,
        var_T22  = var_T22,
        zygosity = zygosity,
        stringsAsFactors = FALSE
      )

      # ---- 3: kurtosis imposed on the twin difference score -----------------
      TdiffT3 <- Kurtfun(Tdiff0, k)
      kaf3    <- kurtosis(TdiffT3);   kafe3    <- kaf3 - 3
      var_T13 <- twinT(df$var_T1, Tdiff0, TdiffT3)
      var_T23 <- twinT(df$var_T2, Tdiff0, TdiffT3)

      df3 <- data.frame(
        var_T13  = var_T13,
        var_T23  = var_T23,
        zygosity = zygosity,
        stringsAsFactors = FALSE
      )

      twin1k3 <- kurtosis(df3$var_T13); twin1ke3 <- twin1k3 - 3
      twin2k3 <- kurtosis(df3$var_T23); twin2ke3 <- twin2k3 - 3

      # ---- store this replication -------------------------------------------
      kurtcheck2[i, ] <- c(x, y, z, k,
                           twin1ke0, twin2ke0, kbfe0,
                           twin1ke1, twin2ke1, kafe1,
                           twin1ke2, twin2ke2, kafe2,
                           twin1ke3, twin2ke3, kafe3
      )

      print(i)
      print(j)
      end_time <- Sys.time()
      print(end_time - start_time)
    }
    listktest2 <- append(listktest2, list(kurtcheck2))
  }
}

# ---- Summarise step 2 --------------------------------------------------------
meanskcheck2 <- sapply(listktest2, function(x) apply(x, 2, mean))
sdskcheck2   <- sapply(listktest2, function(x) apply(x, 2, sd))
sdskcheck2   <- t(sdskcheck2)
meanskcheck2 <- t(meanskcheck2)
colnames(sdskcheck2)   <- paste0(colnames(sdskcheck2),   " SD")
colnames(meanskcheck2) <- paste0(colnames(meanskcheck2), " means")
meanskcheck2  <- round(meanskcheck2, 3)
matrixkcheck2 <- as.data.frame(round(cbind(meanskcheck2, sdskcheck2), 3))

# kurt_trans <- rep(klist, times = 9)
# matrixkcheck2 <- cbind(matrixkcheck2, kurt_trans)
# meansk2 <- meanskcheck2[, -c(8:10)]

write.csv(matrixkcheck2, paste("sim_kurt_twin1_2_Dif_step2_", dat, ".csv"), row.names = FALSE)

# write.table(subset_c02, "kurtsim_expl_c02_250422", row.names = FALSE, col.names = TRUE)


# ------------------------------------------------------------------------------
# 4a. STEP 2 FIGURES
# ------------------------------------------------------------------------------

# ---- Pooled over the ACE conditions ------------------------------------------

df <- matrixkcheck2 %>% janitor::clean_names()   # turns spaces into underscores

# Columns used:
#   imposed c:          imposed_c_means
#   twin diff kurtosis: kurt_twin_dif_bf_means, kurt_twin_dif_1_means,
#                       kurt_twin_dif_2_means,  kurt_twin_dif_3_means
cols_kurt <- c("kurt_twin_dif_bf_means",
               "kurt_twin_dif_1_means",
               "kurt_twin_dif_2_means",
               "kurt_twin_dif_3_means")

df_long <- df %>%
  select(imposed_c_means, all_of(cols_kurt)) %>%
  pivot_longer(
    cols      = all_of(cols_kurt),
    names_to  = "manip",
    values_to = "kurt"
  ) %>%
  mutate(
    manipulation = dplyr::recode(
      manip,
      kurt_twin_dif_bf_means = "Before (no transform)",
      kurt_twin_dif_1_means  = "1 twin transformed",
      kurt_twin_dif_2_means  = "2 twins transformed",
      kurt_twin_dif_3_means  = "Diff transformed"
    ),
    # If the values are raw kurtosis (above 5 is possible), convert to excess;
    # otherwise assume they are already excess kurtosis.
    excess_kurtosis = if_else(kurt > 5, kurt - 3, kurt),
    imposed_c_means = as.numeric(imposed_c_means)
  ) %>%
  arrange(imposed_c_means)

combined_ACE <- ggplot(df_long, aes(x = imposed_c_means, y = excess_kurtosis,
                                    color = manipulation, group = manipulation)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Excess Kurtosis of Twin Difference vs Imposed c",
    x     = "Imposed c",
    y     = "Excess kurtosis (twin difference)",
    color = "Manipulation"
  ) +
  theme_minimal()

ggsave("step2_combiace_shortc.png", combined_ACE, width = 11, height = 7, dpi = 300)


# ---- One panel per ACE condition ---------------------------------------------

df <- matrixkcheck2 %>% janitor::clean_names()

# Build an ACE label from the cleaned names (a_means, c_means, e_means).
df <- df %>%
  mutate(
    ace_label = paste0("A=", a_means, "  C=", c_means, "  E=", e_means)
  )

cols_kurt <- c("kurt_twin_dif_bf_means",
               "kurt_twin_dif_1_means",
               "kurt_twin_dif_2_means",
               "kurt_twin_dif_3_means")

df_long <- df %>%
  select(ace_label, imposed_c_means, all_of(cols_kurt)) %>%
  pivot_longer(
    cols      = all_of(cols_kurt),
    names_to  = "manip",
    values_to = "kurt"
  ) %>%
  mutate(
    manipulation = recode(
      manip,
      kurt_twin_dif_bf_means = "Before (no transform)",
      kurt_twin_dif_1_means  = "1 twin transformed",
      kurt_twin_dif_2_means  = "2 twins transformed",
      kurt_twin_dif_3_means  = "Diff transformed"
    ),
    excess_kurtosis = if_else(kurt > 5, kurt - 3, kurt),
    imposed_c_means = as.numeric(imposed_c_means),
    manipulation = factor(
      manipulation,
      levels = c("Before (no transform)", "1 twin transformed",
                 "2 twins transformed", "Diff transformed")
    )
  ) %>%
  arrange(ace_label, imposed_c_means, manipulation)

ACE_sep <- ggplot(df_long, aes(x = imposed_c_means, y = excess_kurtosis,
                               color = manipulation, group = manipulation)) +
  geom_line() +
  geom_point(size = 1) +
  facet_wrap(~ ace_label, scales = "free_y") +
  labs(
    title = "Excess Kurtosis of Twin Difference vs Imposed c",
    x     = "Imposed c",
    y     = "Excess kurtosis (twin difference)",
    color = "Manipulation"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("step2_ACE_sep_shortc.png", ACE_sep, width = 11, height = 7, dpi = 300)


# ==============================================================================
# 5. STEP 3
# ==============================================================================
# As step 2, but now MDM and CTD are also fitted before imposing kurtosis and
# after each of the three ways of imposing it, so the parameter estimates can be
# compared. Eight model fits per replication:
#
#   bf  before any transformation        MDM + CTD
#   1   kurtosis on one twin score       MDM + CTD
#   2   kurtosis on both twin scores     MDM + CTD
#   3   kurtosis on the twin difference  MDM + CTD
#
# Results are written to one .rds per (variance condition, c value) so that an
# interrupted run can be resumed, and are aggregated further down.
# ==============================================================================

save_dir <- STEP3_SAVE_DIR
if (!dir.exists(save_dir)) dir.create(save_dir)

clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)

# ---- Variance component conditions for steps 3 and 4 -------------------------
# A shorter grid than in steps 1 and 2: nine A-dominant sets plus four extra
# cases, including one with C exactly zero.
var1  <- c(.10, .45, .45)
var2  <- c(.20, .40, .40)
var3  <- c(.30, .35, .35)
var4  <- c(.40, .30, .30)
var5  <- c(.50, .25, .25)
var6  <- c(.60, .20, .20)
var7  <- c(.70, .15, .15)
var8  <- c(.80, .10, .10)
var9  <- c(.90, .05, .05)
var10 <- c(.50, .00, .50)
var11 <- c(.45, .10, .45)
var12 <- c(.40, .20, .40)
var13 <- c(.60, .05, .35)

variancecomp <- matrix(c(var1, var2, var3, var4, var5, var6, var7,
                         var8, var9, var10, var11, var12, var13),
                       ncol = 3, byrow = TRUE)
colnames(variancecomp) <- c("A", "C", "E")

# Variables saved per replication: the kurtosis diagnostics of step 2, followed
# by the standardised A, C and E from each model in each condition.
columns <- c("A", "C", "E", "imposed c",
             "kurt twin1 bf", "kurt twin2 bf", "kurt twin dif bf",
             "kurt twin1 1",  "kurt twin2 1",  "kurt twin dif 1",
             "kurt twin1 2",  "kurt twin2 2",  "kurt twin dif 2",
             "kurt twin1 3",  "kurt twin2 3",  "kurt twin dif 3",
             "A MDM bf", "C MDM bf", "E MDM bf",
             "A CTD bf", "C CTD bf", "E CTD bf",
             "A MDM 1",  "C MDM 1",  "E MDM 1",
             "A CTD 1",  "C CTD 1",  "E CTD 1",
             "A MDM 2",  "C MDM 2",  "E MDM 2",
             "A CTD 2",  "C CTD 2",  "E CTD 2",
             "A MDM 3",  "C MDM 3",  "E MDM 3",
             "A CTD 3",  "C CTD 3",  "E CTD 3"
)

# The result frame is created inside the loop, once per condition, so that each
# condition is saved separately.
# kurtcheck3 <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
# colnames(kurtcheck3) <- columns
# listktest3 <- list()

for (j in 1:nrow(variancecomp)) {

  x <- variancecomp[j, 1]   # true A
  y <- variancecomp[j, 2]   # true C
  z <- variancecomp[j, 3]   # true E

  for (k in clist) {

    kurtcheck3 <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
    colnames(kurtcheck3) <- columns

    for (i in 1:nrow(kurtcheck3)) {

      start_time <- Sys.time()

      # ---- simulate ---------------------------------------------------------
      df <- simACE(Nmz = NMZ, Ndz = NDZ, A1 = x, C1 = y, E1 = z,
                   univariate = TRUE)
      df$var_T1 <- as.numeric(df$var_T1)
      df$var_T2 <- as.numeric(df$var_T2)
      df        <- as.data.frame(df)
      zygosity  <- df$zygosity

      # =======================================================================
      # BEFORE IMPOSING KURTOSIS
      # =======================================================================

      # ---- kurtosis of the marginal and difference scores -------------------
      twin1k0  <- kurtosis(df$var_T1)
      twin1ke0 <- twin1k0 - 3
      twin2k0  <- kurtosis(df$var_T2)
      twin2ke0 <- twin2k0 - 3
      Tdiff0   <- df$var_T1 - df$var_T2
      kbf0     <- kurtosis(Tdiff0)
      kbfe0    <- kbf0 - 3

      # ---- MDM: mixture model, zygosity unknown -----------------------------
      # The two submodels are called MZcorrect and DZcorrect because the
      # specification comes from Neale's (2003) zygosity misclassification
      # script. Here both receive the full sample and pMZ decides how much
      # weight each carries:
      #   L_i = pMZ * L(y_i | MZ covariance) + (1 - pMZ) * L(y_i | DZ covariance)
      # mxFitFunctionML(vector = TRUE) returns the per-row likelihoods that this
      # mixture needs.
      mzData <- subset(df, zygosity == "MZ")
      dzData <- subset(df, zygosity == "DZ")

      dataMZ <- subset(df, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModelbf1 <- mxModel(
        "twinACE",

        # Proportion of MZ pairs in the sample; free = TRUE means it is
        # estimated. Original note: "because estimating the proportion is wrong,
        # use free = F and set the proportion equal to the simulated one" [doe
        # omdat estimation prop fout is free = F en proportie gelijk aan
        # simulatie]. In the version that was run it is free.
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFitbf1 <- mxTryHard(twinACEModelbf1, extraTries = EXTRA_TRIES)
      sumACEfitbf1  <- summary(twinACEFitbf1)

      Aubf <- twinACEFitbf1$A$result[1, 1]
      Cubf <- twinACEFitbf1$C$result[1, 1]
      Eubf <- twinACEFitbf1$E$result[1, 1]

      totubf <- Aubf + Cubf + Eubf

      Aubf_s <- Aubf / totubf
      Cubf_s <- Cubf / totubf
      Eubf_s <- Eubf / totubf

      print("this was MDM bf")

      # ---- CTD: standard ACE model, zygosity known --------------------------
      # Start values are the true values plus .05, so the optimiser does not
      # start exactly at the truth.
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1        # number of variables in the analysis: just twinvar
      ntv <- nv * 2   # number of total variables

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModelbf2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                 estVC, ciACE)
      twinACEfitbf2   <- mxTryHard(twinACEModelbf2, extraTries = EXTRA_TRIES)
      sumACEfitbf2    <- summary(twinACEfitbf2)

      Akbf <- twinACEfitbf2$VA$values[1, 1]
      Ckbf <- twinACEfitbf2$VC$values[1, 1]
      Ekbf <- twinACEfitbf2$VE$values[1, 1]

      totkbf <- Akbf + Ckbf + Ekbf

      Akbf_s <- Akbf / totkbf
      Ckbf_s <- Ckbf / totkbf
      Ekbf_s <- Ekbf / totkbf

      print("this was CTD bf")

      # =======================================================================
      # 1: KURTOSIS IMPOSED ON ONE TWIN SCORE
      # =======================================================================

      var_T11  <- Kurtfun(df$var_T1, k)
      var_T21  <- df$var_T2
      Tdiff1   <- var_T11 - var_T21
      kaf1     <- kurtosis(Tdiff1)
      kafe1    <- kaf1 - 3
      twin1k1  <- kurtosis(var_T11)
      twin1ke1 <- twin1k1 - 3
      twin2k1  <- kurtosis(var_T21)
      twin2ke1 <- twin2k1 - 3

      df1 <- as.data.frame(cbind(var_T11, var_T21, zygosity))
      colnames(df1) <- c("var_T1", "var_T2", "zygosity")
      df1$var_T1 <- as.numeric(df1$var_T1)
      df1$var_T2 <- as.numeric(df1$var_T2)

      # ---- MDM --------------------------------------------------------------
      mzData <- subset(df1, zygosity == "MZ")
      dzData <- subset(df1, zygosity == "DZ")

      dataMZ <- subset(df1, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModel11 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFit11 <- mxTryHard(twinACEModel11, extraTries = EXTRA_TRIES)
      sumACEfit11  <- summary(twinACEFit11)

      Au1 <- twinACEFit11$A$result[1, 1]
      Cu1 <- twinACEFit11$C$result[1, 1]
      Eu1 <- twinACEFit11$E$result[1, 1]

      totu1 <- Au1 + Cu1 + Eu1

      Au1_s <- Au1 / totu1
      Cu1_s <- Cu1 / totu1
      Eu1_s <- Eu1 / totu1

      print("this was MDM 1")

      # ---- CTD --------------------------------------------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1
      ntv <- nv * 2

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModel12 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                estVC, ciACE)
      twinACEfit12   <- mxTryHard(twinACEModel12, extraTries = EXTRA_TRIES)
      sumACEfit12    <- summary(twinACEfit12)

      Ak1 <- twinACEfit12$VA$values[1, 1]
      Ck1 <- twinACEfit12$VC$values[1, 1]
      Ek1 <- twinACEfit12$VE$values[1, 1]

      totk1 <- Ak1 + Ck1 + Ek1

      Ak1_s <- Ak1 / totk1
      Ck1_s <- Ck1 / totk1
      Ek1_s <- Ek1 / totk1

      print("this was CTD 1")

      # =======================================================================
      # 2: KURTOSIS IMPOSED ON BOTH TWIN SCORES
      # =======================================================================

      var_T12  <- Kurtfun(df$var_T1, k)
      var_T22  <- Kurtfun(df$var_T2, k)
      Tdiff2   <- var_T12 - var_T22
      kaf2     <- kurtosis(Tdiff2)
      kafe2    <- kaf2 - 3
      twin1k2  <- kurtosis(var_T12)
      twin1ke2 <- twin1k2 - 3
      twin2k2  <- kurtosis(var_T22)
      twin2ke2 <- twin2k2 - 3

      df2 <- as.data.frame(cbind(var_T12, var_T22, zygosity))
      colnames(df2) <- c("var_T1", "var_T2", "zygosity")
      df2$var_T1 <- as.numeric(df2$var_T1)
      df2$var_T2 <- as.numeric(df2$var_T2)

      # ---- MDM --------------------------------------------------------------
      mzData <- subset(df2, zygosity == "MZ")
      dzData <- subset(df2, zygosity == "DZ")

      dataMZ <- subset(df2, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModel21 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFit21 <- mxTryHard(twinACEModel21, extraTries = EXTRA_TRIES)
      sumACEfit21  <- summary(twinACEFit21)

      Au2 <- twinACEFit21$A$result[1, 1]
      Cu2 <- twinACEFit21$C$result[1, 1]
      Eu2 <- twinACEFit21$E$result[1, 1]

      totu2 <- Au2 + Cu2 + Eu2

      Au2_s <- Au2 / totu2
      Cu2_s <- Cu2 / totu2
      Eu2_s <- Eu2 / totu2

      print("this was MDM 2")

      # ---- CTD --------------------------------------------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1
      ntv <- nv * 2

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModel22 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                estVC, ciACE)
      twinACEfit22   <- mxTryHard(twinACEModel22, extraTries = EXTRA_TRIES)
      sumACEfit22    <- summary(twinACEfit22)

      Ak2 <- twinACEfit22$VA$values[1, 1]
      Ck2 <- twinACEfit22$VC$values[1, 1]
      Ek2 <- twinACEfit22$VE$values[1, 1]

      totk2 <- Ak2 + Ck2 + Ek2

      Ak2_s <- Ak2 / totk2
      Ck2_s <- Ck2 / totk2
      Ek2_s <- Ek2 / totk2

      print("this was CTD 2")

      # =======================================================================
      # 3: KURTOSIS IMPOSED ON THE TWIN DIFFERENCE SCORE
      # =======================================================================

      TdiffT3 <- Kurtfun(Tdiff0, k)
      kaf3    <- kurtosis(TdiffT3)
      kafe3   <- kaf3 - 3
      var_T13 <- twinT(df$var_T1, Tdiff0, TdiffT3)
      var_T23 <- twinT(df$var_T2, Tdiff0, TdiffT3)

      df3 <- as.data.frame(cbind(var_T13, var_T23, zygosity))
      df3$var_T13 <- as.numeric(df3$var_T13)
      df3$var_T23 <- as.numeric(df3$var_T23)

      twin1k3  <- kurtosis(df3$var_T13)
      twin1ke3 <- twin1k3 - 3
      twin2k3  <- kurtosis(df3$var_T23)
      twin2ke3 <- twin2k3 - 3

      colnames(df3) <- c("var_T1", "var_T2", "zygosity")
      df3$var_T1 <- as.numeric(df3$var_T1)
      df3$var_T2 <- as.numeric(df3$var_T2)

      # ---- MDM --------------------------------------------------------------
      mzData <- subset(df3, zygosity == "MZ")
      dzData <- subset(df3, zygosity == "DZ")

      dataMZ <- subset(df3, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModel31 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFit31 <- mxTryHard(twinACEModel31, extraTries = EXTRA_TRIES)
      sumACEfit31  <- summary(twinACEFit31)

      Au3 <- twinACEFit31$A$result[1, 1]
      Cu3 <- twinACEFit31$C$result[1, 1]
      Eu3 <- twinACEFit31$E$result[1, 1]

      totu3 <- Au3 + Cu3 + Eu3

      Au3_s <- Au3 / totu3
      Cu3_s <- Cu3 / totu3
      Eu3_s <- Eu3 / totu3

      print("this was MDM 3")

      # ---- CTD --------------------------------------------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1
      ntv <- nv * 2

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModel32 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                estVC, ciACE)
      twinACEfit32   <- mxTryHard(twinACEModel32, extraTries = EXTRA_TRIES)
      sumACEfit32    <- summary(twinACEfit32)

      Ak3 <- twinACEfit32$VA$values[1, 1]
      Ck3 <- twinACEfit32$VC$values[1, 1]
      Ek3 <- twinACEfit32$VE$values[1, 1]

      totk3 <- Ak3 + Ck3 + Ek3

      Ak3_s <- Ak3 / totk3
      Ck3_s <- Ck3 / totk3
      Ek3_s <- Ek3 / totk3

      print("this was CTD 3")

      # ---- store this replication -------------------------------------------
      kurtcheck3[i, ] <- c(x, y, z, k,
                           twin1ke0, twin2ke0, kbfe0,
                           twin1ke1, twin2ke1, kafe1,
                           twin1ke2, twin2ke2, kafe2,
                           twin1ke3, twin2ke3, kafe3,
                           Aubf_s, Cubf_s, Eubf_s,
                           Akbf_s, Ckbf_s, Ekbf_s,
                           Au1_s, Cu1_s, Eu1_s,
                           Ak1_s, Ck1_s, Ek1_s,
                           Au2_s, Cu2_s, Eu2_s,
                           Ak2_s, Ck2_s, Ek2_s,
                           Au3_s, Cu3_s, Eu3_s,
                           Ak3_s, Ck3_s, Ek3_s
      )

      if (i %% 5 == 0) cat("Progress:", i, "/ 1000\n")
      if (i %% 5 == 0) cat("Progress:", j, "/ 9\n")
      if (i %% 5 == 0) cat("Progress:", k, "/ 11\n")
      end_time <- Sys.time()
      if (i %% 5 == 0) print(end_time - start_time)
    }

    # ---- save this condition ------------------------------------------------
    filename <- paste0(save_dir, "kurtcheck3_var", j, "_k", k, dat, ".rds")
    saveRDS(kurtcheck3, file = filename)
    cat("Saved:", filename, "\n")

    # ---- free memory before the next condition ------------------------------
    rm(kurtcheck3, df, df1, df2, df3,
       twinACEFitbf1, twinACEfitbf2,
       twinACEFit11, twinACEfit12,
       twinACEFit21, twinACEfit22,
       twinACEFit31, twinACEfit32)
    gc()
    # listktest3 <- append(listktest3, list(kurtcheck3))
  }
}


# ------------------------------------------------------------------------------
# 5a. STEP 3: RELOAD AND AGGREGATE
# ------------------------------------------------------------------------------
# Reads the per-condition .rds files back in and summarises them. In the
# original run this pointed at a copy of the save folder, so the timestamped
# originals stayed untouched.

save_dir <- STEP3_RELOAD_DIR

# All .rds files of step 3.
files <- list.files(save_dir, pattern = "^kurtcheck3_var\\d+_k[^_]+_\\d+\\.rds$",
                    full.names = TRUE)

# Strip the trailing "_<timestamp>" from each file name. This renames the files
# on disk; running it a second time simply finds nothing left to rename.
for (f in files) {
  new_name <- sub("_(\\d+)\\.rds$", ".rds", f)   # remove last underscore + digits
  if (f != new_name) {
    file.rename(f, new_name)
    cat("Renamed:", basename(f), "->", basename(new_name), "\n")
  }
}

# Read them into one list.
files_clean  <- list.files(save_dir, pattern = "^kurtcheck3_var\\d+_k[^_]+\\.rds$",
                           full.names = TRUE)
results_list <- lapply(files_clean, readRDS)
listktest3   <- results_list

# Mean and SD of every column, per condition.
meanskcheck3 <- sapply(listktest3, function(x) apply(x, 2, mean))
sdskcheck3   <- sapply(listktest3, function(x) apply(x, 2, sd))

sdskcheck3   <- t(sdskcheck3)
meanskcheck3 <- t(meanskcheck3)
colnames(sdskcheck3)   <- paste0(colnames(sdskcheck3),   " SD")
colnames(meanskcheck3) <- paste0(colnames(meanskcheck3), " means")

meanskcheck3  <- round(meanskcheck3, 3)
matrixkcheck3 <- as.data.frame(round(cbind(meanskcheck3, sdskcheck3), 3))

write.csv(matrixkcheck3,
          file = "sim_kurt_step3_twin1_2_Dif_MDM_CTD_1000_050925.csv",
          row.names = FALSE)

saveRDS(
  listktest3,
  file = file.path(FINAL_DIR,
                   "sim_kurt_step3_twin1_2_Dif_MDM_CTD_1000_list_050925.rds")
)


# ------------------------------------------------------------------------------
# 5b. STEP 3 FIGURES
# ------------------------------------------------------------------------------
# Difference between the MDM and CTD estimates, per component, for the baseline
# and the three ways of imposing kurtosis.

# Make the column names syntactically valid so they can be used with $ and .data
colnames(matrixkcheck3) <- make.names(colnames(matrixkcheck3))

plot_diff_per_component <- function(df, component) {

  comp_mdm0 <- paste0(component, ".MDM.bf.means")
  comp_ctd0 <- paste0(component, ".CTD.bf.means")
  comp_mdm1 <- paste0(component, ".MDM.1.means")
  comp_ctd1 <- paste0(component, ".CTD.1.means")
  comp_mdm2 <- paste0(component, ".MDM.2.means")
  comp_ctd2 <- paste0(component, ".CTD.2.means")
  comp_mdm3 <- paste0(component, ".MDM.3.means")
  comp_ctd3 <- paste0(component, ".CTD.3.means")

  df_long <- df %>%
    mutate(
      diff_0 = .data[[comp_mdm0]] - .data[[comp_ctd0]],
      diff_1 = .data[[comp_mdm1]] - .data[[comp_ctd1]],
      diff_2 = .data[[comp_mdm2]] - .data[[comp_ctd2]],
      diff_3 = .data[[comp_mdm3]] - .data[[comp_ctd3]],
      ACE = paste0("A=", round(A.means, 2),
                   " C=", round(C.means, 2),
                   " E=", round(E.means, 2))
    ) %>%
    dplyr::select(imposed.c.means, diff_0, diff_1, diff_2, diff_3, ACE) %>%
    pivot_longer(cols      = starts_with("diff_"),
                 names_to  = "Kurtosis_condition",
                 values_to = "Difference") %>%
    mutate(Kurtosis_condition = recode(Kurtosis_condition,
                                       diff_0 = "Before",
                                       diff_1 = "Twin1",
                                       diff_2 = "Both Twins",
                                       diff_3 = "Diff Score"))

  ggplot(df_long, aes(x = imposed.c.means, y = Difference,
                      color = Kurtosis_condition)) +
    geom_line() +
    geom_hline(yintercept = 0, linetype = "dotted") +
    facet_wrap(~ ACE) +
    labs(title = paste("diff", component, "MDM - CTD", "per ACE"),
         x = "imposed kurtosis",
         y = paste("diff in", component, "(MDM - CTD)")) +
    theme_minimal()
}

plot_diff_per_component(matrixkcheck3, "A")
plot_diff_per_component(matrixkcheck3, "C")
plot_diff_per_component(matrixkcheck3, "E")

components <- c("A", "C", "E")

plots <- set_names(components) |>
  map(~ plot_diff_per_component(matrixkcheck3, .x))

iwalk(plots, ~ ggsave(
  filename = paste0("step3_dif_", .y, ".pdf"),
  plot     = .x,
  width    = 9, height = 6, dpi = 300
))


# ==============================================================================
# 6. STEP 4
# ==============================================================================
# Fit MDM and CTD three times per replication:
#
#   bf    on the raw simulated data
#   kurt  after imposing kurtosis on the twin difference score
#   blom  after Blom normalising the marginal twin scores of that same
#         kurtotic data set
#
# The point is to see whether a rank based normalisation repairs the bias that
# kurtosis introduces. Six model fits per replication.
# ==============================================================================

save_dir <- STEP4_SAVE_DIR
if (!dir.exists(save_dir)) dir.create(save_dir)

clist <- c(-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2)
klist <- c(-1.01, -0.70, -0.57, -0.42, -0.23, 0, 0.27, 0.60, 0.99, 1.50, 4.15)

# Same 13 variance component conditions as step 3.
var1  <- c(.10, .45, .45)
var2  <- c(.20, .40, .40)
var3  <- c(.30, .35, .35)
var4  <- c(.40, .30, .30)
var5  <- c(.50, .25, .25)
var6  <- c(.60, .20, .20)
var7  <- c(.70, .15, .15)
var8  <- c(.80, .10, .10)
var9  <- c(.90, .05, .05)
var10 <- c(.50, .00, .50)
var11 <- c(.45, .10, .45)
var12 <- c(.40, .20, .40)
var13 <- c(.60, .05, .35)

variancecomp <- matrix(c(var1, var2, var3, var4, var5, var6, var7,
                         var8, var9, var10, var11, var12, var13),
                       ncol = 3, byrow = TRUE)
colnames(variancecomp) <- c("A", "C", "E")

# Variables saved per replication.
#   bf   = before any transformation
#   c    = after the kurtosis transformation
#   b    = after Blom normalisation
columns <- c("A", "C", "E", "imposed c",
             "kurt twin1 bf", "kurt twin2 bf", "kurt twin dif bf",
             "kurt twin1 c",  "kurt twin2 c",  "kurt twin dif c",
             "kurt twin1 b",  "kurt twin2 b",  "kurt twin dif b",
             "A MDM bf",   "C MDM bf",   "E MDM bf",
             "A CTD bf",   "C CTD bf",   "E CTD bf",
             "A MDM kurt", "C MDM kurt", "E MDM kurt",
             "A CTD kurt", "C CTD kurt", "E CTD kurt",
             "A MDM blom", "C MDM blom", "E MDM blom",
             "A CTD blom", "C CTD blom", "E CTD blom"
)

for (j in 1:nrow(variancecomp)) {

  x <- variancecomp[j, 1]   # true A
  y <- variancecomp[j, 2]   # true C
  z <- variancecomp[j, 3]   # true E

  for (k in clist) {

    kurtcheck4 <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
    colnames(kurtcheck4) <- columns

    for (i in 1:nrow(kurtcheck4)) {

      start_time <- Sys.time()

      # ---- simulate ---------------------------------------------------------
      df <- simACE(Nmz = NMZ, Ndz = NDZ, A1 = x, C1 = y, E1 = z,
                   univariate = TRUE)
      df$var_T1 <- as.numeric(df$var_T1)
      df$var_T2 <- as.numeric(df$var_T2)
      df        <- as.data.frame(df)
      zygosity  <- df$zygosity

      # =======================================================================
      # BEFORE IMPOSING KURTOSIS
      # =======================================================================

      twin1k0  <- kurtosis(df$var_T1)
      twin1ke0 <- twin1k0 - 3
      twin2k0  <- kurtosis(df$var_T2)
      twin2ke0 <- twin2k0 - 3
      Tdiff0   <- df$var_T1 - df$var_T2
      kbf0     <- kurtosis(Tdiff0)
      kbfe0    <- kbf0 - 3

      # ---- MDM: mixture model, zygosity unknown -----------------------------
      mzData <- subset(df, zygosity == "MZ")
      dzData <- subset(df, zygosity == "DZ")

      dataMZ <- subset(df, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModelbf1 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFitbf1 <- mxTryHard(twinACEModelbf1, extraTries = EXTRA_TRIES)
      sumACEfitbf1  <- summary(twinACEFitbf1)

      Aubf <- twinACEFitbf1$A$result[1, 1]
      Cubf <- twinACEFitbf1$C$result[1, 1]
      Eubf <- twinACEFitbf1$E$result[1, 1]

      totubf <- Aubf + Cubf + Eubf

      Aubf_s <- Aubf / totubf
      Cubf_s <- Cubf / totubf
      Eubf_s <- Eubf / totubf

      print("this was MDM bf")

      # ---- CTD: standard ACE model, zygosity known --------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1        # number of variables in the analysis: just twinvar
      ntv <- nv * 2   # number of total variables

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModelbf2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                 estVC, ciACE)
      twinACEfitbf2   <- mxTryHard(twinACEModelbf2, extraTries = EXTRA_TRIES)
      sumACEfitbf2    <- summary(twinACEfitbf2)

      Akbf <- twinACEfitbf2$VA$values[1, 1]
      Ckbf <- twinACEfitbf2$VC$values[1, 1]
      Ekbf <- twinACEfitbf2$VE$values[1, 1]

      totkbf <- Akbf + Ckbf + Ekbf

      Akbf_s <- Akbf / totkbf
      Ckbf_s <- Ckbf / totkbf
      Ekbf_s <- Ekbf / totkbf

      print("this was CTD bf")

      # =======================================================================
      # KURTOSIS IMPOSED ON THE TWIN DIFFERENCE SCORE
      # =======================================================================

      TdiffT_k  <- Kurtfun(Tdiff0, k)
      kaf_k     <- kurtosis(TdiffT_k)
      kafe_k    <- kaf_k - 3
      var_T1_k  <- twinT(df$var_T1, Tdiff0, TdiffT_k)
      var_T2_k  <- twinT(df$var_T2, Tdiff0, TdiffT_k)

      df_k <- as.data.frame(cbind(var_T1_k, var_T2_k, zygosity))
      df_k$var_T1_k <- as.numeric(df_k$var_T1_k)
      df_k$var_T2_k <- as.numeric(df_k$var_T2_k)

      twin1k_k  <- kurtosis(df_k$var_T1_k)
      twin1ke_k <- twin1k_k - 3
      twin2k_k  <- kurtosis(df_k$var_T2_k)
      twin2ke_k <- twin2k_k - 3

      colnames(df_k) <- c("var_T1", "var_T2", "zygosity")
      df_k$var_T1 <- as.numeric(df_k$var_T1)
      df_k$var_T2 <- as.numeric(df_k$var_T2)

      # ---- MDM --------------------------------------------------------------
      mzData <- subset(df_k, zygosity == "MZ")
      dzData <- subset(df_k, zygosity == "DZ")

      dataMZ <- subset(df_k, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModel_k1 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFit_k1 <- mxTryHard(twinACEModel_k1, extraTries = EXTRA_TRIES)
      sumACEfit_k1  <- summary(twinACEFit_k1)

      Au_k <- twinACEFit_k1$A$result[1, 1]
      Cu_k <- twinACEFit_k1$C$result[1, 1]
      Eu_k <- twinACEFit_k1$E$result[1, 1]

      totu_k <- Au_k + Cu_k + Eu_k

      Au_k_s <- Au_k / totu_k
      Cu_k_s <- Cu_k / totu_k
      Eu_k_s <- Eu_k / totu_k

      print("this was MDM _k")

      # ---- CTD --------------------------------------------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1
      ntv <- nv * 2

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModel_k2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                 estVC, ciACE)
      twinACEfit_k2   <- mxTryHard(twinACEModel_k2, extraTries = EXTRA_TRIES)
      sumACEfit_k2    <- summary(twinACEfit_k2)

      Ak_k <- twinACEfit_k2$VA$values[1, 1]
      Ck_k <- twinACEfit_k2$VC$values[1, 1]
      Ek_k <- twinACEfit_k2$VE$values[1, 1]

      totk_k <- Ak_k + Ck_k + Ek_k

      Ak_k_s <- Ak_k / totk_k
      Ck_k_s <- Ck_k / totk_k
      Ek_k_s <- Ek_k / totk_k

      print("this was CTD _k")

      # =======================================================================
      # BLOM NORMALISATION OF THE KURTOTIC DATA
      # =======================================================================

      # Long format with pair IDs, so both twins sit in the same distribution
      # and are normalised together.
      df_k_long <- df_k %>%
        group_by(zygosity) %>%
        mutate(pair_id = row_number()) %>%
        ungroup() %>%
        pivot_longer(
          c(var_T1, var_T2),
          names_to      = "twin",
          names_pattern = "var_T(\\d+)",
          values_to     = "score"
        ) %>%
        mutate(
          twin     = as.integer(twin),
          pair_uid = paste(zygosity, pair_id, sep = "-")
        )

      # Normalise with the Blom rank based transformation, then go back to wide.
      df_blom_long <- df_k_long %>%
        mutate(score_kurt_blom = rcompanion::blom(score)) %>%
        select(zygosity, pair_uid, twin, score_kurt_blom)

      df_blom_wide <- df_blom_long %>%
        mutate(twin = paste0("var_T", twin)) %>%
        tidyr::pivot_wider(names_from = twin, values_from = score_kurt_blom) %>%
        arrange(factor(zygosity, levels = c("MZ", "DZ")), pair_uid) %>%
        select(var_T1, var_T2, zygosity)

      df_b      <- df_blom_wide
      TdiffT_b  <- df_b$var_T1 - df_b$var_T2
      kaf_b     <- kurtosis(TdiffT_b)
      kafe_b    <- kaf_b - 3
      twin1k_b  <- kurtosis(df_b$var_T1)
      twin1ke_b <- twin1k_b - 3
      twin2k_b  <- kurtosis(df_b$var_T2)
      twin2ke_b <- twin2k_b - 3

      # ---- re-estimate after normalisation ----------------------------------

      # ---- MDM --------------------------------------------------------------
      mzData <- subset(df_b, zygosity == "MZ")
      dzData <- subset(df_b, zygosity == "DZ")

      dataMZ <- subset(df_b, select = -zygosity)
      selVars <- c("T1", "T2")
      names(dataMZ) <- selVars

      twinACEModel_b1 <- mxModel(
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
                 lbound = .01, ubound = 10, label = "e", name = "Z"),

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

      twinACEFit_b1 <- mxTryHard(twinACEModel_b1, extraTries = EXTRA_TRIES)
      sumACEfit_b1  <- summary(twinACEFit_b1)

      Au_b <- twinACEFit_b1$A$result[1, 1]
      Cu_b <- twinACEFit_b1$C$result[1, 1]
      Eu_b <- twinACEFit_b1$E$result[1, 1]

      totu_b <- Au_b + Cu_b + Eu_b

      Au_b_s <- Au_b / totu_b
      Cu_b_s <- Cu_b / totu_b
      Eu_b_s <- Eu_b / totu_b

      print("this was MDM _b")

      # ---- CTD --------------------------------------------------------------
      svVA <- x + 0.05
      svVC <- y + 0.05
      svVE <- z + 0.05
      svMe <- 0

      nv  <- 1
      ntv <- nv * 2

      selVars <- c("var_T1", "var_T2")

      meantrait <- mxMatrix(type = "Full", nrow = 1, ncol = ntv, free = TRUE,
                            values = svMe, labels = c("mean", "mean"),
                            name = "meantrait")

      covA <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVA, label = "VA11", name = "VA", lbound = 0.001)
      covC <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVC, label = "VC11", name = "VC", lbound = 0.001)
      covE <- mxMatrix(type = "Symm", nrow = nv, ncol = nv, free = TRUE,
                       values = svVE, label = "VE11", name = "VE", lbound = 0.001)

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

      twinACEModel_b2 <- mxModel("oneACEvc", pars, modelMZ, modelDZ, multi,
                                 estVC, ciACE)
      twinACEfit_b2   <- mxTryHard(twinACEModel_b2, extraTries = EXTRA_TRIES)
      sumACEfit_b2    <- summary(twinACEfit_b2)

      Ak_b <- twinACEfit_b2$VA$values[1, 1]
      Ck_b <- twinACEfit_b2$VC$values[1, 1]
      Ek_b <- twinACEfit_b2$VE$values[1, 1]

      totk_b <- Ak_b + Ck_b + Ek_b

      Ak_b_s <- Ak_b / totk_b
      Ck_b_s <- Ck_b / totk_b
      Ek_b_s <- Ek_b / totk_b

      print("this was CTD _b")

      # ---- store this replication -------------------------------------------
      kurtcheck4[i, ] <- c(x, y, z, k,
                           twin1ke0, twin2ke0, kbfe0,
                           twin1ke_k, twin2ke_k, kafe_k,
                           twin1ke_b, twin2ke_b, kafe_b,
                           Aubf_s, Cubf_s, Eubf_s,
                           Akbf_s, Ckbf_s, Ekbf_s,
                           Au_k_s, Cu_k_s, Eu_k_s,
                           Ak_k_s, Ck_k_s, Ek_k_s,
                           Au_b_s, Cu_b_s, Eu_b_s,
                           Ak_b_s, Ck_b_s, Ek_b_s
      )

      if (i %% 5 == 0) cat("Progress:", i, "/ 1000\n")
      if (i %% 5 == 0) cat("Progress:", j, "/ 9\n")
      if (i %% 5 == 0) cat("Progress:", k, "/ 11\n")
      end_time <- Sys.time()
      if (i %% 5 == 0) print(end_time - start_time)
    }

    # ---- save this condition ------------------------------------------------
    filename <- paste0(save_dir, "kurtcheck4_var", j, "_k", k, "_251021.rds")
    saveRDS(kurtcheck4, file = filename)
    cat("Saved:", filename, "\n")

    # ---- free memory before the next condition ------------------------------
    rm(kurtcheck4, df, df_b, df_k, df_blom_wide, df_blom_long, df_k_long,
       twinACEFitbf1, twinACEfitbf2,
       twinACEFit_k1, twinACEfit_k2,
       twinACEFit_b1, twinACEfit_b2)
    gc()
  }
}


# ------------------------------------------------------------------------------
# 6a. STEP 4: RELOAD AND AGGREGATE
# ------------------------------------------------------------------------------

save_dir <- STEP4_RELOAD_DIR

# All .rds files of step 4.
files <- list.files(save_dir, pattern = "^kurtcheck4_var\\d+_k[^_]+_\\d+\\.rds$",
                    full.names = TRUE)

# Strip the trailing "_<timestamp>" from each file name.
for (f in files) {
  new_name <- sub("_(\\d+)\\.rds$", ".rds", f)   # remove last underscore + digits
  if (f != new_name) {
    file.rename(f, new_name)
    cat("Renamed:", basename(f), "->", basename(new_name), "\n")
  }
}

# Read them into one list.
files_clean  <- list.files(save_dir, pattern = "^kurtcheck4_var\\d+_k[^_]+\\.rds$",
                           full.names = TRUE)
results_list <- lapply(files_clean, readRDS)
listktest4   <- results_list

# Mean and SD of every column, per condition.
meanskcheck4 <- sapply(listktest4, function(x) apply(x, 2, mean))
sdskcheck4   <- sapply(listktest4, function(x) apply(x, 2, sd))

sdskcheck4   <- t(sdskcheck4)
meanskcheck4 <- t(meanskcheck4)
colnames(sdskcheck4)   <- paste0(colnames(sdskcheck4),   " SD")
colnames(meanskcheck4) <- paste0(colnames(meanskcheck4), " means")

meanskcheck4  <- round(meanskcheck4, 3)
matrixkcheck4 <- as.data.frame(round(cbind(meanskcheck4, sdskcheck4), 3))

glimpse(matrixkcheck4)

saveRDS(
  listktest4,
  file = file.path(FINAL_DIR, "sim_kurt_step_4_list_251117.rds")
)

write.csv(
  matrixkcheck4,
  file = file.path(FINAL_DIR, "sim_kurt_step_4_251117.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# 6b. STEP 4 FIGURES
# ------------------------------------------------------------------------------

# ---- Reshape the summary matrix to long format -------------------------------

## 1. Start from the summary matrix and add an id
df <- matrixkcheck4 %>%
  mutate(
    id        = row_number(),
    imposed_c = `imposed c means`
  )

## 2. Identify the mean and SD columns for component x method x condition
cols_means <- grep("^(A|C|E) (MDM|CTD) (bf|kurt|blom) means$", names(df), value = TRUE)
cols_sd    <- grep("^(A|C|E) (MDM|CTD) (bf|kurt|blom) SD$",    names(df), value = TRUE)

## 3. Long format for the means
df_means <- df %>%
  select(id, imposed_c, all_of(cols_means)) %>%
  pivot_longer(
    cols          = all_of(cols_means),
    names_to      = c("component", "method", "condition"),
    names_pattern = "(A|C|E) (MDM|CTD) (bf|kurt|blom) means",
    values_to     = "mean"
  )

## 4. Long format for the SDs
df_sd <- df %>%
  select(id, imposed_c, all_of(cols_sd)) %>%
  pivot_longer(
    cols          = all_of(cols_sd),
    names_to      = c("component", "method", "condition"),
    names_pattern = "(A|C|E) (MDM|CTD) (bf|kurt|blom) SD",
    values_to     = "sd"
  )

## 5. Join means and SDs, one to one via id
df_full <- df_means %>%
  left_join(df_sd,
            by = c("id", "imposed_c", "component", "method", "condition")) %>%
  mutate(
    component = factor(component, levels = c("A", "C", "E")),
    method    = factor(method,    levels = c("MDM", "CTD")),
    condition = factor(condition, levels = c("bf", "kurt", "blom"),
                       labels = c("Before", "Kurtosis", "Blom"))
  )

## 6. MDM minus CTD per row
df_diff_id <- df_full %>%
  select(id, imposed_c, component, condition, method, mean, sd) %>%
  pivot_wider(
    names_from  = method,
    values_from = c(mean, sd)
  ) %>%
  mutate(
    diff_mean = mean_MDM - mean_CTD,
    # propagate the uncertainty from the MDM and CTD SDs
    diff_sd   = sqrt(sd_MDM^2 + sd_CTD^2),
    diff_low  = diff_mean - diff_sd,
    diff_high = diff_mean + diff_sd
  )

df_diff <- df_diff_id

## 7. MDM minus CTD (mean +/- 1 SD) by c, for A, C, E and before / kurt / blom
ggplot(df_diff,
       aes(x     = imposed_c,
           y     = diff_mean,
           color = condition,
           fill  = condition,
           group = condition)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_ribbon(aes(ymin = diff_low, ymax = diff_high),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ component, scales = "free_y") +
  labs(
    title    = "Difference Between MDM and CTD Estimates (A, C, E)",
    subtitle = "Lines = mean(MDM - CTD), ribbons = +/-1 SD\nBefore vs Kurtosis vs Blom normalization",
    x        = "Imposed kurtosis parameter (c)",
    y        = "MDM - CTD",
    color    = "Condition",
    fill     = "Condition"
  ) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "grey92"),
    panel.grid.minor = element_blank()
  )


# ---- One figure per component ------------------------------------------------

plot_component <- function(comp) {
  df_diff %>%
    filter(component == comp) %>%
    ggplot(aes(x     = imposed_c,
               y     = diff_mean,
               color = condition,
               fill  = condition,
               group = condition)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_ribbon(aes(ymin = diff_low, ymax = diff_high),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    labs(
      title    = paste0("MDM - CTD Differences for Component ", comp),
      subtitle = "Mean difference +/-1 SD\nConditions: Before, Kurtosis, Blom",
      x        = "Imposed kurtosis parameter (c)",
      y        = "MDM - CTD",
      color    = "Condition",
      fill     = "Condition"
    ) +
    theme_bw(base_size = 14) +
    theme(
      strip.background = element_rect(fill = "grey92"),
      panel.grid.minor = element_blank()
    )
}

plot_A <- plot_component("A")
plot_C <- plot_component("C")
plot_E <- plot_component("E")

plot_A
plot_C
plot_E


# ---- Alternative layout, faceted per ACE condition, as in step 3 -------------

df <- matrixkcheck4 %>%
  mutate(
    id        = row_number(),
    imposed_c = `imposed c means`,
    A_true    = `A means`,
    C_true    = `C means`,
    E_true    = `E means`
  )

cols_means <- grep("^(A|C|E) (MDM|CTD) (bf|kurt|blom) means$", names(df), value = TRUE)
cols_sd    <- grep("^(A|C|E) (MDM|CTD) (bf|kurt|blom) SD$",    names(df), value = TRUE)

df_means <- df %>%
  select(id, imposed_c, A_true, C_true, E_true, all_of(cols_means)) %>%
  pivot_longer(
    cols          = all_of(cols_means),
    names_to      = c("component", "method", "condition"),
    names_pattern = "(A|C|E) (MDM|CTD) (bf|kurt|blom) means",
    values_to     = "mean"
  )

df_sd <- df %>%
  select(id, imposed_c, all_of(cols_sd)) %>%
  pivot_longer(
    cols          = all_of(cols_sd),
    names_to      = c("component", "method", "condition"),
    names_pattern = "(A|C|E) (MDM|CTD) (bf|kurt|blom) SD",
    values_to     = "sd"
  )

df_full <- df_means %>%
  left_join(df_sd,
            by = c("id", "imposed_c", "component", "method", "condition")) %>%
  mutate(
    component = factor(component, levels = c("A", "C", "E")),
    method    = factor(method,    levels = c("MDM", "CTD")),
    condition = factor(condition, levels = c("bf", "kurt", "blom"),
                       labels = c("Before", "Kurtosis", "Blom"))
  )

df_diff_id <- df_full %>%
  select(id, imposed_c, component, condition, method,
         mean, sd, A_true, C_true, E_true) %>%
  pivot_wider(
    names_from  = method,
    values_from = c(mean, sd)
  ) %>%
  mutate(
    diff_mean = mean_MDM - mean_CTD,
    diff_sd   = sqrt(sd_MDM^2 + sd_CTD^2),
    facet_label = paste0(
      "A=", round(A_true, 2),
      " C=", round(C_true, 2),
      " E=", round(E_true, 2)
    )
  )

plot_diff_component_facets <- function(comp) {
  df_diff_id %>%
    filter(component == comp) %>%
    ggplot(aes(x     = imposed_c,
               y     = diff_mean,
               color = condition,
               fill  = condition,
               group = condition)) +

    # zero line
    geom_hline(yintercept = 0,
               linetype  = "dashed",
               color     = "grey40",
               linewidth = 0.4) +

    # SD ribbon (+/-1 SD)
    geom_ribbon(aes(ymin = diff_mean - diff_sd,
                    ymax = diff_mean + diff_sd),
                alpha = 0.12,
                color = NA) +

    geom_line(linewidth = 0.9) +
    geom_point(size = 1.7) +

    # one panel per ACE combination
    facet_wrap(~ facet_label, ncol = 4) +

    scale_color_manual(
      name   = "Kurtosis_condition",
      values = c(
        "Before"   = "#D55E00",   # orange/red
        "Kurtosis" = "#009E73",   # green
        "Blom"     = "#0072B2"    # blue
      )
    ) +
    scale_fill_manual(
      name   = "Kurtosis_condition",
      values = c(
        "Before"   = "#D55E00",
        "Kurtosis" = "#009E73",
        "Blom"     = "#0072B2"
      )
    ) +

    labs(
      title = paste0("diff ", comp, " MDM - CTD per ACE"),
      x     = "imposed kurtosis",
      y     = "difference (MDM - CTD)"
    ) +

    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95"),
      strip.text       = element_text(face = "bold"),
      legend.position  = "right"
    )
}

plot_A <- plot_diff_component_facets("A")
plot_C <- plot_diff_component_facets("C")
plot_E <- plot_diff_component_facets("E")

plot_A
plot_C
plot_E


# ---- Does Blom normalisation reduce the bias more than nothing does? ---------
# Compares the MDM minus CTD gap under the kurtosis condition with the gap under
# the Blom condition.

glimpse(df_diff_id)

df_kurt_blom <- df_diff_id %>%
  filter(condition %in% c("Kurtosis", "Blom")) %>%
  select(id, imposed_c, component, condition, diff_mean, diff_sd,
         A_true, C_true, E_true, facet_label) %>%
  pivot_wider(
    names_from  = condition,
    values_from = c(diff_mean, diff_sd)
  ) %>%
  mutate(
    diff_mean_KminusB = diff_mean_Kurtosis - diff_mean_Blom,
    diff_sd_KminusB   = sqrt(diff_sd_Kurtosis^2 + diff_sd_Blom^2)
  )

ggplot(df_kurt_blom,
       aes(x = imposed_c,
           y = diff_mean_KminusB)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(aes(color = component), size = 0.9) +
  geom_point(aes(color = component), size = 2) +
  facet_wrap(~ facet_label, ncol = 4) +
  labs(
    title = "Difference: (MDM-CTD Kurtosis) - (MDM-CTD Blom)",
    y     = "Kurtosis bias minus Blom bias",
    x     = "Imposed kurtosis"
  ) +
  theme_bw()

# ==============================================================================
# End of script
# ==============================================================================
