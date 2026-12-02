# ==============================================================================
# Expected twin correlation in a mixed MZ / DZ sample of unknown zygosity
# ==============================================================================
# ==============================================================================
# READ THIS FIRST
# ==============================================================================
# Everything below in this header is documentation and review notes. From the
# line marked "START OF SCRIPT" onward, the comments describe only what the code
# does, so the body of the script stays readable for anyone using it.
#
# ------------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
# ------------------------------------------------------------------------------
# It works out what a single pooled twin correlation looks like when MZ and DZ
# pairs are analysed together without knowing who is who. Twin data are
# simulated under a known ACE model, the MZ and DZ pairs are pooled, and one
# correlation is computed across all pairs. Because that correlation mixes the
# MZ and the DZ correlation, it depends both on the true variance components and
# on the MZ share of the sample.
#
# Three blocks, identical except for which variance component is varied:
#
#   Block A   A runs from .10 to .90, C and E split the remainder  ->  average_simA
#   Block C   C runs from .10 to .90, A and E split the remainder  ->  average_simC
#   Block E   E runs from .10 to .90, A and C split the remainder  ->  average_simE
#
# Each block crosses its 9 variance conditions with 9 MZ : DZ ratios, from 50 MZ
# and 450 DZ pairs up to 450 MZ and 50 DZ pairs. The total is always 500 pairs.
# That is 81 conditions per block, each replicated N_REP times, and no models
# are fitted: only cor(var_T1, var_T2) is recorded.
#
# The three blocks are then stacked into one data frame and plotted several
# ways. 
#
# ------------------------------------------------------------------------------
# HOW TO RUN
# ------------------------------------------------------------------------------
# 1. Edit the CONFIGURATION block (OUT_DIR, N_REP).
# 2. Run the file top to bottom. The plotting sections need all three blocks to
#    have run, because they use average_simA, average_simC and average_simE.
#
# RUNTIME: 3 blocks x 81 conditions x N_REP simulations of 500 pairs. At
# N_REP = 1000 that is 243,000 calls to umx_make_TwinData, which takes a while
# but needs no model fitting. Set N_REP to a small number for a test run first.
#
# ------------------------------------------------------------------------------
# OUTPUT
# ------------------------------------------------------------------------------
#   combined_scatter_plots.png              A against C, coloured by correlation
#   combined_expected_twin_correlations.png the same in three line panels
#   sim_rtwin_260513.png                    the final figure
#
# The write.table() calls that would save average_simA, average_simC and
# average_simE to disk are commented out in the original, so the three tables
# live only in the R session. Uncomment them if you want the numbers on disk.
#
# ------------------------------------------------------------------------------
# Associated manuscript
#   Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the
#   Normal Finite-Mixture-Distribution Twin Model.
#   Preprint: https://doi.org/10.31234/osf.io/rkxgp_v1
#   Correspondence: Bruno Sauce (b.sauce@vu.nl)
#
# Requirements: R >= 4.0, plus the packages loaded below.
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
library(umx)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(gridExtra)

# ---- CONFIGURATION -----------------------------------------------------------

# Working directory. All figures are written here.
OUT_DIR <- #put your own directory here
OUT_DIR <- "C:/Users/mkr533/OneDrive - Vrije Universiteit Amsterdam/PhD/MDM project RMII/Data Analysis/sharable scripts"

# Replications per condition. Original: 1000.
N_REP <- 1000

setwd(OUT_DIR)
set.seed(2222)

# ---- end configuration -------------------------------------------------------


# ==============================================================================
# 1. BLOCK A: VARYING THE ADDITIVE GENETIC COMPONENT
# ==============================================================================
# A runs from .10 to .90 while C and E split the remainder equally. Each of the
# nine variance conditions is crossed with nine MZ : DZ ratios, and for every
# replication the pooled twin correlation over all 500 pairs is recorded.
# ==============================================================================

# Variables saved per replication.
columns <- c("rtwin", "prop mz", "prop dz", "a", "c", "e")

# One row per replication, one column per saved variable.
Testdfr <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfr) <- columns

# Storage for the per-condition data frames.
Testr <- list()

# ---- Variance component conditions -------------------------------------------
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

# ---- MZ : DZ conditions ------------------------------------------------------
# Number of MZ and DZ pairs; every condition totals 500 pairs.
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

# ---- Simulate ----------------------------------------------------------------
for (k in 1:nrow(variancecomp)) {
  for (j in 1:nrow(propMZDZ)) {
    for (i in 1:nrow(Testdfr)) {

      x <- propMZDZ[j, 1]       # number of MZ pairs
      y <- propMZDZ[j, 2]       # number of DZ pairs
      a <- variancecomp[k, 1]   # true A
      c <- variancecomp[k, 2]   # true C
      e <- variancecomp[k, 3]   # true E

      # simulate data
      df <- umx_make_TwinData(nMZpairs = x, nDZpairs = y, AA = a, CC = c, EE = e)

      # one correlation over the pooled MZ and DZ pairs
      r <- cor(df$var_T1, df$var_T2)

      Testdfr[i, ] <- c(r, x, y, a, c, e)
    }
    condition_name <- paste("var", k, "prop", j, sep = "_")
    Testr[[condition_name]] <- Testdfr
  }
}

# ---- Average over replications, per condition --------------------------------

# Empty list to store the averages.
averages_list <- list()

for (condition in names(Testr)) {

  # the data frame for the current condition
  df_condition <- Testr[[condition]]

  # mean of each column
  avg_condition <- colMeans(df_condition, na.rm = TRUE)

  # as a one-row data frame
  avg_df <- as.data.frame(t(avg_condition))

  # add the condition name as a column
  avg_df$condition <- condition

  averages_list[[condition]] <- avg_df
}

# Combine all averages into a single data frame.
averages_df <- do.call(rbind, averages_list)

rownames(averages_df) <- NULL

average_simA <- averages_df

# write.table(averages_df1, file = "average_simA", col.names = TRUE, row.names = FALSE)


# ==============================================================================
# 2. BLOCK C: VARYING THE SHARED ENVIRONMENT COMPONENT
# ==============================================================================
# Identical to block A except that C runs from .10 to .90 while A and E split
# the remainder equally.
# ==============================================================================

columns <- c("rtwin", "prop mz", "prop dz", "a", "c", "e")

Testdfr <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfr) <- columns

Testr <- list()

# ---- Variance component conditions -------------------------------------------
var1 <- c(.45, .10, .45)
var2 <- c(.40, .20, .40)
var3 <- c(.35, .30, .35)
var4 <- c(.30, .40, .30)
var5 <- c(.25, .50, .25)
var6 <- c(.20, .60, .20)
var7 <- c(.15, .70, .15)
var8 <- c(.10, .80, .10)
var9 <- c(.05, .90, .05)

variancecomp <- matrix(c(var1, var2, var3, var4, var5,
                         var6, var7, var8, var9),
                       ncol = 3, byrow = TRUE)
colnames(variancecomp) <- c("A", "C", "E")

# ---- MZ : DZ conditions ------------------------------------------------------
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

# ---- Simulate ----------------------------------------------------------------
for (k in 1:nrow(variancecomp)) {
  for (j in 1:nrow(propMZDZ)) {
    for (i in 1:nrow(Testdfr)) {

      x <- propMZDZ[j, 1]       # number of MZ pairs
      y <- propMZDZ[j, 2]       # number of DZ pairs
      a <- variancecomp[k, 1]   # true A
      c <- variancecomp[k, 2]   # true C
      e <- variancecomp[k, 3]   # true E

      # simulate data
      df <- umx_make_TwinData(nMZpairs = x, nDZpairs = y, AA = a, CC = c, EE = e)

      r <- cor(df$var_T1, df$var_T2)

      Testdfr[i, ] <- c(r, x, y, a, c, e)
    }
    condition_name <- paste("var", k, "prop", j, sep = "_")
    Testr[[condition_name]] <- Testdfr
  }
}

# ---- Average over replications, per condition --------------------------------

averages_list <- list()

for (condition in names(Testr)) {

  df_condition <- Testr[[condition]]

  avg_condition <- colMeans(df_condition, na.rm = TRUE)

  avg_df <- as.data.frame(t(avg_condition))

  avg_df$condition <- condition

  averages_list[[condition]] <- avg_df
}

averages_df <- do.call(rbind, averages_list)

rownames(averages_df) <- NULL

average_simC <- averages_df

# write.table(averages_df, file = "average_simC", col.names = TRUE, row.names = FALSE)


# ==============================================================================
# 3. BLOCK E: VARYING THE UNIQUE ENVIRONMENT COMPONENT
# ==============================================================================
# Identical to blocks A and C except that E runs from .10 to .90 while A and C
# split the remainder equally.
# ==============================================================================

columns <- c("rtwin", "prop mz", "prop dz", "a", "c", "e")

Testdfr <- data.frame(matrix(nrow = N_REP, ncol = length(columns)))
colnames(Testdfr) <- columns

Testr <- list()

# ---- Variance component conditions -------------------------------------------
var1 <- c(.45, .45, .10)
var2 <- c(.40, .40, .20)
var3 <- c(.35, .35, .30)
var4 <- c(.30, .30, .40)
var5 <- c(.25, .25, .50)
var6 <- c(.20, .20, .60)
var7 <- c(.15, .15, .70)
var8 <- c(.10, .10, .80)
var9 <- c(.05, .05, .90)

variancecomp <- matrix(c(var1, var2, var3, var4, var5,
                         var6, var7, var8, var9),
                       ncol = 3, byrow = TRUE)
colnames(variancecomp) <- c("A", "C", "E")

# ---- MZ : DZ conditions ------------------------------------------------------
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

# ---- Simulate ----------------------------------------------------------------
for (k in 1:nrow(variancecomp)) {
  for (j in 1:nrow(propMZDZ)) {
    for (i in 1:nrow(Testdfr)) {

      x <- propMZDZ[j, 1]       # number of MZ pairs
      y <- propMZDZ[j, 2]       # number of DZ pairs
      a <- variancecomp[k, 1]   # true A
      c <- variancecomp[k, 2]   # true C
      e <- variancecomp[k, 3]   # true E

      # simulate data
      df <- umx_make_TwinData(nMZpairs = x, nDZpairs = y, AA = a, CC = c, EE = e)

      r <- cor(df$var_T1, df$var_T2)

      Testdfr[i, ] <- c(r, x, y, a, c, e)
    }
    condition_name <- paste("var", k, "prop", j, sep = "_")
    Testr[[condition_name]] <- Testdfr
  }
}

# ---- Average over replications, per condition --------------------------------

averages_list <- list()

for (condition in names(Testr)) {

  df_condition <- Testr[[condition]]

  avg_condition <- colMeans(df_condition, na.rm = TRUE)

  avg_df <- as.data.frame(t(avg_condition))

  avg_df$condition <- condition

  averages_list[[condition]] <- avg_df
}

averages_df <- do.call(rbind, averages_list)

rownames(averages_df) <- NULL

average_simE <- averages_df

# write.table(averages_df, file = "average_simE", col.names = TRUE, row.names = FALSE)


# ==============================================================================
# 4. COMBINE THE THREE BLOCKS
# ==============================================================================
# 81 rows per block, stacked in the order A, C, E. The MZ share is the number of
# MZ pairs over the 500 pairs in every condition.
# ==============================================================================

df_a <- rbind(average_simA, average_simC, average_simE)
df_a$prop_mz_ratio <- df_a$`prop mz` / 500

# If the three tables were saved to disk earlier, they can be read back instead
# of rerunning the simulations:
# df_a <- read.table("average_simA", header = TRUE)
# df_c <- read.table("average_simC", header = TRUE)
# df_e <- read.table("average_simE", header = TRUE)

df_combined <- df_a

# Proportion of MZ twins, recomputed on the combined frame.
df_combined <- df_combined %>%
  mutate(prop_mz_ratio = `prop mz` / (`prop mz` + `prop dz`))
head(df_combined)


# ==============================================================================
# 5. FIGURES
# ==============================================================================

# ---- 5a. A against C, coloured by the pooled correlation ---------------------
# Three MZ shares: 20 percent, 50 percent, 80 percent.

df_02 <- df_combined %>% filter(abs(prop_mz_ratio - 0.2) < 1e-6)
df_05 <- df_combined %>% filter(abs(prop_mz_ratio - 0.5) < 1e-6)
df_08 <- df_combined %>% filter(abs(prop_mz_ratio - 0.8) < 1e-6)

create_scatter_plot <- function(df, title) {
  ggplot(df, aes(x = c, y = a, color = rtwin)) +
    geom_point() +
    scale_color_gradientn(colors = c("blue", "red")) +
    labs(title = title,
         x     = "Shared Environmental Effects (C)",
         y     = "Additive Genetic Effects (A)",
         color = "Correlation") +
    theme_minimal()
}

plot_02 <- create_scatter_plot(df_02, "Proportion of MZ Twins = 0.2")
plot_05 <- create_scatter_plot(df_05, "Proportion of MZ Twins = 0.5")
plot_08 <- create_scatter_plot(df_08, "Proportion of MZ Twins = 0.8")

# Side by side, then saved.
combined_plot <- grid.arrange(plot_02, plot_05, plot_08, ncol = 3)
ggsave("combined_scatter_plots.png", plot = combined_plot, width = 30, height = 10)


# ---- 5b. The same three MZ shares as line panels -----------------------------

# The three MZ shares used below.
mz_proportions <- c(0.2, 0.5, 0.8)

df_little_mz <- df_a %>% filter(prop_mz_ratio == 0.2)
df_equal_mz  <- df_a %>% filter(prop_mz_ratio == 0.5)
df_lot_mz    <- df_a %>% filter(prop_mz_ratio == 0.8)

p1 <- ggplot(df_little_mz, aes(x = c, y = a, color = rtwin)) +
  geom_line() +
  scale_color_viridis_c() +
  labs(title = "Little MZ Twins (0.2)",
       x     = "Shared Environmental Effects (C)",
       y     = "Additive Genetic Effects (A)")

p2 <- ggplot(df_equal_mz, aes(x = c, y = a, color = rtwin)) +
  geom_line() +
  scale_color_viridis_c() +
  labs(title = "Equal MZ Twins (0.5)",
       x     = "Shared Environmental Effects (C)",
       y     = "Additive Genetic Effects (A)")

p3 <- ggplot(df_lot_mz, aes(x = c, y = a, color = rtwin)) +
  geom_line() +
  scale_color_viridis_c() +
  labs(title = "A Lot of MZ Twins (0.8)",
       x     = "Shared Environmental Effects (C)",
       y     = "Additive Genetic Effects (A)")

# Combined, with the legend caption below the panels.
combined_plot <- grid.arrange(p1, p2, p3, ncol = 3, bottom = "Correlation (rtwin)")

ggsave("combined_expected_twin_correlations.png", combined_plot,
       width = 24, height = 8)


# ---- 5c. Correlation against MZ share, one panel per varied component --------

str(df_combined)

# sim_focus labels each stacked row by position: the first 81 rows are block A,
# the next 81 block C, the last 81 block E.
df_plot <- df_combined %>%
  rename(
    prop_mz = `prop mz`,
    prop_dz = `prop dz`
  ) %>%
  mutate(
    sim_focus = rep(
      c("A varied", "C varied", "E varied"),
      each = 81
    ),
    varied_value = case_when(
      sim_focus == "A varied" ~ a,
      sim_focus == "C varied" ~ c,
      sim_focus == "E varied" ~ e
    ),
    prop_mz_percent = prop_mz_ratio * 100
  )

p <- ggplot(
  df_plot,
  aes(
    x     = prop_mz_percent,
    y     = rtwin,
    group = varied_value,
    color = varied_value
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ sim_focus, nrow = 1) +
  scale_x_continuous(
    breaks = seq(10, 90, 10),
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    x     = "Proportion MZ twins",
    y     = "Twin correlation",
    color = "Varied ACE\ncomponent"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.text      = element_text(face = "bold"),
    legend.position = "right"
  )

p


# ---- 5d. The same, with each line labelled by its full ACE combination -------

df_plot <- df_combined %>%
  rename(
    prop_mz = `prop mz`,
    prop_dz = `prop dz`
  ) %>%
  mutate(
    sim_focus = rep(
      c("A varied", "C varied", "E varied"),
      each = 81
    ),
    ace_label = paste0(
      "A = ", round(a, 2),
      ", C = ", round(c, 2),
      ", E = ", round(e, 2)
    ),
    varied_value = case_when(
      sim_focus == "A varied" ~ a,
      sim_focus == "C varied" ~ c,
      sim_focus == "E varied" ~ e
    ),
    prop_mz_percent = prop_mz_ratio * 100
  )

# One label per line, placed at the right hand end.
label_df <- df_plot %>%
  group_by(sim_focus, ace_label) %>%
  filter(prop_mz_percent == max(prop_mz_percent)) %>%
  ungroup()

p <- ggplot(
  df_plot,
  aes(
    x     = prop_mz_percent,
    y     = rtwin,
    group = ace_label,
    color = varied_value
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.8) +
  geom_text_repel(
    data         = label_df,
    aes(label = ace_label),
    size         = 3,
    direction    = "y",
    hjust        = 0,
    nudge_x      = 3,
    segment.size = 0.2,
    show.legend  = FALSE
  ) +
  facet_wrap(~ sim_focus, nrow = 1) +
  scale_x_continuous(
    breaks = seq(10, 90, 10),
    labels = function(x) paste0(x, "%"),
    limits = c(10, 112)
  ) +
  labs(
    x     = "Proportion MZ twins",
    y     = "Twin correlation",
    color = "Varied ACE\ncomponent"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.text      = element_text(face = "bold"),
    legend.position = "right"
  )

p


# ---- 5e. Final figure, discrete colour per varied value ---------------------
# This is the one saved as sim_rtwin_260513.png.

df_plot <- df_combined %>%
  rename(
    prop_mz = `prop mz`,
    prop_dz = `prop dz`
  ) %>%
  mutate(
    sim_focus = rep(c("A varied", "C varied", "E varied"), each = 81),
    varied_value = case_when(
      sim_focus == "A varied" ~ a,
      sim_focus == "C varied" ~ c,
      sim_focus == "E varied" ~ e
    ),
    varied_value_f = factor(
      round(varied_value, 1),
      levels = seq(0.1, 0.9, 0.1)
    )
  )

shade_df <- data.frame(
  ymin = seq(0,   0.9, 0.2),
  ymax = seq(0.1, 1.0, 0.2)
)

p <- ggplot(
  df_plot,
  aes(
    x     = prop_mz_ratio,
    y     = rtwin,
    group = interaction(sim_focus, varied_value_f),
    color = varied_value_f
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  facet_wrap(~ sim_focus, nrow = 1) +
  scale_x_continuous(
    breaks = seq(0.1, 0.9, 0.1),
    limits = c(0.1, 0.9),
    labels = c(".1", ".2", ".3", ".4", ".5", ".6", ".7", ".8", ".9")
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.1)
  ) +
  scale_color_manual(
    values = c(
      "0.1" = "#6A00A8",
      "0.2" = "#3366CC",
      "0.3" = "#009E9A",
      "0.4" = "#1FA64A",
      "0.5" = "#7BC043",
      "0.6" = "#FDBF00",
      "0.7" = "#FF7F0E",
      "0.8" = "#F04E23",
      "0.9" = "#E41A1C"
    ),
    name = "Varied ACE\ncomponent\nvalue"
  ) +
  labs(
    x = "Proportion MZ twins",
    y = "Twin correlation"
  ) +
  theme_classic(base_size = 20) +
  theme(
    strip.text      = element_text(face = "bold", size = 15),
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title      = element_text(size = 15),
    legend.title    = element_text(size = 13),
    legend.text     = element_text(size = 12),
    legend.position = "right",
    legend.key.size = unit(1.2, "lines")
  )

p

ggsave(
  "sim_rtwin_260513.png",
  p,
  width  = 13,
  height = 6,
  dpi    = 300,
  bg     = "white"
)

# ==============================================================================
# End of script
# ==============================================================================
