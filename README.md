# Twin Analyses Without Zygosity Information: simulation scripts

R scripts for the simulation studies in *Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the Normal Finite-Mixture-Distribution Twin Model*.

## Purpose

The classical twin design (CTD) estimates additive genetic (A), shared environmental (C) and unique environmental (E) variance by comparing monozygotic (MZ) and dizygotic (DZ) twins. That requires knowing each pair's zygosity. The normal finite-mixture-distribution model (MDM; Neale, 2003) gets around this: every pair contributes to an MZ-shaped and a DZ-shaped likelihood, weighted by an estimated mixing proportion (pMZ). The model can then estimate A, C and E, as well as each pair's posterior probability of being MZ or DZ, without any zygosity labels.

The MDM depends on the assumption that twin scores are bivariate normal within each zygosity group. This assumption cannot be checked when zygosity is unknown. These scripts use simulation to test how well the MDM recovers variance components compared with the CTD (fitted with the true zygosity labels) under different conditions:

- sample size
- true A, C and E values
- the MZ : DZ ratio
- non-normality (kurtosis) of the phenotype, imposed in several ways
- univariate and bivariate (two correlated traits) models

The scripts also explore how a pooled twin correlation behaves when MZ and DZ pairs are mixed, and whether rank-based (Blom) normalisation fixes the bias that kurtosis introduces.

## Associated publication

Kuijper, M. I., van der Laan, C., Hofman, A., van Bergen, E., & Sauce, B. Twin Analyses Without Zygosity Information: The Promise and Pitfalls of the Normal Finite-Mixture-Distribution Twin Model.

Preprint: https://doi.org/10.31234/osf.io/rkxgp_v1

## File descriptions

| Script | What it does |
|---|---|
| `Sim_uni_prob_stnd_small_N_clean.R` | Main **univariate** simulation. Fits the MDM (zygosity unknown) and CTD (zygosity known) to each simulated data set across four studies, each varying one factor: (1) sample size, 100 to 600 pairs; (2) true A/C/E values; (3) kurtosis imposed on the within-pair difference score; (4) MZ : DZ ratio from .10 to .90. Saves standardised A, C and E from both models and the per-pair posterior P(MZ) and P(DZ). Data are generated with `umx::umx_make_TwinData`. |
| `sim_small_N_bi_clean.R` | **Bivariate** counterpart of the script above. Simulates two correlated traits (rA = rC = rE = .70) under a Cholesky ACE model and compares the bivariate MDM with the bivariate CTD (based on Maes' `twoACEvc`). Three blocks: (1) sample size, 200 to 10,000 pairs; (2) kurtosis on trait A only; (3) 13 combinations of true ACE values for the two traits. Saves standardised A, C and E per trait, rA, rC and rE, and the per-pair posteriors. Produces an overview figure (`BI_ACE_overview_by_condition.pdf`). |
| `sim_rtwin_3versions_clean.R` | No model fitting. Shows what a single **pooled twin correlation** looks like when MZ and DZ pairs are analysed together without zygosity labels. Varies A, C or E (three blocks) across nine MZ : DZ ratios at 500 pairs, records the pooled correlation and plots it against the MZ proportion (final figure: `sim_rtwin_260513.png`). |
| `kurtosis_sim_clean.R` | In-depth look at **kurtosis** in the univariate MDM, in four steps. Step 1: how kurtosis imposed on the twin difference score carries over to the marginal twin scores. Step 2: compares three ways of imposing kurtosis (on one twin, on both twins, on the difference score). Step 3: fits the MDM and CTD before and after each of the three manipulations. Step 4: fits the MDM and CTD on raw data, on kurtotic data, and after Blom normalisation, to test whether normalisation removes the bias. Steps 3 and 4 save one `.rds` per condition so an interrupted run can be resumed. |
| `bi_kurt_clean.R` | **Bivariate kurtosis** simulation. Imposes kurtosis on the within-pair difference of trait A only, or of both traits, across 11 values of the kurtosis parameter c, and compares the bivariate MDM with the CTD. Saves one `.rds` per (condition, c) combination, then summarises them into `ACE_summary_MDM_vs_CTD_by_c.csv` and plots the MDM minus CTD difference. |

### A note on the kurtosis parameter

Kurtosis is introduced with the Cornish-Fisher transformation used by Benyamin et al. (2006): y = x + (c / 24)(x^3 - 3x). The parameter **c is not the excess kurtosis itself**. The scripts use c in {-2, -1, -.75, -.5, -.25, 0, .25, .5, .75, 1, 2}, which gives realised excess kurtosis of roughly -1.01 to 4.15 (lookup vector `klist` in the scripts).

## Software requirements

- **R** >= 4.0
- **OpenMx** >= 2.19 (all model fitting)
- **umx** >= 4.0 (data generation in `Sim_uni_prob_stnd_small_N_clean.R` and `sim_rtwin_3versions_clean.R`)
- **MASS** (`mvrnorm`, data generation in the bivariate and kurtosis scripts)
- **moments** (kurtosis)
- **rcompanion** (Blom normalisation)
- **psych**, **mvtnorm**
- **tidyverse** packages: dplyr, tidyr, ggplot2, purrr, stringr, tibble
- **janitor**, **ggrepel**, **gridExtra**

Install everything at once:

```r
install.packages(c("OpenMx", "umx", "MASS", "moments", "rcompanion", "psych",
                   "mvtnorm", "dplyr", "tidyr", "ggplot2", "purrr", "stringr",
                   "tibble", "janitor", "ggrepel", "gridExtra"))
```

If `MASS` is attached after `dplyr`, `MASS::select` masks `dplyr::select` and some of the summary code will fail. Call `dplyr::select()` explicitly or detach `MASS` if this happens.

## Instructions

The five scripts are **independent** of one another. You can run them in any order, and none needs output from another. Each script simulates its own data. A logical reading order that follows the paper:

1. `sim_rtwin_3versions_clean.R`: why a pooled twin correlation still carries information about A and C (fast, no model fitting)
2. `Sim_uni_prob_stnd_small_N_clean.R`: main univariate results
3. `kurtosis_sim_clean.R`: univariate kurtosis in depth
4. `sim_small_N_bi_clean.R`: main bivariate results
5. `bi_kurt_clean.R`: bivariate kurtosis

For each script:

1. **Edit the CONFIGURATION block** at the top. Set the output directory (or directories) as a quoted path, for example `OUT_DIR <- "C:/path/to/output/"`. Where a folder path is pasted directly onto a file name, keep the trailing slash.
2. **Do a test run first.** Set `N_REP` (replications per condition) to something small, such as 5. The original analyses used `N_REP = 1000`.
3. **Run the full script** top to bottom, or section by section. Within a script, the study blocks share only the functions and objects defined at the top, so they can also be run one at a time.

**Runtime.** At 1000 replications, every script except `sim_rtwin_3versions_clean.R` involves tens of thousands of OpenMx fits with `mxTryHard`, which takes days on a single core. Running one block or condition per R session, or spreading conditions across machines, is recommended. `kurtosis_sim_clean.R` (steps 3 and 4) and `bi_kurt_clean.R` save results per condition, so an interrupted run can pick up where it stopped.

**Reproducibility.** All scripts set `set.seed(2222)`. Results only reproduce exactly if blocks are run in the original order within a script, because each block continues the same random number stream.

## Data availability

**No external data are needed.** Every data set analysed by these scripts is simulated inside the scripts themselves, so the repository contains code only. Running the scripts with the settings above regenerates the simulated data and results.

The paper also includes an empirical application using Math Garden (Rekentuin) data from twin pairs. Those data and the code for that analysis are **not** part of this repository. Data access requests can be sent to the Prowise Learn team or Abe Hofman. 

## Contact information

- **corresponding author:** Bruno Sauce, Vrije Universiteit Amsterdam, b.sauce@vu.nl
- **Questions about the code/paper:** Madelief Kuijper, Vrije Universiteit Amsterdam, m.i.kuijper@vu.nl

## References

- Benyamin, B., Deary, I. J., & Visscher, P. M. (2006). Precision and bias of a normal finite mixture distribution model to analyze twin data when zygosity is unknown. *Behavior Genetics, 36*(6), 935-946. https://doi.org/10.1007/s10519-006-9086-3
- Neale, M. C. (2003). A finite mixture distribution model for data collected from twins. *Twin Research, 6*(3), 235-239. https://doi.org/10.1375/136905203765693898
- Neale, M. C., & Maes, H. H. M. (2004). *Methodology for Genetic Studies of Twins and Families.* Dordrecht: Kluwer.
- Neale, M. C., Hunter, M. D., Pritikin, J. N., et al. (2016). OpenMx 2.0: Extended structural equation and statistical modeling. *Psychometrika, 81*(2), 535-549. https://doi.org/10.1007/s11336-014-9435-8
- Bates, T. C., Maes, H., & Neale, M. C. (2019). umx: Twin and path-based structural equation modeling in R. *Twin Research and Human Genetics, 22*(1), 27-41. https://doi.org/10.1017/thg.2019.2
- The bivariate ACE model code and helper functions are adapted from Hermine Maes' course materials (`twoACEvc` and `miFunctions`).
