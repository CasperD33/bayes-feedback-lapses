# Feedback and attentional lapses

Group assignment, Bayesian Models of Cognitive Processes (Group 2).

**Research question:** To what extent can differences in reaction times between the feedback and no-feedback conditions be explained by changes in the probability of attentional lapses versus changes in response speed during attentive trials?

We analyze trial-level reaction times (RTs) from Experiment 2 of Robison, Unsworth, and Brewer (2021). Both models use a hierarchical mixture of attentive and lapse responses. They differ in where feedback and its interaction with the goal enter the model.

- **M1** allows feedback to change the probability of attentiveness. Lapse probability is one minus that probability.
- **M2** allows feedback to change median RT during attentive trials.

We compare feedback and no-feedback groups at five RT quantiles within each goal condition. We also evaluate how well each model predicts a held-out trial from an observed participant.

## Analysis workflow

Start with the data, then follow the branch you need. The arrows show the main steps. See [How to run](#how-to-run) for commands.

```mermaid
flowchart TD
    A["00 Download"] --> B["01 Prepare"]
    B --> C["02 Observed data"]
    C --> D["03 Prior predictions"]
    B --> E["04 Recovery"]
    E --> F["05 Recovery plots"]
    F --> I["08 Paper figures"]
    B --> H["07 Fit models"]
    H --> J["09 Posterior checks"]
    H --> G["06 Prior sensitivity"]
    G --> K["10 Cross-validation"]
```

## Repository structure

```text
bayes-feedback-lapses/
├── R/
│   ├── 00_download_data.R
│   ├── 01_prepare_data.R
│   ├── 02_diagnostic_statistic.R
│   ├── 03_prior_predictive.R
│   ├── 04_parameter_recovery.R
│   ├── 05_plot_recovery.R
│   ├── 06_prior_sensitivity.R
│   ├── 07_fit_real_data.R
│   ├── 08_recovery_paper.R
│   ├── 09_posterior_predictive.R
│   └── 10_cross_validation.R
├── stan/
│   ├── M1.stan
│   ├── M2.stan
│   ├── M1_sensitivity.stan
│   └── M2_sensitivity.stan
├── data/                   # Downloaded locally, ignored by Git
├── fits/                   # Saved fits and caches, ignored by Git
├── reports/                # Generated locally
│   ├── fit_review/
│   └── results/
├── figures/
│   ├── recovery_M1.png
│   ├── recovery_M2.png
│   └── posterior_predictive.png
├── CHECKLIST.md
├── .gitignore
└── README.md
```

### R scripts

| File | Purpose |
|---|---|
| [00_download_data.R](R/00_download_data.R) | Downloads the OSF archive and checks the four Experiment 2 trial files. |
| [01_prepare_data.R](R/01_prepare_data.R) | Applies participant and trial exclusions, codes feedback and goal, and centers block at 3. |
| [02_diagnostic_statistic.R](R/02_diagnostic_statistic.R) | Averages participant quantiles within groups and plots feedback minus no-feedback differences. |
| [03_prior_predictive.R](R/03_prior_predictive.R) | Simulates RTs from both models’ priors using the Experiment 2 design and Experiment 1 as a reference. |
| [04_parameter_recovery.R](R/04_parameter_recovery.R) | Defines simulations, fitting and diagnostic helpers for four recovery scenarios per model. |
| [05_plot_recovery.R](R/05_plot_recovery.R) | Reads recovery fits and summarizes parameter estimates, generating values and diagnostics. |
| [06_prior_sensitivity.R](R/06_prior_sensitivity.R) | Fits narrower and wider priors, loads saved fits and computes Savage–Dickey Bayes factors. |
| [07_fit_real_data.R](R/07_fit_real_data.R) | Fits the original models, checks sampling and defines feedback effects in percentage points or milliseconds. |
| [08_recovery_paper.R](R/08_recovery_paper.R) | Creates recovery figures for the paper and trace, rank and recovery plots for review. |
| [09_posterior_predictive.R](R/09_posterior_predictive.R) | Summarizes feedback effects and checks replicated group quantiles and contrasts against the observations. |
| [10_cross_validation.R](R/10_cross_validation.R) | Compares trial-level PSIS-LOO scores across three prior settings and reports Pareto diagnostics. |

### Stan models

| File | Purpose |
|---|---|
| [M1.stan](stan/M1.stan) | Models the feedback effect on log odds of attentiveness. |
| [M2.stan](stan/M2.stan) | Models the feedback effect on attentive log-median RT. |
| [M1_sensitivity.stan](stan/M1_sensitivity.stan) | Takes the prior SD for both M1 feedback terms as data. |
| [M2_sensitivity.stan](stan/M2_sensitivity.stan) | Takes the prior SD for both M2 feedback terms as data. |

All four programs retain trial log likelihoods. Only the original programs generate replicated RTs.

### Figures and project files

- [recovery_M1.png](figures/recovery_M1.png) shows recovery of the attentiveness effects and participant SDs.
- [recovery_M2.png](figures/recovery_M2.png) shows recovery of the attentive-speed effects and participant SDs.
- [posterior_predictive.png](figures/posterior_predictive.png) overlays observed contrasts and 100 replicated datasets per model.
- [CHECKLIST.md](CHECKLIST.md) records assignment tasks and progress. [.gitignore](.gitignore) lists local files excluded from Git. This README describes the analysis and how to run it.

## How to run

Start in the repository root, where the `R/` and `stan/` directories are visible. Use the R console for R blocks and a terminal for shell blocks. If you already have the data and fits, see [Running with existing fits](#running-with-existing-fits).

### 1. Set up R and CmdStan

Install R and a C++ toolchain for CmdStan. The analysis uses R 4.5, CmdStanR 0.9.0 and CmdStan 2.40.0. In R, install missing dependencies and check the toolchain.

```r
install.packages(c("readr", "dplyr", "tidyr", "ggplot2", "extraDistr",
                   "bayesplot", "matrixStats", "polspline", "loo"))
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                      "https://cloud.r-project.org"))
cmdstanr::check_cmdstan_toolchain()
cmdstanr::install_cmdstan(version = "2.40.0")  # Skip if already installed
cmdstanr::cmdstan_version()
```

### 2. Download and check the data

The repository omits the raw data because the OSF project did not specify a license. In R, run the download once and confirm that preparation reports **139 participants and 19,411 trials**.

```r
source("R/00_download_data.R")
source("R/01_prepare_data.R")
```

For a manual download, open [OSF project n7qa2](https://osf.io/n7qa2/), download the complete Files archive and extract it under `data/`. Check these paths if the download script skips an existing dataset. It verifies only Experiment 2.

- `data/Data/Experiment 2/` needs `goal_feedback.csv`, `goal_nofeedback.csv`, `nogoal_feedback.csv` and `nogoal_nofeedback.csv`.
- `data/Data/Experiment 1/` needs `no_goal.csv` and `goal_300.csv` for script 03.

### 3. Inspect the observed data and prior predictions

Run both scripts interactively in R to view the plots. Script 02 prints the observed figure and leaves it in `figure_1`.

```r
source("R/02_diagnostic_statistic.R")
source("R/03_prior_predictive.R")
```

### 4. Run parameter recovery

A full run involves eight recovery fits, two original fits and four sensitivity fits. Allow substantial time and disk space for the chain CSVs. Run the stages sequentially. In R, sourcing script 04 defines the functions. The loop starts sampling for missing fits.

```r
source("R/04_parameter_recovery.R")
for (model in c("M1", "M2")) {
  for (scenario in df_settings$scenario) {
    run_recovery(model, scenario)
    gc()
  }
}
```

In a terminal, summarize the reference, smaller-effect, greater-overlap and fewer-lapses scenarios and generate the figures.

```sh
Rscript R/05_plot_recovery.R both all
Rscript R/08_recovery_paper.R
```

### 5. Fit the original models

Run script 07 before the sensitivity comparison. It uses helpers from 04 and can run independently of the recovery fits.

```sh
Rscript R/07_fit_real_data.R M1
Rscript R/07_fit_real_data.R M2
```

### 6. Evaluate prior sensitivity

In R, fit the four alternatives and compare them with the original priors. Sourcing script 06 alone does not start sampling.

```r
source("R/06_prior_sensitivity.R")
run_all_sensitivity()
compare_sensitivity()
```

### 7. Check posterior predictions

Script 09 imports the fit loader from 06 and needs only the two original fits. It summarizes all 12,000 replicated datasets per model.

```sh
Rscript R/09_posterior_predictive.R
```

### 8. Compare predictive performance

Script 10 uses the two original and four sensitivity fits. Check the Pareto diagnostics before interpreting the M1 minus M2 difference in expected log predictive density (ELPD) alongside its paired standard error.

```sh
Rscript R/10_cross_validation.R
```

## Running with existing fits

Keep the original chain CSVs in place. Recovery and original-fit metadata store absolute paths to those files. Moving the repository or copying only the RDS files can break those paths. The sensitivity fits store their draws in RDS files.

To regenerate summaries without sampling, use the terminal commands in step 4 for scripts 05 and 08, then run the following in R and finish with steps 7 and 8.

```r
source("R/06_prior_sensitivity.R")
compare_sensitivity()
```

Use a fresh R process for each memory-intensive step. Direct LOO scoring reached about 15.7 GiB of R vector memory during testing. Script 10 reuses matching cached scores.

## Where to find results

| Location | Contents |
|---|---|
| `fits/recovery_summary/both_all/` | Recovery summaries and diagnostics |
| `fits/real_M1/`, `fits/real_M2/` | Original chain files, metadata and sampling diagnostics |
| `fits/sensitivity/` | Alternative fits, `sensitivity.csv` and `feedback_BF.png` |
| `fits/cross_validation/` | Cached LOO scores by model and prior |
| `figures/` | Recovery and posterior predictive figures |
| `reports/fit_review/` | Recovery, trace and rank plots |
| `reports/results/effects.csv` | Goal-specific changes in attentiveness or attentive median RT |
| `reports/results/contrasts.csv` | Observed and predicted feedback contrasts |
| `reports/results/groups.csv` | Separate checks for each feedback and goal group |
| `reports/results/comparison.csv` | ELPD differences and paired standard errors |
| `reports/results/pareto.csv` | Model scores, maximum Pareto k and counts above 0.7 |

## Reference

Robison, M. K., Unsworth, N., & Brewer, G. A. (2021). Examining the effects of goal-setting, feedback, and incentives on sustained attention. *Journal of Experimental Psychology: Human Perception and Performance, 47*(6), 869–891. https://doi.org/10.1037/xhp0000926
