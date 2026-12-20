# Project checklist

**Research question:** To what extent can differences in reaction times between the feedback and no-feedback conditions be explained by changes in the probability of attentional lapses versus changes in response speed during attentive trials?

**Models:** M1 (feedback changes the attentiveness probability $p_n$) vs. M2 (feedback changes the attentive log-median RT $\mu_n$). The lapse probability is $1-p_n$. Everything else is identical.

**Deadline:** 22 December 2026

## Steps

| Done | Step                     | Who            | Checked by | Status                                                                                                                                                                                                 | Needs                                     | For our project                                                                                                                                                                                                                                        |          Points |
| :--: | ------------------------ | -------------- | ---------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ----------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | --------------: |
| [x]  | 0. Data preparation      | Casper         |            | Done: `R/01_prepare_data.R`                                                                                                                                                                            | –                                         | Exp. 2, all four groups; exclusions → 139 participants, 19,411 trials; code $F$, $G$ as ±0.5, center block                                                                                                                                             |               – |
| [ ]  | 1. Introduction          |                |            | Proposal contains background and references; adapt to the final paper and check the length.                                                                                                            | –                                         | Sustained attention, lapses, Robison et al. (2021); max. ¾ page                                                                                                                                                                                        |  10 (steps 1–2) |
| [x]  | 2. Question + models     | Casper         |            | Specification, priors and prior predictive code drafted by Casper; team review remains. Source draft contains competing versions with/without interaction: resolve before finalizing.                  | –                                         | Original models approved. Review the revised priors, model equations and notation in Overleaf alongside `R/03_prior_predictive.R`.                                                                                                                     |  10 (steps 1–2) |
| [x]  | Stan models M1 + M2      | Casper; Michal |            | Both implemented; truncation correction stabilized in both. M1 reference fit validated; M2 sampling/diagnostics and final equation–code review remain.                                                 | 0, interaction decision                   | Truncated lognormal mixture, hierarchical, non-centered; feedback acts on a different cognitive parameter, with the remaining structure matched.                                                                                                       |               – |
| [x]  | 3. Diagnostic prediction | Casper         |            | Code + figure done (`R/02_diagnostic_statistic.R`). To do: paper text, and @florijn @michal need to check whether quantiles are okay                                                                   | 0                                         | M1: slow tail shrinks, fastest RTs stay. M2: whole distribution shifts, fastest RTs too. Statistic: RT quantiles, feedback vs. no feedback. **Figure 1:** observed data                                                                                |              10 |
| [x]  | 4. Parameter recovery    | Casper; Michal |            | M1 reference: 12,000 draws; numerical checks pass; 12/13 population intervals contain truth. Main feedback effect recovered near truth; interaction misses narrowly. Only one setting/model evaluated. | Stan models, final interaction decision   | Finish M1 smaller-effect, more-overlap and fewer-lapses settings; run all four M2 settings. Diagnose every fit, compare truth/posteriors including effects and spreads; explain weak recovery and check relevance to real-data estimates. **Figure 2** |              15 |
| [x]  | 5. Sensitivity analysis  | Michal         |            | Not run. Justify alternative priors, refit both models, compare estimates and predictive comparison; plot feedback-effect BF against prior width and assess reliability.                               | 6, final interaction decision             | Vary priors on $\beta_L$/$\beta_S$ (and $\Delta$, $\sigma_L$); refit both; Savage–Dickey BF for $\delta$ (lecturer) and for the feedback effect $\beta$ (assignment), as a function of the prior                                                       |              10 |
| [x]  | 6. Fit + diagnostics     | Michal         |            | M1 simulated reference passes numerical checks and reviewed plots; this is not a real-data fit. Fit both models to observed RTs and diagnose every fit used in the paper.                              | Stan models, approved final specification | R-hat, ESS, divergences for every fit; feedback effect in percentage points (M1) or ms (M2), with 95% CrI                                                                                                                                              |  15 (steps 6–7) |
| [x]  | 7. Targeted PPC          | Michal         |            | Not run; use the same diagnostic quantiles as step 3 for both models, including group checks.                                                                                                          | 3, 6                                      | Statistic of step 3 predicted by both models; also per goal × feedback group. **Figure 3**                                                                                                                                                             |  15 (steps 6–7) |
| [x]  | 8. Model comparison      | Michal         |            | Not run; justify held-out unit, report ELPD difference ± SE and Pareto diagnostics; use K-fold/refits if needed.                                                                                       | 6                                         | LOO or K-fold, ELPD difference ± SE, Pareto $\hat{k}$                                                                                                                                                                                                  |              10 |
| [ ]  | 9. Model criticism       |                |            | Pending results; demonstrate a specific missed pattern with data or a PPC.                                                                                                                             | 7, 8                                      | One pattern the preferred model misses (e.g., the thought probes)                                                                                                                                                                                      | 10 (steps 9–11) |
| [ ]  | 10. Answer               |                |            | Pending recovery, sensitivity, effects, targeted PPC and model comparison.                                                                                                                             | 4, 5, 8, 9                                | Answer the question directly, within the limits of steps 4, 5, and 9                                                                                                                                                                                   | 10 (steps 9–11) |
| [ ]  | 11. Counterfactual       |                |            | Pending results; name a concrete finding that would change the answer and explain why.                                                                                                                 | 10                                        | Which concrete result would have changed our answer                                                                                                                                                                                                    | 10 (steps 9–11) |

Throughout (20 points): question → model → Stan → figure consistent (15); units, intervals, no "significant", max. 6 pages (5).

## Action items

| Action item                                                  | Status                        |
| ------------------------------------------------------------ | ----------------------------- |
| Evaluate M1 recovery of `delta_L`                            | Pending further investigation |
| Complete M1 recovery across the remaining parameter settings | Pending                       |
| Perform M2 parameter recovery                                | Pending                       |
| Fit M1 to empirical data                                     | Pending                       |
| Fit M2 to empirical data                                     | Pending                       |
| Check convergence and report effects for both empirical fits | Pending                       |
| Posterior predictive checks                                  | Pending                       |
| Cross-validation and model comparison                        | Pending                       |
| Prior sensitivity analysis and Bayes factors                 | Pending                       |
| Final cognitive interpretation                               | Pending                       |

## Order of work

```mermaid
flowchart TD
    A["Download data<br/>00_download_data.R"]
    B["Prepare data<br/>01_prepare_data.R"]
    C["Observed RT quantiles<br/>02_diagnostic_statistic.R"]
    D["Prior predictive checks<br/>03_prior_predictive.R"]
    E["Recovery design + fitting functions<br/>04_parameter_recovery.R"]
    F["M1: four scenarios fitted<br/>run_recovery() in 04_parameter_recovery.R<br/>Approx. 5 h 32 min total"]
    G["Review saved M1 recovery<br/>05_plot_recovery.R M1 all"]
    I["Fit four M2 scenarios<br/>run_recovery() in 04_parameter_recovery.R<br/>All four: 5 h 43 min total"]
    U["Review saved M2 recovery<br/>05_plot_recovery.R M2 all"]
    J["Fit M1 to real data<br/>1 h 41 min 48 s"]
    K["Fit M2 to real data"]
    L["Convergence + effect estimates"]
    M["Targeted predictive checks"]
    N["Cross-validation comparison"]
    O["Prior sensitivity<br/>Refit M1 and M2 on the same real data with alternative priors"]
    P["Bayes factors"]
    Q["Model criticism"]
    R["Cognitive interpretation"]
    S["Counterfactual"]
    T["Paper + reproducible submission"]

    A --> B --> C --> D --> E
    E --> F --> G --> J
    E --> I --> U --> K
    J --> L
    K --> L
    L --> M --> N --> O --> P --> Q --> R --> S --> T
```

Filenames mark existing R scripts; tasks without filenames need implementation. The M1 and M2 branches can run in parallel. This is a practical work order; detailed requirements remain in the Steps and Submission checklists.

## Open decisions

- [x] Keep $\delta$ (lecturer, 23 Nov)
- [ ] Which quantiles for the diagnostic statistic? Checked by Casper: .1, .3, .5, .7, .9 (Ratcliff & McKoon, 2008). I used it in 02, check it for yourself
- [ ] Cross-validation per trial or per participant?

## Submission

- [ ] Paper PDF (CogSci template, max. 6 pages + 1 page references)
- [ ] Rendered Quarto document + Stan files, reproducing every number
- [ ] Data instructions (download script + README)
- [ ] Statements: who did what, AI use, three oral-check slots (11, 12, or 14 January)
