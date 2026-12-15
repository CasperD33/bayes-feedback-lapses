# Project checklist

**Research question:** To what extent can differences in reaction times between the feedback and no-feedback conditions be explained by changes in the probability of attentional lapses versus changes in response speed during attentive trials?

**Models:** M1 (feedback changes the attentiveness probability $p_n$) vs. M2 (feedback changes the attentive log-median RT $\mu_n$). The lapse probability is $1-p_n$. Everything else is identical.

**Deadline:** 22 December 2026

## Steps

| Done | Step | Who | Checked by | Status | Needs | For our project | Points |
|:---:|---|---|---|---|---|---|---:|
| [x] | 0. Data preparation | Casper | | Done: `R/01_prepare_data.R` | – | Exp. 2, all four groups; exclusions → 139 participants, 19,411 trials; code $F$, $G$ as ±0.5, center block | – |
| [ ] | 1. Introduction |  | | | – | Sustained attention, lapses, Robison et al. (2021); max. ¾ page | 10 (steps 1–2) |
| [ ] | 2. Question + models | Casper | | Model specification, prior selection, prior predictive checks and paper section complete. @florijn and/or @michal need to check still | – | Original models approved. Review the revised priors, model equations and notation in Overleaf alongside `R/03_prior_predictive.R`. | 10 (steps 1–2) |
| [ ] | Stan models M1 + M2 | Casper  | | first version, still need to check, and then after that I can basically do parameter recovery as well after that | 0 | Truncated lognormal mixture, hierarchical, non-centered; M1 and M2 differ in one line | – |
| [ ] | 3. Diagnostic prediction | Casper | | Code + figure done (`R/02_diagnostic_statistic.R`). To do: paper text, and @florijn @michal need to check whether quantiles are okay| 0 | M1: slow tail shrinks, fastest RTs stay. M2: whole distribution shifts, fastest RTs too. Statistic: RT quantiles, feedback vs. no feedback. **Figure 1:** observed data | 10 |
| [ ] | 4. Parameter recovery | Casper | | | Stan models | Simulate from M1 and M2 with the real design, several settings; recover $\beta$, $\delta$, $\tau$'s. **Figure 2** | 15 |
| [ ] | 5. Sensitivity analysis |  | | | 6 | Vary priors on $\beta_L$/$\beta_S$ (and $\Delta$, $\sigma_L$); refit both; Savage–Dickey BF for $\delta$ (lecturer) and for the feedback effect $\beta$ (assignment), as a function of the prior | 10 |
| [ ] | 6. Fit + diagnostics |  | | | Stan models | R-hat, ESS, divergences for every fit; feedback effect in percentage points (M1) or ms (M2), with 95% CrI | 15 (steps 6–7) |
| [ ] | 7. Targeted PPC |  | | | 3, 6 | Statistic of step 3 predicted by both models; also per goal × feedback group. **Figure 3** | 15 (steps 6–7) |
| [ ] | 8. Model comparison |  | | | 6 | LOO or K-fold, ELPD difference ± SE, Pareto $\hat{k}$ | 10 |
| [ ] | 9. Model criticism |  | | | 7, 8 | One pattern the preferred model misses (e.g., the thought probes) | 10 (steps 9–11) |
| [ ] | 10. Answer |  | | | 4, 5, 8, 9 | Answer the question directly, within the limits of steps 4, 5, and 9 | 10 (steps 9–11) |
| [ ] | 11. Counterfactual |  | | | 10 | Which concrete result would have changed our answer | 10 (steps 9–11) |

Throughout (20 points): question → model → Stan → figure consistent (15); units, intervals, no "significant", max. 6 pages (5).

## Order of work

```
Data preparation ──► Step 3: observed-data figure (no model needed)
        │
        ▼
Stan models M1 + M2   ◄── bottleneck
        ├──► Step 4: recovery
        └──► Step 6: fit ──► Step 7: PPC ──► Step 8: LOO ──► Steps 9–11
                  └──► Step 5: sensitivity + Bayes factor
```

## Open decisions

- [x] Keep $\delta$ (lecturer, 23 Nov)
- [ ] Which quantiles for the diagnostic statistic? Checked by Casper: .1, .3, .5, .7, .9 (Ratcliff & McKoon, 2008). I used it in 02, check it for yourself
- [ ] Cross-validation per trial or per participant?

## Submission

- [ ] Paper PDF (CogSci template, max. 6 pages + 1 page references)
- [ ] Rendered Quarto document + Stan files, reproducing every number
- [ ] Data instructions (download script + README)
- [ ] Statements: who did what, AI use, three oral-check slots (11, 12, or 14 January)
