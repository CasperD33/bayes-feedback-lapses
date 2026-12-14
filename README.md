# Feedback and attentional lapses: competing Bayesian mixture models

Group 2, Bayesian Models of Cognitive Processes (Tilburg University).

Research question: to what extent can differences in reaction times between the feedback and no-feedback conditions be explained by changes in the probability of attentional lapses versus changes in response speed during attentive trials?

- **Paper:** written on Overleaf (https://www.overleaf.com/project/6af0614e36825e57b2ccedb2), main file `final_paper.tex`. The approved model specification is `cogsci_full_paper_template.tex` in the same project.
- **This repository:** data download, Stan models, and analysis code.

## Data

Robison, M. K., Unsworth, N., & Brewer, G. A. (2021). Examining the effects of goal-setting, feedback, and incentives on sustained attention. *Journal of Experimental Psychology: Human Perception and Performance, 47*(6), 869–891. https://doi.org/10.1037/xhp0000926

The data are on OSF (https://osf.io/n7qa2/). OSF specifies no license, so the data are not stored in this repository. To get them, run from the repository root in R:

```r
source("R/00_download_data.R")
```

This downloads the whole OSF storage as a zip file, unpacks it into `data/`, and checks the MD5 checksums of the four Experiment 2 trial files we analyze (`data/Data/Experiment 2/{goal,nogoal}_{feedback,nofeedback}.csv`). If the files are already present and correct, nothing is downloaded.

Manual alternative: on https://osf.io/n7qa2/ open *Files*, download the OSF Storage as a zip file, and unpack it into `data/`, so that the trial files end up in `data/Data/Experiment 2/`.

## Structure

```
R/00_download_data.R   downloads and verifies the data
data/                  data from OSF (not tracked by git)
```

## Requirements

R (tested with 4.4.1). No packages are needed for the download script.
