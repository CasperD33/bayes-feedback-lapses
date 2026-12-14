# Feedback and attentional lapses

Group assignment, Bayesian Models of Cognitive Processes (Group 2).

**Research question:** To what extent can differences in reaction times between the feedback and no-feedback conditions be explained by changes in the probability of attentional lapses versus changes in response speed during attentive trials?

## Getting the data

We use Experiment 2 from Robison, Unsworth, and Brewer (2021). The data are on OSF, and since there is no license attached, we don't store them in this repo. Everyone downloads them once.

**Quick way.** Open R in the repo folder and run:

```r
source("R/00_download_data.R")
```

This pulls the whole OSF project as a zip, unpacks it into `data/`, and checks that the four Experiment 2 files match ours. If you already have them, it does nothing.

**Manual way.** Go to https://osf.io/n7qa2/, open *Files*, download everything as a zip, and unpack it into a folder called `data/` in the repo. The trial files should end up in `data/Data/Experiment 2/`.

## Structure

```
bayes-feedback-lapses/
├── R/
│   ├── 00_download_data.R    downloads and checks the data
│   └── 01_prepare_data.R     exclusions and coding, creates df_rt
├── data/                     not in git, created by the download script
│   └── Data/
│       └── Experiment 2/     the four trial files we analyze
├── .gitignore
└── README.md
```

## Reference

Robison, M. K., Unsworth, N., & Brewer, G. A. (2021). Examining the effects of goal-setting, feedback, and incentives on sustained attention. *Journal of Experimental Psychology: Human Perception and Performance, 47*(6), 869–891. https://doi.org/10.1037/xhp0000926
