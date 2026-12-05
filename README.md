# Continual ridge regression

R code for the numerical experiments in **High-dimensional Asymptotics of Generalization Performance in Continual Ridge Regression** by Yihan Zhao, Wenqing Su, and Ying Yang (2026). 

The experiments fit ridge regression to a sequence of tasks, using the estimate from the previous task as the center of the ridge penalty. They compare theoretical predictions with simulations for average risk, backward transfer, and forward transfer as tasks accumulate.


## Running an experiment

For example, to reproduce Figure 13(c), which compares tuning by cross-validation with the paper’s stepwise rule for increasing block sizes, run the following command in a terminal.

```sh
Rscript cross_validation/increasing_blocks.R
```

In R or RStudio, set the working directory to the repository root and run the same script with `source()`.

```r
source("cross_validation/increasing_blocks.R")
```

Either command writes `fig_revision/case3_cv.pdf`. The other experiment scripts run the same way and save their PDF panels in `fig_revision/`.

## Scripts by figure

| Figures | Experiment | Script or folder |
| --- | --- | --- |
| 1, 2, 9 | Identity covariances | `01_identity.R` |
| 3, 4, 10, 12 | Increasing covariance scales | `02_increasing_scale.R` |
| 5, 6, 11 | Increasing block sizes | `03_increasing_blocks.R` |
| 7, 8 | General commuting covariances | `04_general_commuting.R` |
| 13(a–c) | Current-task cross-validation | `cross_validation/` |
| 14 | Rotated eigendirections | `rotation.R` |
| 15(a–c) | Joint ridge comparison | `joint_ridge/` |

In both `cross_validation/` and `joint_ridge/`, panels (a), (b), and (c) correspond to `identity.R`, `increasing_scale.R`, and `increasing_blocks.R`, respectively.
