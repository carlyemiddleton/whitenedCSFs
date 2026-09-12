## whitenedCSFs

[![R-CMD-check](https://github.com/carlyemiddleton/whitenedCSFs/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/carlyemiddleton/whitenedCSFs/actions/workflows/R-CMD-check.yaml)

<img src="man/figures/sticker-output.png" align="right" height="139" alt="" />

This package computes Critical Success Factors (CSFs) for evaluating study success with correlated endpoints, incorporating ZCA-cor whitening to remove endpoint correlation and improve the Bayesian power of correctly declaring study success. CSFs are posterior probability-based decision rules used to guide phase-transition decisions in clinical trials. Under a uniform prior, the package estimates the proportion of passed CSFs across candidate sample sizes and treatment efficacy scenarios, providing a direct measure of Bayesian power. When multiple correlated endpoints are evaluated jointly, ZCA-cor whitening can optionally be applied to decorrelate endpoints prior to posterior probability evaluation, extracting independent contributions from each endpoint and increasing Bayesian power to correctly conclude study success. Plotting functions are included for convenient visualization of results.

## Installation

First, install and load the dependencies.

```
library(MASS)   
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)
library(grid)
library(magrittr)
```

Once all dependencies are present, install the package:

```
devtools::install_github('carlyemiddleton/whitenedCSFs', build_vignettes = TRUE, force = TRUE)
library(whitenedCSFs)
```

## Vignette

Access the package [vignette:](https://htmlpreview.github.io/?https://github.com/carlyemiddleton/whitenedCSFs/blob/main/vignettes/whitenedCSFs.html)

```
browseVignettes("whitenedCSFs")
```
