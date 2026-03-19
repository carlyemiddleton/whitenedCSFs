## ----include=FALSE------------------------------------------------------------
library(knitr)
opts_chunk$set(
  comment = "#>"
)

## ----error=FALSE, warning=FALSE, message=FALSE--------------------------------
library(ggplot2)
library(fourPNO)
library(rlang)
library(tibble)
library(purrr)
library(dplyr)
library(tidyr)
library(stats)
library(scales)

library(whitenedCSFs)

## -----------------------------------------------------------------------------
set.seed(12345)
data <- whitenedCSFs::computeCSFs(mu.pbo=c(5),
                    mu.trt=c(10),
                    sigma.trt = matrix(1^2),
                    sigma.pbo = matrix(1^2),
                    num_simulations=100,
                    n_pers=seq(2,30,by=2),
                    prTH=.7,
                    EOIs=c(5),
                    cases=list(seq(1,10,by=.5)),
                    whiten=F)

## ----fig.width = 8, fig.height = 4, warning=F, message=F, error=F-------------
whitenedCSFs::ProbPassLinePlot(data)
whitenedCSFs::ProbPassBarPlot(data, low.case=5, base.case=6, high.case=7)

## -----------------------------------------------------------------------------
data <- whitenedCSFs::computeCSFs(mu.pbo=c(5, 15),
                    mu.trt=c(10, 20),
                    sigma.trt = matrix(c(1^2,
                                         0.4,
                                         0.4,
                                         1^2), byrow=T, nrow=2),
                    sigma.pbo = matrix(c(1^2,
                                         0.4,
                                         0.4,
                                         1^2), byrow=T, nrow=2),
                    num_simulations=100,
                    n_pers=c(2, 5, 7),
                    prTH=.7,
                    EOIs=c(5,5),
                    cases=list(seq(2,8,by=2),
                               seq(2,8,by=2)),
                    whiten=T)

## ----fig.width = 9, fig.height = 4.5------------------------------------------
whitenedCSFs::ProbPassHeatmap(data)

