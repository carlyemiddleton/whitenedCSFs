## ----include=FALSE------------------------------------------------------------
library(knitr)
opts_chunk$set(
  comment = "#>"
)

## ----error=FALSE, warning=FALSE, message=FALSE--------------------------------
library(MASS)   
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)
library(grid)

## ----eval=FALSE, error=FALSE, warning=FALSE, message=FALSE--------------------
# devtools::install_github('carlyemiddleton/whitenedCSFs', build_vignettes = TRUE, force=TRUE)

## ----error=FALSE, warning=FALSE, message=FALSE--------------------------------
library(whitenedCSFs)

## ----echo=FALSE, message=FALSE, warning=FALSE---------------------------------
library(knitr)
library(kableExtra)

df <- data.frame(
  Endpoint = "Change from Baseline in Fat Mass",
  Low  = "-30%",
  Base = "-35%",
  High = "-40%",
  check.names = FALSE
)

kable(
  df,
  format = "html",
  escape = FALSE,
  align = c("l", "c", "c", "c")
) %>%
  add_header_above(c(" " = 1, "Case" = 3))


## -----------------------------------------------------------------------------
set.seed(12345)
d <- .2 #assumed proportion of dropout
data <- whitenedCSFs::computeCSFs(mu_ctrl=-10,
                                  mu_trt=-35,
                                  sigma_ctrl = matrix(15^2),
                                  sigma_trt = matrix(15^2),
                                  num_simulations=1000,
                                  n_ctrls=seq(75,120,by=5)*(1-d),
                                  alloc_ratio=1,
                                  p_thres=.9,
                                  eois=-30,
                                  ineq_direction = 'less',
                                  cases=list(-seq(23,43,by=1)),
                                  whiten=F)

## ----fig1, fig.cap="**Figure 1.** Simulated probability of passing the CSF, P(placebo-adjusted % fat mass change < -30%) > 0.90, as a function of assumed true treatment effect and control arm sample size ($n = 75$ to $120$, by $5$), based on 1k simulated datasets per scenario. Outcomes were assumed normally distributed ($\\mu_{1,FM} = -35\\%$, $\\mu_{0,FM} = -10\\%$, $\\sigma = 15\\%$) with $20\\%$ dropout. Dashed vertical and horizontal lines indicate the base case treatment effect ($-35\\%$) and $80\\%$ proportion of passed CSFs, respectively.", fig.width=9, fig.height=4, warning=FALSE, message=FALSE----
whitenedCSFs::ProbPassLinePlot(
  data, 
  axis_title_x = 'Change from Baseline in Pbo-adj % Fat Mass',
  main_title='CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%',
  legend_title = 'Number of Placebos'
  ) + 
  geom_hline(yintercept = 0.8, 
             linetype = "dashed", 
             size = 1.2, 
             color = "grey50") +
  geom_vline(xintercept = -35, 
             linetype = "dashed", 
             size = 1.2, 
             color = "grey50") + 
  scale_color_manual(
    labels = seq(75,120,by=5),
    values = scales::seq_gradient_pal("yellow", "red")(
      seq(0, 1, length.out = length(unique(data$n_ctrl)))
      )
    ) + 
  scale_x_reverse(breaks = seq(from = min(round(data$case1)),
                               to   = max(round(data$case1)),
                               by   = 2),
                  labels = function(x) paste0(x)
                  )

## ----fig2, fig.cap="**Figure 2.** Simulated probability of passing the CSF, P(placebo-adjusted % fat mass change < -30%) > 0.90, by placebo arm sample size ($n = 60$ to $96$, by $4$) under low (-30%), base (-35%), and high (-40%) case treatment effect assumptions, based on 1k simulated datasets per scenario. Outcomes were assumed normally distributed (μ<sub>1,FM</sub> = -35%, μ<sub>0,FM</sub> = -10%, σ = 15%) with 20% dropout. Bar color indicates the assumed treatment effect scenario: low case (red, -30%), base case (orange, -35%), and high case (green, -40%).", fig.width=9, fig.height=4, warning=FALSE, message=FALSE, error=FALSE----
whitenedCSFs::ProbPassBarPlot(
  data, 
  low_case=-30, 
  base_case=-35, 
  high_case=-40, 
  facet_title_left = c('Low Case: ','Base Case: ', 'High Case: '),
  facet_title_right = '%',
  axis_title_x='Number of Placebos',
  main_title='CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%'
  ) + 
  theme(strip.text = element_text(size = 10, face = "bold"))


## ----echo=FALSE, message=FALSE, warning=FALSE---------------------------------
library(knitr)
library(kableExtra)

df <- data.frame(
  Endpoint = c("Change from Baseline in Fat Mass", "Change from Baseline in Lean Mass"),
  Low  = c("-30%", "-10%"),
  Base = c("-35%", "-5%"),
  High = c("-40%", "-0% (net preservation)"),
  check.names = FALSE
)

kable(
  df,
  format = "html",
  escape = FALSE,
  align = c("l", "c", "c", "c")
) %>%
  add_header_above(c(" " = 1, "Case" = 3))

## -----------------------------------------------------------------------------
set.seed(12345)
d <- .2
data <- computeCSFs(mu_ctrl=c(-10, -5),
                    mu_trt=c(-35, -10),
                    sigma_ctrl = matrix(c(15^2,
                                         0.5*15*5,
                                         0.5*15*5,
                                         5^2), byrow=T, nrow=2),
                    sigma_trt = matrix(c(15^2,
                                         0.5*15*5,
                                         0.5*15*5,
                                         5^2), byrow=T, nrow=2),
                    num_simulations=1000,
                    n_ctrls=c(30, 45)*(1-d), 
                    alloc_ratio=1,
                    p_thres=.9,
                    eois=c(-30,-10),
                    ineq_direction = c('less', 'greater'), #fat mass loss is preferred, and lean mass loss is not preferred
                    cases=list(-seq(30,35,by=1),
                               -seq(5,10,by=1)),
                    whiten=F)

## ----fig3-cap, include=FALSE--------------------------------------------------
fig3_cap <- paste(
  "**Figure 3. (No whitening)** Simulated probability of passing the joint CSF, ",
  "P(Pbo-adj % reduction from baseline in fat mass < -30%) > 0.90 or",
  "\\textit{or} P(Pbo-adj % reduction from baseline in lean mass < -10%) > 0.90, ",
  "across combinations of assumed true treatment effects for fat mass",
  "(-35% to -30%) and lean mass (-10% to -5%), by per-arm sample size",
  "(n = 24 and n = 36), based on 1k simulated datasets per scenario.",
  "Endpoints were assumed to follow a bivariate normal distribution",
  "($\\boldsymbol{\\mu}_1 = (-35\\%, -10\\%)$, $\\boldsymbol{\\mu}_0 = (-10\\%, -5\\%)$,",
  "$\\sigma_{FM} = 15\\%$, $\\sigma_{LM} = 5\\%$, $\\rho = 0.5$) with 20% dropout.",
  "Cell values represent P(Pass CSF); color intensity reflects magnitude."
)

## ----fig3, fig.cap=fig3_cap, fig.width=9, fig.height=4.5, warning=FALSE, message=FALSE, error=FALSE----
whitenedCSFs::ProbPassHeatmap(
  data,
  axis_title_x = "Change from Baseline in Pbo-adj % Fat Mass",
  axis_title_y = "Change from Baseline in Pbo-adj % Lean Mass",
  facet_title_left = "Treatment n=",
  facet_title_mid = ", Placebo n="
)

## ----fig.width = 9, fig.height = 5--------------------------------------------
set.seed(12345)
d <- .2
data <- computeCSFs(mu_ctrl=c(-10, -5),
                    mu_trt=c(-35, -10),
                    sigma_ctrl = matrix(c(15^2,
                                         0.5*15*5,
                                         0.5*15*5,
                                         5^2), byrow=T, nrow=2),
                    sigma_trt = matrix(c(15^2,
                                         0.5*15*5,
                                         0.5*15*5,
                                         5^2), byrow=T, nrow=2),
                    num_simulations=1000,
                    n_ctrls=c(30, 45)*(1-d), 
                    alloc_ratio=1,
                    p_thres=.9,
                    eois=c(-30,-10),
                    ineq_direction = c('less', 'greater'), #fat mass loss is preferred, and lean mass loss is not preferred
                    cases=list(-seq(30,35,by=1),
                               -seq(5,10,by=1)),
                    whiten=T)

## ----fig4-cap, include=FALSE--------------------------------------------------
fig4_cap <- paste(
  "**Figure 4. (With whitening)** Simulated probability of passing the joint CSF,",
  "P(Pbo-adj % reduction from baseline in fat mass < -30%) > 0.90 or",
  "\\textit{or} P(Pbo-adj % reduction from baseline in lean mass < -10%) > 0.90,",
  "across combinations of assumed true treatment effects for fat mass",
  "(-35% to -30%) and lean mass (-10% to -5%), by per-arm sample size",
  "(n = 24 and n = 36), based on 1k simulated datasets per scenario.",
  "Endpoints were assumed to follow a bivariate normal distribution",
  "($\\boldsymbol{\\mu}_1 = (-35\\%, -10\\%)$, $\\boldsymbol{\\mu}_0 = (-10\\%, -5\\%)$,",
  "$\\sigma_{FM} = 15\\%$, $\\sigma_{LM} = 5\\%$, $\\rho = 0.5$) with 20% dropout.",
  "Cell values represent P(Pass CSF); color intensity reflects magnitude."
)

## ----fig4, fig.cap=fig4_cap, fig.width=9, fig.height=4.5, warning=FALSE, message=FALSE, error=FALSE----
whitenedCSFs::ProbPassHeatmap(
  data,
  axis_title_x = "Change from Baseline in Pbo-adj % Fat Mass",
  axis_title_y = "Change from Baseline in Pbo-adj % Lean Mass",
  facet_title_left = "Treatment n=",
  facet_title_mid = ", Placebo n="
)

