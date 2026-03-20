#------------------------------------------------------------------------------------
# Purpose: Compute CSFs for fat mass loss and lean mass preservation
#          Effect of Interest (EOI): TRT - CTRL = low case asset profile response rate
#          Desired probability threshold: 90%
#          CSF: P(TRT-CTRL > EOI) > 90%
#          If the CSF is passed, we are 90% confident TRT exceeds the low case in
#          the asset profile
#
#
# Asset profile response rates (Fat mass):
# Low Case:     30 #% reduction in fat mass from baseline
# Base Case:    35 #% reduction in fat mass from baseline
# High Case: >= 40 #% reduction in fat mass from baseline
#
# Asset profile response rates (Lean mass):
# Low Case:     10 #% reduction in lean mass from baseline
# Base Case:    5  #% reduction in lean mass from baseline
# High Case: >= 0  #% reduction in lean mass from baseline
#
# Correlation between endpoints = 0.5
#
# Date last updated: 19-March-2026
#------------------------------------------------------------------------------------

fat_ctrl_mean  <- 10 #%CFB
fat_trt_mean  <- 35 #%CFB
lean_ctrl_mean <- 5  #%CFB
lean_trt_mean <- 10 #%CFB
sd_fm <- 15
sd_lm <- 5

#Amount of dropout:
d <- .2 #.2 => 20% dropout and so on

library(ggplot2)
library(MASS)
library(tidyr)
library(purrr)
library(dplyr)

computeCSFs <- function(mu_ctrl,
                        mu_trt,
                        sigma_ctrl,
                        sigma_trt,
                        num_simulations,
                        n_ctrls,
                        alloc_ratio,
                        p_thres,
                        eois,
                        ineq_direction,
                        cases,
                        whiten=FALSE){
  if(p_thres>1 | p_thres<0){
    stop("p_thres must be between 0 and 1")
  }
  if(dim(sigma_ctrl)[1] != length(mu_ctrl)){
    stop("sigma_ctrl must be square with dimensions matching the length of mu_ctrl")
  }
  if(dim(sigma_trt)[1] != length(mu_trt)){
    stop("sigma_trt must be square with dimensions matching the length of mu_trt")
  }
  if(whiten != TRUE & whiten != FALSE){
    stop("whiten must equal TRUE or FALSE")
  }
  if(!num_simulations>1){
    stop("num_simulations must be greater than 1")
  }
  if(any(n_ctrls < 1)){
    stop("n_ctrls must be greater than or equal to 1")
  }

  n_trts <- n_ctrls*alloc_ratio
  if (any(n_trts %% 1 != 0)) {
    stop("alloc_ratio must be such that the number of treated individuals is a whole number")
  }

  num.endpoints <- length(mu_ctrl)

  if (length(ineq_direction) != num.endpoints) {
    stop("ineq_direction must be length 1 or length equal to number of endpoints")
  }
  if (!all(ineq_direction %in% c("greater", "less"))) {
    stop("ineq_direction entries must be either 'greater' or 'less'")
  }

  if(num.endpoints<2 & whiten==T){stop('Cannot whiten a single endpoint')}
  add_on_levels <- lapply(seq_along(cases), function(i) {
    cases[[i]] - (mu_trt[i] - mu_ctrl[i])
  })
  names(add_on_levels) <- paste0("add.on", seq_along(add_on_levels))

  csf_prob <- function(add.ons, n_trt, n_ctrl){
    #generate CTRL arms as correlated
    X.ctrl <- MASS::mvrnorm(n=n_ctrl,
                            mu=mu_ctrl,
                            Sigma=sigma_ctrl)
    #generate TRT arms as correlated
    X.trt <- MASS::mvrnorm(n=n_trt,
                           mu=mu_trt+add.ons,
                           Sigma=sigma_trt)
    #pooled covariance matrix
    pooled_cov <- ((n_trt-1)*stats::cov(X.trt)+(n_ctrl-1)*stats::cov(X.ctrl))/(n_trt+n_ctrl-2)

    if(whiten==TRUE){
      #Whiten X, using the approach in the package `whitening`
      R = stats::cov2cor(pooled_cov)
      eR = eigen(R, symmetric=TRUE)
      G = eR$vectors
      theta = eR$values
      v = diag(pooled_cov)
      W = G %*% diag(1/sqrt(theta)) %*% t(G) %*% diag(1/sqrt(v))
      #W <- t(whitening::whiteningMatrix(pooled_cov, method = "ZCA-cor")) #equivalently
      Z.ctrl <- X.ctrl %*% t(W)
      Z.trt <- X.trt %*% t(W)
    }else{
      Z.ctrl <- X.ctrl
      Z.trt <- X.trt
    }

    te <- colMeans(Z.trt) - colMeans(Z.ctrl)

    # Get SE from t-test
    tt <- lapply(seq_len(ncol(Z.trt)), function(i) {
      stats::t.test(Z.trt[, i], Z.ctrl[, i], alternative = "greater", var.equal = FALSE)
    })
    SEs <- sapply(tt, function(res) res$stderr)

    if(whiten==TRUE){
      whitened.eois <- matrix(eois, nrow=1, byrow=T) %*% t(W)
    }else{
      whitened.eois <- matrix(eois, nrow=1, byrow=T)
    }


    #Calculate the posterior probability (uniform prior)
    post_probs <- sapply(seq_len(ncol(Z.trt)), function(i) {
      eoi_val <- as.numeric(whitened.eois[1, i])
      t_val <- as.numeric(te[i])
      se_val <- as.numeric(SEs[i])
      df_val <- as.numeric(tt[[i]]$parameter["df"])

      if (any(is.na(c(eoi_val, t_val, se_val, df_val)))) return(NA_real_)

      dir_i <- ineq_direction[i]

      stats::pt(
        (eoi_val - t_val) / se_val,
        df = df_val,
        lower.tail = (dir_i == "less")
      )
    })
    result <- post_probs

    return(result)
  }

  simulate <- function(..., n_trt, n_ctrl) {
    args <- list(...)
    add_ons_vec <- unlist(args[grepl("^add.on", names(args))])
    sims <- replicate(num_simulations, csf_prob(add_ons_vec, n_trt, n_ctrl))
    t(sims)
  }


  add_on_levels <- purrr::set_names(add_on_levels, paste0("add.on", seq_along(add_on_levels)))
  add_on_grid <- do.call(
    expand.grid,
    c(add_on_levels, stringsAsFactors = FALSE)
  )
  stopifnot(length(n_trts) == length(n_ctrls))
  n_grid <- data.frame(
    n_trt  = n_trts,
    n_ctrl = n_ctrls
  )
  scenarios <- merge(add_on_grid, n_grid, by = NULL)

  results <- dplyr::mutate(
    scenarios,
    sim_data = purrr::pmap(scenarios, simulate)
  )

  if(num.endpoints==1){
    summarized <- results %>%
      dplyr::mutate(prob_success = purrr::map_dbl(sim_data, ~ mean(unlist(.x)>p_thres))) %>%
      dplyr::select(-sim_data) %>%
      dplyr::mutate(n_trt = factor(n_trt),
                    n_ctrl = factor(n_ctrl))
    add_on_cols <- summarized %>% dplyr::select(dplyr::starts_with("add.on")) %>% colnames()
    for (i in seq_along(add_on_cols)) {
      summarized[[paste0("case", i)]] <- summarized[[add_on_cols[i]]] + (mu_trt[i] - mu_ctrl[i])
    }
    summarized <- summarized %>%
      dplyr::select(-dplyr::all_of(add_on_cols))
  }else{
    summarized <- results %>%
      dplyr::mutate(sim_data = lapply(sim_data, as.data.frame),
                    n_trt = factor(n_trt),
                    n_ctrl = factor(n_ctrl)) %>%
      tidyr::unnest(sim_data) %>%
      dplyr::group_by(dplyr::across(dplyr::starts_with("add.on")), n_trt, n_ctrl) %>%
      dplyr::summarize(
        dplyr::across(dplyr::starts_with("V"), ~mean(.x > p_thres), .names = "prob_success.{.col}"),
        prob_success_joint = mean(dplyr::if_any(dplyr::starts_with("V"), ~.x > p_thres)),
        .groups = "drop"
      )
    add_on_cols <- summarized %>% dplyr::select(dplyr::starts_with("add.on")) %>% colnames()
    for (i in seq_along(add_on_cols)) {
      summarized[[paste0("case", i)]] <- summarized[[add_on_cols[i]]] + (mu_trt[i] - mu_ctrl[i])
    }
    summarized <- summarized %>%
      dplyr::select(-dplyr::all_of(add_on_cols))
  }
  return(summarized)
}


#Plotting functions
ProbPassLinePlot <- function(df, axis_title_x, main_title, legend_title){
  df %>%
    ggplot2::ggplot(ggplot2::aes(x = case1, y = prob_success, group = n_ctrl)) +
    ggplot2::geom_line(ggplot2::aes(color = n_ctrl), size = 1) +
    ggplot2::scale_color_manual(
      values = c(
        scales::seq_gradient_pal("yellow", "red")(seq(0, 1, length.out = length(unique(df$n_ctrl))))
      )
    ) +
    ggplot2::labs(
      title = paste0(main_title),
      x = axis_title_x,
      y = "P(Pass CSF)",
      color = legend_title
    ) +
    ggplot2::scale_x_continuous( breaks = seq(from = min(round(df$case1)),
                                              to   = max(round(df$case1)),
                                              by   = 2),
                                 labels = function(x) paste0(x)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, face = "bold", hjust=0),
      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      axis.text = ggplot2::element_text(size = 13),
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12), legend.title.align = 0.5
    )
}
ProbPassBarPlot <- function(df,
                            low_case,
                            base_case,
                            high_case,
                            facet_title_left,
                            facet_title_right,
                            axis_title_x,
                            main_title){
  df %>%
    dplyr::mutate(name = factor(ifelse(case1==low_case, 'Low case',
                                       ifelse(case1==base_case, 'Base case',
                                              ifelse(case1==high_case, 'High case', NA))),
                                levels = c('Low case','Base case','High case'))) %>%
    tidyr::drop_na() %>%
    dplyr::mutate(nlabel=paste0(n_ctrl, "in ctrl arm")) %>%
    dplyr::mutate(pretty = paste0(facet_title_left, round(case1), facet_title_right)) %>%
    dplyr::mutate(pretty = factor(pretty, levels = paste0(facet_title_left, c(low_case,base_case,high_case), facet_title_right))) %>%
    dplyr::mutate(powerlabel=sprintf("%.0f%%", 100*prob_success)) %>%
    ggplot2::ggplot(ggplot2::aes(x=n_ctrl, y=prob_success)) +
    ggplot2::geom_col(ggplot2::aes(fill=name)) +
    ggplot2::guides(fill=ggplot2::guide_none()) +
    ggplot2::scale_y_continuous(labels=~paste0(.x*100, "%"), limits=c(0,1)) +
    ggplot2::facet_wrap(ggplot2::vars(pretty)) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.ticks.x = ggplot2::element_blank(),
                   panel.grid.major.x=ggplot2::element_blank(),
                   panel.grid.minor.x=ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 14, face = "bold"),   #subpanel titles
                   plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),  #main title
                   axis.title.x = ggplot2::element_text(size = 14),
                   axis.title.y = ggplot2::element_text(size = 14)
    ) +
    ggplot2::labs(title=paste0(main_title),
                  x=axis_title_x, y="P(Pass CSF)") +
    ggplot2::scale_fill_manual(values=c("red2", "orange1", "green3")) +
    ggplot2::geom_label(
      ggplot2::aes(label = powerlabel, y = prob_success/2),
      size = 2.3,
      label.padding = grid::unit(0.03, "lines"),
      label.size = 0.1
    )
}
ProbPassHeatmap <- function(data,
                            axis_title_x,
                            axis_title_y,
                            facet_title_left='',
                            facet_title_mid='',
                            facet_title_right=''){
  data <- data %>%
    dplyr::mutate(facet_n = paste0(facet_title_left, n_trt, facet_title_mid, n_ctrl, facet_title_right))

  ggplot2::ggplot(data %>%
                    dplyr::mutate(case1 = factor(case1, levels = sort(unique(case1))),
                                  case2 = factor(case2, levels = sort(unique(case2)))),
                  ggplot2::aes(x = case1,
                               y = case2,
                               fill = prob_success_joint)
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = round(prob_success_joint, 2)), size = 3) +

    ggplot2::labs(x = axis_title_x,
                  y = axis_title_y) +

    ggplot2::scale_fill_gradient2(
      low = "white", mid = "yellow", high = "red",
      midpoint = 0.5, limits = c(0, 1),
      name = "P(Pass CSF)"
    ) +
    ggplot2::facet_grid(. ~ facet_n) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.title = ggplot2::element_text(size = 14),
      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      plot.title = ggplot2::element_text(size = 18),
      strip.text = ggplot2::element_text(size = 14)
    ) +
    ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5))
}
#Single endpoint
set.seed(12345)
data <- computeCSFs(mu_ctrl=-10,
                    mu_trt=-35,
                    sigma_ctrl = matrix(15^2),
                    sigma_trt = matrix(15^2),
                    num_simulations=10000,
                    n_ctrls=seq(75,120,by=5)*(1-d),
                    alloc_ratio=1,
                    p_thres=.9,
                    eois=-30,
                    ineq_direction = 'less',
                    cases=list(-seq(23,43,by=1)),
                    whiten=F)

png('ProbPassBarPlot.png', width=3000, height=1200, res = 300)
ProbPassBarPlot(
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
dev.off()


png('ProbPassLinePlot.png', width=3000, height=1200, res = 300)
ProbPassLinePlot(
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
dev.off()

#Dual primary endpoints
set.seed(12345)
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
                    num_simulations=10000,
                    n_ctrls=c(30, 45)*(1-d),
                    alloc_ratio=1,
                    p_thres=.9,
                    eois=c(-30,-10),
                    ineq_direction = c('less', 'greater'), #fat mass loss is preferred, and lean mass loss is not preferred
                    cases=list(-seq(30,35,by=1),
                               -seq(5,10,by=1)),
                    whiten=T)
png('dual-primary-heatmap.png', width=1800, height=900, res = 300)
ProbPassHeatmap(data,
                axis_title_x = "Change from Baseline in Pbo-adj % Fat Mass",
                axis_title_y = "Change from Baseline in Pbo-adj % Lean Mass",
                facet_title_left = "Treatment n=",
                facet_title_mid = ", Placebo n=") +
  ggplot2::labs(
       title = paste0(
         "CSF: P(Pbo-adj % reduction from baseline in fat mass < -30%) > 0.90 or
               P(Pbo-adj % reduction from baseline in lean mass < -10%) > 0.90\n",
         "Whitening")
       )  +
  ggplot2::theme(
    plot.title   = ggplot2::element_text(size = 14*.7, face = "bold"),
    axis.title.x = ggplot2::element_text(size = 14*.5),
    axis.title.y = ggplot2::element_text(size = 14*.5),
    axis.text.x  = ggplot2::element_text(size = 14*.7),
    axis.text.y  = ggplot2::element_text(size = 14*.7),

    strip.text   = ggplot2::element_text(size = 14*.7, face = "bold"),

    legend.title = ggplot2::element_text(size = 14*.7),
    legend.text  = ggplot2::element_text(size = 14*.7)
  )
dev.off()

set.seed(12345)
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
                    num_simulations=10000,
                    n_ctrls=c(30, 45)*(1-d),
                    alloc_ratio=1,
                    p_thres=.9,
                    eois=c(-30,-10),
                    ineq_direction = c('less', 'greater'), #fat mass loss is preferred, and lean mass loss is not preferred
                    cases=list(-seq(30,35,by=1),
                               -seq(5,10,by=1)),
                    whiten=F)
png('dual-primary-heatmap_no-whitening.png', width=1800, height=900, res = 300)
ProbPassHeatmap(data,
                axis_title_x = "Change from Baseline in Pbo-adj % Fat Mass",
                axis_title_y = "Change from Baseline in Pbo-adj % Lean Mass",
                facet_title_left = "Treatment n=",
                facet_title_mid = ", Placebo n=") +
  ggplot2::labs(
    title = paste0(
      "\n\n",
      "No Whitening")
  )  +
  ggplot2::theme(
    plot.title   = ggplot2::element_text(size = 14*.7, face = "bold"),
    axis.title.x = ggplot2::element_text(size = 14*.5),
    axis.title.y = ggplot2::element_text(size = 14*.5),
    axis.text.x  = ggplot2::element_text(size = 14*.7),
    axis.text.y  = ggplot2::element_text(size = 14*.7),

    strip.text   = ggplot2::element_text(size = 14*.7, face = "bold"),

    legend.title = ggplot2::element_text(size = 14*.7),
    legend.text  = ggplot2::element_text(size = 14*.7)
  )
dev.off()


