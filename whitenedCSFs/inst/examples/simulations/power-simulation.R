#------------------------------------------------------------------------------------
# Purpose: Simulate CSFs for dual primary correlated endpoints, comparing
#          whitening vs. no whitening
#          Effect of Interest (EOI): TRT - CTRL = low case asset profile
#          response rate
#          Desired probability threshold: 70%
#          CSF: P(TRT-CTRL > EOI) > 70%
#          If the CSF is passed, we are 70% confident that the effect exceeds the low case in
#          the asset profile
#
# Date last updated: 19-March-2026
#------------------------------------------------------------------------------------

library(MASS)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)
library(grid)
library(ggpubr)

#This function performs the same calculations as computeCSFs(), once with and once without whitening,
#while also keeping track of the proportion of failed CSFs in each simulated dataset
#without whitening that became passed with whitening
computeCSFs_with_switch_rate <- function(mu_ctrl,
                                         mu_trt,
                                         sigma_ctrl,
                                         sigma_trt,
                                         num_simulations,
                                         n_ctrls,
                                         alloc_ratio,
                                         p_thres,
                                         eois,
                                         cases) {

  n_trts <- n_ctrls * alloc_ratio
  if (any(n_trts %% 1 != 0)) {
    stop("alloc_ratio must be such that the number of treated individuals is a whole number")
  }

  num.endpoints <- length(mu_ctrl)
  if (num.endpoints < 2) stop("This function is intended for 2+ endpoints (whitening + switching).")

  # Same "cases -> add_on_levels" convention as computeCSFs()
  add_on_levels <- lapply(seq_along(cases), function(i) {
    cases[[i]] - (mu_trt[i] - mu_ctrl[i])
  })
  names(add_on_levels) <- paste0("add.on", seq_along(add_on_levels))

  add_on_grid <- do.call(expand.grid, c(add_on_levels, stringsAsFactors = FALSE))

  stopifnot(length(n_trts) == length(n_ctrls))
  n_grid <- data.frame(n_trt = n_trts, n_ctrl = n_ctrls)

  scenarios <- merge(add_on_grid, n_grid, by = NULL)

  post_probs_from_data <- function(X.ctrl, X.trt, whiten) {
    pooled_cov <- ((nrow(X.trt) - 1) * stats::cov(X.trt) + (nrow(X.ctrl) - 1) * stats::cov(X.ctrl)) /
      (nrow(X.trt) + nrow(X.ctrl) - 2)

    if (whiten) {
      R <- stats::cov2cor(pooled_cov)
      eR <- eigen(R, symmetric = TRUE)
      G <- eR$vectors
      theta <- eR$values
      v <- diag(pooled_cov)
      W <- G %*% diag(1 / sqrt(theta)) %*% t(G) %*% diag(1 / sqrt(v))

      Z.ctrl <- X.ctrl %*% t(W)
      Z.trt  <- X.trt  %*% t(W)
      whitened.eois <- matrix(eois, nrow = 1, byrow = TRUE) %*% t(W)
    } else {
      Z.ctrl <- X.ctrl
      Z.trt  <- X.trt
      whitened.eois <- matrix(eois, nrow = 1, byrow = TRUE)
    }

    te <- colMeans(Z.trt) - colMeans(Z.ctrl)

    tt <- lapply(seq_len(ncol(Z.trt)), function(i) {
      stats::t.test(Z.trt[, i], Z.ctrl[, i], alternative = "greater", var.equal = FALSE)
    })
    SEs <- sapply(tt, function(res) res$stderr)
    dfs <- sapply(tt, function(res) as.numeric(res$parameter["df"]))

    sapply(seq_len(ncol(Z.trt)), function(i) {
      eoi_val <- as.numeric(whitened.eois[1, i])
      stats::pt((eoi_val - te[i]) / SEs[i], df = dfs[i], lower.tail = FALSE)
    })
  }

  run_one_scenario <- function(add_ons_vec, n_trt, n_ctrl) {
    succ_w_per_ep  <- integer(num.endpoints)
    succ_nw_per_ep <- integer(num.endpoints)
    succ_w_joint   <- 0L
    succ_nw_joint  <- 0L

    failed_before  <- 0L
    become_passed  <- 0L

    for (s in seq_len(num_simulations)) {
      X.ctrl <- MASS::mvrnorm(n = n_ctrl, mu = mu_ctrl, Sigma = sigma_ctrl)
      X.trt  <- MASS::mvrnorm(n = n_trt,  mu = mu_trt + add_ons_vec, Sigma = sigma_trt)

      pp_nw <- post_probs_from_data(X.ctrl, X.trt, whiten = FALSE)
      pp_w  <- post_probs_from_data(X.ctrl, X.trt, whiten = TRUE)

      pass_nw_per_ep <- pp_nw > p_thres
      pass_w_per_ep  <- pp_w  > p_thres

      pass_nw_joint <- any(pass_nw_per_ep)
      pass_w_joint  <- any(pass_w_per_ep)

      succ_nw_per_ep <- succ_nw_per_ep + as.integer(pass_nw_per_ep)
      succ_w_per_ep  <- succ_w_per_ep  + as.integer(pass_w_per_ep)

      succ_nw_joint <- succ_nw_joint + as.integer(pass_nw_joint)
      succ_w_joint  <- succ_w_joint  + as.integer(pass_w_joint)

      if (!pass_nw_joint) {
        failed_before <- failed_before + 1L
        if (pass_w_joint) become_passed <- become_passed + 1L
      }
    }

    list(
      prob_success_w_per_ep  = succ_w_per_ep  / num_simulations,
      prob_success_nw_per_ep = succ_nw_per_ep / num_simulations,
      prob_success_w_joint   = succ_w_joint   / num_simulations,
      prob_success_nw_joint  = succ_nw_joint  / num_simulations,
      diff_prob_success_joint = (succ_w_joint - succ_nw_joint) / num_simulations,
      prop_become_passed = if (failed_before == 0L) NA_real_ else become_passed / failed_before
    )
  }

  out_rows <- vector("list", nrow(scenarios))

  add_on_cols <- grep("^add\\.on", names(scenarios), value = TRUE)

  for (i in seq_len(nrow(scenarios))) {
    add_ons_vec <- unlist(scenarios[i, add_on_cols, drop = FALSE], use.names = FALSE)
    n_trt <- scenarios$n_trt[i]
    n_ctrl <- scenarios$n_ctrl[i]

    res <- run_one_scenario(add_ons_vec, n_trt, n_ctrl)

    row <- scenarios[i, , drop = FALSE]

    for (k in seq_len(num.endpoints)) {
      row[[paste0("prob_success_w_V", k)]]  <- res$prob_success_w_per_ep[k]
      row[[paste0("prob_success_nw_V", k)]] <- res$prob_success_nw_per_ep[k]
    }

    row$prob_success_joint_whiten   <- res$prob_success_w_joint
    row$prob_success_joint_nowhiten <- res$prob_success_nw_joint
    row$diff_prob_success_joint     <- res$diff_prob_success_joint
    row$prop_become_passed          <- res$prop_become_passed

    out_rows[[i]] <- row
  }

  out <- dplyr::bind_rows(out_rows) %>%
    dplyr::mutate(
      n_trt  = factor(n_trt),
      n_ctrl = factor(n_ctrl)
    )

  add_on_cols <- out %>% dplyr::select(dplyr::starts_with("add.on")) %>% names()
  for (j in seq_along(add_on_cols)) {
    out[[paste0("case", j)]] <- out[[add_on_cols[j]]] + (mu_trt[j] - mu_ctrl[j])
  }
  out <- out %>% dplyr::select(-dplyr::all_of(add_on_cols))

  out
}

#------------------------------------------------------------------------------------

##Setup
num_simulations <- 3000
p_thres <- .7
sigma_ctrl <- 10
sigma1 <- 10 #SD for endpoint 1 (in both trt and ctrl)
sigma2 <- 10 #SD for endpoint 2 (in both trt and ctrl)
rho_grid <- c(0,.3,.5,.7,.9)
mu_ctrl=c(1, 1)
mu_trt=c(1, 1)
eois <- c(1,1)
n_ctrls <- 50
alloc_ratio <- 1
delta1_grid <- seq(0,4,by=1)
delta2_grid <- seq(0,4,by=1)

##Simulate
set.seed(12345)

summarized_list <- summarized_df_list <- list()

for(rho in rho_grid){
  data <- computeCSFs_with_switch_rate(
    mu_ctrl = mu_ctrl,
    mu_trt = mu_trt,
    sigma_ctrl = matrix(c(sigma1^2,
                          rho*sigma1*sigma2,
                          rho*sigma1*sigma2,
                          sigma2^2), byrow=T, nrow=2),
    sigma_trt  = matrix(c(sigma1^2,
                          rho*sigma1*sigma2,
                          rho*sigma1*sigma2,
                          sigma2^2), byrow=T, nrow=2),
    num_simulations = num_simulations,
    n_ctrls = n_ctrls,
    alloc_ratio = alloc_ratio,
    p_thres = p_thres,
    eois = eois,
    cases = list(delta1_grid, delta2_grid)
  ) %>%
    dplyr::mutate(rho = rho)

  summarized_df_list[[as.character(rho)]] <- data
  summarized_list[[as.character(rho)]] <- data$prob_success_joint
}

##Difference in P(Pass CSF) for whitening vs. no whitening
summarized_all <- dplyr::bind_rows(summarized_df_list)
diff_df <- summarized_all %>%
  dplyr::mutate(
    diff_prob_success_joint = prob_success_joint_whiten - prob_success_joint_nowhiten
  ) %>%
  dplyr::select(
    rho, case1, case2, n_trt, n_ctrl,
    prob_success_joint_whiten,
    prob_success_joint_nowhiten,
    diff_prob_success_joint
  )

##Proportion of failed CSFs that become passed after whitening
switch_df <- summarized_all %>%
  dplyr::select(
    rho, case1, case2, n_trt, n_ctrl,
    prop_become_passed
  )
switch_df <- switch_df %>%
  dplyr::left_join(
    diff_df,
    by = c("rho", "case1", "case2", "n_trt", "n_ctrl")
  )

###########
##Plots ###
###########

##Difference heatmaps
## rho = 0
summarized <- diff_df %>%
  dplyr::filter(rho == 0) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,                 # optional; just to mimic old structure
    prob_success.dual = diff_prob_success_joint
  )

p1 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "red", mid = "white", high = 'green',
                       midpoint = 0, limits = c(-.4, .4),
                       name = "Difference in \nP(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.5
summarized <- diff_df %>%
  dplyr::filter(rho == 0.5) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = diff_prob_success_joint
  )

p2 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "red", mid = "white", high = 'green',
                       midpoint = 0, limits = c(-.4, .4),
                       name = "Difference in \nP(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.5)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.9
summarized <- diff_df %>%
  dplyr::filter(rho == 0.9) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = diff_prob_success_joint
  )

p3 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "red", mid = "white", high = 'green',
                       midpoint = 0, limits = c(-.4, .4),
                       name = "Difference in \nP(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.9)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

png('diff-heatmaps.png', width=2350, height=750, res=300)
print(ggarrange(p1, p2, p3,
                common.legend = TRUE,
                legend = "right",
                ncol = 3, nrow = 1) %>%
        annotate_figure(
          top = text_grob("Difference in the Proportion of CSFs That Passed: Whitening - No Whitening",
                          face = "bold", size = 18*.7, hjust = 0, x = .05)
        ))
dev.off()


##Proportion heatmaps
## rho == 0
summarized <- switch_df %>%
  dplyr::filter(rho == 0) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,              # optional, just to mirror old data shape
    prob_success.dual = prop_become_passed
  )

p1 <- ggplot(summarized, aes(x = add.on2, y = add.on1, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(mid = "white", high = '#33C4C4',
                       midpoint = 0, limits = c(0, 1), name = "Proportion") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0)) +
  scale_x_continuous(breaks = unique(summarized$add.on2)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho == 0.5
summarized <- switch_df %>%
  dplyr::filter(rho == 0.5) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prop_become_passed
  )

p2 <- ggplot(summarized, aes(x = add.on2, y = add.on1, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(mid = "white", high = '#33C4C4',
                       midpoint = 0, limits = c(0, 1), name = "Proportion") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.5)) +
  scale_x_continuous(breaks = unique(summarized$add.on2)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho == 0.9
summarized <- switch_df %>%
  dplyr::filter(rho == 0.9) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prop_become_passed
  )

p3 <- ggplot(summarized, aes(x = add.on2, y = add.on1, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(mid = "white", high = '#33C4C4',
                       midpoint = 0, limits = c(0, 1), name = "Proportion") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.9)) +
  scale_x_continuous(breaks = unique(summarized$add.on2)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

png('prop-heatmaps.png', width=2350, height=750, res=300)
print(ggarrange(p1, p2, p3,
                common.legend = TRUE,
                legend = "right",
                ncol = 3, nrow = 1) %>%
        annotate_figure(
          top = text_grob("Proportion of Failed CSFs that Became Passed After Whitening",
                          face = "bold", size = 16 * .7, hjust = 0, x = .05)
        ))
dev.off()

##No whitening plots
## rho = 0
summarized <- summarized_all %>%
  dplyr::filter(rho == 0) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,  # optional; just to mimic old structure
    prob_success.dual = prob_success_joint_nowhiten
  )

p1 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.5
summarized <- summarized_all %>%
  dplyr::filter(rho == 0.5) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prob_success_joint_nowhiten
  )

p2 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.5)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.9
summarized <- summarized_all %>%
  dplyr::filter(rho == 0.9) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prob_success_joint_nowhiten
  )

p3 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.9)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

png('nowhitening-heatmaps.png', width=2350, height=750, res=300)
print(ggarrange(p1, p2, p3,
                common.legend = TRUE,
                legend = "right",
                ncol = 3, nrow = 1) %>%
        annotate_figure(
          top = text_grob("P(Pass CSF):  No Whitening",
                          face = "bold", size = 18 * .7, hjust = 0, x = .05)
        ))
dev.off()



##Whitening plots
## rho = 0
summarized <- summarized_all %>%
  dplyr::filter(rho == 0) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,  # optional; just to mimic old structure
    prob_success.dual = prob_success_joint_whiten
  )

p1 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.5
summarized <- summarized_all %>%
  dplyr::filter(rho == 0.5) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prob_success_joint_whiten
  )

p2 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.5)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

## rho = 0.9
summarized <- summarized_all %>%
  dplyr::filter(rho == 0.9) %>%
  dplyr::transmute(
    add.on1 = case1,
    add.on2 = case2,
    n_per   = n_ctrl,
    prob_success.dual = prob_success_joint_whiten
  )

p3 <- ggplot(summarized,
             aes(x = add.on1,
                 y = add.on2, fill = prob_success.dual)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(prob_success.dual, 2)), size = 3) +
  scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "P(Pass CSF)") +
  labs(x = expression(delta[1]), y = expression(delta[2]),
       title = bquote(rho == 0.9)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0),
    axis.title.x = element_text(size = 16 * 0.7),
    axis.title.y = element_text(size = 16 * 0.7),
    strip.text   = element_text(size = 16 * 0.7),
    plot.title   = element_text(size = 16 * .7, hjust = 0.5),
    legend.position = "none",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.5, "cm")
  )

png('whitening-heatmaps.png', width=2350, height=750, res=300)
print(ggarrange(p1, p2, p3,
                common.legend = TRUE,
                legend = "right",
                ncol = 3, nrow = 1) %>%
        annotate_figure(
          top = text_grob("P(Pass CSF):  Whitening",
                          face = "bold", size = 18 * .7, hjust = 0, x = .05)
        ))
dev.off()
