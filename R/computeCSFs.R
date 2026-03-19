#' @title Computes the proportion of passed CSFs for various simulated scenarios of treatment effects and sample sizes
#'
#' @param mu_ctrl         Vector containing estimated population means for CTRL group, in order of endpoint
#' @param mu_trt          Vector containing estimated population means for TRT group, in order of endpoint
#' @param sigma_ctrl      Estimated covariance matrix for CTRL group
#' @param sigma_trt       Estimated covariance matrix for TRT group
#' @param num_simulations Number of scenarios to simulate
#' @param n_ctrls         Vector containing candidate numbers of patients in treatment arm
#' @param alloc_ratio     Assumed TRT:CTRL allocation ratio
#' @param p_thres         Posterior probability threshold p*
#' @param eois            Vector containing effects of interest, in order of endpoint
#' @param ineq_direction  The direction of the first inequality in the CSF definition.  Either 'less' to indicate TRT-CTRL < EOI, or 'greater' to indicate TRT-CTRL > EOI.
#' @param cases           list containing possible alternatives of the true treatment effect for each endpoint
#' @param whiten          If TRUE, applies whitening to the endpoints before evaluating the CSF
#'
#' @importFrom magrittr %>%
#'
#' @return A dataset containing the proportion of passed CSFs, P(Pass CSF), across simulated scenarios
#'
#' @export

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
