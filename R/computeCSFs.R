#' @title Computes the proportion of passed CSFs for various simulated scenarios of treatment effects and sample sizes
#'
#' @param mu_ctrl                Vector containing estimated population means for CTRL group, in order of endpoint
#' @param sigma_ctrl             Estimated covariance matrix for CTRL group
#' @param sigma_trt              Estimated covariance matrix for TRT group
#' @param num_simulations        Number of scenarios to simulate
#' @param n_ctrls                Vector containing candidate numbers of patients in control arm
#' @param alloc_ratio            Assumed TRT:CTRL allocation ratio
#' @param p_thres                Posterior probability threshold p*
#' @param eois                   Vector containing effects of interest, in order of endpoint
#' @param ineq_direction         The direction of the first inequality in the CSF definition.  Either 'less' to indicate TRT - CTRL < EOI, or 'greater' to indicate TRT-CTRL > EOI.
#' @param treatment_effect       list containing possible alternatives of the true treatment effect for each endpoint, defined as TRT - CTRL
#' @param whiten                 If TRUE, applies whitening to the endpoints before evaluating the CSF
#'
#' @importFrom magrittr %>%
#'
#' @return A dataset containing the proportion of passed CSFs, P(Pass CSF), across simulated scenarios
#'
#' @export

computeCSFs <- function(mu_ctrl,
                        sigma_ctrl,
                        sigma_trt,
                        num_simulations,
                        n_ctrls,
                        alloc_ratio,
                        p_thres,
                        eois,
                        ineq_direction,
                        treatment_effect,
                        whiten = FALSE){

  if (!is.numeric(mu_ctrl) || !is.vector(mu_ctrl)) {
    stop("mu_ctrl must be a numeric vector")
  }
  if (any(!is.finite(mu_ctrl))) {
    stop("mu_ctrl must contain only finite numeric values")
  }
  if (!is.list(treatment_effect)) {
    stop("treatment_effect must be a list")
  }
  if (!all(vapply(treatment_effect, is.numeric, logical(1)))) {
    stop("each element of treatment_effect must be a numeric vector")
  }
  if (any(vapply(treatment_effect, length, integer(1)) == 0L)) {
    stop("each element of treatment_effect must contain at least one value")
  }
  if (any(!vapply(
    treatment_effect,
    function(x) all(is.finite(x)),
    logical(1)
  ))) {
    stop("treatment_effect must contain only finite numeric values")
  }
  if (length(treatment_effect) != length(mu_ctrl)) {
    stop("treatment_effect must have one element for each endpoint")
  }

  ##checks on sigma_ctrl and sigma_trt
  if (!is.matrix(sigma_ctrl)) {
    stop("sigma_ctrl must be a matrix")
  }
  if (!is.numeric(sigma_ctrl) || any(!is.finite(sigma_ctrl))) {
    stop("sigma_ctrl must contain only finite numeric values")
  }
  if (nrow(sigma_ctrl) != ncol(sigma_ctrl)) {
    stop("sigma_ctrl must be a square matrix")
  }
  if (nrow(sigma_ctrl) != length(mu_ctrl) || ncol(sigma_ctrl) != length(mu_ctrl)) {
    stop("sigma_ctrl dimensions must equal the length of mu_ctrl")
  }
  if (any(sigma_ctrl != t(sigma_ctrl))) {
    stop("sigma_ctrl must be symmetric")
  }
  if (inherits(try(chol(sigma_ctrl), silent = TRUE), "try-error")) {
    stop("sigma_ctrl must be positive definite")
  }
  if (!is.matrix(sigma_trt)) {
    stop("sigma_trt must be a matrix")
  }
  if (!is.numeric(sigma_trt) || any(!is.finite(sigma_trt))) {
    stop("sigma_trt must contain only finite numeric values")
  }
  if (nrow(sigma_trt) != ncol(sigma_trt)) {
    stop("sigma_trt must be a square matrix")
  }
  if (nrow(sigma_trt) != length(mu_ctrl) || ncol(sigma_trt) != length(mu_ctrl)) {
    stop("sigma_trt dimensions must equal the length of mu_ctrl")
  }
  if (any(sigma_trt != t(sigma_trt))) {
    stop("sigma_trt must be symmetric")
  }
  if (inherits(try(chol(sigma_trt), silent = TRUE), "try-error")) {
    stop("sigma_trt must be positive definite")
  }

  ##Additional checks
  if(!num_simulations>1 || !round(num_simulations)==num_simulations){
    stop("num_simulations must be an integer greater than 1")
  }
  if(any(!n_ctrls>1) || any(!round(n_ctrls)==n_ctrls)){
    stop("n_ctrls must be an integer greater than 1")
  }
  n_trts <- n_ctrls*alloc_ratio
  if (any(n_trts %% 1 != 0)) {
    stop("alloc_ratio must be such that the number of treated individuals is a whole number")
  }
  if(p_thres>1 | p_thres<0){
    stop("p_thres must be between 0 and 1")
  }
  if (!is.numeric(eois) || !is.vector(eois)) {
    stop("eois must be a numeric vector")
  }
  if (length(eois) != length(mu_ctrl)) {
    stop("eois must have length equal to mu_ctrl")
  }
  num.endpoints <- length(mu_ctrl)
  if (length(ineq_direction) != num.endpoints) {
    stop("ineq_direction must have length equal to eois and mu_ctrl")
  }
  if (!all(ineq_direction %in% c("greater", "less"))) {
    stop("ineq_direction entries must be either 'greater' or 'less'")
  }
  if(whiten != TRUE & whiten != FALSE){
    stop("whiten must equal TRUE or FALSE")
  }
  if(num.endpoints<2 & whiten==T){stop('Cannot whiten a single endpoint')}

  csf_prob <- function(treatment_effect, n_trt, n_ctrl){
    #generate CTRL arms as correlated
    X.ctrl <- MASS::mvrnorm(n=n_ctrl,
                            mu=mu_ctrl,
                            Sigma=sigma_ctrl)
    #generate TRT arms as correlated
    X.trt <- MASS::mvrnorm(n=n_trt,
                           mu=mu_ctrl + treatment_effect,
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
    treatment_effect_vec <- unlist(args[grepl("^treatment_effect", names(args))])
    sims <- replicate(num_simulations, csf_prob(treatment_effect_vec, n_trt, n_ctrl))
    t(sims)
  }

  treatment_effect <- purrr::set_names(treatment_effect, paste0("treatment_effect", seq_along(treatment_effect)))
  treatment_effect_grid <- do.call(
    expand.grid,
    c(treatment_effect, stringsAsFactors = FALSE)
  )
  stopifnot(length(n_trts) == length(n_ctrls))
  n_grid <- data.frame(
    n_trt  = n_trts,
    n_ctrl = n_ctrls
  )
  scenarios <- merge(treatment_effect_grid, n_grid, by = NULL)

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
  }else{
    summarized <- results %>%
      dplyr::mutate(sim_data = lapply(sim_data, as.data.frame),
                    n_trt = factor(n_trt),
                    n_ctrl = factor(n_ctrl)) %>%
      tidyr::unnest(sim_data) %>%
      dplyr::group_by(dplyr::across(dplyr::starts_with("treatment_effect")), n_trt, n_ctrl) %>%
      dplyr::summarize(
        dplyr::across(dplyr::starts_with("V"), ~mean(.x > p_thres), .names = "prob_success.{.col}"),
        prob_success_joint = mean(dplyr::if_any(dplyr::starts_with("V"), ~.x > p_thres)),
        .groups = "drop"
      )
  }

  #assign summarized its own class called "computeCSFs_result".
  #This allows the plotting functions to check the input data format
  attr(summarized, "num_endpoints") <- num.endpoints
  class(summarized) <- c("computeCSFs_result", class(summarized))

  return(summarized)
}
