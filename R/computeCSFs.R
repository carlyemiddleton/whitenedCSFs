#' @title Computes the proportion of passed CSFs for various simulated scenarios of treatment effects and sample sizes
#'
#' @param mu_ctrl                Vector containing estimated population means for the CTRL group, in order of endpoint
#' @param Sigma_ctrl             A positive definite symmetric matrix specifying the estimated covariance matrix for the control arm.
#' @param Sigma_trt              A positive definite symmetric matrix specifying the estimated covariance matrix for the treatment arm.
#' @param nsims                  Number of scenarios to simulate
#' @param n_ctrls                Vector containing candidate numbers of enrolled (pre-dropout) patients in control arm
#' @param dropout                Single numeric value between 0 (inclusive) and 1 (exclusive) giving the assumed proportion of dropout.  The number of completers analyzed in each arm is computed as the enrolled sample size times \code{(1 - dropout)}.
#' @param alloc_ratio            Single numeric value describing the TRT:CTRL allocation ratio.  For example, if the allocation ratio is 3 TRT: 2 CTRL, then \code{alloc_ratio = 1.5}.
#' @param p_thres                Posterior probability threshold \eqn{p^*}, used in the criterion CSF(TRT - CTRL > EOI) > \eqn{p^*} and CSF(TRT - CTRL < EOI) > \eqn{p^*}.
#' @param eois                   Vector containing effects of interest, in order of endpoint.  For example, evaluating the joint CSF of CSF(TRT - CTRL > -30) > \eqn{p^*} or CSF(TRT - CTRL > -10) > \eqn{p^*} would require \code{eois = c(-30,-10)}.
#' @param ineq_dir               The direction of the first inequality in the CSF definition.  Either 'less' to indicate TRT - CTRL < EOI, or 'greater' to indicate TRT-CTRL > EOI.
#' @param trt_effect1            Vector containing possible alternatives of the true treatment effect for the first endpoint, defined as TRT - CTRL
#' @param trt_effect2            Vector containing possible alternatives of the true treatment effect for the second endpoint, defined as TRT - CTRL.  Required when \code{mu_ctrl} has two endpoints; must be left as \code{NULL} for a single endpoint.
#' @param whiten                 If TRUE, applies whitening to the endpoints before evaluating the CSF
#'
#' @importFrom magrittr %>%
#'
#' @return A dataset containing the proportion of passed CSFs, P(Pass CSF), across simulated scenarios
#'
#' @examples
#' # One endpoint:  fat mass loss
#' set.seed(12345)
#'
#' d <- 0.2  # assumed proportion of dropout
#'
#' data <- computeCSFs(
#'   mu_ctrl = -10,
#'   Sigma_ctrl = matrix(15^2),
#'   Sigma_trt = matrix(15^2),
#'   nsims = 1000,
#'   n_ctrls = seq(75, 120, by = 5),
#'   dropout = d,
#'   alloc_ratio = 1,
#'   p_thres = 0.9,
#'   eois = -30,
#'   ineq_dir = "less",
#'   trt_effect1 = -seq(23, 43, by = 1),
#'   whiten = FALSE
#' )
#'
#' @examples
#' # Two endpoints:  fat mass loss and lean mass preservation
#' set.seed(12345)
#'
#' d <- 0.2
#'
#' data <- computeCSFs(
#'   mu_ctrl = c(-10, -5),
#'   Sigma_ctrl = matrix(
#'     c(15^2, 0.5 * 15 * 5,
#'       0.5 * 15 * 5, 5^2),
#'     byrow = TRUE,
#'     nrow = 2
#'   ),
#'   Sigma_trt = matrix(
#'     c(15^2, 0.5 * 15 * 5,
#'       0.5 * 15 * 5, 5^2),
#'     byrow = TRUE,
#'     nrow = 2
#'   ),
#'   nsims = 1000,
#'   n_ctrls = c(30, 45),
#'   dropout = d,
#'   alloc_ratio = 1,
#'   p_thres = 0.9,
#'   eois = c(-30, -10),
#'   ineq_dir = c(
#'     "less",    # fat mass loss is preferred
#'     "greater"  # lean mass loss is not preferred
#'   ),
#'   trt_effect1 = -seq(30, 35, by = 1),
#'   trt_effect2 = -seq(5, 10, by = 1),
#'   whiten = FALSE
#' )
#'
#' @export

computeCSFs <- function(mu_ctrl,
                        Sigma_ctrl,
                        Sigma_trt,
                        nsims,
                        n_ctrls,
                        dropout = 0,
                        alloc_ratio,
                        p_thres,
                        eois,
                        ineq_dir,
                        trt_effect1,
                        trt_effect2 = NULL,
                        whiten = FALSE){

  trt_effect <- list(trt_effect1)
  if (!is.null(trt_effect2)) {
    trt_effect <- c(trt_effect, list(trt_effect2))
  }

  if (!is.numeric(mu_ctrl) || !is.vector(mu_ctrl)) {
    stop("mu_ctrl must be a numeric vector")
  }
  if (any(!is.finite(mu_ctrl))) {
    stop("mu_ctrl must contain only finite numeric values")
  }
  if (!is.numeric(trt_effect1) || !is.vector(trt_effect1)) {
    stop("trt_effect1 must be a numeric vector")
  }
  if (length(trt_effect1) == 0L) {
    stop("trt_effect1 must contain at least one value")
  }
  if (any(!is.finite(trt_effect1))) {
    stop("trt_effect1 must contain only finite numeric values")
  }
  if (!is.null(trt_effect2)) {
    if (!is.numeric(trt_effect2) || !is.vector(trt_effect2)) {
      stop("trt_effect2 must be a numeric vector")
    }
    if (length(trt_effect2) == 0L) {
      stop("trt_effect2 must contain at least one value")
    }
    if (any(!is.finite(trt_effect2))) {
      stop("trt_effect2 must contain only finite numeric values")
    }
  }
  if (length(mu_ctrl) == 1L && !is.null(trt_effect2)) {
    stop("trt_effect2 must be NULL when mu_ctrl has a single endpoint")
  }
  if (length(mu_ctrl) == 2L && is.null(trt_effect2)) {
    stop("trt_effect2 must be provided when mu_ctrl has two endpoints")
  }
  if (length(trt_effect) != length(mu_ctrl)) {
    stop("the number of trt_effect arguments provided must equal the number of endpoints")
  }

  ##checks on Sigma_ctrl and Sigma_trt
  if (!is.matrix(Sigma_ctrl)) {
    stop("Sigma_ctrl must be a matrix")
  }
  if (!is.numeric(Sigma_ctrl) || any(!is.finite(Sigma_ctrl))) {
    stop("Sigma_ctrl must contain only finite numeric values")
  }
  if (nrow(Sigma_ctrl) != ncol(Sigma_ctrl)) {
    stop("Sigma_ctrl must be a square matrix")
  }
  if (nrow(Sigma_ctrl) != length(mu_ctrl) || ncol(Sigma_ctrl) != length(mu_ctrl)) {
    stop("Sigma_ctrl dimensions must equal the length of mu_ctrl")
  }
  if (any(Sigma_ctrl != t(Sigma_ctrl))) {
    stop("Sigma_ctrl must be symmetric")
  }
  if (inherits(try(chol(Sigma_ctrl), silent = TRUE), "try-error")) {
    stop("Sigma_ctrl must be positive definite")
  }
  if (!is.matrix(Sigma_trt)) {
    stop("Sigma_trt must be a matrix")
  }
  if (!is.numeric(Sigma_trt) || any(!is.finite(Sigma_trt))) {
    stop("Sigma_trt must contain only finite numeric values")
  }
  if (nrow(Sigma_trt) != ncol(Sigma_trt)) {
    stop("Sigma_trt must be a square matrix")
  }
  if (nrow(Sigma_trt) != length(mu_ctrl) || ncol(Sigma_trt) != length(mu_ctrl)) {
    stop("Sigma_trt dimensions must equal the length of mu_ctrl")
  }
  if (any(Sigma_trt != t(Sigma_trt))) {
    stop("Sigma_trt must be symmetric")
  }
  if (inherits(try(chol(Sigma_trt), silent = TRUE), "try-error")) {
    stop("Sigma_trt must be positive definite")
  }

  ##Additional checks
  if(!nsims>1 || !round(nsims)==nsims){
    stop("nsims must be an integer greater than 1")
  }
  if(any(!n_ctrls>1) || any(!round(n_ctrls)==n_ctrls)){
    stop("n_ctrls must be an integer greater than 1")
  }
  if (!is.numeric(dropout) || length(dropout) != 1 || !is.finite(dropout)) {
    stop("dropout must be a single finite numeric value")
  }
  if (dropout < 0 || dropout >= 1) {
    stop("dropout must be between 0 (inclusive) and 1 (exclusive)")
  }
  n_trts <- n_ctrls*alloc_ratio
  if (any(n_trts %% 1 != 0)) {
    stop("alloc_ratio must be such that the product of n_ctrls and alloc_ratio is a whole number")
  }
  n_ctrls_completers <- n_ctrls*(1-dropout)
  n_trts_completers <- n_trts*(1-dropout)
  if (any(!n_ctrls_completers>1) || any(!round(n_ctrls_completers)==n_ctrls_completers)) {
    stop("n_ctrls and dropout must be such that the number of control arm completers, n_ctrls * (1 - dropout), is a whole number greater than 1")
  }
  if (any(!n_trts_completers>1) || any(!round(n_trts_completers)==n_trts_completers)) {
    stop("n_ctrls, alloc_ratio, and dropout must be such that the number of treatment arm completers is a whole number greater than 1")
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
  if (length(ineq_dir) != num.endpoints) {
    stop("ineq_dir must have length equal to eois and mu_ctrl")
  }
  if (!all(ineq_dir %in% c("greater", "less"))) {
    stop("ineq_dir entries must be either 'greater' or 'less'")
  }
  if(whiten != TRUE & whiten != FALSE){
    stop("whiten must equal TRUE or FALSE")
  }
  if(num.endpoints<2 & whiten==T){stop('Cannot whiten a single endpoint')}

  csf_prob <- function(trt_effect, n_trt, n_ctrl){
    #generate CTRL arms as correlated
    X.ctrl <- MASS::mvrnorm(n=n_ctrl,
                            mu=mu_ctrl,
                            Sigma=Sigma_ctrl)
    #generate TRT arms as correlated
    X.trt <- MASS::mvrnorm(n=n_trt,
                           mu=mu_ctrl + trt_effect,
                           Sigma=Sigma_trt)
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

      dir_i <- ineq_dir[i]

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
    trt_effect_vec <- unlist(args[grepl("^trt_effect", names(args))])
    sims <- replicate(nsims, csf_prob(trt_effect_vec, n_trt, n_ctrl))
    t(sims)
  }

  trt_effect <- purrr::set_names(trt_effect, paste0("trt_effect", seq_along(trt_effect)))
  trt_effect_grid <- do.call(
    expand.grid,
    c(trt_effect, stringsAsFactors = FALSE)
  )
  stopifnot(length(n_trts_completers) == length(n_ctrls_completers))
  n_grid <- data.frame(
    n_trt  = n_trts_completers,
    n_ctrl = n_ctrls_completers
  )
  scenarios <- merge(trt_effect_grid, n_grid, by = NULL)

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
      dplyr::group_by(dplyr::across(dplyr::starts_with("trt_effect")), n_trt, n_ctrl) %>%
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
