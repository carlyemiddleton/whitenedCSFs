##Tests on mu_ctrl
test_that("mu_ctrl must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = 'character',
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "mu_ctrl must be a numeric vector",
    fixed=TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = matrix(5),
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "mu_ctrl must be a numeric vector",
    fixed=TRUE
  )
})

##Tests on sigma_ctrl and sigma_trt
test_that("sigma_ctrl must be a matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = 15^2,
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl must be a matrix",
    fixed = TRUE
  )
})

test_that("sigma_trt must be a matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = 15^2,
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt must be a matrix",
    fixed = TRUE
  )
})

test_that("sigma_ctrl must contain only finite numeric values", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(Inf),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl must contain only finite numeric values",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix('character'),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl must contain only finite numeric values",
    fixed = TRUE
  )
})

test_that("sigma_trt must contain only finite numeric values", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(Inf),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt must contain only finite numeric values",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix('character'),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt must contain only finite numeric values",
    fixed = TRUE
  )
})

test_that("sigma_ctrl must be a square matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(c(1,1,1,1,1,1), nrow=2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl must be a square matrix",
    fixed = TRUE
  )
})

test_that("sigma_trt must be a square matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt =  matrix(c(1,1,1,1,1,1), nrow=2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt must be a square matrix",
    fixed = TRUE
  )
})

test_that("sigma_ctrl dimensions must equal the length of mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(c(1,1,1,1), nrow=2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(c(1,1,1,1), ncol=2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_ctrl dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
})

test_that("sigma_trt dimensions must equal the length of mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(c(1,1,1,1), nrow=2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(c(1,1,1,1), ncol=2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "sigma_trt dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
})

test_that("sigma_ctrl must be symmetric", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      sigma_ctrl = matrix( #not symmetric but is positive definite
        c(1, 1,
          -1, 1),
        nrow = 2,
        byrow = TRUE
      ),
      sigma_trt = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_direction = c('less', 'less'),
      treatment_effect = list(-23,-23),
      whiten = FALSE
    ),
    "sigma_ctrl must be symmetric",
    fixed = TRUE
  )
})

test_that("sigma_trt must be symmetric", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      sigma_trt = matrix( #not symmetric but is positive definite
        c(1, 1,
          -1, 1),
        nrow = 2,
        byrow = TRUE
      ),
      sigma_ctrl = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_direction = c('less', 'less'),
      treatment_effect = list(-23,-23),
      whiten = FALSE
    ),
    "sigma_trt must be symmetric",
    fixed = TRUE
  )
})

test_that("sigma_ctrl must be positive definite", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      sigma_ctrl = matrix( #symmetric but not positive definite
        c(1, 2,
          2, 1),
        nrow = 2,
        byrow = TRUE
      ),
      sigma_trt = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_direction = c('less', 'less'),
      treatment_effect = list(-23,-23),
      whiten = FALSE
    ),
    "sigma_ctrl must be positive definite",
    fixed = TRUE
  )
})

test_that("sigma_trt must be positive definite", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      sigma_trt = matrix( #symmetric but not positive definite
        c(1, 2,
          2, 1),
        nrow = 2,
        byrow = TRUE
      ),
      sigma_ctrl = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_direction = c('less', 'less'),
      treatment_effect = list(-23,-23),
      whiten = FALSE
    ),
    "sigma_trt must be positive definite",
    fixed = TRUE
  )
})

##Additional tests
test_that("num_simulations must be an integer greater than 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 1,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "num_simulations must be an integer greater than 1",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 1.5,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "num_simulations must be an integer greater than 1",
    fixed = TRUE
  )
})

test_that("n_ctrls must be an integer greater than 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 1,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "n_ctrls must be an integer greater than 1",
    fixed = TRUE
  )
})

test_that("alloc_ratio must be such that the number of treated individuals is a whole number", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = .25,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "alloc_ratio must be such that the number of treated individuals is a whole number",
    fixed = TRUE
  )
})

test_that("p_thres must be between 0 and 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = -.1,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "p_thres must be between 0 and 1",
    fixed = TRUE
  )
})

test_that("eois must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = 'character',
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "eois must be a numeric vector",
    fixed=TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = matrix(5),
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "eois must be a numeric vector",
    fixed=TRUE
  )
})

test_that("eois must have length equal to mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "eois must have length equal to mu_ctrl",
    fixed = TRUE
  )
})

test_that("ineq_direction must have length equal to eois and mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = c('less','less'),
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "ineq_direction must have length equal to eois and mu_ctrl",
    fixed = TRUE
  )
})

test_that("ineq_direction entries must be either 'greater' or 'less'", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = c('equal'),
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "ineq_direction entries must be either 'greater' or 'less'",
    fixed = TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 5,
      treatment_effect = list(-23),
      whiten = FALSE
    ),
    "ineq_direction entries must be either 'greater' or 'less'",
    fixed = TRUE
  )
})

test_that("treatment_effect must be a list", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = -23,
      whiten = FALSE
    ),
    "treatment_effect must be a list",
    fixed = TRUE
  )
})

test_that("treatment_effect must have one element for each endpoint", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23, -23),
      whiten = FALSE
    ),
    "treatment_effect must have one element for each endpoint",
    fixed = TRUE
  )
})

test_that("each element of treatment_effect must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list('character'),
      whiten = FALSE
    ),
    "each element of treatment_effect must be a numeric vector",
    fixed = TRUE
  )
})

test_that("whiten must equal TRUE or FALSE", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = 'less',
      treatment_effect = list(-23),
      whiten = 5
    ),
    "whiten must equal TRUE or FALSE",
    fixed = TRUE
  )
})

test_that("Cannot whiten a single endpoint", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      sigma_ctrl = matrix(15^2),
      sigma_trt = matrix(15^2),
      num_simulations = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_direction = c('less'),
      treatment_effect = list(-23),
      whiten = TRUE
    ),
    "Cannot whiten a single endpoint",
    fixed = TRUE
  )
})

##Test a valid single endpoint call
test_that("valid single-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  expect_no_error(
    computeCSFs(mu_ctrl = -10,
                sigma_ctrl = matrix(15^2),
                sigma_trt = matrix(15^2),
                num_simulations = 2,
                n_ctrls = seq(75,120,by=5)*(1-d),
                alloc_ratio = 1,
                p_thres = .9,
                eois = -30,
                ineq_direction = 'less',
                treatment_effect = list(-seq(23,43,by=1)),
                whiten = FALSE)
  )
})

##Test a valid dual endpoint call
test_that("valid dual-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  expect_no_error(
    computeCSFs(mu_ctrl = c(-10, -5),
                sigma_ctrl = matrix(c(15^2,
                                      0.5*15*5,
                                      0.5*15*5,
                                      5^2), byrow = TRUE, nrow = 2),
                sigma_trt = matrix(c(15^2,
                                     0.5*15*5,
                                     0.5*15*5,
                                     5^2), byrow = TRUE, nrow = 2),
                num_simulations = 2,
                n_ctrls = c(30, 45)*(1-d),
                alloc_ratio = 1,
                p_thres = .9,
                eois = c(-30,-10),
                ineq_direction = c('less', 'greater'),
                treatment_effect = list(-seq(30,35,by=1),
                             -seq(5,10,by=1)),
                whiten = FALSE)
  )
})

test_that("P(Pass CSF) is calculated correctly for example inputs", {

  #################################
  ##Example decimal input #
  #################################
  mu_ctrl <- 0
  sigma_ctrl <- matrix(3^2)
  sigma_trt <- matrix(3^2)
  eois <- 2.5
  ineq_direction <- 'less'
  num_simulations <- 1000
  p_thres <- 0.7

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    sigma_ctrl = sigma_ctrl,
    sigma_trt = sigma_trt,
    num_simulations = num_simulations,
    n_ctrls = 30,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_direction = ineq_direction,
    treatment_effect = list(2.5),
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(num_simulations, {
    X.ctrl <- MASS::mvrnorm(
      n = 30,
      mu = mu_ctrl,
      Sigma = sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 30,
      mu = 2.5,
      Sigma = sigma_trt
    )
    te <- mean(X.trt) - mean(X.ctrl)
    tt <- stats::t.test(
      X.trt,
      X.ctrl,
      alternative = "greater",
      var.equal = FALSE
    )
    stats::pt(
      (eois - te) / tt$stderr,
      df = unname(tt$parameter["df"]),
      lower.tail = TRUE
    )
  })

  correct.answer1 <- mean(post_probs > p_thres)

  expect_equal(
    observed$prob_success,
    correct.answer1
  )

  #################################
  ##Example single endpoint input #
  #################################
  mu_ctrl <- -10
  sigma_ctrl <- matrix(15^2)
  sigma_trt <- matrix(15^2)
  eois <- -30
  ineq_direction <- "less"
  num_simulations <- 1000
  p_thres <- 0.7

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    sigma_ctrl = sigma_ctrl,
    sigma_trt = sigma_trt,
    num_simulations = num_simulations,
    n_ctrls = 100,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_direction = ineq_direction,
    treatment_effect = list(-35),
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(num_simulations, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,
      mu = mu_ctrl,
      Sigma = sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 100,
      mu = -45,
      Sigma = sigma_trt
    )
    te <- mean(X.trt) - mean(X.ctrl)
    tt <- stats::t.test(
      X.trt,
      X.ctrl,
      alternative = "greater",
      var.equal = FALSE
    )
    stats::pt(
      (eois - te) / tt$stderr,
      df = unname(tt$parameter["df"]),
      lower.tail = TRUE
    )
  })

  correct.answer1 <- mean(post_probs > p_thres)

  expect_equal(
    observed$prob_success,
    correct.answer1
  )


  ###################################
  ##With different allocation ratio #
  ###################################

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    sigma_ctrl = sigma_ctrl,
    sigma_trt = sigma_trt,
    num_simulations = num_simulations,
    n_ctrls = 100,
    alloc_ratio = 3, #3:1 TRT:CTRL
    p_thres = p_thres,
    eois = eois,
    ineq_direction = ineq_direction,
    treatment_effect = list(-35),
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(num_simulations, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,  #3:1 TRT:CTRL
      mu = mu_ctrl,
      Sigma = sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 300,  #3:1 TRT:CTRL
      mu = -45,
      Sigma = sigma_trt
    )
    te <- mean(X.trt) - mean(X.ctrl)
    tt <- stats::t.test(
      X.trt,
      X.ctrl,
      alternative = "greater",
      var.equal = FALSE
    )
    stats::pt(
      (eois - te) / tt$stderr,
      df = unname(tt$parameter["df"]),
      lower.tail = TRUE
    )
  })

  correct.answer2 <- mean(post_probs > p_thres)

  expect_equal(
    observed$prob_success,
    correct.answer2
  )

  #######################################
  ##With different inequality direction #
  #######################################

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    sigma_ctrl = sigma_ctrl,
    sigma_trt = sigma_trt,
    num_simulations = num_simulations,
    n_ctrls = 100,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_direction = 'greater',
    treatment_effect = list(-35),
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(num_simulations, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,
      mu = mu_ctrl,
      Sigma = sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 100,
      mu = -45,
      Sigma = sigma_trt
    )
    te <- mean(X.trt) - mean(X.ctrl)
    tt <- stats::t.test(
      X.trt,
      X.ctrl,
      alternative = "less", ##'less'
      var.equal = FALSE
    )
    stats::pt(
      (eois - te) / tt$stderr,
      df = unname(tt$parameter["df"]),
      lower.tail = FALSE ##FALSE
    )
  })

  correct.answer3 <- mean(post_probs > p_thres)

  expect_equal(
    observed$prob_success,
    correct.answer3
  )

  ##############################
  ##With different sample size #
  ##############################
  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    sigma_ctrl = sigma_ctrl,
    sigma_trt = sigma_trt,
    num_simulations = num_simulations,
    n_ctrls = 5,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_direction = ineq_direction,
    treatment_effect = list(-35),
    whiten = FALSE
  )

  #did decreasing the sample size make the CSF harder to pass?
  correct.answer4 <- observed$prob_success
  expect_lt(correct.answer4, correct.answer1)

})

