##Tests on mu_ctrl
test_that("mu_ctrl must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = 'character',
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "mu_ctrl must be a numeric vector",
    fixed=TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = matrix(5),
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "mu_ctrl must be a numeric vector",
    fixed=TRUE
  )
})

##Tests on Sigma_ctrl and Sigma_trt
test_that("Sigma_ctrl must be a matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = 15^2,
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must be a matrix",
    fixed = TRUE
  )
})

test_that("Sigma_trt must be a matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = 15^2,
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must be a matrix",
    fixed = TRUE
  )
})

test_that("Sigma_ctrl must contain only finite numeric values", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(Inf),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must contain only finite numeric values",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix('character'),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must contain only finite numeric values",
    fixed = TRUE
  )
})

test_that("Sigma_trt must contain only finite numeric values", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(Inf),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must contain only finite numeric values",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix('character'),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must contain only finite numeric values",
    fixed = TRUE
  )
})

test_that("Sigma_ctrl must be a square matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(c(1,1,1,1,1,1), nrow=2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must be a square matrix",
    fixed = TRUE
  )
})

test_that("Sigma_trt must be a square matrix", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt =  matrix(c(1,1,1,1,1,1), nrow=2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must be a square matrix",
    fixed = TRUE
  )
})

test_that("Sigma_ctrl dimensions must equal the length of mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(c(1,1,1,1), nrow=2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(c(1,1,1,1), ncol=2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
})

test_that("Sigma_trt dimensions must equal the length of mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(c(1,1,1,1), nrow=2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(c(1,1,1,1), ncol=2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "Sigma_trt dimensions must equal the length of mu_ctrl",
    fixed = TRUE
  )
})

test_that("Sigma_ctrl must be symmetric", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      Sigma_ctrl = matrix( #not symmetric but is positive definite
        c(1, 1,
          -1, 1),
        nrow = 2,
        byrow = TRUE
      ),
      Sigma_trt = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less', 'less'),
      trt_effect1 = -23,
      trt_effect2 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must be symmetric",
    fixed = TRUE
  )
})

test_that("Sigma_trt must be symmetric", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      Sigma_trt = matrix( #not symmetric but is positive definite
        c(1, 1,
          -1, 1),
        nrow = 2,
        byrow = TRUE
      ),
      Sigma_ctrl = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less', 'less'),
      trt_effect1 = -23,
      trt_effect2 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must be symmetric",
    fixed = TRUE
  )
})

test_that("Sigma_ctrl must be positive definite", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      Sigma_ctrl = matrix( #symmetric but not positive definite
        c(1, 2,
          2, 1),
        nrow = 2,
        byrow = TRUE
      ),
      Sigma_trt = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less', 'less'),
      trt_effect1 = -23,
      trt_effect2 = -23,
      whiten = FALSE
    ),
    "Sigma_ctrl must be positive definite",
    fixed = TRUE
  )
})

test_that("Sigma_trt must be positive definite", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10,-10),
      Sigma_trt = matrix( #symmetric but not positive definite
        c(1, 2,
          2, 1),
        nrow = 2,
        byrow = TRUE
      ),
      Sigma_ctrl = matrix( #symmetric and positive definite
        c(2, 1,
          1, 2),
        nrow = 2,
        byrow = TRUE
      ),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less', 'less'),
      trt_effect1 = -23,
      trt_effect2 = -23,
      whiten = FALSE
    ),
    "Sigma_trt must be positive definite",
    fixed = TRUE
  )
})

##Additional tests
test_that("nsims must be an integer greater than 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 1,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "nsims must be an integer greater than 1",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 1.5,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "nsims must be an integer greater than 1",
    fixed = TRUE
  )
})

test_that("n_ctrls must be an integer greater than 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 1,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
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
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = .25,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "alloc_ratio must be such that the number of treated individuals is a whole number",
    fixed = TRUE
  )
})

test_that("dropout must be a single finite numeric value", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 60,
      dropout = c(.2, .3),
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "dropout must be a single finite numeric value",
    fixed = TRUE
  )
})

test_that("dropout must be between 0 (inclusive) and 1 (exclusive)", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 60,
      dropout = 1,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "dropout must be between 0 (inclusive) and 1 (exclusive)",
    fixed = TRUE
  )
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 60,
      dropout = -.1,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "dropout must be between 0 (inclusive) and 1 (exclusive)",
    fixed = TRUE
  )
})

test_that("n_ctrls and dropout must yield a whole number of control arm completers", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 77,
      dropout = .2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "n_ctrls and dropout must be such that the number of control arm completers, n_ctrls * (1 - dropout), is a whole number greater than 1",
    fixed = TRUE
  )
})

test_that("n_ctrls, alloc_ratio, and dropout must yield a whole number of treatment arm completers", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 60,
      dropout = .2,
      alloc_ratio = 1.1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "n_ctrls, alloc_ratio, and dropout must be such that the number of treatment arm completers is a whole number greater than 1",
    fixed = TRUE
  )
})

test_that("dropout defaults to 0 and leaves n_ctrls unchanged as completers", {
  set.seed(12345)
  with_dropout_default <- computeCSFs(
    mu_ctrl = -10,
    Sigma_ctrl = matrix(15^2),
    Sigma_trt = matrix(15^2),
    nsims = 2,
    n_ctrls = 60,
    alloc_ratio = 1,
    p_thres = .9,
    eois = -30,
    ineq_dir = 'less',
    trt_effect1 = -23,
    whiten = FALSE
  )
  set.seed(12345)
  with_dropout_zero <- computeCSFs(
    mu_ctrl = -10,
    Sigma_ctrl = matrix(15^2),
    Sigma_trt = matrix(15^2),
    nsims = 2,
    n_ctrls = 60,
    dropout = 0,
    alloc_ratio = 1,
    p_thres = .9,
    eois = -30,
    ineq_dir = 'less',
    trt_effect1 = -23,
    whiten = FALSE
  )
  expect_equal(with_dropout_default, with_dropout_zero)
  expect_equal(as.numeric(as.character(with_dropout_default$n_ctrl)), 60)
})

test_that("dropout reduces n_ctrls and n_trt to the expected completer counts", {
  set.seed(12345)
  result <- computeCSFs(
    mu_ctrl = -10,
    Sigma_ctrl = matrix(15^2),
    Sigma_trt = matrix(15^2),
    nsims = 2,
    n_ctrls = 75,
    dropout = .2,
    alloc_ratio = 1,
    p_thres = .9,
    eois = -30,
    ineq_dir = 'less',
    trt_effect1 = -23,
    whiten = FALSE
  )
  expect_equal(as.numeric(as.character(result$n_ctrl)), 60)
  expect_equal(as.numeric(as.character(result$n_trt)), 60)
})

test_that("p_thres must be between 0 and 1", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = -.1,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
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
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = 'character',
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "eois must be a numeric vector",
    fixed=TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = matrix(5),
      ineq_dir = 'less',
      trt_effect1 = -23,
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
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = 'less',
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "eois must have length equal to mu_ctrl",
    fixed = TRUE
  )
})

test_that("ineq_dir must have length equal to eois and mu_ctrl", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = c('less','less'),
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "ineq_dir must have length equal to eois and mu_ctrl",
    fixed = TRUE
  )
})

test_that("ineq_dir entries must be either 'greater' or 'less'", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = c('equal'),
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "ineq_dir entries must be either 'greater' or 'less'",
    fixed = TRUE
  )

  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 5,
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "ineq_dir entries must be either 'greater' or 'less'",
    fixed = TRUE
  )
})

test_that("trt_effect1 must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = 'character',
      whiten = FALSE
    ),
    "trt_effect1 must be a numeric vector",
    fixed = TRUE
  )
})

test_that("trt_effect2 must be a numeric vector", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10, -10),
      Sigma_ctrl = matrix(c(1,0,0,1), nrow = 2),
      Sigma_trt = matrix(c(1,0,0,1), nrow = 2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less','less'),
      trt_effect1 = -23,
      trt_effect2 = 'character',
      whiten = FALSE
    ),
    "trt_effect2 must be a numeric vector",
    fixed = TRUE
  )
})

test_that("trt_effect2 must be NULL when mu_ctrl has a single endpoint", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
      trt_effect2 = -23,
      whiten = FALSE
    ),
    "trt_effect2 must be NULL when mu_ctrl has a single endpoint",
    fixed = TRUE
  )
})

test_that("trt_effect2 must be provided when mu_ctrl has two endpoints", {
  expect_error(
    computeCSFs(
      mu_ctrl = c(-10, -10),
      Sigma_ctrl = matrix(c(1,0,0,1), nrow = 2),
      Sigma_trt = matrix(c(1,0,0,1), nrow = 2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = c(-30,-30),
      ineq_dir = c('less','less'),
      trt_effect1 = -23,
      whiten = FALSE
    ),
    "trt_effect2 must be provided when mu_ctrl has two endpoints",
    fixed = TRUE
  )
})


test_that("whiten must equal TRUE or FALSE", {
  expect_error(
    computeCSFs(
      mu_ctrl = -10,
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = 'less',
      trt_effect1 = -23,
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
      Sigma_ctrl = matrix(15^2),
      Sigma_trt = matrix(15^2),
      nsims = 2,
      n_ctrls = 2,
      alloc_ratio = 1,
      p_thres = .9,
      eois = -30,
      ineq_dir = c('less'),
      trt_effect1 = -23,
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
                Sigma_ctrl = matrix(15^2),
                Sigma_trt = matrix(15^2),
                nsims = 2,
                n_ctrls = seq(75,120,by=5),
                dropout = d,
                alloc_ratio = 1,
                p_thres = .9,
                eois = -30,
                ineq_dir = 'less',
                trt_effect1 = -seq(23,43,by=1),
                whiten = FALSE)
  )
})

##Test a valid dual endpoint call
test_that("valid dual-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  expect_no_error(
    computeCSFs(mu_ctrl = c(-10, -5),
                Sigma_ctrl = matrix(c(15^2,
                                      0.5*15*5,
                                      0.5*15*5,
                                      5^2), byrow = TRUE, nrow = 2),
                Sigma_trt = matrix(c(15^2,
                                     0.5*15*5,
                                     0.5*15*5,
                                     5^2), byrow = TRUE, nrow = 2),
                nsims = 2,
                n_ctrls = c(30, 45),
                dropout = d,
                alloc_ratio = 1,
                p_thres = .9,
                eois = c(-30,-10),
                ineq_dir = c('less', 'greater'),
                trt_effect1 = -seq(30,35,by=1),
                trt_effect2 = -seq(5,10,by=1),
                whiten = FALSE)
  )
})

test_that("P(Pass CSF) is calculated correctly for example inputs", {

  #################################
  ##Example decimal input #
  #################################
  mu_ctrl <- 0
  Sigma_ctrl <- matrix(3^2)
  Sigma_trt <- matrix(3^2)
  eois <- 2.5
  ineq_dir <- 'less'
  nsims <- 1000
  p_thres <- 0.7

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    Sigma_ctrl = Sigma_ctrl,
    Sigma_trt = Sigma_trt,
    nsims = nsims,
    n_ctrls = 30,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_dir = ineq_dir,
    trt_effect1 = 2.5,
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(nsims, {
    X.ctrl <- MASS::mvrnorm(
      n = 30,
      mu = mu_ctrl,
      Sigma = Sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 30,
      mu = 2.5,
      Sigma = Sigma_trt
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
  Sigma_ctrl <- matrix(15^2)
  Sigma_trt <- matrix(15^2)
  eois <- -30
  ineq_dir <- "less"
  nsims <- 1000
  p_thres <- 0.7

  set.seed(12345)
  observed <- computeCSFs(
    mu_ctrl = mu_ctrl,
    Sigma_ctrl = Sigma_ctrl,
    Sigma_trt = Sigma_trt,
    nsims = nsims,
    n_ctrls = 100,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_dir = ineq_dir,
    trt_effect1 = -35,
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(nsims, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,
      mu = mu_ctrl,
      Sigma = Sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 100,
      mu = -45,
      Sigma = Sigma_trt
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
    Sigma_ctrl = Sigma_ctrl,
    Sigma_trt = Sigma_trt,
    nsims = nsims,
    n_ctrls = 100,
    alloc_ratio = 3, #3:1 TRT:CTRL
    p_thres = p_thres,
    eois = eois,
    ineq_dir = ineq_dir,
    trt_effect1 = -35,
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(nsims, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,  #3:1 TRT:CTRL
      mu = mu_ctrl,
      Sigma = Sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 300,  #3:1 TRT:CTRL
      mu = -45,
      Sigma = Sigma_trt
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
    Sigma_ctrl = Sigma_ctrl,
    Sigma_trt = Sigma_trt,
    nsims = nsims,
    n_ctrls = 100,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_dir = 'greater',
    trt_effect1 = -35,
    whiten = FALSE
  )

  # Reproduce the same simulations manually
  set.seed(12345)
  post_probs <- replicate(nsims, {
    X.ctrl <- MASS::mvrnorm(
      n = 100,
      mu = mu_ctrl,
      Sigma = Sigma_ctrl
    )
    X.trt <- MASS::mvrnorm(
      n = 100,
      mu = -45,
      Sigma = Sigma_trt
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
    Sigma_ctrl = Sigma_ctrl,
    Sigma_trt = Sigma_trt,
    nsims = nsims,
    n_ctrls = 5,
    alloc_ratio = 1,
    p_thres = p_thres,
    eois = eois,
    ineq_dir = ineq_dir,
    trt_effect1 = -35,
    whiten = FALSE
  )

  #did decreasing the sample size make the CSF harder to pass?
  correct.answer4 <- observed$prob_success
  expect_lt(correct.answer4, correct.answer1)

})

