test_that("data must be a data.frame returned by computeCSFs()", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    trt_effect1 = c(1, 1)
  )
  expect_error(
    ProbPassLinePlot(
      data = data,
      xlab = " ",
      title = " ",
      legend = " "
    ),
    "data must be a data.frame returned by computeCSFs()",
    fixed = TRUE
  )
})

test_that("data must be for a single endpoint", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    trt_effect1 = c(1, 1)
  )
  class(data) <- c("computeCSFs_result", class(data))
  attr(data, "num_endpoints") <- 2

  expect_error(
    ProbPassLinePlot(
      data = data,
      xlab = "Treatment effect",
      title = "Probability of success",
      legend = "Sample size"
    ),
    "data must be for a single endpoint",
    fixed = TRUE
  )
})

##Test a valid call
test_that("valid single-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  data <- computeCSFs(mu_ctrl = -10,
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
  expect_no_error(
    ProbPassLinePlot(data,
                     xlab = 'title x',
                     title = 'title main',
                     legend = 'title legend')
  )
})
