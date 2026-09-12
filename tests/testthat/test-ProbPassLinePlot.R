test_that("data must be a data.frame returned by computeCSFs()", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    treatment_effect1 = c(1, 1)
  )
  expect_error(
    ProbPassLinePlot(
      data = data,
      axis_title_x = " ",
      main_title = " ",
      legend_title = " "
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
    treatment_effect1 = c(1, 1)
  )
  class(data) <- c("computeCSFs_result", class(data))
  attr(data, "num_endpoints") <- 2

  expect_error(
    ProbPassLinePlot(
      data = data,
      axis_title_x = "Treatment effect",
      main_title = "Probability of success",
      legend_title = "Sample size"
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
  expect_no_error(
    ProbPassLinePlot(data,
                     axis_title_x = 'title x',
                     main_title = 'title main',
                     legend_title = 'title legend')
  )
})
