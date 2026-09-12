test_that("data must be a data.frame returned by computeCSFs()", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    treatment_effect1 = c(1, 1)
  )
  expect_error(
    ProbPassBarPlot(
      data,
      low_case = -30,
      base_case = -35,
      high_case = -40,
      facet_title_left = c('Low Case: ','Base Case: ', 'High Case: '),
      facet_title_right = '%',
      axis_title_x = 'Number in Treatment Arm',
      main_title='CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%'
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
    ProbPassBarPlot(
      data,
      low_case = -30,
      base_case = -35,
      high_case = -40,
      facet_title_left = c('Low Case: ','Base Case: ', 'High Case: '),
      facet_title_right = '%',
      axis_title_x = 'Number in Treatment Arm',
      main_title='CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%'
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
    ProbPassBarPlot(
      data,
      low_case = -30,
      base_case = -35,
      high_case = -40,
      facet_title_left = c('Low Case: ','Base Case: ', 'High Case: '),
      facet_title_right = '%',
      axis_title_x = 'Number in Treatment Arm',
      main_title='CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%'
    )
  )
})
