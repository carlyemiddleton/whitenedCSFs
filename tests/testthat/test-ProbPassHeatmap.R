test_that("data must be a data.frame returned by computeCSFs()", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    treatment_effect1 = c(1, 1)
  )
  expect_error(
    ProbPassHeatmap(data,
                    axis_title_x='x title',
                    axis_title_y='y title',
                    facet_title_left='left',
                    facet_title_mid='mid',
                    facet_title_right='right'),
    "data must be a data.frame returned by computeCSFs()",
    fixed = TRUE
  )
})

test_that("data must be for dual endpoints", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    treatment_effect1 = c(1, 1)
  )
  class(data) <- c("computeCSFs_result", class(data))
  attr(data, "num_endpoints") <- 1

  expect_error(
    ProbPassHeatmap(data,
                    axis_title_x='x title',
                    axis_title_y='y title',
                    facet_title_left='left',
                    facet_title_mid='mid',
                    facet_title_right='right'),
    "data must be for dual endpoints",
    fixed = TRUE
  )
})

##Test a valid call
test_that("valid dual-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  data <- computeCSFs(mu_ctrl = c(-10, -5),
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
  expect_no_error(
    ProbPassHeatmap(data,
                    axis_title_x='x title',
                    axis_title_y='y title',
                    facet_title_left='left',
                    facet_title_mid='mid',
                    facet_title_right='right')
  )
})
