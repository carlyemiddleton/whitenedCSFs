test_that("data must be a data.frame returned by computeCSFs()", {
  data <- data.frame(
    n_trt = factor(c(1, 1)),
    n_ctrl = factor(c(1, 1)),
    prob_success = c(1, 1),
    trt_effect1 = c(1, 1)
  )
  expect_error(
    ProbPassHeatmap(data,
                    xlab='x title',
                    ylab='y title',
                    facet_left='left',
                    facet_mid='mid',
                    facet_right='right'),
    "data must be a data.frame returned by computeCSFs()",
    fixed = TRUE
  )
})

# test_that("data must be for dual endpoints", {
#   data <- data.frame(
#     n_trt = factor(c(1, 1)),
#     n_ctrl = factor(c(1, 1)),
#     prob_success = c(1, 1),
#     trt_effect1 = c(1, 1)
#   )
#   class(data) <- c("computeCSFs_result", class(data))
#   attr(data, "num_endpoints") <- 1
#
#   expect_error(
#     ProbPassHeatmap(data,
#                     xlab='x title',
#                     ylab='y title',
#                     facet_left='left',
#                     facet_mid='mid',
#                     facet_right='right'),
#     "data must be for dual endpoints",
#     fixed = TRUE
#   )
# })

##Test some valid calls
test_that("valid dual-endpoint inputs work", {
  set.seed(12345)
  d <- .2
  data <- computeCSFs(mu_ctrl = c(-10, -5),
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
  expect_no_error(
    ProbPassHeatmap(data,
                    xlab='x title',
                    ylab='y title',
                    facet_left='left',
                    facet_mid='mid',
                    facet_right='right')
  )
})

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
    ProbPassHeatmap(data,
                    xlab='x title',
                    ylab='y title',
                    title='main title')
  )
})
