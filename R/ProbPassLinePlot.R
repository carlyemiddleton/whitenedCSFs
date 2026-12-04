#' @title Creates a line plot of P(Pass CSF) by treatment effect alternative and sample size for a single endpoint
#'
#' @param data          Dataset returned by computeCSFs()
#' @param xlab  Desired title for the x axis.  Should describe the placebo-adjusted treatment effect
#' @param title    Main plot title
#' @param legend  Legend title
#'
#' @importFrom magrittr %>%
#'
#' @return A ggplot object containing the resulting line plot
#'
#' @examples
#' # Generate single-endpoint CSF data
#' set.seed(12345)
#'
#' d <- 0.2  # assumed proportion of dropout
#'
#' data <- computeCSFs(
#'   mu_ctrl = -10,
#'   Sigma_ctrl = matrix(15^2),
#'   Sigma_trt = matrix(15^2),
#'   nsims = 100,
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
#' # Plot P(Pass CSF) by treatment effect and sample size
#' ProbPassLinePlot(
#'   data,
#'   xlab = "Change from Baseline in Pbo-adj % Fat Mass",
#'   title = "CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%",
#'   legend = "Number in \nTreatment Arm"
#' )
#'
#' @export

ProbPassLinePlot <- function(data,
                             xlab,
                             title,
                             legend){
  #data format checks
  if (!inherits(data, "computeCSFs_result")) {
    stop("data must be a data.frame returned by computeCSFs()")
  }
  if (as.numeric(attr(data, 'num_endpoints')) != 1) {
    stop("data must be for a single endpoint")
  }

  data %>%
    ggplot2::ggplot(ggplot2::aes(x = trt_effect1, y = prob_success, group = n_ctrl)) +
    ggplot2::geom_line(ggplot2::aes(color = n_ctrl), linewidth = 1) +
    ggplot2::scale_color_manual(
      values = c(
        scales::seq_gradient_pal("yellow", "red")(seq(0, 1, length.out = length(unique(data$n_ctrl))))
      )
    ) +
    ggplot2::labs(
      title = paste0(title),
      x = xlab,
      y = "P(Pass CSF)",
      color = legend
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, face = "bold", hjust=0),
      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      axis.text = ggplot2::element_text(size = 13),
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12), legend.title.align = 0.5
    )
}


