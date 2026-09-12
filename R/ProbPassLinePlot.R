#' @title Creates a line plot of P(Pass CSF) by treatment effect alternative and sample size for a single endpoint
#'
#' @param data          Dataset returned by computeCSFs()
#' @param axis_title_x  Desired title for the x axis.  Should describe the placebo-adjusted treatment effect
#' @param main_title    Main plot title
#' @param legend_title  Legend title
#'
#' @importFrom magrittr %>%
#'
#' @return A ggplot object containing the resulting line plot
#'
#' @export

ProbPassLinePlot <- function(data,
                             axis_title_x,
                             main_title,
                             legend_title){
  #data format checks
  if (!inherits(data, "computeCSFs_result")) {
    stop("data must be a data.frame returned by computeCSFs()")
  }
  if (as.numeric(attr(data, 'num_endpoints')) != 1) {
    stop("data must be for a single endpoint")
  }

  data %>%
    ggplot2::ggplot(ggplot2::aes(x = treatment_effect1, y = prob_success, group = n_ctrl)) +
    ggplot2::geom_line(ggplot2::aes(color = n_ctrl), linewidth = 1) +
    ggplot2::scale_color_manual(
      values = c(
        scales::seq_gradient_pal("yellow", "red")(seq(0, 1, length.out = length(unique(data$n_ctrl))))
      )
    ) +
    ggplot2::labs(
      title = paste0(main_title),
      x = axis_title_x,
      y = "P(Pass CSF)",
      color = legend_title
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


