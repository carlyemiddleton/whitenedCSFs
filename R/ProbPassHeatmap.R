#' @title Creates a heatmap of P(Pass CSF) by treatment effect for dual primary endpoints
#'
#' @param data              Dataset returned by computeCSFs()
#' @param axis_title_x      Desired title for the x axis.  Should describe the placebo-adjusted treatment effect for the first endpoint
#' @param axis_title_y      Desired title for the y axis.  Should describe the placebo-adjusted treatment effect for the second endpoint
#' @param facet_title_left  Desired text to appear before the case values in the subpanels.  Should describe the placebo-adjusted treatment effect
#' @param facet_title_mid   Desired text to appear in between the case values in the subpanels.  Should describe the placebo-adjusted treatment effect
#' @param facet_title_right Desired text to appear after the case values in the subpanels.  Should describe the placebo-adjusted treatment effect
#'
#' @importFrom magrittr %>%
#'
#' @return A ggplot object containing the resulting heatmap
#'
#' @export

ProbPassHeatmap <- function(data,
                            axis_title_x,
                            axis_title_y,
                            facet_title_left='',
                            facet_title_mid='',
                            facet_title_right=''){
  data <- data %>%
    dplyr::mutate(facet_n = paste0(facet_title_left, n_trt, facet_title_mid, n_ctrl, facet_title_right))

  ggplot2::ggplot(data %>%
           dplyr::mutate(case1 = factor(case1, levels = sort(unique(case1))),
                  case2 = factor(case2, levels = sort(unique(case2)))),
         ggplot2::aes(x = case1,
             y = case2,
             fill = prob_success_joint)
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = round(prob_success_joint, 2)), size = 3) +

    ggplot2::labs(x = axis_title_x,
         y = axis_title_y) +

    ggplot2::scale_fill_gradient2(
      low = "white", mid = "yellow", high = "red",
      midpoint = 0.5, limits = c(0, 1),
      name = "P(Pass CSF)"
    ) +
    ggplot2::facet_grid(. ~ facet_n) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.title = ggplot2::element_text(size = 14),
      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      plot.title = ggplot2::element_text(size = 18),
      strip.text = ggplot2::element_text(size = 14)
    ) +
    ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5))
}



