#' @title Creates a bar plot of P(Pass CSF) by sample size at low, base, and high case treatment alternatives for a single endpoint
#'
#' @param data              Dataset returned by computeCSFs()
#' @param low_case          The asset profile low case. Should describe a placebo-adjusted treatment effect
#' @param base_case         The asset profile base case. Should describe a placebo-adjusted treatment effect
#' @param high_case         The asset profile high case. Should describe a placebo-adjusted treatment effect
#' @param facet_title_left  Desired text to appear before the case values in the subpanels
#' @param facet_title_right Desired text to appear after the case values in the subpanels
#' @param axis_title_x      x axis title
#' @param main_title        Main plot title
#'
#' @importFrom magrittr %>%
#'
#' @return A ggplot object containing the resulting bar plot
#'
#' @export

ProbPassBarPlot <- function(data,
                            low_case,
                            base_case,
                            high_case,
                            facet_title_left='',
                            facet_title_right='',
                            axis_title_x,
                            main_title){
  #data format checks
  if (!inherits(data, "computeCSFs_result")) {
    stop("data must be a data.frame returned by computeCSFs()")
  }
  if (as.numeric(attr(data, 'num_endpoints')) != 1) {
    stop("data must be for a single endpoint")
  }
  data %>%
    dplyr::mutate(name = factor(ifelse(treatment_effect1==low_case, 'Low case',
                                       ifelse(treatment_effect1==base_case, 'Base case',
                                              ifelse(treatment_effect1==high_case, 'High case', NA))),
                                levels = c('Low case','Base case','High case'))) %>%
    tidyr::drop_na() %>%
    dplyr::mutate(nlabel=paste0(n_trt, "in trt arm")) %>%
    dplyr::mutate(pretty = paste0(facet_title_left, round(treatment_effect1), facet_title_right)) %>%
    dplyr::mutate(pretty = factor(pretty, levels = paste0(facet_title_left, c(low_case,base_case,high_case), facet_title_right))) %>%
    dplyr::mutate(powerlabel=sprintf("%.0f%%", 100*prob_success)) %>%
    ggplot2::ggplot(ggplot2::aes(x=n_trt, y=prob_success)) +
    ggplot2::geom_col(ggplot2::aes(fill=name)) +
    ggplot2::guides(fill=ggplot2::guide_none()) +
    ggplot2::scale_y_continuous(labels=~paste0(.x*100, "%"), limits=c(0,1)) +
    ggplot2::facet_wrap(ggplot2::vars(pretty)) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.ticks.x = ggplot2::element_blank(),
                   panel.grid.major.x=ggplot2::element_blank(),
                   panel.grid.minor.x=ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 14, face = "bold"),   #subpanel titles
                   plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),  #main title
                   axis.title.x = ggplot2::element_text(size = 14),
                   axis.title.y = ggplot2::element_text(size = 14)
    ) +
    ggplot2::labs(title=paste0(main_title),
                  x=axis_title_x, y="P(Pass CSF)") +
    ggplot2::scale_fill_manual(values=c("red2", "orange1", "green3")) +
    ggplot2::geom_label(
      ggplot2::aes(
        label = powerlabel,
        y = prob_success / 2
      ),
      size = 2.3,
      linewidth = 0.1,
      label.padding = grid::unit(0.03, "lines")
    )
}


