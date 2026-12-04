#' @title Creates a heatmap of P(Pass CSF) by treatment effect for single or dual primary endpoints
#'
#' @param data        Dataset returned by computeCSFs()
#' @param xlab        Desired title for the x axis. If single-endpoint data is specified, it should describe the placebo-adjusted treatment effect.  If dual-endpoint data is specified, it should describe the placebo-adjusted treatment effect for the first endpoint.
#' @param ylab        Desired title for the y axis. If single-endpoint data is specified, it should describe the candidate sample size.  If dual-endpoint data is specified, it should describe the placebo-adjusted treatment effect for the second endpoint.
#' @param title       Main plot title. Only used for single endpoint data; ignored for dual endpoint data
#' @param facet_left  Desired text to appear before the case values in the subpanels. Only
#'                    used for dual endpoint data; ignored for single endpoint data
#' @param facet_mid   Desired text to appear in between the case values in the subpanels. Only
#'                    used for dual endpoint data; ignored for single endpoint data
#' @param facet_right Desired text to appear after the case values in the subpanels. Only
#'                    used for dual endpoint data; ignored for single endpoint data
#'
#' @importFrom magrittr %>%
#'
#' @return A ggplot object containing the resulting heatmap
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
#' # Plot P(Pass CSF) heatmap by treatment effect and sample size
#' ProbPassHeatmap(
#'   data,
#'   xlab = "Change from Baseline in Pbo-adj % Fat Mass",
#'   ylab = "Number in Treatment Arm",
#'   title = "CSF: P(Change from Baseline in Pbo-adj % Fat Mass < -30%) > 90%"
#' )
#'
#' # Generate dual-endpoint CSF data
#' set.seed(12345)
#'
#' d <- 0.2  # assumed proportion of dropout
#'
#' data <- computeCSFs(
#'   mu_ctrl = c(-10, -5),
#'   Sigma_ctrl = matrix(
#'     c(15^2, 0.5 * 15 * 5,
#'       0.5 * 15 * 5, 5^2),
#'     byrow = TRUE,
#'     nrow = 2
#'   ),
#'   Sigma_trt = matrix(
#'     c(15^2, 0.5 * 15 * 5,
#'       0.5 * 15 * 5, 5^2),
#'     byrow = TRUE,
#'     nrow = 2
#'   ),
#'   nsims = 100,
#'   n_ctrls = c(30, 45),
#'   dropout = d,
#'   alloc_ratio = 1,
#'   p_thres = 0.9,
#'   eois = c(-30, -10),
#'   ineq_dir = c(
#'     "less",    # fat mass loss is preferred
#'     "greater"  # lean mass loss is not preferred
#'   ),
#'   trt_effect1 = -seq(30, 35, by = 1),
#'   trt_effect2 = -seq(5, 10, by = 1),
#'   whiten = FALSE
#' )
#'
#' # Plot P(Pass CSF) heatmap across candidate treatment effects
#' ProbPassHeatmap(
#'   data,
#'   xlab = "Change from Baseline in Pbo-adj % Fat Mass",
#'   ylab = "Change from Baseline in Pbo-adj % Lean Mass",
#'   facet_left = "Treatment n=",
#'   facet_mid = ", Placebo n="
#' )
#'
#' @export

ProbPassHeatmap <- function(data,
                            xlab,
                            ylab,
                            title='',
                            facet_left='',
                            facet_mid='',
                            facet_right=''){
  #data format checks
  if (!inherits(data, "computeCSFs_result")) {
    stop("data must be a data.frame returned by computeCSFs()")
  }
  num_endpoints <- as.numeric(attr(data, 'num_endpoints'))
  if (!num_endpoints %in% c(1, 2)) {
    stop("data must be for either one or two endpoints")
  }

  if (num_endpoints == 1) {

    # Single endpoint: x = treatment effect, y = sample size, no faceting needed
    data <- data %>%
      dplyr::mutate(trt_effect1 = factor(trt_effect1, levels = sort(unique(trt_effect1))),
                    n_ctrl = factor(n_ctrl, levels = sort(unique(n_ctrl))))

    ggplot2::ggplot(data,
                    ggplot2::aes(x = trt_effect1,
                                 y = n_ctrl,
                                 fill = prob_success)
    ) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::geom_text(ggplot2::aes(label = round(prob_success, 2)), size = 3) +

      ggplot2::labs(x = xlab,
                    y = ylab,
                    title = title) +

      ggplot2::scale_fill_gradient2(
        low = "white", mid = "yellow", high = "red",
        midpoint = 0.5, limits = c(0, 1),
        name = "P(Pass CSF)"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        legend.title = ggplot2::element_text(size = 14),
        axis.title.x = ggplot2::element_text(size = 14),
        axis.title.y = ggplot2::element_text(size = 14),
        plot.title = ggplot2::element_text(size = 18)
      ) +
      ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5))

  } else {

    # Dual endpoint: existing behavior, faceted by sample size combination
    data <- data %>%
      dplyr::mutate(facet_n = paste0(facet_left, n_trt, facet_mid, n_ctrl, facet_right))

    ggplot2::ggplot(data %>%
                      dplyr::mutate(trt_effect1 = factor(trt_effect1, levels = sort(unique(trt_effect1))),
                                    trt_effect2 = factor(trt_effect2, levels = sort(unique(trt_effect2)))),
                    ggplot2::aes(x = trt_effect1,
                                 y = trt_effect2,
                                 fill = prob_success_joint)
    ) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::geom_text(ggplot2::aes(label = round(prob_success_joint, 2)), size = 3) +

      ggplot2::labs(x = xlab,
                    y = ylab) +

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
}
