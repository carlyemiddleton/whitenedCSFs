#------------------------------------------------------------------------------------
# Purpose: Visualize rotated and scaled data after whitening
#
# Date last updated: 19-March-2026
#------------------------------------------------------------------------------------

library(MASS)
library(ggplot2)
library(ggpubr)

Sigma <- matrix(c(10,-6,-6,10), byrow = TRUE, nrow = 2)
mu   <- c(1,1)

set.seed(1234)
X <- MASS::mvrnorm(n = 2000, mu = mu, Sigma = Sigma)

make_plot <- function(df, xvar, yvar, xlab, ylab, title_expr,
                      x_min, x_max, y_min, y_max) {

  cor_val <- round(cor(df[[xvar]], df[[yvar]]), 2)
  label_text <- paste0("r = ", cor_val)

  ggplot2::ggplot(df, ggplot2::aes_string(x = xvar, y = yvar)) +
    ggplot2::geom_point(alpha = 0.4, color = "#DC143C") +
    ggplot2::annotate("text",
             x = x_max - 1,
             y = y_max - 1,
             label = label_text,
             hjust = 1, vjust = 1,
             size = 4, fontface = "italic") +
    ggplot2::theme_bw() +
    ggplot2::coord_cartesian(xlim = c(x_min, x_max),
                    ylim = c(y_min, y_max)) +
    ggplot2::labs(x = xlab, y = ylab) +
    ggplot2::ggtitle(title_expr) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 14, face = "bold"))
}

dfX <- data.frame(X1 = X[,1], X2 = X[,2])
x_min <- min(dfX$X1) - 1
x_max <- max(dfX$X1) + 1
y_min <- min(dfX$X2) - 1
y_max <- max(dfX$X2) + 1

R     <- cov2cor(cov(X))
eR    <- eigen(R, symmetric = TRUE)
G     <- eR$vectors
theta <- eR$values
W_Y   <- G %*% diag(1/sqrt(theta)) %*% t(G)
Y     <- X %*% t(W_Y)
v   <- diag(cov(X))
W_Z <- G %*% diag(1/sqrt(theta)) %*% t(G) %*% diag(1/sqrt(v))
Z   <- X %*% t(W_Z)

# Plot X
plot.x <- make_plot(dfX, "X1", "X2",
                    xlab = expression(X[1]),
                    ylab = expression(X[2]),
                    title_expr = expression(X == X %*% (R^{-1/2})^T),
                    x_min, x_max, y_min, y_max)

# Plot Y
dfY <- data.frame(Y1 = Y[,1], Y2 = Y[,2])
plot.y <- make_plot(dfY, "Y1", "Y2",
                    xlab = expression(Y[1]),
                    ylab = expression(Y[2]),
                    title_expr = expression(Y == X %*% (R^{-1/2})^T),
                    x_min, x_max, y_min, y_max)

# Plot Z
dfZ <- data.frame(Z1 = Z[,1], Z2 = Z[,2])
plot.z <- make_plot(dfZ, "Z1", "Z2",
                    xlab = expression(Z[1]),
                    ylab = expression(Z[2]),
                    title_expr = expression(Z == X %*% (R^{-1/2} %*% diag(Sigma[x])^{-1/2})^T),
                    x_min, x_max, y_min, y_max)

p <- ggpubr::ggarrange(plot.x, plot.y, plot.z,
               ncol = 3, nrow = 1)
png("whitening-demo.png", width = 3600, height = 1280, res=300)

ggpubr::annotate_figure(
  p,
  top = ggpubr::text_grob(
    "Decorrelation with ZCA-Cor Whitening",
    face = "bold", size = 16
  )
)

dev.off()
