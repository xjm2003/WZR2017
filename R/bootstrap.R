#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Bootstrap algorithm to derive standard error and confident interval.
#'
#' @export
#' @param SACE SACE object, results of PROP_ER, PROP_SM, PROP_NI or Naive
#' @param estimation estimation method used in the SACE object.
#' @param samples sample size in bootstrap resampling, default is 2000.
#' @param alpha determines length of the confident interval, default is 0.05.
#' 
#' @return A list with components `estimation` (the method used), `SD`
#'   (bootstrap standard error) and `CI` (percentile confidence interval).
#' 
#' @examples
#' set.seed(1)
#' sim  <- makedata(500, delta1 = 0, delta2 = 0)
#' fit  <- PROP_ER(sim)
#' boot <- bootstrap(fit, samples = 200)
#' boot$SD
#' boot$CI
bootstrap <- function(SACE, estimation="PROP_ER", samples = 2000, alpha = 0.05) {
    n <- SACE$n
    data <- SACE$data
    resampled <- vector()
    Y = data$Y
    Z = data$Z
    S = data$S
    X = data$X
    A = data$A
    for (i in 1:samples) {
      indices <- sample(1:n, n, replace = TRUE)
      data_indiced = list(Y=Y[indices], Z=Z[indices], S=S[indices], X=as.matrix(X)[indices,], A=as.matrix(A)[indices,])
      result <- try(get(estimation)(data_indiced, VARIANCE = FALSE))
      if (!('try-error' %in% class(result))) (resampled[length(resampled) + 1] <- result$sace)
    }
    return(list(estimation=estimation, SD = sd(resampled), CI = quantile(resampled, c(alpha / 2, 1 - alpha / 2)))) 
}