#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Estimate with straight OLS.
#'
#' @export
#' @param data list of needed variables Y,S,Z,X and A.
#' @param VARIANCE logical; determines whether to calculate variance
#' 
#' @return SACE object, list with data, size, method, sace, and the variance
#' 
#' @examples
#' # Input format, illustrated with n = 4. Too small to estimate from;
#' # see the simulation example below for a runnable case.
#' toy <- list(
#'   Z = c(0, 0, 1, 1),
#'   S = c(0, 1, 1, 1),
#'   Y = c(NA, 0, 1, 2),
#'   X = c(1, 0, 1, 0),
#'   A = c(1, 1, 1, 0)
#' )
#' \dontrun{
#' Naive(toy)
#' }
#'
#' # Runnable example on data from the Wang et al. (2017) simulation design
#' set.seed(1)
#' sim <- makedata(500, delta1 = 0, delta2 = 0)
#' printSACE(Naive(sim))
Naive <- function(data, VARIANCE=TRUE){
  Y<-data$Y 
  S<-data$S
  Z<-data$Z
  X<-data$X
  A<-data$A
  
  if (!is.null(X)) X <- as.matrix(X)
  if (!is.null(A)) A <- as.matrix(A)
  
  n <- length(Z)
  stopifnot(length(S) == n, length(Y) == n, is.null(X) || nrow(X) == n, is.null(A) || nrow(A) == n)
  stopifnot(sum(is.na(Y[(S == 1)])) == 0, is.null(X) || sum(is.na(X)) == 0, is.null(A) || sum(is.na(A)) == 0)
  
  ols <-lm(Y ~ 1 + X + A + Z)
  alpha <- ols$coef
  sace <- alpha["Z"]
  if(VARIANCE){
    alpha_var <- vcov(ols)
    sace_var <- alpha_var["Z","Z"]
    results <- list(data = data, n = n, sace = sace, sace_var = sace_var)
  }
  else results <- list(data = data, n = n, sace = sace, sace_var = NULL)
  return(results)
}