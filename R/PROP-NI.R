#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Estimate under settings following assumptions 1-3,5 and 7.
#'
#' @export
#' @param data list of needed variables Y,S,Z,X and A.
#' @param method method for optimization. Default is "BFGS"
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
#' PROP_NI(toy)
#' }
#'
#' # Runnable example on data from the Wang et al. (2017) simulation design
#' set.seed(1)
#' sim <- makedata(500, delta1 = 0, delta2 = 0)
#' printSACE(PROP_NI(sim))



PROP_NI <- function(data, method="BFGS", VARIANCE=TRUE) {
  Y<-data$Y
  S<-data$S
  Z<-data$Z
  X<-data$X
  A<-data$A
  
  if (!is.null(X)) X <- as.matrix(X)
  if (!is.null(A)) A <- as.matrix(A)
  
  n <- length(Z)
  stopifnot(length(S) == n, length(Y) == n, is.null(X) || nrow(X) == n, is.null(A) || nrow(A) == n)
  stopifnot(sum(is.na(Y[as.logical(S)])) == 0, is.null(X) || sum(is.na(X)) == 0, is.null(A) || sum(is.na(A)) == 0)
  if (is.null(A)) {
    warning("A is missing, applying OLS.")
    if (is.null(X)) return(lm(Y ~ Z, subset = S))
    else return(lm(Y ~ Z + X, subset = S))
  }
  
  W <- cbind(rep(1, n), X, A)
  d <- ncol(W)
  d2 <- d + 2
  expit <- function(x) exp(x) / (1 + exp(x))
  
  
  fit_model7 <- function(gamma) {
    G_est <- expit(W %*% gamma) 
    G_est[Z == 0 & S ==1] <- 1
    G_est[S==0] <- NA
    if (is.null(X)) model7 <- lm(Y ~ 1 + A + G_est + Z)
    else model7 <- lm(Y ~ 1 + X + A + G_est + Z)
    return(model7)
  }
  
  fit_model34 <- function(){
    log_like <- function(beta, gamma) {
      theta_1 = expit(W %*% beta)
      theta_01 = expit(W %*% gamma)
      loglike = sum((S == 1) * log(theta_1) + 
                      (S == 0 & Z == 1) * log(1 - theta_1) + 
                      (S == 1 & Z == 0) * log(theta_01) + 
                      (S == 0 & Z == 0) * log(1 - theta_1 * theta_01))
      return(loglike)
    }
    
    param.grad <- function(beta, gamma) {
      theta_1 = as.vector(expit(W %*% beta))
      theta_01 = as.vector(expit(W %*% gamma))
      grad_beta <- colSums(((S == 1) * (1 - theta_1) + (S == 0 & Z == 1) * (-theta_1) + (S == 0 & Z == 0) / (1 - theta_1 * theta_01) * (-theta_01) * (theta_1) * (1 - theta_1)) * W)
      grad_gamma <- colSums(((S == 1 & Z == 0) * (1 - theta_01) + (S == 0 & Z == 0) / (1 - theta_1 * theta_01) * (-theta_1) * (theta_01) * (1 - theta_01)) * W)
      return (c(grad_beta, grad_gamma))
    }
    opt <- optim(c(rep(0, d), rep(0, d)),
                 function(param) log_like(param[1:d], param[-(1:d)]),
                 gr = function(param) param.grad(param[1:d], param[-(1:d)]),
                 method = method,
                 hessian = TRUE,
                 control = list(fnscale = -1, maxit = 2000))
    return(opt)
  }
  
  model34 <- fit_model34()
  beta <- model34$par[1:d]
  gamma <- model34$par[-(1:d)]
  model7 <- fit_model7(gamma)
  alpha_4 <- model7$coef
  sace <- alpha_4["Z"]
  if(VARIANCE){
    param_var <- solve(-model34$hessian)
    beta_var <- param_var[1:d, 1:d]
    gamma_var <- param_var[-(1:d), - (1:d)]
    alpha_4_var <- vcov(model7)
    alpha_4.par_gamma <- matrix(nrow = d2, ncol = d)
    for (i in 1:d2) {
      alpha_4.par_gamma[i,] <- numDeriv::grad(function(x)(fit_model7(x)$coef)[i], gamma)
    }
    alpha_4_var <- alpha_4_var + alpha_4.par_gamma %*% gamma_var %*% t(alpha_4.par_gamma)
    sace_var <- alpha_4_var["Z","Z"]
    results <- list(data = data, n = n, sace = sace, sace_var = sace_var)
  }
  else results <- list(data = data, n = n, sace = sace,sace_var = NULL)
  return(results)
}