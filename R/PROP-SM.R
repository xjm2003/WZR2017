#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Estimate under settings following assumptions 2-6.
#'
#' @export
#' @param data list of needed variables Y,S,Z,X and A.
#' @param rho association between S(1) and S(0)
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
#' PROP_SM(toy, rho = 0)
#' }
#'
#' # Runnable example on data from the Wang et al. (2017) simulation design
#' set.seed(1)
#' sim <- makedata(500, delta1 = 0, delta2 = 0)
#' printSACE(PROP_SM(sim, rho = 0))

PROP_SM <- function(data, rho = 0, method = "BFGS", VARIANCE=TRUE) {
  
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
  if (is.null(A)) {
    warning("A is missing, applying OLS.")
    if (is.null(X)) return(lm(Y ~ Z, subset = S))
    else return(lm(Y ~ Z + X, subset = S))
  }
  
  W <- cbind(rep(1, n), X, A)
  d <- ncol(W)
  d1 <- if (!is.null(X)) ncol(X) + 2 else 2
  expit <- function(x) exp(x) / (1 + exp(x))
  
  fit_model5 <- function(beta_0, beta){
    G_est <- pmin(expit(W %*% beta_0), expit(W %*% beta)) * rho /
      expit(W %*% beta_0) + expit(W %*% beta) * (1 - rho)
    if (is.null(X)) model5 <- lm(Y ~ 1 + G_est, subset = (Z == 0 & S == 1))
    else model5 <- lm(Y ~ 1 + X + G_est, subset = (Z == 0 & S == 1))
    return(model5)
  }
  
  fit_model2 <- function(beta_0, beta) {
    G_est <- pmin(expit(W %*% beta_0), expit(W %*% beta)) * rho /
      expit(W %*% beta) + expit(W %*% beta_0) * (1 - rho) 
    if (is.null(X)) model2 <- lm(Y ~ 1 + G_est, subset = (Z == 1 & S == 1))
    else model2 <- lm(Y ~ 1 + X + G_est, subset = (Z == 1 & S == 1))
    return(model2)
  }
  
  fit_model36 <- function(){
    log_like <- function(beta, beta_0) {
      theta_1 = expit(W %*% beta)
      theta_0 = expit(W %*% beta_0)
      loglike = sum((S == 1 & Z == 1) * log(theta_1) + 
                      (S == 0 & Z == 1) * log(1 - theta_1) + 
                      (S == 1 & Z == 0) * log(theta_0) + 
                      (S == 0 & Z == 0) * log(1 - theta_0))
      return(loglike)
    }
    
    param.grad <- function(beta, beta_0) {
      theta_1 = as.vector(expit(W %*% beta))
      theta_0 = as.vector(expit(W %*% beta_0))
      grad_beta <- colSums(((S == 1 & Z == 1) * (1 - theta_1) + (S == 0 & Z == 1) * (-theta_1)) * W)
      grad_gamma <- colSums(((S == 1 & Z == 0) * (1 - theta_0) + (S == 0 & Z == 0) * (- theta_0)) * W)
      return (c(grad_beta, grad_gamma))
    }
    opt <- optim(c(rep(0, d), rep(0, d)),
                 function(param) log_like(param[1:d], param[-(1:d)]),
                 gr = function(param) param.grad(param[1:d], param[-(1:d)]),
                 method = method, hessian = TRUE,
                 control = list(fnscale = -1, maxit = 2000))
    return(opt)
  }
  
  cal_mu_0LL <- function(params) {
    alpha <- params[1:d1]
    beta <- params[(d1 + 1):(d1 + d)]
    beta_0 <- params[(d1 + d + 1):(d1 + 2 * d)]
    mu_0LLW <- cbind(rep(1, n), X, rep(1, n)) %*% alpha 
    pi_LLW <- expit(W %*% beta_0) 
    mu_0LL <- sum(mu_0LLW * pi_LLW) / sum(pi_LLW) 
    return(mu_0LL)
  }
  cal_mu_1LL <- function(params) {
    alpha <- params[1:d1]
    beta <- params[(d1 + 1):(d1 + d)]
    beta_0 <- params[(d1 + d + 1):(d1 + 2 * d)]
    mu_1LLW <- cbind(rep(1, n), X, rep(1, n)) %*% alpha
    pi_LLW <- expit(W %*% beta_0) 
    mu_1LL <- sum(mu_1LLW * pi_LLW) / sum(pi_LLW) 
    return(mu_1LL)
  }
  model36 <- fit_model36()
  beta <- model36$par[1:d]
  beta_0 <- model36$par[-(1:d)]
  
  
  model5 <- fit_model5(beta_0,beta)
  model2 <- fit_model2(beta_0,beta)
  alpha_1 <- model5$coef
  alpha_2 <- model2$coef
  
  mu_0LL <- cal_mu_0LL(c(alpha_1, beta, beta_0))
  mu_1LL <- cal_mu_1LL(c(alpha_2, beta, beta_0))
  sace <- mu_1LL - mu_0LL
  
  if(VARIANCE){
    param_var <- solve(-model36$hessian)
    beta_var <- param_var[1:d, 1:d]
    beta_0_var <- param_var[-(1:d), - (1:d)]
    alpha_1_var <- vcov(model5)
    alpha_1_par <- matrix(nrow = d1, ncol = d)
    for (i in 1:d1) {
      alpha_1_par[i,] <- numDeriv::grad(function(x)(fit_model5(x,beta)$coef)[i], beta_0)
    }
    alpha_1_var <- alpha_1_var + alpha_1_par %*% (beta_var+beta_0_var-2*param_var[1:d, -(1:d)]) %*% t(alpha_1_par)
  
    alpha_2_var <- vcov(model2)
    alpha_2_par <- matrix(nrow = d1, ncol = d)
    for (i in 1:d1) {
      alpha_2_par[i,] <- numDeriv::grad(function(x)(fit_model2(x,beta)$coef)[i], beta_0)
    }
    alpha_2_var <- alpha_2_var + alpha_2_par %*% (beta_var+beta_0_var-2*param_var[1:d, -(1:d)]) %*% t(alpha_2_par)
  
  
    var <- matrix(0, nrow = 2 * d + 2 * d1, ncol = 2 * d + 2 * d1)
    var[1:d1, 1:d1] <- alpha_1_var
    var[(d1 + 1):(2 * d1), (d1 + 1):(2 * d1)] <- alpha_2_var
    var[(2* d1 + 1):( 2 * d + 2 * d1), (2* d1 + 1):( 2 * d + 2 * d1)] <- param_var
  
    sace_grad <- c(-numDeriv::grad(cal_mu_0LL, c(alpha_1, beta, beta_0))[1:d],
                  numDeriv::grad(cal_mu_1LL, c(alpha_1, beta, beta_0))[1:d1],
                  numDeriv::grad(cal_mu_1LL, c(alpha_2, beta, beta_0))[-(1:d1)] - 
                  numDeriv::grad(cal_mu_0LL, c(alpha_1, beta, beta_0))[-(1:d)])
  
    sace_var <- sace_grad %*% var %*% sace_grad
    results <- list(data = data, n = n,
                  method = method,
                  sace = sace, sace_var = sace_var)
  }
  else results <- list(data = data, n = n,
                       method = method,
                       sace = sace, sace_var = NULL)
  return(results)
}