#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Estimate under settings following assumptions 1-5.
#'
#' @export
#' @importFrom stats lm vcov optim sd quantile rnorm rbinom coef
#' @param data list of needed variables Y,S,Z,X and A.
#' @param method method for optimization. Default is "BFGS"
#' @param VARIANCE logical; determines whether to calculate variance
#' 
#' @return SACE object, list with data, size, method, sace and the variance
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
#' PROP_ER(toy)
#' }
#'
#' # Runnable example on data from the Wang et al. (2017) simulation design
#' set.seed(1)
#' sim <- makedata(500, delta1 = 0, delta2 = 0)
#' printSACE(PROP_ER(sim))


PROP_ER <- function(data, method = "BFGS", VARIANCE = TRUE) {
    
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
    
  fit_model1 <- function(){
    if (is.null(X)) model1 <- lm(Y ~ 1 + A, subset = (Z == 0))
    else model1 <- lm(Y ~ 1 + X + A, subset = (Z == 0))
    return(model1)
  }
    
  fit_model2 <- function(gamma) {
    G_est <- expit(W %*% gamma) 
    if (is.null(X)) model2 <- lm(Y ~ 1 + G_est, subset = (Z == 1 & S == 1))
    else model2 <- lm(Y ~ 1 + X + G_est, subset = (Z == 1 & S == 1))
    return(model2)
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
                method = method, hessian = TRUE,
                control = list(fnscale = -1, maxit = 2000))
    return(opt)
  }
    
  cal_mu_0LL <- function(params) {
    alpha <- params[1:d]
    beta <- params[(d + 1):(2 * d)]
    gamma <- params[(2 * d + 1):(3 * d)]
    mu_0LLW <- W %*% alpha 
    pi_LLW <- expit(W %*% beta) * expit(W %*% gamma) 
    mu_0LL <- sum(mu_0LLW * pi_LLW) / sum(pi_LLW) 
    return(mu_0LL)
  }
  cal_mu_1LL <- function(params) {
    alpha_2 <- params[1:d1]
    beta <- params[(d1 + 1):(d1 + d)]
    gamma <- params[(d1 + d + 1):(d1 + 2 * d)]
    mu_1LLW <- cbind(rep(1, n), X, rep(1, n)) %*% alpha_2 
    pi_LLW <- expit(W %*% beta) * expit(W %*% gamma) 
    mu_1LL <- sum(mu_1LLW * pi_LLW) / sum(pi_LLW) 
    return(mu_1LL)
  }
  model34 <- fit_model34()
  beta <- model34$par[1:d]
  gamma <- model34$par[-(1:d)]
  
    
  model1 <- fit_model1()
  model2 <- fit_model2(gamma)
  alpha_1 <- model1$coef
  alpha_2 <- model2$coef
  mu_0LL <- cal_mu_0LL(c(alpha_1, beta, gamma))
  mu_1LL <- cal_mu_1LL(c(alpha_2, beta, gamma))
  sace <- mu_1LL - mu_0LL
  if(VARIANCE){
    param_var <- solve(-model34$hessian)
    beta_var <- param_var[1:d, 1:d]
    gamma_var <- param_var[-(1:d), - (1:d)]
    alpha_1_var <- vcov(model1)
    alpha_2_var <- vcov(model2)
    alpha_2.par_gamma <- matrix(nrow = d1, ncol = d)
    for (i in 1:d1) {
      alpha_2.par_gamma[i,] <- numDeriv::grad(function(x)(fit_model2(x)$coef)[i], gamma)
    }
    alpha_2_var <- alpha_2_var + alpha_2.par_gamma %*% gamma_var %*% t(alpha_2.par_gamma)
    
    var <- matrix(0, nrow = 3 * d + d1, ncol = 3 * d + d1)
    var[1:d, 1:d] <- alpha_1_var
    var[(d + 1):(d + d1), (d + 1):(d + d1)] <- alpha_2_var
    var[(d + d1 + 1):(3 * d + d1), (d + d1 + 1):(3 * d + d1)] <- param_var
    
    sace_grad <- c(-numDeriv::grad(cal_mu_0LL, c(alpha_1, beta, gamma))[1:d],
                  numDeriv::grad(cal_mu_1LL, c(alpha_1, beta, gamma))[1:d1],
                  numDeriv::grad(cal_mu_1LL, c(alpha_2, beta, gamma))[-(1:d1)] - 
                  numDeriv::grad(cal_mu_0LL, c(alpha_1, beta, gamma))[-(1:d)])
  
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