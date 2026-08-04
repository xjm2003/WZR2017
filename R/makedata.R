#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Generate simulated data following the design of Wang et al. (2017).
#'
#' @export
#' @param n integer; sample size (number of independent units to generate).
#' @param delta1 binary; corresponds to the presence of confounding between Z and Y.
#' @param delta2 binary; corresponds to the presence of confounding between S and Y.
#' @param ERviolation logical; determines whether exclusion restriction is hold.
#' 
#' @return A list with components `Y`, `Z`, `S`, `X` and `A`. `Y` is `NA`
#'   wherever `S == 0`, reflecting truncation by death.
#'
#' @examples
#' set.seed(1)
#' sim <- makedata(500, delta1 = 1, delta2 = 1)
#' str(sim)

makedata <- function(n, delta1, delta2, ERviolation=FALSE){
  u <- rep(0.5, 3)
  beta <- c(4, rep(delta2, 3), 2) / 2
  gamma <- c(0, -3 * delta2, delta2, delta2, 2) / 2
  expit <- function(x) { exp(x) / (1 + exp(x)) }
  # NOTE (fixed 2026-08): Wang et al. (2017) specify X1 as taking values
  # 1 or -1 with probability 1/2 each. The original line below drew from
  # {0, 1} instead, shifting E[X1] from 0 to 0.5. Because u = (0.5, 0.5, 0.5),
  # this shifted E[X'u] by 0.25 and propagated into Pr(A = 1 | X),
  # Pr(Z = 1 | X, A), both survival probabilities and all outcome means --
  # a likely cause of the mismatch with the published simulation tables.
  # To reproduce the original 2024 report output exactly, swap the two lines.
  #   X1 <- rbinom(n, 1, 0.5)                                  # original
  X1 <- sample(c(1, -1), n, prob = c(0.5, 0.5), replace = TRUE)
  mu <- c(1, -1)
  sigma <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  X23 <- MASS::mvrnorm(n, mu, sigma)
  X <- cbind(X1, X23)
  colnames(X) <- c("1", "2", "3")
  A <- rbinom(n, 1, expit(X %*% u))
  Z <- rbinom(n, 1, expit(delta1 * (X %*% u + A)))
  S1 <- rbinom(n, 1, expit(2 + X %*% rep(delta2, 3) / 2 + A))
  S0 <- rbinom(n, 1, expit(X %*% c(-3 * delta2, delta2, delta2) / 2 + A))
  S0[S1 == 0] <- 0
  S <- S1 * Z + S0 * (1 - Z)
  
  Y1_LL <- rnorm(n, X %*% u + 5 + A * ERviolation, 0.5)
  Y0_LL <- rnorm(n, X %*% u + 4 + A * ERviolation, 0.5)
  Y1_LD <- rnorm(n, X %*% u + 7 + A * ERviolation, 0.5)
  Y1 <- S0 * Y1_LL + (1 - S0) * Y1_LD
  Y0 <- Y0_LL
  Y <- Y1 * Z + Y0 * (1 - Z)
  Y[S == 0] <- NA
  data <- list(Y = Y, Z = Z, S = S, X = X, A = A)
  return(data)
}

