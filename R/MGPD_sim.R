#' Random numbers from a multivariate standard Generalized
#' Pareto distribution
#'
#' This function simulates random numbers from a d-variate
#' multivariate standard Generalized Pareto distribution
#' @param n positive integer: number of simulated random vectors.
#' @param cop_par Gumbel copula parameter.
#' @param parsMat (4xd) matrix containing the marginal parameters:
#' each column contains the four parameters of the j-th marginal.
#' @return A (nxd) matrix containing n iid random vectors from a
#' d-variate distribution with log-SAS marginals and Gumbel copula.
#' @export
#' @examples
#' gammap <- 1.5
#' parsMat <- cbind(c(0,1,1,1.5),c(0,1,1.3,1.5),c(0,1,.7,1.2)) # ,c(0,1,1.3,.8))
#' YSim <- rMultLogShasho2Gumb(100,gammap,parsMat)
MGPD_sim <- function(U,alphaU,M)
{
  n <- nrow(U)
  K <- ncol(U)
  q <- rep(0,K)

  # Step 1, p. 10

  Estand <- -log(1-U)
  q <- apply(Estand, 2, quantile, probs = alphaU)
  Tall <- unique(unlist(lapply(1:K, function(j) which(Estand[, j] > q[j])), use.names = FALSE))
  Estandexc <- Estand[Tall, , drop = FALSE]

  # Compute standardized excesses
  # Step 2., p. 10

  ExcessStand <- as.data.frame(sweep(Estandexc, 2, q, "-"))

  # Simulate standard MGPD
  # Run Algo 1, p. 12

  # print(c("M = ",M))
  SimStd <- MGPDsim(ExcessStand,M,replacing=TRUE)
  res <- list(SimStd=SimStd,q=q,Tall=Tall)
  res
}
