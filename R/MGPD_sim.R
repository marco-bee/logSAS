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

  for (j in 1:K)
  {
    q[j] <- quantile(Estand, probs = alphaU)
    var_name <- paste0("Texc_", j)
    assign(var_name, which(Estand[,j] > q[j]))
  }
  Texc_names <- paste0("Texc_", 1:K)
  Texc_vec <- unlist(mget(Texc_names), use.names = FALSE)
  Tall <- unique(Texc_vec)
  Estandall <- Estand[Tall,]

  # Compute standardized excesses
  # Step 2., p. 10

  ExcessStand <- sweep(Estandall, 2, q, "-")

  # Simulate standard MGPD
  # Run Algo 1, p. 12

  SimStd <- MGPDsim(ExcessStand,M,replacing=TRUE)
  res <- list(SimStd=SimStd,q=q,Tall=Tall)
  res
}
