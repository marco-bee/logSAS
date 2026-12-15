#' Random numbers from a multivariate distribution with log-SAS
#' marginals and Gumbel copula
#'
#' This function simulates random numbers from a d-variate
#' distribution with log-SAS marginals and Gumbel copula in the
#' parametrization of Sect. 4.3 of Jones and Pewsey
#' (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param n positive integer: number of simulated random vectors.
#' @param cop_par Gumbel copula parameter.
#' @param parsMat (4xd) matrix containing the marginal parameters:
#' each column contains the four parameters of the j-th marginal.
#' @return A (nxd) matrix containing n iid random vectors from a
#' d-variate distribution with log-SAS marginals and Gumbel copula.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' gammap <- 1.5
#' parsMat <- cbind(c(0,1,1,1.5),c(0,1,1.3,1.5),c(0,1,.7,1.2)) # ,c(0,1,1.3,.8))
#' YSim <- rMultLogShasho2Gumb(100,gammap,parsMat)
rMultLogShasho2Gumb <- function(n,cop_par,parsMat)
{
  dim <- ncol(parsMat)
  gumb.cop <- copula::gumbelCopula(param = cop_par, dim=dim)
  u <- copula::rCopula(n, gumb.cop)
  X <- matrix(0,n,dim)
  for (j in 1:dim)
  {
    X[,j] <- qLOGSHASHo2(u[,j],parsMat[1,j],parsMat[2,j],parsMat[3,j],parsMat[4,j])
  }
  X[X == Inf] <- 1e+308
  return(X)
}
