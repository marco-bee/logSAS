#' Random numbers from a multivariate log-SAS distribution
#'
#' This function simulates random numbers from a d-variate log-SAS
#' distribution in the parametrization of Sect. 4.3 of Jones and Pewsey
#' (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param n positive integer: number of simulated random vectors.
#' @param mu corcoef (dx(d-1)/2) vector: correlation coefficients.
#' @param parsMat (4xd) matrix containing the marginal parameters:
#' each column contains the four parameters of the j-th marginal.
#' @return A (nxd) matrix containing n iid random vectors from a
#' d-variate log-SAS distribution.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' corcoef <- c(0.6, 0.3, -0.4) # , 0.5, -0.1, 0.5)
#' parsMat <- cbind(c(0,1,1,1.5),c(0,1,1.3,1.5),c(0,1,.7,1.2)) # ,c(0,1,1.3,.8))
#' YSim <- rMultLogSHASHo2(100,corcoef,parsMat)
rMultLogShasho2 <- function(n,corcoef,parsMat)
{
  require(gamlss.dist)
  ndim <- ncol(parsMat)
  norm.cop <- copula::normalCopula(corcoef, dim = ndim, dispstr = "un")
  u <- copula::rCopula(n, norm.cop)
  X <- matrix(0,n,ndim)
  for (j in 1:ndim)
  {
    X[,j] <- qLOGSHASHo2(u[,j],
             parsMat[1,j],parsMat[2,j],parsMat[3,j],parsMat[4,j])
  }
  X[X == Inf] <- 1e+308
  return(X)
}
