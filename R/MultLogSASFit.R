#' Maximum likelihood estimation of the log-SAS distribution
#'
#' This function performs maximum likelihood estimation of the multivariate
#' log-SAS distribution in the parametrization of Sect. 4.3 of Jones
#' and Pewsey (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param X (nxd) matrix: data matrix.
#' @return A vector with the MLEs of \eqn{\mu}, \eqn{\sigma},
#' \eqn{\nu} and \eqn{\tau}.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' corcoef <- c(0.6, 0.3, -0.4)
#' parsMat <- cbind(c(0,1,1,1.5),c(0,1,1.3,1.5),c(0,1,.7,1.2))
#' X <- rMultLogSHASHo2(100,corcoef,parsMat)
#' res <- MultLogSASFit(X)
MultLogSASFit <- function(X)
{
  n <- nrow(X)
  ndim <- ncol(X)
  Ups <- matrix(0,n,ndim)
  margPars <- matrix(0,4,ndim)
  for (j in 1:ndim)
  {
    x0 <- c(mean(log(X[,j])), log(sd(log(X[,j]))), 1, 1)
    res <- optim(c(x0[1],log(abs(x0[2:4]))),lSASo2,gr=NULL,log(X[,j]),
                 control=list(fnscale=-1))
    margPars[,j] <- c(res$par[1],exp(res$par[2:4]))
    Ups[,j] <- pLOGSHASHo2(X[,j],margPars[1,j],
                           margPars[2,j],
                           margPars[3,j],
                           margPars[4,j])
  }
  fit.rho <- coefficients(fitCopula(normalCopula(dim=ndim,, dispstr='un'),
                                        Ups, method="irho"))
  res <- list(margPars = margPars, Rho=fit.rho)
}

