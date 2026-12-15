#' Log-likelihood function of the log-SAS distribution
#'
#' This function evaluates the log-likelihood function of the
#' log-SAS distribution in the parametrization of Sect. 4.3 of Jones
#' and Pewsey (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param x (4x1) vector: parameter values (\eqn{\mu},\eqn{\sigma},
#' \eqn{\nu},\eqn{\tau}).
#' @param y vector: observed sample from the log-SAS distribution.
#' @return A vector with the values of the log-likelihood function.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' yl <- lSASo2(1,1.2,1.3,0.5,.8)
lSASo2 <- function(x,y)
{
  yd <- sum(dSHASHo2(y, mu = x[1],
                     sigma = exp(x[2]),
                     nu = exp(x[3]),
                     tau = exp(x[4]), log = TRUE))
  # (mu,sigma,nu,tau)=(mu,sigma,alpha,beta)=(mu,sigma,epsilon,delta)
  return(yd)
}
