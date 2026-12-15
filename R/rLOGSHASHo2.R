#' Random numbers from a log-SAS distribution
#'
#' This function simulates random numbers from a log-SAS distribution in the
#' parametrization of Sect. 4.3 of Jones and Pewsey (2009), corresponding
#' to SHASHo2 in the gamlss.dist package
#' @param n positive integer: number of simulated random numbers.
#' @param mu real: location parameter.
#' @param sigma positive real: scale parameter.
#' @param nu real: skewness parameter.
#' @param tau positive real: tail-heaviness parameter.
#' @return A vector containing n iid random numbers from a log-SAS distribution.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' ySim <- rLOGSHASHo2(100,1.2,1.3,0.5,.8)
rLOGSHASHo2 <- function(n, mu = 0, sigma = 1, nu = 0.5, tau = 0.5)
{
  if (any(sigma <= 0))
    stop(paste("sigma must be positive", "\n", ""))
  n <- ceiling(n)
  p <- runif(n)
  r <- qLOGSHASHo2(p, mu = mu, sigma = sigma, nu = nu, tau = tau)
  r
}
