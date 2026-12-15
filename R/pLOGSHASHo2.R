#' Cumulative distribution function of the log-SAS distribution
#'
#' This function computes the cumulative distribution function of the
#' log-SAS distribution in the parametrization of Sect. 4.3 of Jones
#' and Pewsey (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param x positive real: values where the cdf is evaluated.
#' @param mu real: location parameter.
#' @param sigma positive real: scale parameter.
#' @param nu real: skewness parameter.
#' @param tau positive real: tail-heaviness parameter.
#' @return A vector with the values of the cdf.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' yp <- pLOGSHASHo2(1,1.2,1.3,0.5,.8)
pLOGSHASHo2 <- function (x, mu = 0, sigma = 1, nu = 0.5, tau = 0.5)
{
  if (any(sigma < 0))
    stop(paste("sigma must be positive", "\n", ""))
  if (any(tau < 0))
    stop(paste("tau must be positive", "\n", ""))
  n <- max(length(x), length(mu), length(sigma), length(nu),
           length(tau))
  x <- rep_len(x, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  nu <- rep_len(nu, n)
  tau <- rep_len(tau, n)
  p <- pSHASHo2(log(x), mu = mu, sigma = sigma, nu = nu, tau = tau)
  p
}
