#' Quantile function of the log-SAS distribution
#'
#' This function computes the quantile function of the
#' log-SAS distribution in the parametrization of Sect. 4.3 of Jones
#' and Pewsey (2009), corresponding to SHASHo2 in the gamlss.dist package
#' @param q 0<q<1: probability level.
#' @param mu real: location parameter.
#' @param sigma positive real: scale parameter.
#' @param nu real: skewness parameter.
#' @param tau positive real: tail-heaviness parameter.
#' @return A vector with the values of the quantile function.
#' @references
#' Jones, M. C., & Pewsey, A. (2009). Sinh-arcsinh distributions.
#' \emph{Biometrika}, 96(4), 761-780. \doi{10.1093/biometka/asp053}
#' @export
#' @examples
#' yq <- qLOGSHASHo2(.5,1.2,1.3,0.5,.8)
qLOGSHASHo2 <- function (p, mu = 0, sigma = 1, nu = 0.5, tau = 0.5, lower.tail = TRUE,
                         log.p = FALSE)
{
  if (any(sigma < 0))
    stop(paste("sigma must be positive", "\n", ""))
  if (any(tau < 0))
    stop(paste("tau must be positive", "\n", ""))
  if (log.p)
    p <- exp(p)
  if (!lower.tail)
    p <- 1 - p
  n <- max(length(p), length(mu), length(sigma), length(nu),
           length(tau))
  p <- rep_len(p, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  nu <- rep_len(nu, n)
  tau <- rep_len(tau, n)
  q <- exp(gamlss.dist::qSHASHo2(p, mu = mu, sigma = sigma, nu = nu, tau = tau))
  q[p == 0] <- 0
  q[p == 1] <- Inf
  q[p < 0] <- NaN
  q[p > 1] <- NaN
  q
}
