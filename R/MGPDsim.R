#' Preprocessing and simulating the MGPD
#'
#' This function transforms pseudo-observations to standard MGPD
#' and simulates random numbers from the MGPD.
#' @param nxd matrix with elements in (0,1): pseudo-observations.
#' @param alpha_U scalar in (0,1): quantile level.
#' @param M positive integer: number of simulated random vectors.
#' @return res: a list containing n iid random vectors from the
#' standard MGPD (SimStd), the d quantiles (q) and the indexes of
#' the observations with at least one component larger than the
#' threshold.
#' @export
#' @examples
#' uC <- rCopula(n,gumbelCopula(1.5, dim = ndim))
#' MGPDsim(uC,.9,1000)
MGPDsim <- function(U,alphaU,M)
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
  SimStd <- ExtBoot(ExcessStand,M,replacing=TRUE)
  res <- list(SimStd=SimStd,q=q,Tall=Tall)
  res
}
