#' Cumulativ distribution function of the log-SAS distribution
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
#' @export
#' @examples
#' yp <- pLOGSHASHo2(1,1.2,1.3,0.5,.8)
MGPDsim <- function(sample, M, replacing = FALSE) {
  N <- nrow(sample)
  K <- ncol(sample)
  DELTA <- as.data.frame(matrix(NA_real_, nrow = N, ncol = K - 1))
  for (k in seq_len(K - 1)) {
    DELTA[[k]] <- sample[[1]] - sample[[k + 1]]
  }
  set.seed(1)
  idx <- sample(seq_len(N), M, replace = replacing)
  Msample <- DELTA[idx, , drop = FALSE]
  set.seed(1)
  E <- rexp(M)
  newSample <- as.data.frame(matrix(NA_real_, nrow = M, ncol = K))
  for (m in seq_len(M)) {
    deltaMatrix_m <- DeltaMatrix(m, Msample, K)
    for (k in seq_len(K)) {
      newSample[m, k] <- E[m] + ComputeWk(k, deltaMatrix_m)
    }
  }
  newSample
}
