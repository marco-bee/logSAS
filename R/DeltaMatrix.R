#' Cumulativ distribution function of the log-SAS distribution
#'
#' This function computes the cdf of the
#' log-SAS distribution.
#' @param x positive real: values where the cdf is evaluated.
#' @param mu real: location parameter.
#' @param sigma positive real: scale parameter.
#' @noRd
DeltaMatrix <- function(i, DELTA, K) {
  deltaMatrix_i <- matrix(0, nrow = K, ncol = K)
  deltaMatrix_i[1, 2:K] <- as.numeric(DELTA[i, ])
  deltaMatrix_i[, 1] <- -deltaMatrix_i[1, ]
  for (k in 2:K) {
    for (l in k:K) {
      if (k != l) {
        deltaMatrix_i[k, l] <- deltaMatrix_i[1, l] - deltaMatrix_i[1, k]
        deltaMatrix_i[l, k] <- -deltaMatrix_i[k, l]
      }
    }
  }
  deltaMatrix_i
}
