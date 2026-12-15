#' Cumulativ distribution function of the log-SAS distribution
#'
#' This function computes the cumulativ distribution function of the
#' log-SAS distribution.
#' @param x positive real: values where the cdf is evaluated.
#' @param mu real: location parameter.
#' @noRd
prodInd <- function(j, deltaMatrix) {
  vectDelta_j <- deltaMatrix[, j]
  vectDelta_j <- vectDelta_j[-j]
  as.numeric(all(vectDelta_j < 0))
}
