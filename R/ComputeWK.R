#' Cumulative distribution function of the log-SAS distribution
#'
#' This function computes the cumulative distribution function of the
#' log-SAS distribution
#' @param x positive real: values where the cdf is evaluated.
#' @param mu real: location parameter.
#' @param sigma positive real: scale parameter.
#' @param nu real: skewness parameter.
#' @param tau positive real: tail-heaviness parameter.
#' @return A vector with the values of the cdf.
#' @export
#' @examples
#' yp <- pLOGSHASHo2(1,1.2,1.3,0.5,.8)
ComputeWk <- function(k, deltaMatrix) {
  K <- nrow(deltaMatrix)
  Delta <- deltaMatrix[k, ]
  Delta <- Delta[-k]
  indices <- setdiff(seq_len(K), k)
  Ind <- sapply(indices, function(j) prodInd(j, deltaMatrix))
  sum(Delta * Ind)
}
