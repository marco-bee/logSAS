#' Extreme spectral bootstrap simulation
#'
#' This function implements Algorithm 1 in Madhar et
#' al. (2026), called multivariate extreme spectral
#' bootstrap simulation algorithm.
#' @param X vector with at least one non-negative component:
#' an iid sample from the standard multivariate GPD.
#' @param M positive integer: number of simulated vectors.
#' @param replacing logical: should the sample be with
#' replacement? Defaults to FALSE.
#' @return A vector with M simulated multivariate standard
#' GPD vectors.
#' @references
#' Madhar, N., Legrand, J., & Thomas, M. (2026). Nonparametric simulation of
#' multivariate extreme events via spectral bootstrap.
#' \emph{Scandinavian Journal of Statistics}, 53(1), 482–497.
#' \doi{10.1111/sjos.70048}
#' @export
#' @examples
#' yp <- pLOGSHASHo2(1,1.2,1.3,0.5,.8)
ExtBoot <- function(X, M, replacing = FALSE) {
  N <- nrow(X)
  K <- ncol(X)
  DELTA <- as.data.frame(matrix(NA_real_, nrow = N, ncol = K - 1))
  for (k in seq_len(K - 1)) {
    DELTA[[k]] <- X[[1]] - X[[k + 1]]
  }
  idx <- sample(seq_len(N), M, replace = replacing)
  Msample <- DELTA[idx, , drop = FALSE]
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
