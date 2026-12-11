#' Format percentages cleanly
#' @param x Numeric vector.
#' @noRd
prodInd <- function(j, deltaMatrix) {
  vectDelta_j <- deltaMatrix[, j]
  vectDelta_j <- vectDelta_j[-j]
  as.numeric(all(vectDelta_j < 0))
}

ComputeWk <- function(k, deltaMatrix) {
  K <- nrow(deltaMatrix)
  Delta <- deltaMatrix[k, ]
  Delta <- Delta[-k]
  indices <- setdiff(seq_len(K), k)
  Ind <- sapply(indices, function(j) prodInd(j, deltaMatrix))
  sum(Delta * Ind)
}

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

MGPDsim <- function(sample, M, replacing = FALSE) {
  N <- nrow(sample)
  K <- ncol(sample)
  DELTA <- as.data.frame(matrix(NA_real_, nrow = N, ncol = K - 1))
  for (k in seq_len(K - 1)) {
    DELTA[[k]] <- sample[[1]] - sample[[k + 1]]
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

