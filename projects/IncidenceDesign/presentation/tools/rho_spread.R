# ============================================================
# Script: rho_spread.R
# Purpose: Tabulate how the spatial multiplier (I - rho W)^-1 spreads a one-unit change in one
#          cluster's error to its queen neighbors on the 10 x 10 grid (Part II backup slide).
# Author: Andrew Walther
# Created: 2026-12-04
# Dependencies: base R only. Run from the presentation folder:
#   Rscript tools/rho_spread.R   (writes data/rho_spread.csv)
# ============================================================

# Grid and weights ----
n <- 10L                                   # 10 x 10 grid of 100 clusters (as in the grid simulation)
id <- function(r, c) (r - 1L) * n + c      # row-major cluster index
W <- matrix(0, n * n, n * n)
for (r in 1:n) for (c in 1:n) for (dr in -1:1) for (dc in -1:1) {
  rr <- r + dr; cc <- c + dc
  # queen neighbors: any of the 8 surrounding cells (edge or corner)
  if (!(dr == 0 && dc == 0) && rr >= 1 && rr <= n && cc >= 1 && cc <= n) W[id(r, c), id(rr, cc)] <- 1
}
W <- W / rowSums(W)                        # row-standardize: w_ij = 1 / (number of neighbors of i)

# Spread of a shock from an interior cluster (row 5, column 5) ----
i <- id(5, 5)   # cluster that receives the unit change
j <- id(5, 6)   # one of its eight queen neighbors
rho_vals <- c(0, 0.01, 0.2, 0.5)
out <- do.call(rbind, lapply(rho_vals, function(rho) {
  M <- solve(diag(n * n) - rho * W)        # spatial multiplier (I - rho W)^-1
  V <- M %*% t(M)                          # outcome covariance under independent N(0, 1) noise
  data.frame(rho = rho,
             own = M[i, i],                # change in the cluster's own outcome per unit change
             neighbor = M[j, i],           # change in each queen neighbor's outcome
             total = sum(M[, i]),          # change summed over all clusters
             nbr_cor = V[i, j] / sqrt(V[i, i] * V[j, j]))  # correlation of adjacent outcomes
}))
# Check: with row-standardized W the row sums of the multiplier equal 1 / (1 - rho)
stopifnot(all.equal(sum(solve(diag(n * n) - 0.5 * W)[i, ]), 1 / (1 - 0.5)))
write.csv(out, "data/rho_spread.csv", row.names = FALSE)
print(out)
