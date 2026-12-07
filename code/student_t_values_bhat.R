#!/usr/bin/env Rscript
# student_t_allowance.R  --  run with:  Rscript student_t_allowance.R   (a few minutes)
#
# Reproduces Table 7 of Appendix H: nu * max_h d_w( E[xi(T_{nu,h})] ), where T_{nu,h} is noncentral t with
# nu df and noncentrality h. Its supremum over nu is the constant K_t of Proposition 7, so the procedure's
# allowance is 0.034 * mean(1 / nu_i) for symmetrized t-scores. Each d_w is bounded above as in Section H.2:
#   d_w(theta) <= dtilde_{w,J}(theta) + eps_J,
#   eps_J = (2 pi)^{-1/2} (sum_{j > J} w_j^2)^{1/2} + 2^{-J/2} / sqrt(4 pi),
# where dtilde_{w,J} is the grid projection of Section 4, computed as in functions_all_weighted.R
# (same basis, NNLS with the simplex constraint as a heavy row).
#
# Numerics: the noncentral t density E[Q dnorm(Q t - h)], Q = sqrt(V / nu), V ~ chi2_nu, by Gauss-Hermite
# quadrature in z with V = qchisq(pnorm(z), nu) (400 Golub-Welsch nodes); theta by the trapezoid rule on
# [c - 16, c + 16] with step 0.005; J = 60; the grid of Remark 8 widened to [-10, 10] at the same spacing;
# max over h by the grid h = 0, 0.25, ..., 6, refined with optimize().
#
# Status: a port of student_t_allowance.py that has not yet been run in R. A line-by-line Python mirror of
# this algorithm agrees with student_t_allowance.py to 2e-10. It should print (up to the last digit):
#    nu shifted+symmetrized symmetrized only neither
#     1              0.0060           0.0149  0.0149
#     2              0.0085           0.0203  0.0208
#     3              0.0105           0.0232  0.0242
#     5              0.0141           0.0263  0.0282
#    10              0.0194           0.0295  0.0327
#    20              0.0242           0.0315  0.0358
#    30              0.0265           0.0322  0.0371
#    50              0.0287           0.0328  0.0382
#   100              0.0307           0.0333  0.0390
#   200              0.0318           0.0336  0.0395
#   500              0.0326           0.0337  0.0399
#  1000              0.0329           0.0338  0.0400

library(nnls)

# phi(u) psi_j(u) / sigma_Y with u = x / sigma_Y, columns j = 0, ..., numcoeffs - 1
# (identical to phi_psi_stable in functions_all_weighted.R)
phi_psi_stable <- function(x, numcoeffs, sigma_Y = 1) {
  u   <- x / sigma_Y
  sq  <- sqrt(dnorm(u))
  out <- matrix(0, nrow = length(u), ncol = numcoeffs)
  hm2 <- sq
  out[, 1] <- hm2 * sq / sigma_Y
  if (numcoeffs >= 2) {
    hm1 <- u * sq
    out[, 2] <- hm1 * sq / sigma_Y
  }
  if (numcoeffs >= 3) {
    for (k in 2:(numcoeffs - 1)) {
      hk <- (u * hm1 - sqrt(k - 1) * hm2) / sqrt(k)
      out[, k + 1] <- hk * sq / sigma_Y
      hm2 <- hm1
      hm1 <- hk
    }
  }
  out
}

# Gauss-Hermite nodes and weights for E[g(Z)], Z ~ N(0, 1), by Golub-Welsch
gh_nodes <- function(n) {
  b  <- sqrt(1:(n - 1))
  Jm <- matrix(0, n, n)
  Jm[cbind(1:(n - 1), 2:n)] <- b
  Jm[cbind(2:n, 1:(n - 1))] <- b
  e  <- eigen(Jm, symmetric = TRUE)
  list(z = e$values, w = e$vectors[1, ]^2)
}

# Nodes and weights for E[g(Q)], Q = sqrt(V / nu), V ~ chi2_nu
q_nodes <- function(nu, n = 400) {
  gh <- gh_nodes(n)
  z  <- gh$z
  V  <- suppressWarnings(ifelse(z < 0,
                                qchisq(pnorm(z), df = nu),
                                qchisq(pnorm(z, lower.tail = FALSE), df = nu, lower.tail = FALSE)))
  ok <- is.finite(V) & V > 0
  list(Q = sqrt(V[ok] / nu), w = gh$w[ok])
}

# Density of T_{nu,h} at the points t
nct_dens <- function(t, h, qn) as.vector(dnorm(outer(t, qn$Q) - h) %*% (qn$Q * qn$w))

# Fixed ingredients for one configuration of the test
make_allowance <- function(shift, symmetrize, J0, J = 60, L = 10, spacing = 13 / 2999, step = 0.005) {
  w       <- pmin(1, 0.5^((0:J) - J0))                                   # = create_weights(J + 1, 2, J0)
  numgrid <- round(2 * L / spacing) + 1
  pis     <- c(seq(-L, L, length.out = numgrid), 0, 9999)
  U       <- t(phi_psi_stable(pis, J + 1, sqrt(2))) * sqrt(1 / 2)^(0:J)  # = create_basis_stable(J + 1, L, numgrid)
  Uw      <- U * w                                                        # row j scaled by w_j
  tt      <- seq(shift - 16, shift + 16, by = step)
  jt      <- (J + 1):(J + 1000)
  list(sym   = symmetrize,
       even  = symmetrize || shift == 0,                                 # d_w is then even in h
       w     = w,
       Uw    = Uw,
       A_aug = rbind(Uw, 1e5),                                            # last row enforces sum(alpha) = 1
       tt    = tt,
       step  = step,
       Xi    = phi_psi_stable(tt - shift, J + 1),                         # xi_j(t) = phi(t - c) psi_j(t - c)
       eps_J = sqrt(sum(pmin(1, 0.5^(jt - J0))^2)) / sqrt(2 * pi) + 2^(-J / 2) / sqrt(4 * pi))
}

# theta = E[xi(T_{nu,h})] by the trapezoid rule (the integrand is negligible at both ends)
theta_nct <- function(A, h, qn) {
  th <- as.vector(crossprod(A$Xi, nct_dens(A$tt, h, qn))) * A$step
  if (A$sym) {   # -T has density f(-t)
    th <- 0.5 * (th + as.vector(crossprod(A$Xi, nct_dens(-A$tt, h, qn))) * A$step)
  }
  th
}

# Grid projection dtilde_{w,J}: exact NNLS onto the simplex (as project_simplex_nnls)
dtilde <- function(A, theta) {
  v     <- A$w * theta
  alpha <- nnls::nnls(A$A_aug, c(v, 1e5))$x
  alpha <- alpha / sum(alpha)                       # an exact probability vector, i.e. a member of D_X
  sqrt(sum((v - as.vector(A$Uw %*% alpha))^2))
}

# Upper bound on max_h d_w(E[xi(T_{nu,h})]) and its maximizing h
Delta_w <- function(A, nu, hgrid = if (A$even) seq(0, 6, by = 0.25) else seq(-6, 6, by = 0.25)) {
  qn   <- q_nodes(nu)
  f    <- function(h) dtilde(A, theta_nct(A, h, qn))
  vals <- sapply(hgrid, f)
  i    <- which.max(vals)
  opt  <- optimize(f, c(hgrid[max(i - 1, 1)], hgrid[min(i + 1, length(hgrid))]),
                   maximum = TRUE, tol = 1e-3)
  if (opt$objective > vals[i]) {
    c(Delta = opt$objective + A$eps_J, h = opt$maximum)
  } else {
    c(Delta = vals[i] + A$eps_J, h = hgrid[i])
  }
}

nus     <- c(1, 2, 3, 5, 10, 20, 30, 50, 100, 200, 500, 1000)
configs <- data.frame(name  = c("shifted+symmetrized", "symmetrized only", "neither"),
                      shift = c(1.96, 0, 0),
                      sym   = c(TRUE, TRUE, FALSE))
J0 <- 20   # set to 30 for the J0 = 30 weights (entries change by at most 2.3%)

tab <- sapply(seq_len(nrow(configs)), function(k) {
  A <- make_allowance(configs$shift[k], configs$sym[k], J0)
  sapply(nus, function(nu) Delta_w(A, nu)[["Delta"]])
})
colnames(tab) <- configs$name
cat(sprintf("Table 7: nu * max_h d_w(E[xi(T_{nu,h})]), J0 = %d\n", J0))
print(data.frame(nu = nus, round(tab * nus, 4), check.names = FALSE), row.names = FALSE)
cat("max over nu:", round(apply(tab * nus, 2, max), 4), "\n")