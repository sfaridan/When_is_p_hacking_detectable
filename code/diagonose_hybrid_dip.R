
ROOT     <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable"  #"C:/Users/stefa/OneDrive/Documents/GitHub/When_is_p_hacking_detectable"
setwd(paste0(ROOT,"/code"))

# =============================================================================
#  diagnose_hybrid_dip2.R  (round 2)
#
#  Round 1 showed that the form of the bounds does not matter: the restrictions that bind in
#  the problem cells are ones every candidate set shares (Kudrin's own upper bounds in eq. 23).
#  This round varies the two remaining choices in the hybrid:
#    ORDERS      which differences of G are restricted: 1:3 (the histogram and its first and
#                second differences; the current code) or 1:2 (the histogram and its first
#                differences only)
#    EIG_FLOORS  the floor on the eigenvalues of Omega_tilde in the projection metric
#                (1e-8 is the current code; 1 gives the identity metric)
#  It also records which difference orders bind, by how much G_tilde violated the
#  restrictions, and how far the projection moved it. Same cells and meta-samples as round 1.
#  A few minutes. Needs the patched kudrin_tests.R.
# =============================================================================

POOLS_FILE <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable/figures/kudrin_fig2_fig3/pools.rds"
KT_FILE    <- "kudrin_tests_modded.R"      # the patched version
REPS       <- 400
ORDERS     <- list(o123 = 1:3, o12 = 1:2)
EIG_FLOORS <- c(1e-8, 1e-6, 1e-4, 1e-2, 1)
SEED       <- 20261117              # as in round 1, so the meta-samples are the same

source(KT_FILE)
if (!exists(".kt_restriction_bounds")) stop(KT_FILE, " is the old version: use the patched kudrin_tests.R")
pools <- readRDS(POOLS_FILE)

cells <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
S    row       panel tau his_TH his_hyb rep_hyb role
5000 minimum   h1    0.4 0.551  0.565   0.188   problem
5000 minimum   h1    0.5 0.801  0.799   0.729   problem
5000 minimum   h1    0.6 0.935  0.944   1.000   problem
5000 minimum   h2    0.9 0.058  0.051   0.157   problem
5000 minimum   h2    1.0 0.070  0.089   0.583   problem
1000 minimum   h1    0.5 0.227  0.380   0.379   reference
1000 minimum   h1    0.6 0.306  0.829   0.843   reference
1000 minimum   h1    0.7 0.417  0.993   0.996   reference
1000 minimum   h2    1.0 0.096  0.394   0.410   reference
1000 threshold h1    0.5 0.451  0.679   0.782   context
1000 threshold h1    0.6 0.593  0.975   0.990   context
1000 threshold h2    0.3 0.427  0.603   0.731   context
5000 minimum   h1    0.0 0.023  0.020   0.024   size
1000 minimum   h1    0.0 0.052  0.055   0.070   size")

st0 <- .kt_setup(3, seq(0.01, 0.15, by = 0.01), 8, 0.01, 1:3, "hull")
J   <- length(st0$xJ)
pm  <- .kt_point_mass(st0$cJ, seq(0, 40, by = 0.002), .kt_make_I(3))
ORD <- rep(1:3, times = J + 1 - (1:3))                  # difference order of each row of st0$LM
RESTR <- lapply(ORDERS, function(o) {
  keep <- ORD %in% o
  LM   <- st0$LM[keep, , drop = FALSE]
  c(list(LM = LM, ord = ORD[keep]), .kt_restriction_bounds(LM, pm, o, J, "hull"))
})
CFGS <- expand.grid(ord = names(ORDERS), floor = EIG_FLOORS, stringsAsFactors = FALSE)
CFGS$name <- sprintf("%s_f%g", CFGS$ord, CFGS$floor)
CUR <- CFGS$name[CFGS$ord == "o123" & CFGS$floor == 1e-8]   # the current code
IDN <- CFGS$name[CFGS$ord == "o123" & CFGS$floor == 1]      # identity metric, for contrast

draw_meta <- function(pool, column, tau, S) {
  idx  <- sample.int(nrow(pool), S, replace = TRUE)
  hack <- runif(S) < tau
  ifelse(hack, pool[idx, column], pool[idx, "honest"])
}

one_sample <- function(tstats) {
  a   <- abs(tstats)
  S   <- length(a)
  XiJ <- .kt_xi(st0$cJ, a, st0$kappa)
  IJ  <- outer(2 * pnorm(-a), st0$xJ, "<=") * 1
  zJ  <- IJ - XiJ
  Bh  <- colMeans(zJ)
  Cl  <- t(chol(crossprod(sweep(zJ, 2, Bh)) / S))
  cc  <- function(b) {
    s <- .kt_ldp(rbind(Cl, -Cl), c(st0$blo - b, b - st0$bhi))
    k <- sum(s$active)
    if (k == 0) 1 else pchisq(S * sum(s$x^2), k, lower.tail = FALSE)
  }
  Gt  <- colMeans(XiJ)
  Gh  <- colMeans(IJ)
  ev  <- eigen(crossprod(sweep(XiJ, 2, Gt)) / S, symmetric = TRUE)
  out <- c(p_TH = cc(Bh))
  for (k in seq_len(nrow(CFGS))) {
    R    <- RESTR[[CFGS$ord[k]]]
    nm   <- CFGS$name[k]
    r0   <- as.vector(R$LM %*% Gt)
    viol <- max(0, R$lo - r0, r0 - R$hi)                 # largest violation of a restriction
    GR   <- Gt
    bind <- c(0, 0, 0)
    if (viol > 0) {
      Bm  <- sweep(ev$vectors, 2, sqrt(pmax(ev$values, CFGS$floor[k] * max(ev$values))), "*")
      LB  <- R$LM %*% Bm
      fl  <- is.finite(R$lo)
      fh  <- is.finite(R$hi)
      sol <- tryCatch(.kt_ldp(rbind(LB[fl, , drop = FALSE], -LB[fh, , drop = FALSE]),
                              c(R$lo[fl] - r0[fl], r0[fh] - R$hi[fh])), error = function(e) NULL)
      if (is.null(sol)) {
        GR <- NA
      } else {
        GR   <- Gt + as.vector(Bm %*% sol$x)
        bind <- tabulate(c(R$ord[fl], R$ord[fh])[sol$active], nbins = 3)
      }
    }
    out[paste0("p_", nm)]    <- if (anyNA(GR)) NA_real_ else cc(Gh - GR)
    out[paste0("res_", nm)]  <- as.numeric(viol > 0)
    out[paste0("viol_", nm)] <- viol
    out[paste0("move_", nm)] <- if (anyNA(GR)) NA_real_ else max(abs(GR - Gt))
    out[paste0("b1_", nm)]   <- bind[1]
    out[paste0("b2_", nm)]   <- bind[2]
    out[paste0("b3_", nm)]   <- bind[3]
  }
  out
}

rate <- function(p) mean(p <= 0.05, na.rm = TRUE)
cond_mean <- function(d, nm, what) {                        # mean over meta-samples that were restricted
  rs <- d[, paste0("res_", nm)] == 1
  if (!any(rs)) return(NA_real_)
  1000 * mean(d[rs, paste0(what, "_", nm)], na.rm = TRUE)
}
rows <- vector("list", nrow(cells))
t0   <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]
  set.seed(SEED + i)
  d <- do.call(rbind, lapply(seq_len(REPS), function(r)
    one_sample(draw_meta(pools[[cl$panel]], cl$row, cl$tau, cl$S))))
  rows[[i]] <- data.frame(cl, our_TH = rate(d[, "p_TH"]),
                          t(sapply(setNames(CFGS$name, CFGS$name), function(nm) rate(d[, paste0("p_", nm)]))),
                          cur_restricted = mean(d[, paste0("res_", CUR)]),
                          cur_bind_order1 = mean(d[, paste0("b1_", CUR)]),
                          cur_bind_order2 = mean(d[, paste0("b2_", CUR)]),
                          cur_bind_order3 = mean(d[, paste0("b3_", CUR)]),
                          viol_x1000 = cond_mean(d, CUR, "viol"),
                          move_cur_x1000 = cond_mean(d, CUR, "move"),
                          move_identity_x1000 = cond_mean(d, IDN, "move"),
                          check.names = FALSE)
  message(sprintf("%2d/%d  S = %d  %-9s %-3s tau = %.1f   (%.1f min)", i, nrow(cells), cl$S, cl$row,
                  cl$panel, cl$tau, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(dirname(POOLS_FILE), "hybrid_diagnosis_round2.csv"), row.names = FALSE)

key <- c("S", "row", "panel", "tau")
for (o in names(ORDERS)) {
  nms <- CFGS$name[CFGS$ord == o]
  cat(sprintf("\nHybrid rejection rates, restricting differences of orders %s, by eigenvalue floor:\n",
              paste(ORDERS[[o]], collapse = ", ")))
  print(format(res[, c(key, "his_TH", "our_TH", "his_hyb", nms)], digits = 3), row.names = FALSE)
}
cat("\nCurrent code (orders 1-3, floor 1e-8): share restricted, mean number of binding restrictions\n")
cat("by difference order, and, among restricted meta-samples, the largest violation and the largest\n")
cat("move of G_tilde (both x 1000), with the move under the identity metric for contrast:\n")
print(format(res[, c(key, "cur_restricted", "cur_bind_order1", "cur_bind_order2", "cur_bind_order3",
                     "viol_x1000", "move_cur_x1000", "move_identity_x1000")], digits = 2), row.names = FALSE)

zsc  <- function(o, h) (o - h) / sqrt(pmax(o * (1 - o), .01) / REPS + pmax(h * (1 - h), .01) / 1000)
use  <- res$role != "context"
summ <- t(sapply(setNames(CFGS$name, CFGS$name), function(nm) {
  zz <- zsc(res[[nm]], res$his_hyb)
  c(max_abs_z_problem   = max(abs(zz[res$role == "problem"])),
    max_abs_z_reference = max(abs(zz[res$role == "reference"])),
    cells_beyond_3      = sum(abs(zz[use]) > 3),
    sum_z2              = sum(zz[use]^2))
}))
cat(sprintf("\nDistance of each configuration's hybrid from his (%d cells; Thresholding cells excluded):\n",
            sum(use)))
print(round(summ, 1))
ok <- rownames(summ)[summ[, "cells_beyond_3"] == 0]
if (length(ok) > 0) {
  win <- ok[which.min(summ[ok, "sum_z2"])]
  w   <- CFGS[CFGS$name == win, ]
  cat(sprintf("\nReproduces both figures: %s.\nUse orders = %s and eig_floor = %g in kudrin_tests().\n",
              paste(ok, collapse = ", "), deparse(ORDERS[[w$ord]]), w$floor))
} else {
  best <- rownames(summ)[which.min(summ[, "sum_z2"])]
  cat(sprintf("\nNo configuration reproduces both figures; the closest is %s. Time to ask Kudrin.\n", best))
}