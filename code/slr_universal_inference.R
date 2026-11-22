################################################################################
#  slr_universal_inference.R
#
#  The split likelihood-ratio test of Wasserman, Ramdas and Balakrishnan (2020, PNAS, "universal
#  inference") applied to the paper's null H0: the reported t-curve is a N(., 1) location mixture.
#  It is compared with the projection test on (a) the meta-samples of Figure 5 (the DGP of
#  Proposition 6) and (b) a clustered design in which H0 holds exactly.
#
#  The test. Split the meta-sample into halves D0 and D1 (by study, or by article when t-statistics
#  are clustered). Fit any density p1 on D1, and compute the largest log-likelihood of D0 over ALL
#  N(., 1) location mixtures (the Kiefer-Wolfowitz NPMLE). Reject when
#        log U = sum_{D0} log p1(t_i) - max_G sum_{D0} log f_G(t_i)  >  log(1 / alpha).
#  Theorem 3 of Wasserman et al. gives P(U > 1/alpha) <= alpha under H0 in finite samples when the
#  t-statistics are i.i.d. The cross-fit version averages U over the two directions (their eq. 10).
#  Stored p-values are min(1, 1/U); rejecting when p <= alpha is rejecting when U >= 1/alpha.
#
#  Certified denominator. Validity needs the NPMLE log-likelihood or an UPPER bound on it (their
#  section "Upper Bounding the Null Maximum Likelihood"). An EM solution that has not converged is a
#  LOWER bound and would make the test anti-conservative. Concavity of the mixture log-likelihood
#  gives, for any mixing weights w,
#        max_G l(G) <= l(w) + n * sup_u D(w, u),   D(w, u) = mean_i phi(t_i - u) / f_w(t_i) - 1,
#  where D is Lindsay's (1983) gradient. For u outside [min t, max t], D(w, u) moves away from the
#  data as u does, so the sup is attained inside that interval. We evaluate D on a fine grid there
#  and refine around the five largest values with optimize(). The bound is valid wherever the EM
#  iterations stop; stopping early only makes the test more conservative.
#
#  Numerators, each fit on the other half:
#    kde  Gaussian kernel density estimate with Silverman's rule (the default suggested in
#         Wasserman et al.'s log-concavity example)
#    mix  NPMLE of a N(., 0.6^2) location mixture, which nests H0 because 0.6 < 1
#
#  Designs:
#    fig5     The meta-samples of prop6_power_curves.R, rebuilt with the same seeds
#             (set.seed(CFG$seed + 1000 r), then honest draws, published draws, uniforms), so both
#             tests see identical data. Projection-test p-values are read from that script's cached
#             repetitions (RUN_PROJ = "cache"), or recomputed here (RUN_PROJ = "compute").
#             Within a repetition, every tau uses the same split.
#    cluster  J articles with m t-statistics each. Article j has true effect H_j ~ N(0, var_h), and
#             T_ij = H_j + sqrt(rho) E_j + sqrt(1 - rho) E_ij. Each t-statistic is N(H_j, 1) given
#             H_j, so H0 holds exactly. The SLR splits by article; the projection test clusters by
#             article (title = article id).
#
#  Outputs in OUT_DIR:
#    slr_rates.csv                 rejection rates by design, tau and test; median log U
#    slr_comparison.tex            LaTeX table for the appendix
#    slr_comparison.pdf / .png     power curves: projection test and cross-fit LRTs
#    reps/                         one file per design and repetition, so an interrupted run resumes
#
#  Run once with QUICK <- TRUE to check the pipeline (40 repetitions). A Python port of the same
#  test, with 40 repetitions, gave these rejection rates at alpha = 0.05:
#    fig5, tau = 1.00:  mix split 0.825, mix cross-fit 0.975, kde 0
#    fig5, tau = 0.95:  mix split 0.150, mix cross-fit 0.325, kde 0
#    fig5, tau = 0.90:  0 for every variant
#    fig5, tau = 0 and the clustered null: 0 for every variant
################################################################################

rm(list = ls())

## ---- 0. Settings -------------------------------------------------------------------------

ROOT      <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable"
CODE_DIR  <- file.path(ROOT, "code")
PROP6_DIR <- file.path(ROOT, "simulations", "prop6_power")   # OUT_DIR of prop6_power_curves.R
QUICK     <- TRUE   # TRUE: 40 repetitions to check the pipeline
RUN_PROJ  <- "cache" # "cache":   projection p-values from prop6_power_curves.R's cached repetitions
#            (identical meta-samples); the clustered design still computes them
# "compute": run the projection test here on every meta-sample
# "skip":    split LRT only

CFG <- list(
  name          = "slr_comparison",
  # Must equal prop6_power_curves.R's settings, so that the meta-samples are identical
  n             = 5000,
  taus          = c(0, 0.5, 0.8, 0.85, 0.9, 0.95, 1),
  var_h         = 2,
  filter_scale  = 12,
  seed          = 20261103,
  table_taus    = c(0, 0.8, 0.9, 0.95, 1),   # columns of the LaTeX table (must be among taus)
  
  # Clustered null: cl_J articles x cl_m t-statistics, within-article noise correlation cl_rho
  cl_J          = 250,
  cl_m          = 20,
  cl_rho        = 0.9,
  
  # Split LRT
  alpha         = 0.05,
  grid_step     = 0.1,    # support grid of the NPMLE, spanning the data
  fine_step     = 0.01,   # grid on which Lindsay's gradient is maximized before refinement
  cert_tol      = 0.5,    # stop EM once the certified gap is below this many nats (or stalls)
  em_max_iter   = 4000,
  check_every   = 40,
  mix_sd        = 0.6,    # component sd of the mixture numerator
  mix_iter      = 400,
  
  # Projection test, as in prop6_power_curves.R (used for RUN_PROJ = "compute" and the clustered design)
  num_coeffs    = 41,
  J0            = 20,
  p_weight      = 2,
  shift         = 1.96,
  L             = 6.5,
  numgrid       = 3000,
  proj_boots    = 200,
  epsilon_U_pre = 0.0006333757,   # the paper's value; used if proj_constants.rds is not found
  
  # Computing
  reps          = 500,
  n_cores       = max(1L, parallel::detectCores() - 1L, na.rm = TRUE),
  resume        = TRUE
)
OUT_DIR <- file.path(ROOT, "simulations", CFG$name)
if (QUICK) {
  CFG$reps       <- 40
  CFG$proj_boots <- 99
  OUT_DIR        <- paste0(OUT_DIR, "_quick")
}
REP_DIR <- file.path(OUT_DIR, "reps")
dir.create(REP_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(RUN_PROJ %in% c("cache", "compute", "skip"), any(CFG$taus == 0),
          all(round(CFG$table_taus, 8) %in% round(CFG$taus, 8)), CFG$mix_sd < 1)
if (QUICK && RUN_PROJ == "cache") {
  message("QUICK: the projection p-values are read from ", PROP6_DIR,
          "; point PROP6_DIR at the _quick folder if that is the run you have.")
}


## ---- 1. The DGP of Proposition 6, copied verbatim from prop6_power_curves.R ---------------------

V_T   <- 1 + CFG$var_h                                                 # Var(T): 3
V_F   <- V_T * (CFG$filter_scale / 2) / (V_T + CFG$filter_scale / 2)   # 2
P_NOT <- sqrt(V_F / V_T)
F_PUB <- function(x) (pnorm(x / sqrt(V_T)) - P_NOT * pnorm(x / sqrt(V_F))) / (1 - P_NOT)   # CDF of T | R

TAU_STAR <- if (CFG$var_h <= 0 || V_F <= 1) 0 else {
  r <- sqrt((V_F - 1) / (V_T - 1))
  min(1, r / (1 - r) * (1 - P_NOT) / P_NOT)
}

draw_honest <- function(n) rnorm(n, sd = sqrt(CFG$var_h)) + rnorm(n)    # T = H + Z

draw_published <- function(n) {
  out <- numeric(0)
  while (length(out) < n) {
    m    <- ceiling(1.25 * (n - length(out)) / (1 - P_NOT)) + 100
    t    <- draw_honest(m)
    keep <- runif(m) < 1 - exp(-t^2 / CFG$filter_scale)
    out  <- c(out, t[keep])
  }
  out[seq_len(n)]
}

# Clustered null: H0 holds exactly, with dependence within articles
draw_clustered <- function(J, m, rho) {
  H  <- rnorm(J, sd = sqrt(CFG$var_h))
  E0 <- rnorm(J)
  list(t       = rep(H + sqrt(rho) * E0, each = m) + sqrt(1 - rho) * rnorm(J * m),
       article = rep(seq_len(J), each = m))
}


## ---- 2. The split likelihood-ratio test ------------------------------------------------------

lse2 <- function(a, b) max(a, b) + log1p(exp(-abs(a - b)))   # log(exp(a) + exp(b)), stable

# Lindsay's gradient D(w, u) at the points u, given the mixture density f = f_w(x) at the data
lindsay_grad <- function(u, x, f) colMeans(dnorm(outer(x, u, "-")) / f) - 1

# Certified upper bound on the largest log-likelihood of x over all N(., 1) location mixtures.
# SQUAREM-accelerated EM (Varadhan and Roland 2008) on a grid, then the bound of the header.
npmle_ll_upper <- function(x, step = CFG$grid_step, fine_step = CFG$fine_step, tol = CFG$cert_tol,
                           max_iter = CFG$em_max_iter, check_every = CFG$check_every) {
  n    <- length(x)
  grid <- seq(floor(min(x)) - 1, ceiling(max(x)) + 1, by = step)
  A    <- dnorm(outer(x, grid, "-"))
  fine <- unique(c(seq(min(x), max(x), by = fine_step), max(x)))
  B    <- dnorm(outer(x, fine, "-"))
  em   <- function(w) w * drop(crossprod(A, 1 / drop(A %*% w))) / n
  ll   <- function(w) sum(log(drop(A %*% w)))
  cert <- function(w) {
    f    <- drop(A %*% w)
    Dg   <- colMeans(B / f) - 1
    Dmax <- max(Dg)
    for (k in order(Dg, decreasing = TRUE)[seq_len(min(5, length(Dg)))]) {
      opt  <- optimize(function(u) lindsay_grad(u, x, f),
                       interval = c(fine[k] - fine_step, fine[k] + fine_step), maximum = TRUE)
      Dmax <- max(Dmax, opt$objective)
    }
    list(ll = sum(log(f)), gap = n * max(Dmax, 0))
  }
  w    <- rep(1 / length(grid), length(grid))
  gaps <- numeric(0)
  it   <- 0L
  for (it in seq_len(max_iter)) {
    w1 <- em(w)
    w2 <- em(w1)
    r  <- w1 - w
    v  <- w2 - w1 - r
    a  <- if (sum(v^2) > 1e-300) min(-sqrt(sum(r^2) / sum(v^2)), -1) else -1
    wn <- pmax(w - 2 * a * r + a^2 * v, 0)
    if (!all(is.finite(wn)) || sum(wn) <= 0) {
      w <- w2
    } else {
      wn <- em(wn / sum(wn))
      w  <- if (is.finite(ll(wn)) && ll(wn) >= ll(w2)) wn else w2
    }
    if (it %% check_every == 0) {
      gaps <- c(gaps, cert(w)$gap)
      k    <- length(gaps)
      if (gaps[k] < tol || (k >= 4 && gaps[k] > 0.98 * gaps[k - 3])) break
    }
  }
  cc <- cert(w)
  list(ll_upper = cc$ll + cc$gap, ll = cc$ll, gap = cc$gap, iter = it)
}

# Numerator 1: Gaussian kernel density estimate, Silverman's rule, evaluated in chunks
kde_logdens <- function(train, at, chunk = 2000) {
  h   <- 0.9 * min(sd(train), IQR(train) / 1.34) * length(train)^(-1/5)
  out <- numeric(length(at))
  for (s in seq(1, length(at), by = chunk)) {
    i      <- s:min(length(at), s + chunk - 1)
    out[i] <- log(rowMeans(dnorm(outer(at[i], train, "-") / h)) / h)
  }
  out
}

# Numerator 2: NPMLE of a N(., sd^2) location mixture by EM on a grid
mix_logdens <- function(train, at, sd = CFG$mix_sd, iters = CFG$mix_iter, step = CFG$grid_step) {
  grid <- seq(floor(min(train)) - 1, ceiling(max(train)) + 1, by = step)
  A    <- dnorm(outer(train, grid, "-"), sd = sd)
  w    <- rep(1 / length(grid), length(grid))
  for (i in seq_len(iters)) w <- w * drop(crossprod(A, 1 / drop(A %*% w))) / length(train)
  log(drop(dnorm(outer(at, grid, "-"), sd = sd) %*% w))
}

# Halves: by study, or by article (whole articles go to one half)
make_split <- function(n, groups = NULL) {
  if (is.null(groups)) {
    i0 <- sort(sample.int(n, n %/% 2))
  } else {
    g  <- unique(groups)
    g0 <- g[sample.int(length(g), length(g) %/% 2)]
    i0 <- which(groups %in% g0)
  }
  list(I0 = i0, I1 = setdiff(seq_len(n), i0))
}

# Split and cross-fit LRTs with both numerators: p-values min(1, 1/U), and log U of the split test
slr_test <- function(x, split) {
  x0  <- x[split$I0]
  x1  <- x[split$I1]
  u0  <- npmle_ll_upper(x0)$ll_upper
  u1  <- npmle_ll_upper(x1)$ll_upper
  num <- list(kde = kde_logdens, mix = mix_logdens)
  out <- numeric(0)
  for (nm in names(num)) {
    a <- sum(num[[nm]](x1, x0)) - u0     # numerator fit on D1, likelihood ratio evaluated on D0
    b <- sum(num[[nm]](x0, x1)) - u1     # the swapped direction, for the cross-fit test
    out[paste0("slr_", nm, "_split")] <- min(1, exp(-a))
    out[paste0("slr_", nm, "_cross")] <- min(1, exp(-(lse2(a, b) - log(2))))
    out[paste0("slr_", nm, "_logU")]  <- a
  }
  out
}


## ---- 3. Checks, before any simulation --------------------------------------------------------

local({
  set.seed(1)
  # (i) The certified bound must lie above the log-likelihood of the true mixing distribution
  x       <- c(rnorm(1000, -1), rnorm(1000, 1.5))
  fit     <- npmle_ll_upper(x)
  ll_true <- sum(log(0.5 * dnorm(x + 1) + 0.5 * dnorm(x - 1.5)))
  message(sprintf(paste("Certificate check: true mixture log-likelihood %.2f; EM log-likelihood %.2f;",
                        "certified bound %.2f (gap %.3f nats after %d iterations)."),
                  ll_true, fit$ll, fit$ll_upper, fit$gap, as.integer(fit$iter)))
  if (fit$ll_upper < ll_true) stop("The certified bound is below the true model's log-likelihood.")
  # (ii) Both numerators are densities
  tr <- rnorm(1000)
  lo <- min(tr) - 10
  hi <- max(tr) + 10
  I1 <- integrate(function(z) exp(kde_logdens(tr, z)), lo, hi, subdivisions = 1000L)$value
  I2 <- integrate(function(z) exp(mix_logdens(tr, z, iters = 50)), lo, hi, subdivisions = 1000L)$value
  if (abs(I1 - 1) > 1e-3 || abs(I2 - 1) > 1e-3) stop(sprintf("Numerators integrate to %.4f and %.4f.", I1, I2))
  # (iii) The published draws match the exact distribution of T | R (as in prop6_power_curves.R)
  ks <- suppressWarnings(ks.test(draw_published(2e5), F_PUB))
  if (ks$p.value < 1e-3) warning("The published draws do not match the exact distribution of T | R.")
  message(sprintf("Numerators integrate to %.4f and %.4f; DGP KS p = %.3f; tau* = %.4f.", I1, I2, ks$p.value, TAU_STAR))
})


## ---- 4. The projection test (only if needed) -------------------------------------------------

NEED_PROJ <- RUN_PROJ != "skip"   # the clustered design computes it unless RUN_PROJ = "skip"
PROJ_CODE <- file.path(CODE_DIR, "functions_all_weighted.R")
PROJ      <- NULL
if (NEED_PROJ) {
  if (!file.exists(PROJ_CODE)) stop("Not found: ", PROJ_CODE)
  source(PROJ_CODE)
  stopifnot(exists("run_test_weight_fast"), exists("create_basis_stable"))
  pf <- file.path(PROP6_DIR, "proj_constants.rds")
  if (file.exists(pf)) {
    PROJ <- readRDS(pf)
    same <- identical(strsplit(PROJ$key, " ")[[1]][1:3],
                      as.character(c(CFG$num_coeffs, CFG$L, CFG$numgrid)))
    if (!same) PROJ <- NULL
  }
  if (is.null(PROJ)) {
    PROJ <- list(epsilon_U_pre = CFG$epsilon_U_pre,
                 U = create_basis_stable(CFG$num_coeffs, L = CFG$L, numgrid = CFG$numgrid, sigma_Y = 1))
  }
  message(sprintf("Projection test: epsilon_U = %.7f per sqrt(n).", PROJ$epsilon_U_pre))
}

# As proj_test() in prop6_power_curves.R, with a cluster id (title) argument
proj_p <- function(t, title = as.character(seq_along(t))) {
  pr <- tryCatch(run_test_weight_fast(data.frame(t = t, title = title, stringsAsFactors = FALSE),
                                      numcoeffs = CFG$num_coeffs, sigma_Y = 1, shift = CFG$shift,
                                      L = CFG$L, numgrid = CFG$numgrid, boots = CFG$proj_boots,
                                      U = PROJ$U, epsilon_U_pre = PROJ$epsilon_U_pre,
                                      p = CFG$p_weight, J0 = CFG$J0),
                 error = function(e) NULL)
  if (is.null(pr) || length(pr$pval) == 0) NA_real_ else as.numeric(pr$pval)[1]
}

# prop6_power_curves.R's cached repetition r (a data frame with columns tau, filtered, proj, ...)
read_prop6_rep <- function(r) {
  f <- file.path(PROP6_DIR, sprintf("reps_n%d", as.integer(CFG$n)), sprintf("rep_%05d.rds", as.integer(r)))
  if (!file.exists(f)) return(NULL)
  z <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(z) || is.null(z$res)) NULL else z$res
}


## ---- 5. One repetition of each design ---------------------------------------------------------

one_rep_fig5 <- function(r) {
  set.seed(CFG$seed + 1000 * r)                 # identical to one_rep() in prop6_power_curves.R
  t_hon  <- draw_honest(CFG$n)
  t_pub  <- draw_published(CFG$n)
  u      <- runif(CFG$n)
  set.seed(CFG$seed + 1000 * r + 1)             # the split, shared by every tau
  sp     <- make_split(CFG$n)
  cached <- if (RUN_PROJ == "cache") read_prop6_rep(r) else NULL
  out <- lapply(CFG$taus, function(tau) {
    through <- u < tau
    x       <- ifelse(through, t_pub, t_hon)
    pj      <- NA_real_
    if (!is.null(cached)) {
      # Same uniforms imply the same random-number stream, hence the same meta-sample
      row <- cached[abs(cached$tau - tau) < 1e-9, , drop = FALSE]
      if (nrow(row) == 1 && abs(row$filtered - mean(through)) < 1e-12) pj <- row$proj
    } else if (RUN_PROJ == "compute") {
      pj <- proj_p(x)
    }
    data.frame(design = "fig5", rep = r, tau = tau, filtered = mean(through), proj = pj,
               as.list(slr_test(x, sp)), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

one_rep_cluster <- function(r) {
  set.seed(CFG$seed + 1000 * r + 2)
  d  <- draw_clustered(CFG$cl_J, CFG$cl_m, CFG$cl_rho)
  sp <- make_split(length(d$t), d$article)
  pj <- if (NEED_PROJ) proj_p(d$t, title = as.character(d$article)) else NA_real_
  data.frame(design = "cluster", rep = r, tau = NA_real_, filtered = NA_real_, proj = pj,
             as.list(slr_test(d$t, sp)), stringsAsFactors = FALSE)
}

RUN_KEY <- paste("slr", CFG$n, paste(CFG$taus, collapse = ","), CFG$var_h, CFG$filter_scale, CFG$seed,
                 CFG$cl_J, CFG$cl_m, CFG$cl_rho, CFG$grid_step, CFG$fine_step, CFG$cert_tol, CFG$mix_sd,
                 CFG$mix_iter, RUN_PROJ, CFG$proj_boots)

rep_cached <- function(r, design) {
  f <- file.path(REP_DIR, sprintf("%s_rep_%05d.rds", design, as.integer(r)))
  if (CFG$resume && file.exists(f)) {
    z <- tryCatch(readRDS(f), error = function(e) NULL)
    if (!is.null(z) && identical(z$key, RUN_KEY)) return(z$res)
  }
  res <- if (design == "fig5") one_rep_fig5(r) else one_rep_cluster(r)
  saveRDS(list(key = RUN_KEY, res = res), f)
  res
}


## ---- 6. Rejection rates, table and figure ----------------------------------------------------

P_COLS <- c("slr_kde_split", "slr_kde_cross", "slr_mix_split", "slr_mix_cross")

summarise_slr <- function(raw) {
  raw$cell <- ifelse(is.na(raw$tau), raw$design, sprintf("%s|%.6f", raw$design, raw$tau))
  sm <- do.call(rbind, lapply(split(raw, raw$cell), function(d) {
    s <- data.frame(design = d$design[1], tau = d$tau[1], reps = nrow(d),
                    proj = if (all(is.na(d$proj))) NA_real_ else mean(d$proj <= CFG$alpha, na.rm = TRUE),
                    proj_reps = sum(!is.na(d$proj)))
    for (pc in P_COLS) s[[pc]] <- mean(d[[pc]] <= CFG$alpha)
    s$median_logU_kde <- median(d$slr_kde_logU)
    s$median_logU_mix <- median(d$slr_mix_logU)
    s
  }))
  sm[order(sm$design != "fig5", sm$tau), , drop = FALSE]
}

ROW_TEX <- c(proj          = "Projection test",
             slr_kde_split = "Split LRT, kernel density numerator",
             slr_kde_cross = "Cross-fit LRT, kernel density numerator",
             slr_mix_split = "Split LRT, mixture numerator",
             slr_mix_cross = "Cross-fit LRT, mixture numerator")

write_tex <- function(sm, file) {
  f5   <- sm[sm$design == "fig5", , drop = FALSE]
  cl   <- sm[sm$design == "cluster", , drop = FALSE]
  cols <- lapply(CFG$table_taus, function(x) f5[which(abs(f5$tau - x) < 1e-9)[1], , drop = FALSE])
  head <- sprintf("$\\tau = %s$", vapply(CFG$table_taus, format, ""))
  if (nrow(cl) == 1) {
    cols <- c(cols, list(cl))
    head <- c(head, "Clustered $H_0$")
  }
  cell <- function(v) if (length(v) == 0 || !is.finite(v)) "--" else sprintf("%.3f", v)
  body <- vapply(names(ROW_TEX), function(rn) {
    paste0(ROW_TEX[[rn]], " & ", paste(vapply(cols, function(cc) cell(cc[[rn]]), ""), collapse = " & "), " \\\\")
  }, "")
  reps  <- min(sm$reps)
  notes <- paste0(
    sprintf("Rejection rates of %s\\%%-level tests over %d repetitions. ", format(100 * CFG$alpha), as.integer(reps)),
    sprintf(paste0("Columns $\\tau$: the meta-samples of Figure 5 ($n = %s$ $t$-statistics; a share $\\tau$ of studies ",
                   "passes the publication filter of Proposition 6), on which $H_0$ holds for $\\tau \\le %.3f$. "),
            gsub(",", "{,}", format(CFG$n, big.mark = ","), fixed = TRUE), TAU_STAR),
    sprintf(paste0("Clustered $H_0$: %d articles with %d $t$-statistics each, sharing a true effect $H \\sim N(0, %s)$ ",
                   "and noise with within-article correlation %s; every $t$-statistic is $N(H, 1)$ given $H$, so ",
                   "$H_0$ holds exactly. "), as.integer(CFG$cl_J), as.integer(CFG$cl_m), format(CFG$var_h), format(CFG$cl_rho)),
    paste0("Split LRT: the split likelihood-ratio test of Wasserman, Ramdas and Balakrishnan (2020), which rejects ",
           "when the split likelihood ratio exceeds $1/\\alpha$. Its denominator is a certified upper bound, from ",
           "Lindsay's (1983) gradient, on the maximal likelihood of half the sample over all $N(\\cdot, 1)$ location ",
           "mixtures. "),
    sprintf(paste0("The numerator, fit on the other half, is a Gaussian kernel density estimate with Silverman's ",
                   "bandwidth or the nonparametric maximum likelihood estimate of a $N(\\cdot, %s^2)$ location mixture; ",
                   "the cross-fit version averages the two directions. Halves are formed by study, or by article in ",
                   "the clustered design. "), format(CFG$mix_sd)),
    "The projection test and the split LRTs see the same meta-samples.")
  writeLines(c("\\begin{table}[htbp]", "\\centering",
               "\\caption{Projection test and split likelihood-ratio tests of $H_0$}",
               "\\label{tab:slr_comparison}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
               sprintf("\\begin{tabular}{l%s}", strrep("c", length(cols))), "\\toprule",
               paste0("Test & ", paste(head, collapse = " & "), " \\\\"), "\\midrule",
               body, "\\bottomrule", "\\end{tabular}", "\\par\\smallskip",
               sprintf("\\begin{minipage}{\\linewidth}\\footnotesize\\textit{Notes:} %s\\end{minipage}", notes),
               "\\end{table}"), file)
  invisible(file)
}

plot_compare <- function(sm, stem) {
  f5 <- sm[sm$design == "fig5", , drop = FALSE]
  f5 <- f5[order(f5$tau), , drop = FALSE]
  series <- list(proj          = list(lab = "Projection test", col = "#000000", lty = 1, lwd = 1.6, pch = 16),
                 slr_mix_cross = list(lab = "Cross-fit LRT, mixture numerator", col = "#009E73", lty = 2, lwd = 1.2, pch = 17),
                 slr_kde_cross = list(lab = "Cross-fit LRT, kernel density numerator", col = "#D55E00", lty = 3, lwd = 1.2, pch = 4))
  for (ext in c("pdf", "png")) {
    if (ext == "pdf") {
      pdf(paste0(stem, ".pdf"), width = 4.8, height = 3.6, pointsize = 8)
    } else {
      png(paste0(stem, ".png"), width = 4.8, height = 3.6, units = "in", res = 300, pointsize = 8)
    }
    par(mar = c(3, 3.2, 1.5, 0.8), mgp = c(1.7, 0.4, 0), las = 1, tcl = -0.25)
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", ylab = "Rejection rate",
         xlab = expression("Share of studies through the filter ("*tau*"); at "*tau == 0*": size"))
    if (TAU_STAR > 0) rect(0, 0, TAU_STAR, 1, col = "grey95", border = NA)
    abline(h = CFG$alpha, lty = "dotted")
    if (TAU_STAR > 0 && TAU_STAR < 1) abline(v = TAU_STAR, lty = "22", col = "grey35")
    for (k in names(series)) {
      y  <- f5[[k]]
      ok <- is.finite(y)
      st <- series[[k]]
      lines(f5$tau[ok], y[ok], col = st$col, lty = st$lty, lwd = st$lwd)
      points(f5$tau[ok], y[ok], col = st$col, pch = st$pch, cex = 0.6)
    }
    legend("topleft", bty = "n", cex = 0.85, legend = vapply(series, function(s) s$lab, ""),
           col = vapply(series, function(s) s$col, ""), lty = vapply(series, function(s) s$lty, 0),
           lwd = vapply(series, function(s) s$lwd, 0), pch = vapply(series, function(s) s$pch, 0))
    mtext(sprintf("n = %s; %d repetitions", format(CFG$n, big.mark = ","), as.integer(min(f5$reps))),
          side = 3, line = 0.3, cex = 0.75)
    box()
    dev.off()
  }
  invisible(paste0(stem, c(".pdf", ".png")))
}


## ---- 7. Run ----------------------------------------------------------------------------------

set.seed(CFG$seed)
pilot_x <- draw_published(CFG$n)
secs    <- system.time(pilot <- slr_test(pilot_x, make_split(CFG$n)))[["elapsed"]]
message(sprintf("Pilot at tau = 1: log U (kde) = %.1f, log U (mix) = %.1f; %.1f s per meta-sample.",
                pilot[["slr_kde_logU"]], pilot[["slr_mix_logU"]], secs))
message(sprintf("About %.1f hours on %d core(s) for the split LRTs alone.",
                secs * CFG$reps * (length(CFG$taus) + 1) / CFG$n_cores / 3600, as.integer(CFG$n_cores)))

cl <- NULL
if (CFG$n_cores > 1) {
  cl <- parallel::makeCluster(CFG$n_cores)
  if (NEED_PROJ) {
    parallel::clusterExport(cl, "PROJ_CODE", envir = globalenv())
    invisible(parallel::clusterEvalQ(cl, { source(PROJ_CODE); NULL }))
  }
  parallel::clusterExport(cl, c("CFG", "RUN_PROJ", "NEED_PROJ", "RUN_KEY", "REP_DIR", "PROP6_DIR", "PROJ",
                                "V_T", "V_F", "P_NOT", "draw_honest", "draw_published", "draw_clustered",
                                "lse2", "lindsay_grad", "npmle_ll_upper", "kde_logdens", "mix_logdens",
                                "make_split", "slr_test", "proj_p", "read_prop6_rep", "one_rep_fig5",
                                "one_rep_cluster", "rep_cached"), envir = globalenv())
}

run_design <- function(design) {
  acc   <- NULL
  batch <- 4 * max(1L, CFG$n_cores)
  for (b0 in seq(1, CFG$reps, by = batch)) {
    rr  <- b0:min(CFG$reps, b0 + batch - 1)
    t0  <- Sys.time()
    out <- if (is.null(cl)) {
      lapply(rr, rep_cached, design = design)
    } else {
      parallel::parLapply(cl, rr, rep_cached, design = design)
    }
    acc <- rbind(acc, do.call(rbind, out))
    message(sprintf("%s: repetitions %d-%d of %d done (%.1f min).", design, min(rr), max(rr),
                    as.integer(CFG$reps), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  acc
}

RAW <- tryCatch(rbind(run_design("fig5"), run_design("cluster")),
                finally = { if (!is.null(cl)) parallel::stopCluster(cl) })

SM <- summarise_slr(RAW)
write.csv(SM, file.path(OUT_DIR, "slr_rates.csv"), row.names = FALSE)
write_tex(SM, file.path(OUT_DIR, "slr_comparison.tex"))
plot_compare(SM, file.path(OUT_DIR, "slr_comparison"))
print(SM, digits = 3, row.names = FALSE)

if (RUN_PROJ == "cache" && all(is.na(SM$proj[SM$design == "fig5"]))) {
  message("No cached projection p-values matched: run prop6_power_curves.R first, or set RUN_PROJ <- \"compute\".")
}
h0   <- SM[SM$design == "cluster" | (SM$design == "fig5" & SM$tau <= TAU_STAR + 1e-12), , drop = FALSE]
half <- qnorm(0.975) * sqrt(CFG$alpha * (1 - CFG$alpha) / CFG$reps)
over <- Filter(function(pc) any(h0[[pc]] > CFG$alpha + half, na.rm = TRUE), c("proj", P_COLS))
message(if (length(over) == 0) {
  sprintf("Where H0 holds, every test rejects at most %.3f.", CFG$alpha + half)
} else {
  sprintf("Above %.3f where H0 holds: %s.", CFG$alpha + half, paste(over, collapse = ", "))
})
message("Outputs in ", OUT_DIR)