################################################################################
#  tuning_sensitivity.R
#
#  Sensitivity of the projection test to its tuning parameters (referee 5, comment 3(iii)), in
#  the designs of Kudrin (2025, Figs. 2 and 3). A companion to reproduce_kudrin_fig2_fig3.R, with
#  its DGP, pools, tests, engine and seed. What changes:
#    - meta-sample sizes S = 2,000, 5,000 and 8,000, as the referee suggests;
#    - tau = 0 (size) and tau = 1 (every study p-hacks) only. At tau = 0 every study is honest, so
#      the two rows would test the same meta-samples: size gets one cell per (S, panel);
#    - every meta-sample goes through the projection test under each setting of section 3: every
#      J0 with every n_x, the referee's (J, n_x) (with the weights w_j = min{1, (1/2)^(j - J0)},
#      J0 is the number of basis functions at full weight and J = 40 only truncates the sum), and,
#      one at a time from the defaults of Remark 14, the truncation J, the grid width L, the
#      shift, and the step s_n = sncoeff * n^(-1/3) of the bootstrap's numerical derivative
#      (halved and doubled);
#    - each test's run time is recorded (referee 5, comment 3(iv));
#    - two tables instead of power curves.
#
#  Common random numbers. Every test and every setting sees the same meta-samples, and every
#  projection setting the same bootstrap resamples: one_rep() restarts the random number stream
#  at the same point for each setting, so differences between settings come from the settings,
#  not from simulation noise. After the last setting the stream continues from where the default
#  setting left it, as after the engine's one_rep(), so the meta-samples are the engine's. With
#  5000 second in S_values, as in the reproduction, the S = 5000 cells have the seeds of its Fig. 3
#  cells at tau = 0 and tau = 1; section 7 compares the two runs there.
#
#  What is simulated (as in reproduce_kudrin_fig2_fig3.R): covariate selection with K = 3 controls
#  and N = 200; rows thresholding and minimum; panels h = 1, h = 2 and h ~ Pi_hat; one million
#  studies simulated once per panel; a meta-sample draws S of them with replacement and reports,
#  for each, the p-hacked t-statistic with probability tau and the honest one otherwise.
#
#  Uses only:
#    reproduce_kudrin_simulations_functions.R  kudrin_draw()            the DGP
#    kudrin_tests.R                            kudrin_tests()           T_inf, T_H, T_H^hybrid
#    functions_all_weighted.R                  run_test_weight_fast()   projection test
#                                              create_basis_stable(), compute_epsilons()
#                                              (the version whose run_test_weight_fast() takes
#                                              sncoeff, so that s_n can vary)
#    kudrin_figures_engine.R                   draw_meta(), ekw_rejections(), run_cell(),
#                                              start_cluster(), pilot_estimate(); its one_rep()
#                                              and cell_key() are replaced in section 5
#    Tests.R (EKW)                             only if CFG$run_ekw = TRUE
#
#  Outputs in OUT_DIR:
#    tuning_weights_grid.tex/.csv      every J0 with every n_x, a block of rows per S
#    tuning_other.tex/.csv             the default, the other settings and Kudrin's tests, per S
#    results_tuning.csv/.rds           rejection rates by S, row, panel, tau and test, with failure
#                                      shares, run times and the share of the critical value due to E
#    settings.csv                      the projection-test settings and their E(L, delta)
#    comparison_with_reproduction.csv  the common cells of this run and reproduce_kudrin_fig2_fig3.R
#  Both tables are rewritten as each S finishes. E(L, delta) is computed once per grid and kept in
#  E_FILE, for the QUICK and full runs alike. Finished cells are saved in OUT_DIR/cells, so an
#  interrupted run resumes where it stopped.
#
#  Run once with QUICK <- TRUE to check that everything works, then with FALSE.
################################################################################

rm(list = ls())

## ---- 0. Settings -------------------------------------------------------------------------

ROOT      <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable"  #"C:/Users/stefa/OneDrive/Documents/GitHub/When_is_p_hacking_detectable"

CODE_DIR  <- file.path(ROOT, "code")
OUT_DIR   <- file.path(ROOT, "simulations", "tuning_sensitivity")
REPRO_DIR <- file.path(ROOT, "figures", "kudrin_fig2_fig3")   # OUT_DIR of reproduce_kudrin_fig2_fig3.R
E_FILE    <- file.path(OUT_DIR, "grid_error_E.rds")           # E(L, delta) by grid, for QUICK and full runs

QUICK <- FALSE   # TRUE: small run that checks the pipeline; FALSE: the settings below

CFG <- list(
  S_values       = c(2000, 5000, 8000),   # t-statistics per meta-sample (referee 5, 3(iii)). With 5000
  # second, its cells get the reproduction's Fig. 3 seeds
  taus           = c(0, 0.5),               # 0: size (every study honest); 1: every study p-hacks
  reps           = 1000,                  # Monte Carlo repetitions per cell, as in Kudrin's figures
  rows           = c("minimum"), #c("threshold", "minimum"),   # p-hacking methods: his top and bottom rows
  panels         = c("hPi"), #c("h1", "h2", "hPi"),  # h = 1, h = 2, h ~ Pi_hat
  alpha          = 0.05,                  # test level, and the significance threshold of the search
  
  # DGP, passed to kudrin_draw(): the reproduction's, so the pools hold the same studies
  n_pool         = 1e6,                   # studies per pool (EKW and Kudrin use one million)
  K              = 3,
  N              = 200,
  gamma_max      = 0.8,
  dgp            = "regression",
  gamma_shape    = 1.4134,                # Pi_hat = Gamma(shape 1.4134, scale 1.2980); the
  gamma_second   = 1.2980,                # reproduction explains why scale and not rate
  gamma_param    = "scale",
  
  # Kudrin tests: kudrin_tests() at its defaults, the same in every setting (benchmarks)
  run_kudrin     = FALSE,
  kudrin_boots   = 199,                   # T_inf bootstrap draws
  eig_floor      = 1e-8,                  # hybrid metric floor
  
  # Projection test: run_test_weight_fast(). The defaults of Remark 14: J = 40, weights
  # w_j = min(1, (1/p)^(j - J0)) with J0 = 20 and p = 2, a grid of n_x = 3000 points on
  # [-L, L] = [-6.5, 6.5] plus 0 and 9999, centered at 1.96, and s_n = sncoeff * n^(-1/3) with
  # sncoeff = 1 ...
  proj_default   = list(J = 40, J0 = 20, p_weight = 2, L = 6.5, numgrid = 3000, shift = 1.96, sncoeff = 1),
  # ... every J0 with every n_x, the referee's (J, n_x) ...
  J0_values      = c(10, 20, 30),
  numgrid_values = c(1000, 3000, 10000),
  # ... and these changes to the defaults, one at a time (L with n_x fixed, so delta changes too;
  # sncoeff = 0.5 and 2 halve and double s_n). Adding list(J = 30, J0 = 30) would add the
  # unweighted test of the first submission.
  other_settings = list(list(J = 30), list(J = 60), list(L = 5), list(L = 8), list(shift = 0),
                        list(sncoeff = 0.5), list(sncoeff = 2)),
  proj_boots     = 100,
  proj_mode      = "full",                # "full": proj_boots bootstrap draws per meta-sample, as in
  # the paper; "warp": one draw per meta-sample and a pooled
  # critical value (Giacomini, Politis and White 2013)
  
  # EKW tests (Tests.R)
  run_ekw        = FALSE,
  ekw_J          = 15,                    # bins on (0, 0.15], as in EKW (2025) Table 1
  
  # Computing
  n_cores        = max(1L, parallel::detectCores() - 1L, na.rm = TRUE),
  seed           = 20261022,              # the reproduction's seed: same pools, same cells at S = 5000
  resume         = TRUE,
  run_selfchecks = TRUE
)

if (QUICK) {
  CFG$reps         <- 100
  CFG$n_pool       <- 2e5
  CFG$kudrin_boots <- 99
  CFG$proj_mode    <- "warp"
  OUT_DIR          <- paste0(OUT_DIR, "_quick")
  REPRO_DIR        <- paste0(REPRO_DIR, "_quick")
}
stopifnot(length(CFG$S_values) > 0, !anyDuplicated(CFG$S_values), length(CFG$taus) > 0,
          all(CFG$taus >= 0 & CFG$taus <= 1), !anyDuplicated(CFG$taus),
          CFG$proj_mode %in% c("full", "warp"))


## ---- 1. Code ------------------------------------------------------------------------------

CODE_FILES  <- file.path(CODE_DIR, c(if (CFG$run_ekw) "Tests.R",
                                     "reproduce_kudrin_simulations_functions.R",
                                     "functions_all_weighted.R",
                                     "kudrin_tests.R"))
ENGINE_FILE <- file.path(CODE_DIR, "kudrin_figures_engine.R")
missing_files <- c(CODE_FILES, ENGINE_FILE)[!file.exists(c(CODE_FILES, ENGINE_FILE))]
if (length(missing_files) > 0) stop("Not found: ", paste(missing_files, collapse = ", "))
for (f in CODE_FILES) source(f)
source(ENGINE_FILE)
stopifnot(exists("kudrin_draw"), exists("kudrin_tests"), exists("run_test_weight_fast"),
          exists("create_basis_stable"), exists("compute_epsilons"), exists("draw_meta"),
          exists("run_cell"), exists("start_cluster"), exists("pilot_estimate"))
if (!"sncoeff" %in% names(formals(run_test_weight_fast))) {
  stop("run_test_weight_fast() has no argument sncoeff: source the version of functions_all_weighted.R ",
       "that lets s_n vary.")
}
dir.create(file.path(OUT_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)

if (CFG$run_selfchecks) {
  kudrin_selfcheck()          # DGP: vectorised t-statistics equal lm() for every specification
  kudrin_tests_selfcheck()    # Kudrin tests: Si, I(a), E[G_tilde], QP, full runs
}


## ---- 2. Pools of honest and p-hacked t-statistics (kudrin_draw) --------------------------
## As in reproduce_kudrin_fig2_fig3.R. pool_key() is that script's, so its pools.rds is read
## when the settings match, instead of simulating the same studies again.

draw_effects <- function(panel, n) {
  if (panel == "h1") return(rep(1, n))
  if (panel == "h2") return(rep(2, n))
  if (panel == "hPi") {
    if (CFG$gamma_param == "scale") return(rgamma(n, shape = CFG$gamma_shape, scale = CFG$gamma_second))
    return(rgamma(n, shape = CFG$gamma_shape, rate = CFG$gamma_second))
  }
  stop("Unknown panel: ", panel)
}

pool_key <- function() {
  paste("kudrin_fig2_fig3", CFG$n_pool, CFG$K, CFG$N, CFG$gamma_max, CFG$dgp, CFG$gamma_shape,
        CFG$gamma_second, CFG$gamma_param, CFG$alpha, CFG$seed, paste(CFG$panels, collapse = ","))
}

build_pools <- function(file) {
  if (file.exists(file)) {
    pools <- readRDS(file)
    if (identical(attr(pools, "key"), pool_key())) return(pools)
  }
  set.seed(CFG$seed)
  pools <- list()
  for (pn in CFG$panels) {
    message(sprintf("Simulating the %s pool (%s studies) ...", pn,
                    format(CFG$n_pool, big.mark = ",", scientific = FALSE)))
    secs <- system.time(
      d <- kudrin_draw(draw_effects(pn, CFG$n_pool), K = CFG$K, N = CFG$N,
                       gamma_max = CFG$gamma_max, alpha = CFG$alpha, dgp = CFG$dgp)
    )[["elapsed"]]
    pools[[pn]] <- abs(d[, c("honest", "threshold", "minimum")])
    message(sprintf("  done in %.0f s", secs))
  }
  attr(pools, "key") <- pool_key()
  saveRDS(pools, file)
  pools
}

# The reproduction's pools when its file matches, else this script's own (simulated if needed)
load_pools <- function() {
  for (f in c(file.path(OUT_DIR, "pools.rds"), file.path(REPRO_DIR, "pools.rds"))) {
    if (file.exists(f)) {
      pools <- readRDS(f)
      if (identical(attr(pools, "key"), pool_key())) {
        message("Pools read from ", f)
        return(pools)
      }
    }
  }
  build_pools(file.path(OUT_DIR, "pools.rds"))
}

# Reference shares of 2 Phi(-|t|) <= cutoff, as in the reproduction. Differences above 0.005 are
# flagged.
check_pools <- function(pools) {
  cuts <- c(honest = 0.05, honest = 0.15, threshold = 0.01, threshold = 0.04, threshold = 0.05,
            minimum = 0.05, minimum = 0.15)
  ref <- rbind(h1  = c(0.1138, 0.2533, 0.0498, 0.2061, 0.2643, 0.2642, 0.4847),
               h2  = c(0.3040, 0.4973, 0.1917, 0.5183, 0.6083, 0.6080, 0.7958),
               hPi = c(0.2962, 0.4370, 0.2197, 0.4268, 0.4850, 0.4843, 0.6468))
  colnames(ref) <- c("honest p<=.05", "honest p<=.15", "threshold p<=.01", "threshold p<=.04",
                     "threshold p<=.05", "minimum p<=.05", "minimum p<=.15")
  for (pn in names(pools)) {
    got <- sapply(seq_along(cuts), function(j)
      mean(2 * pnorm(-pools[[pn]][, names(cuts)[j]]) <= cuts[[j]]))
    msg <- sprintf("Pool %-3s: %s", pn, paste(sprintf("%s %.4f", colnames(ref), got), collapse = ", "))
    comparable <- pn %in% rownames(ref) && !(pn == "hPi" && CFG$gamma_param != "scale")
    if (comparable) {
      dev <- max(abs(got - ref[pn, ]))
      msg <- paste0(msg, sprintf("  [max deviation from reference %.4f]", dev))
      if (dev > 0.005) warning("Pool ", pn, " differs from the reference by ", round(dev, 4))
    }
    message(msg)
  }
}


## ---- 3. Projection-test settings and their constants ---------------------------------------

PAR <- c("J", "J0", "p_weight", "L", "numgrid", "shift", "sncoeff")

fmt_int     <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_int_tex <- function(x) gsub(",", "{,}", fmt_int(x), fixed = TRUE)

PAR_TEX <- list(J        = function(v) sprintf("$J = %s$", fmt_int_tex(v)),
                J0       = function(v) sprintf("$J_0 = %s$", fmt_int_tex(v)),
                p_weight = function(v) sprintf("$p = %s$", format(v)),
                L        = function(v) sprintf("$L = %s$", format(v)),
                numgrid  = function(v) sprintf("$n_x = %s$", fmt_int_tex(v)),
                shift    = function(v) if (v == 0) "no shift" else sprintf("shift %s", format(v)),
                sncoeff  = function(v) if (v == 1) "$s_n = n^{-1/3}$" else sprintf("$s_n = %s\\,n^{-1/3}$", format(v)))
PAR_TXT <- list(J        = function(v) paste0("J = ", fmt_int(v)),
                J0       = function(v) paste0("J0 = ", fmt_int(v)),
                p_weight = function(v) paste0("p = ", format(v)),
                L        = function(v) paste0("L = ", format(v)),
                numgrid  = function(v) paste0("n_x = ", fmt_int(v)),
                shift    = function(v) if (v == 0) "no shift" else paste0("shift ", format(v)),
                sncoeff  = function(v) if (v == 1) "s_n = n^(-1/3)" else paste0("s_n = ", format(v), " n^(-1/3)"))

# The settings of s that differ from the defaults, and those named in `show`
setting_label <- function(s, fun, show = character(0)) {
  d       <- CFG$proj_default
  changed <- vapply(PAR, function(k) !isTRUE(all.equal(s[[k]], d[[k]])), logical(1))
  keys    <- PAR[PAR %in% show | changed]
  if (length(keys) == 0) return("Default")
  out <- paste(vapply(keys, function(k) fun[[k]](s[[k]]), ""), collapse = ", ")
  if (keys[1] != "shift") return(out)                          # symbols such as n_x and s_n keep their case
  paste0(toupper(substr(out, 1, 1)), substr(out, 2, nchar(out)))
}

# The settings: the defaults first, then every J0 with every n_x, then CFG$other_settings. A
# setting that repeats an earlier one is dropped.
make_settings <- function() {
  d <- CFG$proj_default
  stopifnot(setequal(names(d), PAR))
  one <- function(change, group) {
    if (!all(names(change) %in% PAR)) {
      stop("Unknown projection setting: ", paste(setdiff(names(change), PAR), collapse = ", "))
    }
    s <- modifyList(d, change)
    data.frame(s[PAR], group = group, stringsAsFactors = FALSE)
  }
  V <- one(list(), "default")
  for (j0 in CFG$J0_values) for (nx in CFG$numgrid_values) V <- rbind(V, one(list(J0 = j0, numgrid = nx), "grid"))
  for (ch in CFG$other_settings) V <- rbind(V, one(ch, "other"))
  V <- V[!duplicated(V[, PAR]), , drop = FALSE]
  rownames(V) <- NULL
  stopifnot(all(V$J >= 1 & V$J == round(V$J)), all(V$J0 > 0), all(V$p_weight > 1), all(V$L > 0),
            all(V$numgrid >= 2 & V$numgrid == round(V$numgrid)), all(V$sncoeff > 0))
  lab <- function(fun, show = character(0)) vapply(seq_len(nrow(V)), function(i) setting_label(V[i, ], fun, show), "")
  V$id           <- sprintf("proj%02d", seq_len(nrow(V)))
  V$grid         <- sprintf("L%s_nx%d", as.character(V$L), as.integer(V$numgrid))
  V$basis        <- sprintf("J%d_%s", as.integer(V$J), V$grid)
  V$delta        <- 2 * V$L / (V$numgrid - 1)
  V$setting      <- lab(PAR_TXT)
  V$tex          <- lab(PAR_TEX)
  V$setting_grid <- lab(PAR_TXT, c("J0", "numgrid"))
  V$tex_grid     <- lab(PAR_TEX, c("J0", "numgrid"))
  V
}

# E(L, delta) of Lemma 7 for each grid, from your compute_epsilons(), computed once and kept in
# E_FILE; and the basis of each setting (create_basis_stable(), as in the engine's proj_constants())
proj_constants_all <- function(V) {
  E <- if (file.exists(E_FILE)) readRDS(E_FILE) else numeric(0)
  for (i in which(!duplicated(V$grid))) {
    g <- V$grid[i]
    if (is.finite(E[g])) next
    message(sprintf("Computing E(L = %s, n_x = %d) once; this is slow ...", format(V$L[i]), as.integer(V$numgrid[i])))
    t0   <- proc.time()[["elapsed"]]
    E[g] <- compute_epsilons(V$L[i], nx = V$numgrid[i])$epsilon_U
    message(sprintf("  E = %.7f, in %.0f s", E[[g]], proc.time()[["elapsed"]] - t0))
    dir.create(dirname(E_FILE), recursive = TRUE, showWarnings = FALSE)
    saveRDS(E, E_FILE)
  }
  V$E <- as.numeric(E[V$grid])
  U   <- list()
  for (i in which(!duplicated(V$basis))) {
    U[[V$basis[i]]] <- create_basis_stable(V$J[i] + 1, L = V$L[i], numgrid = V$numgrid[i], sigma_Y = 1)
  }
  key <- paste(do.call(paste, c(V[, PAR], sep = "/")), sprintf("%.10g", V$E), collapse = ";")
  list(variants = V, U = U, E = E[unique(V$grid)], key = key)
}


## ---- 4. Rows, panels and cells ------------------------------------------------------------

ROWS <- list(threshold = list(id = "threshold", title = "Thresholding", column = "threshold"),
             minimum   = list(id = "minimum",   title = "Minimum",      column = "minimum"))[CFG$rows]
PANELS <- list(h1  = list(id = "h1",  tex = "$h = 1$"),
               h2  = list(id = "h2",  tex = "$h = 2$"),
               hPi = list(id = "hPi", tex = "$h \\sim \\hat{\\Pi}$"))[CFG$panels]

# Size (tau = 0) gets one cell per (S, panel), in the row "honest"; power one per (S, row, panel,
# tau > 0). Seeds as in make_cells() of the engine: they depend on the position of S in
# CFG$S_values, the panel and tau, not on the row, so both rows test the same studies.
make_tuning_cells <- function() {
  cells <- list()
  for (fi in seq_along(CFG$S_values)) {
    S <- CFG$S_values[fi]
    for (k in seq_along(PANELS)) {
      pn   <- PANELS[[k]]
      jobs <- c(if (any(CFG$taus == 0)) list(list(row = "honest", column = "honest", tau = 0)),
                unlist(lapply(ROWS, function(rw) lapply(CFG$taus[CFG$taus > 0], function(tau)
                  list(row = rw$id, column = rw$column, tau = tau))), recursive = FALSE))
      for (jb in jobs) {
        cells[[length(cells) + 1]] <- list(
          S = S, row = jb$row, panel = pn$id, tau = jb$tau, pool = pn$id, column = jb$column,
          seed = CFG$seed + 1000000 * fi + 10000 * k + round(1000 * jb$tau),
          file = file.path(OUT_DIR, "cells",
                           sprintf("cell_S%d_%s_%s_tau%04d.rds", as.integer(S), safe_id(jb$row),
                                   safe_id(pn$id), as.integer(round(1000 * jb$tau)))))
      }
    }
  }
  cells
}


## ---- 5. One meta-sample: every test, every projection setting ------------------------------
## The engine's run_cell(), start_cluster() and pilot_estimate() call one_rep() and cell_key()
## by name, so these two replace the engine's. one_rep() keeps the engine's order: meta-sample,
## Kudrin's tests, projection test(s), EKW tests.

one_rep <- function(r, cell) {
  tstats <- draw_meta(POOLS[[cell$pool]], cell$column, cell$tau, cell$S)
  out    <- c(T_inf = NA_real_, T_H = NA_real_, T_H_hybrid = NA_real_, hyb_restricted = NA_real_,
              kudrin_secs = NA_real_)
  
  if (CFG$run_kudrin) {
    t0 <- proc.time()[["elapsed"]]
    kt <- tryCatch(kudrin_tests(tstats, boots = CFG$kudrin_boots, alpha = CFG$alpha,
                                eig_floor = CFG$eig_floor[1]),
                   error = function(e) NULL)
    out[["kudrin_secs"]] <- proc.time()[["elapsed"]] - t0
    if (!is.null(kt)) {
      out[c("T_inf", "T_H", "T_H_hybrid")] <- as.numeric(kt$pval[c("T_inf", "T_H", "T_H_hybrid")] <= CFG$alpha)
      out[["hyb_restricted"]] <- as.numeric(kt$restricted)
    }
    for (f in CFG$eig_floor[-1]) {             # hybrid only; T_H and the hybrid use no bootstrap
      k2 <- tryCatch(kudrin_tests(tstats, boots = 1, alpha = CFG$alpha, eig_floor = f),
                     error = function(e) NULL)
      out[hyb_name(f)] <- if (is.null(k2)) NA_real_ else as.numeric(k2$pval[["T_H_hybrid"]] <= CFG$alpha)
    }
  }
  
  # Every setting starts from the same state of the random number stream, so all of them draw the
  # same bootstrap resamples; afterwards the stream continues from where the first (default)
  # setting left it, as after the engine's single projection test.
  V    <- PROJ$variants
  dat  <- data.frame(t = tstats, title = as.character(seq_along(tstats)))
  rng0 <- get(".Random.seed", envir = globalenv())
  rng1 <- rng0
  for (i in seq_len(nrow(V))) {
    assign(".Random.seed", rng0, envir = globalenv())
    t0 <- proc.time()[["elapsed"]]
    pr <- tryCatch(run_test_weight_fast(dat, numcoeffs = V$J[i] + 1, sigma_Y = 1, shift = V$shift[i],
                                        L = V$L[i], numgrid = V$numgrid[i],
                                        boots = if (CFG$proj_mode == "warp") 1 else CFG$proj_boots,
                                        U = PROJ$U[[V$basis[i]]], epsilon_U_pre = PROJ$E[[V$grid[i]]],
                                        p = V$p_weight[i], J0 = V$J0[i], sncoeff = V$sncoeff[i]),
                   error = function(e) NULL)
    secs <- proc.time()[["elapsed"]] - t0
    if (i == 1) rng1 <- get(".Random.seed", envir = globalenv())
    v <- c(rep(NA_real_, 6), secs)
    if (!is.null(pr)) {
      v[1:6] <- c(as.numeric(pr$pval <= CFG$alpha), as.numeric(pr$pval), as.numeric(pr$resid),
                  as.numeric(pr$resids_boot[1]), as.numeric(pr$epsilon_U), as.numeric(pr$boot95))
    }
    out <- c(out, setNames(v, paste0(V$id[i], c("", "_pval", "_resid", "_boot1", "_epsU", "_boot95", "_secs"))))
  }
  assign(".Random.seed", rng1, envir = globalenv())
  
  if (CFG$run_ekw) {
    t0  <- proc.time()[["elapsed"]]
    out <- c(out, ekw_rejections(tstats))
    out <- c(out, ekw_secs = proc.time()[["elapsed"]] - t0)
  }
  out
}

cell_key <- function(cell) {
  paste(POOL_KEYS[[cell$pool]], cell$column, cell$S, cell$tau, cell$seed, CFG$reps, CFG$run_kudrin,
        CFG$kudrin_boots, paste(CFG$eig_floor, collapse = ","), CFG$proj_mode, CFG$proj_boots,
        PROJ$key, CFG$run_ekw, CFG$ekw_J)
}

# Check, on one meta-sample, that the default setting in one_rep() is the engine's projection test
# run from the same random numbers, and that one_rep() leaves the stream where the engine's
# one_rep() would. Also reports the run time of each setting.
settings_selfcheck <- function(cell) {
  V <- PROJ$variants
  set.seed(CFG$seed + 2)
  a  <- one_rep(1, cell)
  sa <- get(".Random.seed", envir = globalenv())
  set.seed(CFG$seed + 2)
  tstats <- draw_meta(POOLS[[cell$pool]], cell$column, cell$tau, cell$S)
  if (CFG$run_kudrin) {
    invisible(kudrin_tests(tstats, boots = CFG$kudrin_boots, alpha = CFG$alpha, eig_floor = CFG$eig_floor[1]))
    for (f in CFG$eig_floor[-1]) invisible(kudrin_tests(tstats, boots = 1, alpha = CFG$alpha, eig_floor = f))
  }
  pr <- run_test_weight_fast(data.frame(t = tstats, title = as.character(seq_along(tstats))),
                             numcoeffs = V$J[1] + 1, sigma_Y = 1, shift = V$shift[1], L = V$L[1],
                             numgrid = V$numgrid[1], boots = if (CFG$proj_mode == "warp") 1 else CFG$proj_boots,
                             U = PROJ$U[[V$basis[1]]], epsilon_U_pre = PROJ$E[[V$grid[1]]],
                             p = V$p_weight[1], J0 = V$J0[1], sncoeff = V$sncoeff[1])
  if (CFG$run_ekw) invisible(ekw_rejections(tstats))
  sb   <- get(".Random.seed", envir = globalenv())
  same <- c(statistic = identical(a[[paste0(V$id[1], "_resid")]], as.numeric(pr$resid)),
            bootstrap = identical(a[[paste0(V$id[1], "_boot1")]], as.numeric(pr$resids_boot[1])),
            p_value   = identical(a[[paste0(V$id[1], "_pval")]], as.numeric(pr$pval)),
            stream    = identical(sa, sb))
  if (!all(same)) {
    stop("settings_selfcheck: one_rep() and a direct call differ in: ", paste(names(same)[!same], collapse = ", "))
  }
  secs <- a[paste0(V$id, "_secs")]
  message(sprintf(paste("settings_selfcheck: the default setting in one_rep() equals a direct call",
                        "(statistic %.4f, p-value %.2f), and the random number stream continues as in the engine."),
                  as.numeric(pr$resid), as.numeric(pr$pval)))
  message(sprintf("Seconds per setting on one meta-sample (S = %d): %s; Kudrin's tests %.1f.",
                  as.integer(cell$S), paste(sprintf("%s %.1f", V$setting, secs), collapse = ", "),
                  a[["kudrin_secs"]]))
  invisible(a)
}


## ---- 6. Rejection rates and tables ------------------------------------------------------------

KUDRIN_TESTS <- c("T_inf", "T_H", "T_H_hybrid")
TEST_TEX <- c(T_inf = "Kudrin's $T_\\infty$", T_H = "Kudrin's $T_H$",
              T_H_hybrid = "Kudrin's $T_H^{\\mathrm{hybrid}}$", EKW_max = "Max of the EKW tests")
TEST_TXT <- c(T_inf = "Kudrin T_inf", T_H = "Kudrin T_H", T_H_hybrid = "Kudrin T_H^hybrid",
              EKW_max = "Max of EKW tests")

med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)

# One cell: a row per test. For a projection setting also E, the median sqrt(n) E and bootstrap
# critical value (its 95% quantile, or the pooled one under warp), and the share of the critical
# value that is due to E.
summarise_tuning <- function(done) {
  M   <- done$M
  V   <- PROJ$variants
  one <- function(test, rate, failed, secs, E = NA_real_, sqrt_n_E = NA_real_, crit_boot = NA_real_,
                  mean_stat = NA_real_) {
    data.frame(S = done$S, row = done$row, panel = done$panel, tau = done$tau, reps = nrow(M),
               test = test, rate = rate, failed = failed, secs = secs, E = E, sqrt_n_E = sqrt_n_E,
               crit_boot = crit_boot, E_share = sqrt_n_E / (crit_boot + sqrt_n_E), mean_stat = mean_stat,
               cell_secs = done$secs, stringsAsFactors = FALSE)
  }
  out <- list()
  for (i in seq_len(nrow(V))) {
    id  <- V$id[i]
    res <- M[, paste0(id, "_resid")]
    b1  <- M[, paste0(id, "_boot1")]
    eU  <- M[, paste0(id, "_epsU")]
    ok  <- is.finite(res) & is.finite(b1) & is.finite(eU)
    if (CFG$proj_mode == "warp") {
      crit <- if (any(ok)) stats::quantile(b1[ok], 1 - CFG$alpha, names = FALSE) else NA_real_
      rate <- if (any(ok)) mean(res[ok] > crit + eU[ok]) else NA_real_
    } else {
      crit <- med(M[, paste0(id, "_boot95")])
      rate <- mean(M[, id], na.rm = TRUE)
    }
    out[[length(out) + 1]] <- one(id, rate, mean(is.na(res)), med(M[, paste0(id, "_secs")]), V$E[i],
                                  med(eU), crit, if (any(ok)) mean(res[ok]) else NA_real_)
  }
  if (CFG$run_kudrin) {
    ks <- med(M[, "kudrin_secs"])
    for (tn in c(KUDRIN_TESTS, vapply(CFG$eig_floor[-1], hyb_name, ""))) {
      out[[length(out) + 1]] <- one(tn, mean(M[, tn], na.rm = TRUE), mean(is.na(M[, tn])), ks)
    }
  }
  if (CFG$run_ekw) {
    ek    <- grep("^EKW_", colnames(M), value = TRUE)
    rates <- vapply(ek, function(e) mean(M[, e], na.rm = TRUE), 0)
    es    <- med(M[, "ekw_secs"])
    for (e in ek) out[[length(out) + 1]] <- one(e, rates[[e]], 0, es)   # failures count as non-rejections
    out[[length(out) + 1]] <- one("EKW_max", max(rates), 0, es)
  }
  do.call(rbind, out)
}

report_cell <- function(s) {
  p  <- s$rate[s$test %in% PROJ$variants$id]
  r0 <- s$rate[s$test == PROJ$variants$id[1]]
  rg <- if (any(is.finite(p))) range(p, na.rm = TRUE) else c(NA_real_, NA_real_)
  kd <- if (CFG$run_kudrin) {
    sprintf("   T_inf %.3f   T_H %.3f   hybrid %.3f", s$rate[s$test == "T_inf"], s$rate[s$test == "T_H"],
            s$rate[s$test == "T_H_hybrid"])
  } else ""
  message(sprintf("S = %d  %-9s %-3s tau = %.2f:  projection: default %.3f, all settings %.3f-%.3f%s   (%.0f s)",
                  as.integer(s$S[1]), s$row[1], s$panel[1], s$tau[1], r0, rg[1], rg[2], kd, s$cell_secs[1]))
}

# Table columns: size at tau = 0 by panel, then power at each tau > 0 by row and panel
table_columns <- function() {
  cols  <- list()
  ptaus <- CFG$taus[CFG$taus > 0]
  if (any(CFG$taus == 0)) {
    for (pn in PANELS) {
      cols[[length(cols) + 1]] <- list(key = paste0("size_", pn$id), short = paste0("size.", pn$id),
                                       row = "honest", tau = 0, panel = pn$id, group = "size",
                                       title = "Size ($\\tau = 0$)")
    }
  }
  for (tau in ptaus) for (rw in ROWS) for (pn in PANELS) {
    cols[[length(cols) + 1]] <- list(
      key = sprintf("%s_tau%s_%s", rw$id, format(tau), pn$id),
      short = paste0(substr(rw$id, 1, 3), if (length(ptaus) > 1) paste0(".t", format(tau)) else "", ".", pn$id),
      row = rw$id, tau = tau, panel = pn$id, group = paste(rw$id, format(tau)),
      title = sprintf("%s, $\\tau = %s$", rw$title, format(tau)))
  }
  cols
}

# One table as a data frame: a row per (S, test); tex, txt and kind are named by test
table_data <- function(res, tests, tex, txt, kind) {
  cols <- table_columns()
  out  <- list()
  for (S in sort(unique(res$S))) {
    for (tn in tests) {
      r <- res[res$S == S & res$test == tn, , drop = FALSE]
      if (nrow(r) == 0) next
      d <- data.frame(S = S, test = tn, setting = txt[[tn]], label_tex = tex[[tn]], kind = kind[[tn]],
                      E = r$E[1], stringsAsFactors = FALSE)
      for (cc in cols) {
        z <- r$rate[r$row == cc$row & r$panel == cc$panel & abs(r$tau - cc$tau) < 1e-9]
        d[[cc$key]] <- if (length(z) == 0) NA_real_ else z[1]
      }
      d$secs <- med(r$secs)
      out[[length(out) + 1]] <- d
    }
  }
  if (length(out) == 0) return(NULL)
  do.call(rbind, out)
}

fmt_rate <- function(x) if (!is.finite(x)) "--" else sub("^0\\.", ".", sprintf("%.3f", x))

table_notes <- function(rows_note) {
  d    <- CFG$proj_default
  half <- qnorm(0.975) * sqrt(CFG$alpha * (1 - CFG$alpha) / CFG$reps)
  paste0(
    sprintf("Rejection rates of %s\\%%-level tests, %s repetitions per cell. ", format(100 * CFG$alpha),
            fmt_int_tex(CFG$reps)),
    sprintf(paste0("Designs of Kudrin (2025, Figs.~2 and~3), as in Figures~6 and~7: covariate selection with ",
                   "$K = %d$ controls and $N = %d$ observations; true effects $h = 1$, $h = 2$ or $h \\sim \\hat{\\Pi}$. ",
                   "A meta-sample draws $n$ of %s simulated studies with replacement, one $t$-statistic per study, ",
                   "and each study is its own cluster. Size ($\\tau = 0$): every study reports the specification with ",
                   "all controls. Power ($\\tau = 1$): every study reports the specification chosen by thresholding, ",
                   "or the one with the smallest $p$-value. "),
            as.integer(CFG$K), as.integer(CFG$N), fmt_int_tex(CFG$n_pool)),
    sprintf(paste0("Projection test, defaults (Remark~14): $J = %d$, weights $w_j = \\min\\{1, (1/%s)^{j - J_0}\\}$ ",
                   "with $J_0 = %s$, a grid of $n_x = %s$ points on $[-L, L]$ with $L = %s$ plus 0 and 9999, ",
                   "%s, centered at %s, %d bootstrap draws. "),
            as.integer(d$J), format(d$p_weight), format(d$J0), fmt_int_tex(d$numgrid), format(d$L),
            PAR_TEX$sncoeff(d$sncoeff), format(d$shift), as.integer(CFG$proj_boots)),
    rows_note, " ",
    "$10^3 E$: the grid error $E(L, \\delta)$ of Lemma~7, $\\delta = 2L/(n_x - 1)$, times 1,000; the critical ",
    "value includes $\\sqrt{n}\\,E$. ",
    if (CFG$run_kudrin) {
      sprintf(paste0("Kudrin's tests at their defaults: $T_\\infty$ with %d bootstrap draws, $T_H$ and ",
                     "$T_H^{\\mathrm{hybrid}}$, sinc kernel with $\\kappa = 3$. "), as.integer(CFG$kudrin_boots))
    } else "",
    if (CFG$run_ekw) {
      "Max of the EKW tests: the largest rejection rate of the seven tests of Elliott et al.\\ (2022), not a test. "
    } else "",
    "All tests and settings see the same meta-samples, and all projection settings the same bootstrap resamples. ",
    "Sec.: median seconds per meta-sample on one core",
    if (CFG$run_kudrin) "; one call computes all three of Kudrin's tests" else "", ". ",
    sprintf("Bold: size above %.3f, the upper end of the 95\\%% Monte Carlo band around %s\\%%.",
            CFG$alpha + half, format(100 * CFG$alpha)),
    if (CFG$proj_mode == "warp") {
      paste0(" The projection tests use the warp-speed bootstrap (one bootstrap draw per meta-sample and a ",
             "pooled critical value), so their seconds are for one draw.")
    } else ""
  )
}

write_tuning_tex <- function(tab, file, caption, label, notes) {
  cols   <- table_columns()
  grp    <- vapply(cols, function(cc) cc$group, "")
  groups <- unique(grp)
  width  <- vapply(groups, function(g) as.numeric(sum(grp == g)), 0)
  titles <- vapply(groups, function(g) cols[[match(g, grp)]]$title, "")
  first  <- 3 + cumsum(c(0, width[-length(width)]))
  nc     <- 3 + length(cols)
  half   <- qnorm(0.975) * sqrt(CFG$alpha * (1 - CFG$alpha) / CFG$reps)
  head   <- c(paste0(" & & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", as.integer(width), titles), collapse = " & "),
                     " & \\\\"),
              paste(sprintf("\\cmidrule(lr){%d-%d}", as.integer(first), as.integer(first + width - 1)), collapse = " "),
              paste0("Setting & $10^3 E$ & ", paste(vapply(cols, function(cc) PANELS[[cc$panel]]$tex, ""), collapse = " & "),
                     " & Sec. \\\\"))
  body <- character(0)
  Ss   <- sort(unique(tab$S))
  for (i in seq_along(Ss)) {
    d <- tab[tab$S == Ss[i], , drop = FALSE]
    if (i > 1) body <- c(body, "\\midrule")
    body <- c(body, sprintf("\\multicolumn{%d}{l}{\\textit{%s. $n = %s$}} \\\\", nc, LETTERS[i], fmt_int_tex(Ss[i])))
    for (j in seq_len(nrow(d))) {
      if (j > 1 && d$kind[j] != d$kind[j - 1]) body <- c(body, "\\addlinespace")
      v <- vapply(cols, function(cc) {
        x <- d[[cc$key]][j]
        s <- fmt_rate(x)
        if (cc$group == "size" && is.finite(x) && x > CFG$alpha + half) s <- paste0("\\textbf{", s, "}")
        s
      }, "")
      body <- c(body, paste0(d$label_tex[j], " & ", if (is.finite(d$E[j])) sprintf("%.2f", 1e3 * d$E[j]) else "",
                             " & ", paste(v, collapse = " & "), " & ",
                             if (is.finite(d$secs[j])) sprintf("%.2f", d$secs[j]) else "--", " \\\\"))
    }
  }
  writeLines(c("\\begin{table}[htbp]", "\\centering", sprintf("\\caption{%s}", caption),
               sprintf("\\label{%s}", label), "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
               sprintf("\\begin{tabular}{l%s}", strrep("c", nc - 1)), "\\toprule", head, "\\midrule",
               body, "\\bottomrule", "\\end{tabular}", "\\par\\smallskip",
               sprintf("\\begin{minipage}{\\linewidth}\\footnotesize\\textit{Notes:} %s\\end{minipage}", notes),
               "\\end{table}"), file)
  invisible(file)
}

print_table <- function(tab, title) {
  cols <- table_columns()
  message(title)
  for (S in sort(unique(tab$S))) {
    d <- tab[tab$S == S, , drop = FALSE]
    p <- data.frame(setting = d$setting, E_x1000 = ifelse(is.finite(d$E), sprintf("%.2f", 1e3 * d$E), ""),
                    stringsAsFactors = FALSE)
    for (cc in cols) p[[cc$short]] <- vapply(d[[cc$key]], fmt_rate, "")
    p$secs <- ifelse(is.finite(d$secs), sprintf("%.2f", d$secs), "")
    message(sprintf("n = %s", fmt_int(S)))
    print(p, row.names = FALSE)
  }
}

# The two tables: (1) every J0 with every n_x, a block of rows per J0; (2) the defaults, the other
# settings and Kudrin's tests
write_tables <- function(res, show = FALSE) {
  V     <- PROJ$variants
  g     <- V[V$group %in% c("default", "grid"), , drop = FALSE]
  g     <- g[order(g$J0, g$numgrid), , drop = FALSE]
  o     <- V[V$group %in% c("default", "other"), , drop = FALSE]
  bench <- c(if (CFG$run_kudrin) KUDRIN_TESTS, if (CFG$run_ekw) "EKW_max")
  dflt  <- g$group == "default"
  specs <- list(
    weights_grid = list(
      tests   = g$id,
      tex     = setNames(ifelse(dflt, paste(g$tex_grid, "(default)"), g$tex_grid), g$id),
      txt     = setNames(ifelse(dflt, paste(g$setting_grid, "(default)"), g$setting_grid), g$id),
      kind    = setNames(paste("J0", g$J0), g$id),
      caption = "Projection test across weights and grids, in the designs of Kudrin (2025)",
      label   = "tab:tuning_weights_grid",
      notes   = table_notes(paste0("Rows: every combination of $J_0$ and $n_x$, with the other settings at their ",
                                   "defaults. With these weights $J_0$ is the number of basis functions at full ",
                                   "weight, and $J$ only truncates the sum."))),
    other = list(
      tests   = c(o$id, bench),
      tex     = c(setNames(o$tex, o$id), TEST_TEX[bench]),
      txt     = c(setNames(o$setting, o$id), TEST_TXT[bench]),
      kind    = c(setNames(ifelse(o$group == "default", "default", "other"), o$id),
                  setNames(ifelse(bench == "EKW_max", "ekw", "kudrin"), bench)),
      caption = "Projection test across its other tuning parameters, in the designs of Kudrin (2025)",
      label   = "tab:tuning_other",
      notes   = table_notes(paste0("Rows: the defaults, and the defaults with the settings named changed ($L$ with ",
                                   "$n_x$ fixed, so $\\delta$ changes too; no shift: the $t$-statistics are not ",
                                   "centered at 1.96, Remark~13; $s_n$: the step of the bootstrap's numerical ",
                                   "derivative)", if (CFG$run_kudrin) ", and Kudrin's tests" else "",
                                   ".")))
  )
  for (nm in names(specs)) {
    sp  <- specs[[nm]]
    tab <- table_data(res, sp$tests, sp$tex, sp$txt, sp$kind)
    if (is.null(tab)) next
    write.csv(tab[, setdiff(names(tab), c("label_tex", "kind"))], file.path(OUT_DIR, paste0("tuning_", nm, ".csv")),
              row.names = FALSE)
    write_tuning_tex(tab, file.path(OUT_DIR, paste0("tuning_", nm, ".tex")), sp$caption, sp$label, sp$notes)
    if (show) print_table(tab, sp$caption)
  }
}

# The cells this run shares with reproduce_kudrin_fig2_fig3.R (S = 5000 at tau = 0 and 1, with the
# defaults here). With the same pools, settings (reps, kudrin_boots, eig_floor, proj_boots,
# proj_mode, run_kudrin = TRUE, run_ekw = FALSE), seed position of S and number of cores, both runs
# test the same meta-samples with the same bootstrap draws, so the rates agree exactly.
check_reproduction <- function(res, file) {
  if (!file.exists(file)) {
    message("No results of reproduce_kudrin_fig2_fig3.R at ", file, "; comparison skipped.")
    return(invisible(NULL))
  }
  rp  <- readRDS(file)
  map <- c(T_inf = "T_inf", T_H = "T_H", T_H_hybrid = "T_H_hybrid", proj = PROJ$variants$id[1])
  out <- list()
  for (i in seq_len(nrow(rp))) {
    x   <- rp[i, ]
    row <- if (abs(x$tau) < 1e-9) "honest" else x$row
    for (tn in intersect(names(map), names(rp))) {
      z <- res$rate[res$S == x$S & res$row == row & res$panel == x$panel & abs(res$tau - x$tau) < 1e-9 &
                      res$test == map[[tn]]]
      if (length(z) == 1 && is.finite(x[[tn]])) {
        out[[length(out) + 1]] <- data.frame(S = x$S, row = x$row, panel = x$panel, tau = x$tau, test = tn,
                                             this_run = z, reproduction = x[[tn]], reps_reproduction = x$reps,
                                             stringsAsFactors = FALSE)
      }
    }
  }
  if (length(out) == 0) {
    message("No cells in common with ", file, ".")
    return(invisible(NULL))
  }
  cmp      <- do.call(rbind, out)
  cmp$diff <- cmp$this_run - cmp$reproduction
  write.csv(cmp, file.path(OUT_DIR, "comparison_with_reproduction.csv"), row.names = FALSE)
  if (all(cmp$diff == 0)) {
    message(sprintf("All %d common cells agree exactly with reproduce_kudrin_fig2_fig3.R.", nrow(cmp)))
  } else {
    by_test <- tapply(abs(cmp$diff), cmp$test, max)
    message(sprintf(paste("Common cells with reproduce_kudrin_fig2_fig3.R (%d) differ by up to %s. Exact agreement",
                          "needs the same pools, settings and number of cores; Monte Carlo standard error %.3f."),
                    nrow(cmp), paste(sprintf("%s %.3f", names(by_test), by_test), collapse = ", "),
                    sqrt(0.25 * (1 / CFG$reps + 1 / min(cmp$reps_reproduction)))))
  }
  invisible(cmp)
}


## ---- 7. Run ----------------------------------------------------------------------------------

POOLS <- load_pools()
check_pools(POOLS)
POOL_KEYS <- setNames(as.list(paste(pool_key(), names(POOLS))), names(POOLS))

PROJ <- proj_constants_all(make_settings())
write.csv(PROJ$variants[, c("id", "group", "setting", PAR, "delta", "E")], file.path(OUT_DIR, "settings.csv"),
          row.names = FALSE)
message(sprintf("%d projection-test settings (E = E(L, delta) of Lemma 7; paper: 0.00063 at the defaults):",
                nrow(PROJ$variants)))
print(data.frame(id = PROJ$variants$id, setting = PROJ$variants$setting,
                 E_x1000 = sprintf("%.3f", 1e3 * PROJ$variants$E)), row.names = FALSE)

CELLS <- make_tuning_cells()
if (CFG$run_selfchecks) settings_selfcheck(CELLS[[1]])
pilot_estimate(CELLS)

cl  <- start_cluster()
RES <- tryCatch({
  acc <- NULL
  for (S in CFG$S_values) {
    for (cell in Filter(function(cc) cc$S == S, CELLS)) {
      s   <- summarise_tuning(run_cell(cell, cl))
      acc <- rbind(acc, s)
      report_cell(s)
    }
    saveRDS(list(res = acc, settings = PROJ$variants, CFG = CFG), file.path(OUT_DIR, "results_tuning.rds"))
    write_tables(acc)
    message(sprintf("S = %d done; tables written to %s", as.integer(S), OUT_DIR))
  }
  acc
}, finally = {
  if (!is.null(cl)) parallel::stopCluster(cl)
})

saveRDS(list(res = RES, settings = PROJ$variants, CFG = CFG), file.path(OUT_DIR, "results_tuning.rds"))
LABEL_TXT <- c(setNames(PROJ$variants$setting, PROJ$variants$id), TEST_TXT)
PV <- PROJ$variants[match(RES$test, PROJ$variants$id), PAR]
rownames(PV) <- NULL
OUT <- cbind(RES, setting = unname(LABEL_TXT[RES$test]), PV, stringsAsFactors = FALSE)
rownames(OUT) <- NULL
write.csv(OUT, file.path(OUT_DIR, "results_tuning.csv"), row.names = FALSE)
write_tables(RES, show = TRUE)

# Largest size and smallest power of each test over every design and S
message("Over every design and S:")
print(do.call(rbind, lapply(unique(RES$test), function(tn) {
  r <- RES[RES$test == tn, , drop = FALSE]
  m <- function(x, f) if (any(is.finite(x))) f(x, na.rm = TRUE) else NA_real_
  data.frame(test = tn, setting = if (tn %in% names(LABEL_TXT)) LABEL_TXT[[tn]] else tn,
             max_size = m(r$rate[r$tau == 0], max), min_power = m(r$rate[r$tau > 0], min),
             median_secs = med(r$secs), max_failed = m(r$failed, max), stringsAsFactors = FALSE)
})), digits = 3, row.names = FALSE)
if (any(RES$failed > 0, na.rm = TRUE)) {
  warning("Some tests failed in some meta-samples: see the column `failed` of results_tuning.csv")
}

check_reproduction(RES, file.path(REPRO_DIR, "results_fig2_fig3.rds"))
message("Tables and results written to ", OUT_DIR)