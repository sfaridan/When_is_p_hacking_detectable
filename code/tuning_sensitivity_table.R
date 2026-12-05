################################################################################
#  tuning_sensitivity_table.R
#
#  The LaTeX table, with complete notes, of the simulation in tuning_sensitivity_kudrin.R (referee 5,
#  comments 3(iii) and 3(iv)). Run that script first: this one only reads what it saved in its
#  OUT_DIR (results_tuning.rds; timing.csv for the run times, if any) and writes there
#    tuning_sensitivity_table.tex   the table. Rows: the defaults first, then the other combinations
#                                   of J0 and n_x, then the other settings, each group under its own
#                                   heading. Columns: size, then power, at each n (and for each
#                                   effect distribution, if the run had several), then 10^3 E and
#                                   seconds
#    tuning_sensitivity_table.csv   every rate in the table, with its Monte Carlo standard error and
#                                   the share of meta-samples in which the test could not be computed
#  Size and power sit side by side when their columns fit across the page (MAX_RATE_COLS);
#  otherwise each gets a panel, one above the other. The notes are written from the run's own
#  settings (the CFG saved with the results), so they describe what was run. If the run has not
#  finished, the table shows the values of S done so far, with a warning. Settings may change
#  s_n = sncoeff * n^(-1/3); results of runs from before s_n could vary are read as sncoeff = 1.
#
#  Uses only base R.
################################################################################

rm(list = ls())

## ---- 0. Settings -------------------------------------------------------------------------

ROOT    <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable"  #"C:/Users/stefa/OneDrive/Documents/GitHub/When_is_p_hacking_detectable"
QUICK   <- FALSE                            # TRUE: the QUICK run of tuning_sensitivity_kudrin.R
RUN_DIR <- file.path(ROOT, "simulations", "tuning_sensitivity")   # its OUT_DIR
if (QUICK) RUN_DIR <- paste0(RUN_DIR, "_quick")

STEM          <- "tuning_sensitivity_table"   # STEM.tex and STEM.csv, written in RUN_DIR
LABEL         <- "tab:tuning_sensitivity"
CAPTION       <- "Sensitivity of the projection test to its tuning parameters"
MAX_RATE_COLS <- 9                            # most rate columns side by side; beyond, a panel each

# Labels and bibliography keys of the paper that the notes cite through \ref, \citet and \citeauthor
REF  <- c(defaults = "rem:defaults",                 # remark listing the defaults: add \label{rem:defaults} to it
          grid     = "lem:max_grid_approx_error",    # lemma bounding the grid error E(L, delta)
          sym      = "rem:symmetrization",           # remark on symmetrizing the t-statistics
          shift    = "rem:shifting",                 # remark on shifting them by 1.96
          fig2     = "fig:reproduction_kudrin2",     # replication of Kudrin's Fig. 2
          fig3     = "fig:reproduction_kudrin3")     # replication of Kudrin's Fig. 3
CITE <- c(kudrin = "kudrinjmp24", ekw = "Elliott")


## ---- 1. Results of tuning_sensitivity_kudrin.R ---------------------------------------------

RUN_FILE <- file.path(RUN_DIR, "results_tuning.rds")
if (!file.exists(RUN_FILE)) stop("Not found: ", RUN_FILE, ". Run tuning_sensitivity_kudrin.R first.")
RUN <- readRDS(RUN_FILE)
stopifnot(is.list(RUN), all(c("res", "settings", "CFG") %in% names(RUN)))
RES <- RUN$res          # rejection rates: a row per S, row, panel, tau and test
V   <- RUN$settings     # the projection-test settings, with E(L, delta)
CFG <- RUN$CFG          # the run's settings, from which the notes are written

TIME_FILE <- file.path(RUN_DIR, "timing.csv")
TIMING    <- if (file.exists(TIME_FILE)) read.csv(TIME_FILE, stringsAsFactors = FALSE) else NULL

PAR <- c("J", "J0", "p_weight", "L", "numgrid", "shift", "sncoeff")
stopifnot(all(c("S", "row", "panel", "tau", "reps", "test", "rate", "failed") %in% names(RES)),
          all(c("id", "group", "E", setdiff(PAR, "sncoeff")) %in% names(V)), !is.null(CFG$proj_default))
# Runs from before s_n could vary have no sncoeff: their s_n is n^(-1/3)
if (!"sncoeff" %in% names(V)) V$sncoeff <- 1
if (is.null(CFG$proj_default$sncoeff)) CFG$proj_default$sncoeff <- 1
if (!is.null(TIMING)) stopifnot(all(c("S", "test", "secs") %in% names(TIMING)))

S_VALUES <- sort(unique(RES$S))
EFFECTS  <- intersect(CFG$panels, unique(RES$panel))
if (length(setdiff(CFG$S_values, S_VALUES)) > 0) {
  warning("The run has not finished: no results yet for S = ", paste(setdiff(CFG$S_values, S_VALUES), collapse = ", "),
          ". The table shows S = ", paste(S_VALUES, collapse = ", "), ".")
}


## ---- 2. Rows of the table: the settings and their labels ------------------------------------

fmt_int     <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_int_tex <- function(x) gsub(",", "{,}", fmt_int(x), fixed = TRUE)
fmt_num     <- function(x) format(x, scientific = FALSE, trim = TRUE)
fmt_rate    <- function(x) if (!is.finite(x)) "--" else sub("^0\\.", ".", sprintf("%.3f", x))
set_tex     <- function(x) paste0("\\{", paste(fmt_int_tex(x), collapse = ", "), "\\}")
join_or     <- function(x) if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])

PAR_TEX <- list(J        = function(v) sprintf("$J = %s$", fmt_int_tex(v)),
                J0       = function(v) sprintf("$J_0 = %s$", fmt_int_tex(v)),
                p_weight = function(v) sprintf("$p = %s$", fmt_num(v)),
                L        = function(v) sprintf("$L = %s$", fmt_num(v)),
                numgrid  = function(v) sprintf("$n_x = %s$", fmt_int_tex(v)),
                shift    = function(v) if (v == 0) "no shift" else sprintf("shift %s", fmt_num(v)),
                sncoeff  = function(v) if (v == 1) "$s_n = n^{-1/3}$" else sprintf("$s_n = %s\\,n^{-1/3}$", fmt_num(v)))
PAR_TXT <- list(J        = function(v) paste0("J = ", fmt_int(v)),
                J0       = function(v) paste0("J0 = ", fmt_int(v)),
                p_weight = function(v) paste0("p = ", fmt_num(v)),
                L        = function(v) paste0("L = ", fmt_num(v)),
                numgrid  = function(v) paste0("n_x = ", fmt_int(v)),
                shift    = function(v) if (v == 0) "no shift" else paste0("shift ", fmt_num(v)),
                sncoeff  = function(v) if (v == 1) "s_n = n^(-1/3)" else paste0("s_n = ", fmt_num(v), " n^(-1/3)"))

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
labels_of <- function(W, fun, show = character(0)) {
  vapply(seq_len(nrow(W)), function(i) setting_label(W[i, ], fun, show), "")
}

EFFECT_TEX <- c(h1 = "$H = 1$", h2 = "$H = 2$", hPi = "$H \\sim \\widehat{\\Pi}$")
BENCH_TEX  <- c(T_inf = "Kudrin's $T_\\infty$", T_H = "Kudrin's $T_H$", T_H_hybrid = "Kudrin's $T_H^{\\mathrm{hybrid}}$",
                EKW_max = "Max of the EKW tests")
BENCH_TXT  <- c(T_inf = "Kudrin T_inf", T_H = "Kudrin T_H", T_H_hybrid = "Kudrin T_H^hybrid", EKW_max = "Max of EKW tests")

# The defaults first; then the other combinations of J0 and n_x, in J0 then n_x order; then the
# other settings, in the run's order; then Kudrin's or the EKW tests, if the run had them. Each group
# after the defaults is set under its heading.
DEFAULT <- V[V$group == "default", , drop = FALSE]
GRID    <- V[V$group == "grid", , drop = FALSE]
GRID    <- GRID[order(GRID$J0, GRID$numgrid), , drop = FALSE]
OTHER   <- V[V$group == "other", , drop = FALSE]
BENCH   <- intersect(names(BENCH_TEX), unique(RES$test))
stopifnot(nrow(DEFAULT) == 1)
HEADING <- c(grid = "Changing $J_0$ and $n_x$", other = "Changing other settings", bench = "Benchmarks")

make_rows <- function(test, group, tex, txt, E) {
  data.frame(test = test, group = rep(group, length.out = length(test)), tex = unname(tex), txt = unname(txt),
             E = rep(E, length.out = length(test)), stringsAsFactors = FALSE)
}
ROWS_TAB <- do.call(rbind, Filter(function(x) nrow(x) > 0, list(
  make_rows(DEFAULT$id, "default", paste0("Default (", labels_of(DEFAULT, PAR_TEX, c("J0", "numgrid")), ")"),
            paste0("Default (", labels_of(DEFAULT, PAR_TXT, c("J0", "numgrid")), ")"), DEFAULT$E),
  make_rows(GRID$id, "grid", labels_of(GRID, PAR_TEX, c("J0", "numgrid")), labels_of(GRID, PAR_TXT, c("J0", "numgrid")),
            GRID$E),
  make_rows(OTHER$id, "other", labels_of(OTHER, PAR_TEX), labels_of(OTHER, PAR_TXT), OTHER$E),
  make_rows(BENCH, "bench", BENCH_TEX[BENCH], BENCH_TXT[BENCH], NA_real_))))
rownames(ROWS_TAB) <- NULL

# Seconds per meta-sample on one core: the median over the values of S in the table
secs_of <- function(tn) {
  x <- if (is.null(TIMING)) numeric(0) else TIMING$secs[TIMING$test == tn & TIMING$S %in% S_VALUES]
  if (length(x) == 0 || all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
}
ROWS_TAB$secs <- vapply(ROWS_TAB$test, secs_of, 0)
SHOW_SECS     <- any(is.finite(ROWS_TAB$secs))

# Largest relative difference, in percent, between the seconds of a setting at two values of S
secs_spread <- function() {
  if (!SHOW_SECS || length(S_VALUES) < 2) return(NA_real_)
  d <- vapply(V$id, function(id) {
    x <- TIMING$secs[TIMING$test == id & TIMING$S %in% S_VALUES]
    if (length(x) < 2 || any(!is.finite(x)) || min(x) <= 0) NA_real_ else 100 * (max(x) / min(x) - 1)
  }, 0)
  if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE)
}


## ---- 3. Panels of the table ----------------------------------------------------------------

ROW_SHORT  <- c(threshold = "thresholding", minimum = "smallest $p$-value")
POWER_ROWS <- intersect(CFG$rows, unique(RES$row))

BLOCKS <- list()
if (any(abs(RES$tau) < 1e-9)) BLOCKS[[1]] <- list(row = "honest", tau = 0, title = "Size ($\\tau = 0$)")
for (tau in sort(unique(RES$tau[RES$tau > 0]))) {
  for (rw in POWER_ROWS) {
    BLOCKS[[length(BLOCKS) + 1]] <- list(row = rw, tau = tau, title = sprintf("Power%s ($\\tau = %s$)",
                                                                              if (length(POWER_ROWS) > 1) paste0(", ", ROW_SHORT[[rw]]) else "", fmt_num(tau)))
  }
}

# Size and power side by side when their rate columns fit across the page; otherwise a panel each
SIDE    <- length(BLOCKS) * length(S_VALUES) * length(EFFECTS) <= MAX_RATE_COLS
PANELS  <- if (SIDE) list(seq_along(BLOCKS)) else as.list(seq_along(BLOCKS))
N_LINES <- length(PANELS) * (nrow(ROWS_TAB) + length(unique(setdiff(ROWS_TAB$group, "default"))) + !SIDE)
if (N_LINES > 36) {
  warning("The table has ", N_LINES, " lines of rows; with its notes it will not fit on one page. Consider fewer ",
          "settings or effect distributions.")
}

rate_of <- function(test, row, tau, S, effect, col = "rate") {
  z <- RES[[col]][RES$test == test & RES$row == row & abs(RES$tau - tau) < 1e-9 & RES$S == S & RES$panel == effect]
  if (length(z) == 0) NA_real_ else z[1]
}

missing_cells <- 0
for (bl in BLOCKS) for (tn in ROWS_TAB$test) for (S in S_VALUES) for (e in EFFECTS) {
  if (!is.finite(rate_of(tn, bl$row, bl$tau, S, e))) missing_cells <- missing_cells + 1
}
if (missing_cells > 0) warning(missing_cells, " cells of the table have no rate; they show as --.")


## ---- 4. Notes ------------------------------------------------------------------------------
## Written from the run's settings: the design, how a meta-sample is drawn for size and for power,
## the defaults, what each group of rows changes, the columns, and the Monte Carlo precision.

table_notes <- function() {
  d    <- CFG$proj_default
  R    <- min(RES$reps)
  a    <- CFG$alpha
  half <- qnorm(0.975) * sqrt(a * (1 - a) / R)
  eff  <- c(h1 = "$H = 1$", h2 = "$H = 2$",
            hPi = sprintf("$H \\sim \\widehat{\\Pi}$ (gamma; shape %s, %s %s)", fmt_num(CFG$gamma_shape),
                          if (identical(CFG$gamma_param, "rate")) "rate" else "scale", fmt_num(CFG$gamma_second)))[EFFECTS]
  
  designs <- sprintf("Designs of \\citet[Figs.~2--3]{%s}, as in Figures~\\ref{%s} and~\\ref{%s}", CITE[["kudrin"]],
                     REF[["fig2"]], REF[["fig3"]])
  dgp <- if (identical(CFG$dgp, "asymptotic")) {
    sprintf(paste0("%s, in their large-$N$ limit: the $t$-statistics of the $2^K$ specifications with subsets of $K = %d$ ",
                   "controls ($\\gamma_k \\sim U[-%s, %s]$) are exactly normal given $H$, with %s. "),
            designs, as.integer(CFG$K), fmt_num(CFG$gamma_max), fmt_num(CFG$gamma_max), join_or(eff))
  } else {
    sprintf(paste0("%s: $N = %d$ observations of ",
                   "$Y_i = H X_i/\\sqrt{N} + u_i$ regressed by OLS on $X_i$ and each subset of $K = %d$ controls ",
                   "$W_{ki} = \\gamma_k X_i + (1 - \\gamma_k^2)^{1/2} e_{ki}$, with $X_i, u_i, e_{ki}$ i.i.d.\\ $N(0, 1)$, ",
                   "$\\gamma_k \\sim U[-%s, %s]$, and %s. "),
            designs, as.integer(CFG$N), as.integer(CFG$K), fmt_num(CFG$gamma_max), fmt_num(CFG$gamma_max), join_or(eff))
  }
  
  what <- c(threshold = sprintf(paste0("the specification chosen by thresholding (all controls if significant at %s\\%%, ",
                                       "else the most significant with one control fewer, and so on; the smallest ",
                                       "$p$-value if none is)"), fmt_num(100 * a)),
            minimum   = "the specification with the smallest $p$-value")
  kept <- vapply(seq_along(BLOCKS), function(b) {
    bl    <- BLOCKS[[b]]
    where <- if (SIDE) "" else sprintf(" (panel %s)", LETTERS[b])
    if (bl$tau == 0) return(sprintf("for size%s, that of the specification with all controls", where))
    sprintf("for power%s%s, that of %s%s", if (length(POWER_ROWS) > 1) paste0(" under ", ROW_SHORT[[bl$row]]) else "",
            where, what[[bl$row]],
            if (abs(bl$tau - 1) < 1e-9) "" else
              sprintf(" for a random share $\\tau = %s$ of the studies, and of the one with all controls for the rest",
                      fmt_num(bl$tau)))
  }, "")
  meta <- sprintf(paste0("A meta-sample draws $n$ studies with replacement from the %s simulated for its distribution of ",
                         "$H$ and keeps one ",
                         "$t$-statistic per study (each study its own cluster): %s. "),
                  fmt_int_tex(CFG$n_pool), paste(kept, collapse = "; "))
  
  two_L  <- 2 * d$L
  delta  <- if (abs(two_L - round(two_L)) < 1e-9) {
    sprintf("%s/%s", fmt_num(two_L), format(d$numgrid - 1, scientific = FALSE))
  } else sprintf("%.5f", two_L / (d$numgrid - 1))
  centre <- if (d$shift == 0) "symmetrized" else sprintf("symmetrized and centered at %s", fmt_num(d$shift))
  proj <- sprintf(paste0("Projection test defaults (Remark~\\ref{%s}): $w_j = \\min\\{1, (1/%s)^{j - J_0}\\}$, ",
                         "$J_0 = %s$, $J = %s$; $n_x = %s$ grid points on $[-L, L]$, $L = %s$ ($\\delta = %s$), plus 0 and ",
                         "9999; %s; $t$-statistics %s (Remarks~\\ref{%s} and~\\ref{%s}); %s bootstrap draws. "),
                  REF[["defaults"]], fmt_num(d$p_weight), fmt_num(d$J0), fmt_num(d$J), fmt_int_tex(d$numgrid),
                  fmt_num(d$L), delta, PAR_TEX$sncoeff(d$sncoeff), centre, REF[["sym"]], REF[["shift"]],
                  fmt_int_tex(CFG$proj_boots))
  
  why <- c(if (any(OTHER$L != d$L)) "$L$ with $n_x$ fixed",
           if (any(OTHER$shift == 0)) "no shift: not centered",
           if (any(OTHER$sncoeff != d$sncoeff)) "$s_n$: the step of the bootstrap's numerical derivative",
           if (any(OTHER$J != d$J & OTHER$J0 != d$J0)) {
             k <- which(OTHER$J != d$J & OTHER$J0 != d$J0)[1]
             sprintf("$J = %s$, $J_0 = %s$ checks the truncation at $J = %s$ for $J_0 = %s$",
                     fmt_num(OTHER$J[k]), fmt_num(OTHER$J0[k]), fmt_num(d$J), fmt_num(OTHER$J0[k]))
           })
  parts <- c(if (nrow(GRID) > 0) {
    sprintf("the next %d use the other combinations of $J_0 \\in %s$ and $n_x \\in %s$", nrow(GRID),
            set_tex(sort(unique(c(GRID$J0, DEFAULT$J0)))), set_tex(sort(unique(c(GRID$numgrid, DEFAULT$numgrid)))))
  },
  if (nrow(OTHER) > 0) {
    paste0(sprintf("the next %d change the settings named", nrow(OTHER)),
           if (length(why) > 0) paste0(" (", paste(why, collapse = "; "), ")") else "")
  },
  if (length(BENCH) > 0) sprintf("the next %d are benchmarks", length(BENCH)))
  if (length(parts) > 0) parts[length(parts)] <- sub("^the next", "the last", parts[length(parts)])
  rows <- paste0("Rows: the first uses the defaults", if (length(parts) > 0) paste0("; ", paste(parts, collapse = "; ")) else "",
                 ". ")
  
  e_note <- sprintf(paste0("$10^3\\mathcal{E}$: the grid error $\\mathcal{E}(L, \\delta)$ of Lemma~\\ref{%s}, times 1,000; ",
                           "the critical value includes $\\sqrt{n}\\,\\mathcal{E}$. "), REF[["grid"]])
  spread <- secs_spread()
  s_note <- if (SHOW_SECS) {
    sprintf(paste0("Sec.: seconds per meta-sample on one core, nothing else running: the median over %d meta-samples ",
                   "(%s, %s, $\\tau = 1$) at each $n$, then over $n$%s. "),
            as.integer(CFG$time_reps), ROW_SHORT[[CFG$rows[length(CFG$rows)]]], EFFECT_TEX[[CFG$panels[1]]],
            if (is.finite(spread)) sprintf(" (at most %d\\%% apart)", as.integer(ceiling(spread))) else "")
  } else ""
  ab_note <- if (SIDE) "" else if (SHOW_SECS) {
    "$10^3\\mathcal{E}$ and Sec. depend only on the setting and are shown in panel A. "
  } else "$10^3\\mathcal{E}$ depends only on the setting and is shown in panel A. "
  bench <- paste0(
    if (any(BENCH %in% c("T_inf", "T_H", "T_H_hybrid"))) {
      sprintf(paste0("\\citeauthor{%s}'s tests at their defaults ($T_\\infty$ with %d bootstrap draws; sinc kernel, ",
                     "$\\kappa = 3$) share one time, as one call computes all three. "),
              CITE[["kudrin"]], as.integer(CFG$kudrin_boots))
    } else "",
    if ("EKW_max" %in% BENCH) {
      sprintf("Max of the EKW tests: the largest rejection rate of the seven tests of \\citet{%s}, not a test. ",
              CITE[["ekw"]])
    } else "")
  mc <- sprintf(paste0("All settings share the meta-samples and bootstrap resamples. Monte Carlo standard errors are at ",
                       "most %.3f (%.3f at %s\\%%). "), 0.5 / sqrt(R), sqrt(a * (1 - a) / R), fmt_num(100 * a))
  size_rates <- RES$rate[abs(RES$tau) < 1e-9 & RES$test %in% ROWS_TAB$test & RES$S %in% S_VALUES & RES$panel %in% EFFECTS]
  bold <- if (any(size_rates > a + half, na.rm = TRUE)) {
    sprintf("Bold: size above %.3f, the top of the 95\\%% Monte Carlo band around %s\\%%.", a + half, fmt_num(100 * a))
  } else {
    sprintf("No size exceeds %.3f, the top of the 95\\%% Monte Carlo band around %s\\%%.", a + half, fmt_num(100 * a))
  }
  warp <- if (identical(CFG$proj_mode, "warp")) {
    paste0(" Projection-test rates use the warp-speed bootstrap (Giacomini, Politis and White, 2013): one draw per ",
           "meta-sample and a pooled critical value; its seconds are for one draw.")
  } else ""
  fmax <- suppressWarnings(max(RES$failed[RES$test %in% V$id], na.rm = TRUE))
  fail <- if (is.finite(fmax) && fmax > 0) {
    sprintf(" The projection test could not be computed in up to %.1f\\%% of a cell's meta-samples, which are left out.",
            100 * fmax)
  } else ""
  
  paste0(sprintf("Rejection rates at the %s\\%% level, %s repetitions per cell. ", fmt_num(100 * a), fmt_int_tex(R)),
         dgp, meta, proj, rows, e_note, s_note, ab_note, bench, mc, bold, warp, fail)
}


## ---- 5. The table ----------------------------------------------------------------------------

write_table_tex <- function(file) {
  R    <- min(RES$reps)
  a    <- CFG$alpha
  half <- qnorm(0.975) * sqrt(a * (1 - a) / R)
  nE   <- length(EFFECTS)
  nS   <- length(S_VALUES)
  nB   <- length(PANELS[[1]])                       # blocks side by side: all of them, or one per panel
  last <- c("$10^3\\mathcal{E}$", if (SHOW_SECS) "Sec.")
  nc   <- 1 + nB * nS * nE + length(last)
  head <- character(0)
  if (nB > 1) {                                     # size and power over their columns
    w    <- nS * nE
    head <- c(head,
              paste0(" & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", w, vapply(BLOCKS, function(bl) bl$title, "")),
                                  collapse = " & "), strrep(" &", length(last)), " \\\\"),
              paste(sprintf("\\cmidrule(lr){%d-%d}", 2 + (seq_len(nB) - 1) * w, 1 + seq_len(nB) * w), collapse = " "))
  }
  if (nE > 1) {                                     # n over the effect distributions
    head <- c(head,
              paste0(" & ", paste(rep(sprintf("\\multicolumn{%d}{c}{$n = %s$}", nE, fmt_int_tex(S_VALUES)), nB),
                                  collapse = " & "), strrep(" &", length(last)), " \\\\"),
              paste(sprintf("\\cmidrule(lr){%d-%d}", 2 + (seq_len(nB * nS) - 1) * nE, 1 + seq_len(nB * nS) * nE),
                    collapse = " "),
              paste0("Setting & ", paste(rep(EFFECT_TEX[EFFECTS], nB * nS), collapse = " & "), " & ",
                     paste(last, collapse = " & "), " \\\\"))
  } else {                                          # one effect distribution: n heads the columns,
    head <- c(head, paste0("Setting \\hfill $n$ & ",   # its symbol at the right of the first column
                           paste(rep(fmt_int(S_VALUES), nB), collapse = " & "), " & ", paste(last, collapse = " & "),
                           " \\\\"))
  }
  
  body <- character(0)
  for (p in seq_along(PANELS)) {
    if (!SIDE) {
      if (p > 1) body <- c(body, "\\midrule")
      body <- c(body, sprintf("\\multicolumn{%d}{l}{\\textit{%s. %s}} \\\\", nc, LETTERS[p], BLOCKS[[PANELS[[p]]]]$title))
    }
    for (j in seq_len(nrow(ROWS_TAB))) {
      rt <- ROWS_TAB[j, ]
      if (rt$group != "default" && (j == 1 || rt$group != ROWS_TAB$group[j - 1])) {
        body <- c(body, "\\addlinespace", sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", nc, HEADING[[rt$group]]))
      }
      v <- unlist(lapply(PANELS[[p]], function(b) {
        bl <- BLOCKS[[b]]
        unlist(lapply(S_VALUES, function(S) vapply(EFFECTS, function(e) {
          x <- rate_of(rt$test, bl$row, bl$tau, S, e)
          s <- fmt_rate(x)
          if (bl$tau == 0 && is.finite(x) && x > a + half) s <- paste0("\\textbf{", s, "}")
          s
        }, "")))
      }))
      extra <- if (p > 1) rep("", length(last)) else {
        c(if (is.finite(rt$E)) sprintf("%.2f", 1e3 * rt$E) else "",
          if (SHOW_SECS) (if (is.finite(rt$secs)) sprintf("%.2f", rt$secs) else "--"))
      }
      label <- if (rt$group != "default") paste0("\\quad ", rt$tex) else if (SIDE) rt$tex else "Default"
      body  <- c(body, paste0(label, " & ", paste(c(v, extra), collapse = " & "), " \\\\"))
    }
  }
  writeLines(c("\\begin{table}[htbp]", "\\centering", sprintf("\\caption{%s}", CAPTION), sprintf("\\label{%s}", LABEL),
               "\\footnotesize", sprintf("\\setlength{\\tabcolsep}{%s}", if (SIDE) "4pt" else "3pt"),
               sprintf("\\begin{tabular}{l%s}", strrep("c", nc - 1)), "\\toprule", head, "\\midrule", body,
               "\\bottomrule", "\\end{tabular}", "\\par\\smallskip",
               sprintf("\\begin{minipage}{\\linewidth}\\footnotesize\\textit{Notes:} %s\\end{minipage}", table_notes()),
               "\\end{table}"), file)
  invisible(file)
}

# Every rate in the table, a row per (size or power, setting, S, effect), with its Monte Carlo
# standard error
table_csv <- function(file) {
  out <- list()
  for (bl in BLOCKS) {
    for (j in seq_len(nrow(ROWS_TAB))) for (S in S_VALUES) for (e in EFFECTS) {
      rt   <- ROWS_TAB[j, ]
      rate <- rate_of(rt$test, bl$row, bl$tau, S, e)
      reps <- rate_of(rt$test, bl$row, bl$tau, S, e, "reps")
      out[[length(out) + 1]] <- data.frame(
        block = if (bl$tau == 0) "size" else "power", row = bl$row, tau = bl$tau, test = rt$test, setting = rt$txt,
        S = S, effect = e, rate = rate, mc_se = sqrt(rate * (1 - rate) / reps),
        failed = rate_of(rt$test, bl$row, bl$tau, S, e, "failed"), reps = reps, E = rt$E, secs_one_core = rt$secs,
        stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, out)
  pv  <- V[match(out$test, V$id), PAR]
  rownames(pv) <- NULL
  out <- cbind(out, pv)
  write.csv(out, file, row.names = FALSE)
  invisible(out)
}


## ---- 6. Run ----------------------------------------------------------------------------------

write_table_tex(file.path(RUN_DIR, paste0(STEM, ".tex")))
CSV <- table_csv(file.path(RUN_DIR, paste0(STEM, ".csv")))

# The table in the console: size, then power
for (b in seq_along(BLOCKS)) {
  bl <- BLOCKS[[b]]
  P  <- data.frame(setting = ROWS_TAB$txt, stringsAsFactors = FALSE)
  for (S in S_VALUES) for (e in EFFECTS) {
    P[[sprintf("n%d.%s", as.integer(S), e)]] <- vapply(ROWS_TAB$test, function(tn) fmt_rate(rate_of(tn, bl$row, bl$tau, S, e)), "")
  }
  if (b == 1) {
    P$E_x1000 <- ifelse(is.finite(ROWS_TAB$E), sprintf("%.2f", 1e3 * ROWS_TAB$E), "")
    if (SHOW_SECS) P$secs <- ifelse(is.finite(ROWS_TAB$secs), sprintf("%.2f", ROWS_TAB$secs), "")
  }
  message(gsub("[$\\\\]", "", bl$title))
  print(P, row.names = FALSE)
}

# For the text: largest size and smallest power of each setting over every design and n
size <- CSV[CSV$tau == 0, , drop = FALSE]
pow  <- CSV[CSV$tau > 0, , drop = FALSE]
message("Over every design and n:")
print(data.frame(setting   = ROWS_TAB$txt,
                 max_size  = vapply(ROWS_TAB$test, function(tn) suppressWarnings(max(size$rate[size$test == tn], na.rm = TRUE)), 0),
                 min_power = vapply(ROWS_TAB$test, function(tn) suppressWarnings(min(pow$rate[pow$test == tn], na.rm = TRUE)), 0),
                 secs      = ROWS_TAB$secs, row.names = NULL), digits = 3, row.names = FALSE)
message("Table written to ", file.path(RUN_DIR, paste0(STEM, ".tex")))