################################################################################
#  tuning_sensitivity_table.R
#
#  The LaTeX table, with complete notes, of the simulation in tuning_sensitivity.R (referee 5,
#  comments 3(iii) and 3(iv)). Run that script first: this one only reads what it saved in its
#  OUT_DIR (results_tuning.rds; timing.csv for the run times, if any) and writes there
#    tuning_sensitivity_table.tex   the table. Rows: the defaults first, then the other combinations
#                                   of J0 and n_x, then the other settings, each group under its own
#                                   heading. Columns: size, then power, at each n, then 10^3 E and
#                                   seconds. Each distribution of H gets a panel, in EFFECT_ORDER
#                                   (LAYOUT = "effect"); or size and power each get one, with the
#                                   distributions of H side by side within each n (LAYOUT = "block").
#                                   Panels whose rate columns would not fit across the page
#                                   (MAX_RATE_COLS) are split further. Several panels go in separate
#                                   tables (PANEL_FLOATS), as two panels of 16 rows and their notes
#                                   do not fit on an A4 page.
#    tuning_sensitivity_table.csv   every rate in the table, with its Monte Carlo standard error, the
#                                   share of meta-samples in which the test could not be computed,
#                                   and the share of the critical value due to sqrt(n) E
#  The notes are written from the run's settings (the CFG saved with the results), so they describe
#  what was run. If the run has not finished, the table shows the values of S done so far, with a
#  warning. Settings may change s_n = sncoeff * n^(-1/3); results of runs from before s_n could vary
#  are read as sncoeff = 1. Seconds come from timing.csv if it exists, else from the run's own
#  timings (RUN_SECS). The run's E(L, delta) is checked against the closed form of its bound.
#
#  Uses only base R.
################################################################################

rm(list = ls())

## ---- 0. Settings -------------------------------------------------------------------------

ROOT    <- "C:/Users/sfaridani6/Documents/GitHub/When_is_p_hacking_detectable"  #"C:/Users/stefa/OneDrive/Documents/GitHub/When_is_p_hacking_detectable"
QUICK   <- FALSE                            # TRUE: the QUICK run of tuning_sensitivity.R
RUN_DIR <- file.path(ROOT, "simulations", "tuning_sensitivity")   # its OUT_DIR
if (QUICK) RUN_DIR <- paste0(RUN_DIR, "_quick")

STEM          <- "tuning_sensitivity_table"   # STEM.tex and STEM.csv, written in RUN_DIR
LABEL         <- "tab:tuning_sensitivity"
CAPTION       <- "Sensitivity of the projection test to its tuning parameters"
LAYOUT        <- "effect"   # "effect": a panel per distribution of H, with size and power side by side;
# "block": a panel per block (size, power), with the distributions of H
#          side by side within each n
EFFECT_ORDER  <- c("hPi", "h1", "h2")   # order of the distributions of H: the first leads (LABEL, full
# notes); any others in the run follow in its order
MAX_RATE_COLS <- 9          # most rate columns side by side in a panel; beyond, panels are split
RUN_SECS      <- TRUE       # without timing.csv, take Sec. from the run's own timings (FALSE: no Sec.)
SHOW_E_SHARE  <- FALSE      # TRUE: a column, in each panel, with the share of the critical value due to
# sqrt(n) E in the size column at the largest n (LAYOUT = "effect" only)
PANEL_FLOATS  <- "separate" # with several panels: "separate", a table per panel (the first keeps LABEL and
# the full notes, the others refer to it); "continued", one table continued
# across floats (needs \usepackage{caption} for \ContinuedFloat); "single",
# one float with every panel (too long for a page with two panels of 16 rows)
MAX_LINES     <- 32         # body lines of a float beyond which it may not fit on a page with its notes

# Labels and bibliography keys of the paper that the notes cite through \ref, \citet and \citeauthor
REF  <- c(defaults = "rem:defaults",                 # remark listing the defaults: add \label{rem:defaults} to it
          grid     = "lem:max_grid_approx_error",    # lemma bounding the grid error E(L, delta)
          sym      = "rem:symmetrization",           # remark on symmetrizing the t-statistics
          shift    = "rem:shifting",                 # remark on shifting them by 1.96
          fig2     = "fig:reproduction_kudrin2",     # replication of Kudrin's Fig. 2
          fig3     = "fig:reproduction_kudrin3")     # replication of Kudrin's Fig. 3
CITE <- c(kudrin = "kudrinjmp24", ekw = "Elliott")


## ---- 1. Results of tuning_sensitivity.R ----------------------------------------------------

fmt_int     <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_int_tex <- function(x) gsub(",", "{,}", fmt_int(x), fixed = TRUE)
fmt_num     <- function(x) format(x, scientific = FALSE, trim = TRUE)
fmt_rate    <- function(x) if (!is.finite(x)) "--" else sub("^0\\.", ".", sprintf("%.3f", x))
set_tex     <- function(x) paste0("\\{", paste(fmt_int_tex(x), collapse = ", "), "\\}")
join_or     <- function(x) if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])
lcfirst     <- function(x) paste0(tolower(substr(x, 1, 1)), substr(x, 2, nchar(x)))
# x rounded up to one significant digit, in LaTeX
sci_up      <- function(x) {
  e <- floor(log10(x))
  m <- ceiling(x / 10^e - 1e-9)
  if (m >= 10) {
    m <- 1
    e <- e + 1
  }
  if (e >= -2) sprintf("$%s$", fmt_num(m * 10^e)) else sprintf("$%d \\times 10^{%d}$", as.integer(m), as.integer(e))
}

RUN_FILE <- file.path(RUN_DIR, "results_tuning.rds")
if (!file.exists(RUN_FILE)) stop("Not found: ", RUN_FILE, ". Run tuning_sensitivity.R first.")
RUN <- readRDS(RUN_FILE)
stopifnot(is.list(RUN), all(c("res", "settings", "CFG") %in% names(RUN)))
RES <- RUN$res          # rejection rates: a row per S, row, panel, tau and test
V   <- RUN$settings     # the projection-test settings, with E(L, delta)
CFG <- RUN$CFG          # the run's settings, from which the notes are written

TIME_FILE <- file.path(RUN_DIR, "timing.csv")
TIMING    <- if (file.exists(TIME_FILE)) read.csv(TIME_FILE, stringsAsFactors = FALSE) else NULL

PAR <- c("J", "J0", "p_weight", "L", "numgrid", "shift", "sncoeff")
stopifnot(all(c("S", "row", "panel", "tau", "reps", "test", "rate", "failed") %in% names(RES)),
          all(c("id", "group", "E", setdiff(PAR, "sncoeff")) %in% names(V)), !is.null(CFG$proj_default),
          LAYOUT %in% c("effect", "block"), PANEL_FLOATS %in% c("separate", "continued", "single"))
# Runs from before s_n could vary have no sncoeff: their s_n is n^(-1/3)
if (!"sncoeff" %in% names(V)) V$sncoeff <- 1
if (is.null(CFG$proj_default$sncoeff)) CFG$proj_default$sncoeff <- 1
if (!is.null(TIMING)) stopifnot(all(c("S", "test", "secs") %in% names(TIMING)))

S_VALUES <- sort(unique(RES$S))
EFFECTS  <- intersect(CFG$panels, unique(RES$panel))
EFFECTS  <- c(intersect(EFFECT_ORDER, EFFECTS), setdiff(EFFECTS, EFFECT_ORDER))   # in EFFECT_ORDER
if (length(EFFECTS) == 0) stop("No results for the distributions of H in CFG$panels.")
if (length(setdiff(CFG$S_values, S_VALUES)) > 0) {
  warning("The run has not finished: no results yet for S = ", paste(setdiff(CFG$S_values, S_VALUES), collapse = ", "),
          ". The table shows S = ", paste(S_VALUES, collapse = ", "), ".")
}
HALF <- qnorm(0.975) * sqrt(CFG$alpha * (1 - CFG$alpha) / min(RES$reps))   # half the 95% Monte Carlo band at alpha

# The run's E(L, delta) against the closed form of its bound. With k = 1 / (2 pi sqrt(3)),
#   int phi(t) phi(t - L)^2 dt = k exp(-L^2 / 3),
#   int phi(t) (phi(t - a) - phi(t - b))^2 dt = k (exp(-a^2/3) + exp(-b^2/3) - 2 exp(-(a^2 + b^2 - (a + b)^2/3)/2)),
# and the grid term is largest at the midpoints of the grid, the points farthest from it.
E_closed_form <- function(L, nx) {
  k  <- 1 / (2 * pi * sqrt(3))
  g2 <- function(a, b) k * (exp(-a^2 / 3) + exp(-b^2 / 3) - 2 * exp(-(a^2 + b^2 - (a + b)^2 / 3) / 2))
  x  <- seq(-L, L, length.out = nx)
  y  <- (x[-1] + x[-nx]) / 2
  sqrt(k * exp(-L^2 / 3)) + sqrt(max(g2(x[-nx], y), g2(x[-1], y)))
}
V$E_closed <- mapply(E_closed_form, V$L, V$numgrid)
grid_key   <- paste(V$L, V$numgrid)
low        <- which(V$E < (1 - 0.005) * V$E_closed & !duplicated(grid_key))
if (length(low) > 0) {
  warning(sprintf(paste0("The run's E(L, delta) is below the closed form of its bound by up to %.1f%% (10^3 E, run vs ",
                         "closed form: %s). The critical values used the run's E, which the table reports; ",
                         "compute_epsilons() could use E_closed_form() of this script."),
                  max(100 * (1 - V$E[low] / V$E_closed[low])),
                  paste(sprintf("L = %s, n_x = %s: %.3f vs %.3f", fmt_num(V$L[low]), fmt_int(V$numgrid[low]),
                                1e3 * V$E[low], 1e3 * V$E_closed[low]), collapse = "; ")), call. = FALSE)
}


## ---- 2. Rows of the table: the settings and their labels ------------------------------------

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
if (!all(EFFECTS %in% names(EFFECT_TEX))) stop("No label for H in EFFECT_TEX: ", paste(setdiff(EFFECTS, names(EFFECT_TEX)), collapse = ", "))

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

# Seconds per meta-sample of each setting: from timing.csv, a separate run that timed each setting
# with nothing else running, if it exists; else from the simulation itself, which timed every setting
# on every meta-sample (the median over the meta-samples of each cell, then over the cells at each n)
SECS_SOURCE <- if (!is.null(TIMING)) "timing" else if (RUN_SECS && "secs" %in% names(RES)) "run" else "none"
secs_by_S <- function(tn) {
  x <- switch(SECS_SOURCE,
              timing = TIMING[TIMING$test == tn & TIMING$S %in% S_VALUES, c("S", "secs"), drop = FALSE],
              run    = RES[RES$test == tn & RES$S %in% S_VALUES & RES$panel %in% EFFECTS, c("S", "secs"), drop = FALSE],
              NULL)
  if (is.null(x)) return(numeric(0))
  x <- x[is.finite(x$secs), , drop = FALSE]
  if (nrow(x) == 0) return(numeric(0))
  c(tapply(x$secs, x$S, stats::median))
}
secs_of <- function(tn) {
  x <- secs_by_S(tn)
  if (length(x) == 0) NA_real_ else stats::median(x)
}
ROWS_TAB$secs <- vapply(ROWS_TAB$test, secs_of, 0)
SHOW_SECS     <- any(is.finite(ROWS_TAB$secs))
if (SHOW_SECS && SECS_SOURCE == "run") message("Sec. is taken from the run's own timings (no ", TIME_FILE, ").")

# Largest relative difference, in percent, between the seconds of a setting at two values of n
secs_spread <- function() {
  if (!SHOW_SECS || length(S_VALUES) < 2) return(NA_real_)
  d <- vapply(V$id, function(id) {
    x <- secs_by_S(id)
    if (length(x) < 2 || any(!is.finite(x)) || min(x) <= 0) NA_real_ else 100 * (max(x) / min(x) - 1)
  }, 0)
  if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE)
}


## ---- 3. Columns and panels ------------------------------------------------------------------
## Column blocks: size, then power at each tau > 0 for each p-hacking method. Within a panel the
## columns nest the block (outermost), n, and the distribution of H (innermost). Every panel lists
## every row and has the same columns, except for the distribution of H (LAYOUT = "effect") or the
## block (LAYOUT = "block") that it shows.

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
nB <- length(BLOCKS)
nS <- length(S_VALUES)
nE <- length(EFFECTS)
stopifnot(nB > 0)

one_panel <- function(b, e) list(b = b, e = e, title = NULL)
if (LAYOUT == "effect") {
  PANELS <- if (nB * nS <= MAX_RATE_COLS) {
    lapply(EFFECTS, function(e) one_panel(seq_len(nB), e))
  } else {
    unlist(lapply(EFFECTS, function(e) lapply(seq_len(nB), function(b) one_panel(b, e))), recursive = FALSE)
  }
} else {
  PANELS <- if (nB * nS * nE <= MAX_RATE_COLS) {
    list(one_panel(seq_len(nB), EFFECTS))
  } else if (nS * nE <= MAX_RATE_COLS) {
    lapply(seq_len(nB), function(b) one_panel(b, EFFECTS))
  } else {
    unlist(lapply(seq_len(nB), function(b) lapply(EFFECTS, function(e) one_panel(b, e))), recursive = FALSE)
  }
}
# Each panel is named by the distribution of H and the block that it alone shows (the name titles the
# panel, or captions its table); its key ends the labels of separate tables
for (p in seq_along(PANELS)) {
  pn <- PANELS[[p]]
  e  <- if (length(pn$e) == 1 && nE > 1) pn$e
  b  <- if (length(pn$b) == 1 && nB > 1) pn$b
  nm <- c(if (!is.null(e)) EFFECT_TEX[[e]], if (!is.null(b)) BLOCKS[[b]]$title)
  if (length(nm) == 2) nm[2] <- lcfirst(nm[2])
  PANELS[[p]]$name  <- paste(nm, collapse = ", ")
  PANELS[[p]]$key   <- if (length(nm) > 0) paste(c(e, if (!is.null(b)) paste0("b", b)), collapse = "_") else tolower(LETTERS[p])
  PANELS[[p]]$title <- if (length(PANELS) > 1) sprintf("%s. %s", LETTERS[p], PANELS[[p]]$name)
}

# Table floats: one with every panel, or one per panel
FLOATS      <- if (length(PANELS) == 1 || PANEL_FLOATS == "single") list(seq_along(PANELS)) else as.list(seq_along(PANELS))
SEPARATE    <- PANEL_FLOATS == "separate" && length(FLOATS) > 1      # tables with their own numbers
PANEL_REFS  <- !SEPARATE && length(PANELS) > 1                       # panels titled A, B, ... and cited so
float_label <- function(f) {
  if (f == 1) return(LABEL)
  if (SEPARATE) paste0(LABEL, "_", PANELS[[FLOATS[[f]][1]]]$key) else NULL
}

panel_cols <- function(pn) {
  out <- list()
  for (b in pn$b) for (S in S_VALUES) for (e in pn$e) out[[length(out) + 1]] <- list(b = b, S = S, e = e)
  out
}
N_COLS <- vapply(PANELS, function(pn) length(panel_cols(pn)), 0)
stopifnot(all(N_COLS == N_COLS[1]))

# The panels that show only distribution e, or only block b (for the notes)
panels_of_effect <- function(e) {
  if (!PANEL_REFS) return(integer(0))
  which(vapply(PANELS, function(pn) length(pn$e) == 1 && pn$e == e, logical(1)))
}
panels_of_block <- function(b) {
  if (!PANEL_REFS) return(integer(0))
  which(vapply(PANELS, function(pn) length(pn$b) == 1 && pn$b == b, logical(1)))
}
panel_ref <- function(idx) {
  if (length(idx) == 0) return(NULL)
  if (length(idx) == 1) return(sprintf("panel~%s", LETTERS[idx]))
  if (length(idx) == 2) return(sprintf("panels~%s and~%s", LETTERS[idx[1]], LETTERS[idx[2]]))
  sprintf("panels~%s--%s", LETTERS[min(idx)], LETTERS[max(idx)])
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

# The share of the critical value due to sqrt(n) E, in the size column at the largest n
SHOW_SHARE <- SHOW_E_SHARE && "E_share" %in% names(RES) && any(abs(RES$tau) < 1e-9) &&
  all(vapply(PANELS, function(pn) length(pn$e) == 1, logical(1)))
if (SHOW_E_SHARE && !SHOW_SHARE) {
  message("SHOW_E_SHARE needs one distribution of H per panel (LAYOUT = \"effect\"), size columns, and a run that ",
          "saved E_share; the column is left out.")
}
share_of <- function(test, effect) {
  if (!test %in% V$id) return(NA_real_)
  rate_of(test, "honest", 0, max(S_VALUES), effect, "E_share")
}

EXTRAS  <- c("$10^3\\mathcal{E}$", if (SHOW_SECS) "Sec.", if (SHOW_SHARE) "Share (\\%)")
N_LINES <- vapply(FLOATS, function(fl) {
  length(fl) * (nrow(ROWS_TAB) + length(unique(setdiff(ROWS_TAB$group, "default")))) + if (PANEL_REFS) length(fl) else 0
}, 0)
if (any(N_LINES > MAX_LINES)) {
  warning("A table body has ", max(N_LINES), " lines; with its notes it may not fit on one page",
          if (PANEL_FLOATS == "single" && length(PANELS) > 1) " (PANEL_FLOATS = \"separate\" gives each panel its table)" else "",
          ".")
}


## ---- 4. Notes ------------------------------------------------------------------------------
## Written from the run's settings: the design, how a meta-sample is drawn for size and for power,
## the defaults, what each group of rows changes, the columns, and the Monte Carlo precision.

# Notes of the table float that holds panels fl. short: a later separate table, which refers to the
# first; others: the later separate tables, which the first names; ab: 10^3 E and Sec. in panel A only
table_notes <- function(fl = seq_along(PANELS), short = FALSE, others = integer(0), ab = FALSE) {
  d    <- CFG$proj_default
  R    <- min(RES$reps)
  a    <- CFG$alpha
  effs <- unique(unlist(lapply(PANELS[fl], function(pn) pn$e)))
  
  # The distributions of H, each with the panels that show it
  detail <- c(h1 = "", h2 = "",
              hPi = sprintf("gamma; shape %s, %s %s", fmt_num(CFG$gamma_shape),
                            if (identical(CFG$gamma_param, "rate")) "rate" else "scale", fmt_num(CFG$gamma_second)))
  eff_desc <- function(e) {
    parts <- c(if (nzchar(detail[[e]])) detail[[e]], panel_ref(panels_of_effect(e)))
    if (length(parts) == 0) EFFECT_TEX[[e]] else sprintf("%s (%s)", EFFECT_TEX[[e]], paste(parts, collapse = "; "))
  }
  eff <- vapply(effs, eff_desc, "")
  # What panel p alone shows: its distribution of H and its block
  panel_desc <- function(p) {
    pn <- PANELS[[p]]
    paste(c(if (length(pn$e) == 1 && nE > 1) eff_desc(pn$e),
            if (length(pn$b) == 1 && nB > 1) lcfirst(BLOCKS[[pn$b]]$title)), collapse = ", ")
  }
  
  # Sizes above the Monte Carlo band, among the size columns of this float
  has_size   <- any(vapply(PANELS[fl], function(pn) any(vapply(pn$b, function(b) BLOCKS[[b]]$tau == 0, logical(1))),
                           logical(1)))
  size_rates <- RES$rate[abs(RES$tau) < 1e-9 & RES$test %in% ROWS_TAB$test & RES$S %in% S_VALUES & RES$panel %in% effs]
  bold <- if (!has_size) "" else if (any(size_rates > a + HALF, na.rm = TRUE)) {
    sprintf("Bold: size above %.4f, the top of the 95\\%% Monte Carlo band around %s\\%%.", a + HALF, fmt_num(100 * a))
  } else {
    sprintf("No size exceeds %.4f, the top of the 95\\%% Monte Carlo band around %s\\%%.", a + HALF, fmt_num(100 * a))
  }
  if (short) return(paste0(sprintf("As in Table~\\ref{%s}, for %s. ", LABEL, panel_desc(fl[1])), bold))
  see <- paste(vapply(others, function(g) sprintf("Table~\\ref{%s} shows the same for %s. ", float_label(g),
                                                  panel_desc(FLOATS[[g]][1])), ""), collapse = "")
  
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
    ref   <- if (LAYOUT == "block") panel_ref(panels_of_block(b)) else NULL
    where <- if (is.null(ref)) "" else sprintf(" (%s)", ref)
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
  rows <- paste0(if (PANEL_REFS) "Rows of each panel" else "Rows", ": the first uses the defaults",
                 if (length(parts) > 0) paste0("; ", paste(parts, collapse = "; ")) else "", ". ")
  
  # J0 against J: the largest weight that the truncation at J drops, over the settings in the table
  Vt     <- V[V$id %in% ROWS_TAB$test, , drop = FALSE]
  dropw  <- max((1 / Vt$p_weight)^pmax(0, Vt$J + 1 - Vt$J0))
  j_note <- paste0("With these weights $J_0$ is the number of basis functions at full weight and $J$ only truncates ",
                   "the sum", if (dropw < 0.01) sprintf("; in every row, the weights it drops are below %s", sci_up(dropw)) else "",
                   ". ")
  
  e_note <- sprintf(paste0("$10^3\\mathcal{E}$: the grid error $\\mathcal{E}(L, \\delta)$ of Lemma~\\ref{%s}, times 1,000; ",
                           "the critical value includes $\\sqrt{n}\\,\\mathcal{E}$. "), REF[["grid"]])
  spread  <- secs_spread()
  spr_txt <- if (is.finite(spread)) sprintf(" (at most %d\\%% apart)", as.integer(ceiling(spread))) else ""
  s_note  <- if (!SHOW_SECS) "" else if (SECS_SOURCE == "timing") {
    reps_t <- if (!is.null(CFG$time_reps)) CFG$time_reps else if ("reps" %in% names(TIMING)) max(TIMING$reps, na.rm = TRUE) else NA
    sprintf(paste0("Sec.: seconds per meta-sample on one core, nothing else running: the median over %s meta-samples ",
                   "(%s, %s, $\\tau = 1$) at each $n$, then over $n$%s. "),
            if (is.finite(reps_t)) fmt_int(reps_t) else "the", ROW_SHORT[[CFG$rows[length(CFG$rows)]]],
            EFFECT_TEX[[CFG$panels[1]]], spr_txt)
  } else {
    sprintf(paste0("Sec.: seconds per meta-sample (%s) on one core, timed within the simulation, %s: the median over ",
                   "the meta-samples of each cell, then over the cells at each $n$, then over $n$%s. "),
            if (identical(CFG$proj_mode, "warp")) "one bootstrap draw" else paste(fmt_int(CFG$proj_boots), "bootstrap draws"),
            if (isTRUE(CFG$n_cores > 1)) sprintf("with %d meta-samples running at once", as.integer(CFG$n_cores)) else
              "one meta-sample at a time",
            spr_txt)
  }
  sh_note <- if (SHOW_SHARE) {
    sprintf(paste0("Share: the percentage of the critical value (the bootstrap quantile plus $\\sqrt{n}\\,\\mathcal{E}$) ",
                   "that is $\\sqrt{n}\\,\\mathcal{E}$, in the size column at $n = %s$; medians over meta-samples. "),
            fmt_int_tex(max(S_VALUES)))
  } else ""
  set_cols <- c("$10^3\\mathcal{E}$", if (SHOW_SECS) "Sec.")
  ab_note  <- if (ab) {
    sprintf("%s %s only on the setting and %s shown in panel~A. ", paste(set_cols, collapse = " and "),
            if (length(set_cols) > 1) "depend" else "depends", if (length(set_cols) > 1) "are" else "is")
  } else ""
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
         dgp, see, meta, proj, rows, j_note, e_note, s_note, sh_note, ab_note, bench, mc, bold, warp, fail)
}


## ---- 5. The table ----------------------------------------------------------------------------

# Label of value `val` of nesting level v ("b": block, "S": n, "e": distribution of H); `inner` for
# the last header row
level_label <- function(v, val, inner) {
  if (v == "b") return(BLOCKS[[val]]$title)
  if (v == "S") return(if (inner) fmt_int(val) else sprintf("$n = %s$", fmt_int_tex(val)))
  EFFECT_TEX[[val]]
}

# Header rows of a panel's columns: a row per nesting level that varies, the outer ones as
# \multicolumn spans with \cmidrule, the innermost in the row that starts with "Setting"
table_head <- function(cols, extras) {
  lev  <- c("b", "S", "e")
  vals <- function(v) vapply(cols, function(cc) as.character(cc[[v]]), "")
  vary <- lev[vapply(lev, function(v) length(unique(vals(v))) > 1, logical(1))]
  if (length(vary) == 0) vary <- "S"
  head <- character(0)
  for (i in seq_len(length(vary) - 1)) {
    key  <- do.call(paste, c(lapply(vary[seq_len(i)], vals), sep = "|"))
    r    <- rle(key)
    last <- cumsum(r$lengths)
    frst <- last - r$lengths + 1L
    labs <- vapply(frst, function(k) level_label(vary[i], cols[[k]][[vary[i]]], FALSE), "")
    head <- c(head,
              paste0(" & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", as.integer(r$lengths), labs), collapse = " & "),
                     strrep(" &", length(extras)), " \\\\"),
              paste(sprintf("\\cmidrule(lr){%d-%d}", as.integer(1 + frst), as.integer(1 + last)), collapse = " "))
  }
  inner <- vary[length(vary)]
  labs  <- vapply(cols, function(cc) level_label(inner, cc[[inner]], TRUE), "")
  c(head, paste0(if (inner == "S") "Setting \\hfill $n$" else "Setting", " & ", paste(c(labs, extras), collapse = " & "),
                 " \\\\"))
}

# One table float, holding panels FLOATS[[f]]
float_tex <- function(f) {
  fl    <- FLOATS[[f]]
  a     <- CFG$alpha
  cols1 <- panel_cols(PANELS[[fl[1]]])
  nc    <- 1 + length(cols1) + length(EXTRAS)
  body  <- character(0)
  for (k in seq_along(fl)) {
    pn   <- PANELS[[fl[k]]]
    cols <- panel_cols(pn)
    if (k > 1) body <- c(body, "\\midrule")
    if (PANEL_REFS) body <- c(body, sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", nc, pn$title))
    for (j in seq_len(nrow(ROWS_TAB))) {
      rt <- ROWS_TAB[j, ]
      if (rt$group != "default" && (j == 1 || rt$group != ROWS_TAB$group[j - 1])) {
        body <- c(body, "\\addlinespace", sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", nc, HEADING[[rt$group]]))
      }
      v <- vapply(cols, function(cc) {
        bl <- BLOCKS[[cc$b]]
        x  <- rate_of(rt$test, bl$row, bl$tau, cc$S, cc$e)
        s  <- fmt_rate(x)
        if (bl$tau == 0 && is.finite(x) && x > a + HALF) s <- paste0("\\textbf{", s, "}")
        s
      }, "")
      # 10^3 E and Sec. depend only on the setting: the float's first panel; the share depends on H too
      ex <- c(if (k == 1 && is.finite(rt$E)) sprintf("%.2f", 1e3 * rt$E) else "",
              if (SHOW_SECS) {
                if (k > 1) "" else if (is.finite(rt$secs)) sprintf("%.2f", rt$secs) else "--"
              },
              if (SHOW_SHARE) {
                x <- share_of(rt$test, pn$e)
                if (is.finite(x)) sprintf("%.0f", 100 * x) else ""
              })
      label <- if (rt$group == "default") rt$tex else paste0("\\quad ", rt$tex)
      body  <- c(body, paste0(label, " & ", paste(c(v, ex), collapse = " & "), " \\\\"))
    }
  }
  # Notes: in full under the only or first table, or under the last part of a continued one
  notes <- switch(PANEL_FLOATS,
                  separate  = if (f == 1) table_notes(fl, others = seq_along(FLOATS)[-1], ab = length(fl) > 1) else
                    table_notes(fl, short = TRUE),
                  continued = if (f == length(FLOATS)) table_notes() else NULL,
                  single    = table_notes(fl, ab = length(fl) > 1))
  cap <- if (SEPARATE) paste0(CAPTION, ", ", PANELS[[fl[1]]]$name) else if (f > 1) paste(CAPTION, "(continued)") else CAPTION
  lab <- float_label(f)
  c("\\begin{table}[htbp]", if (f > 1 && !SEPARATE) "\\ContinuedFloat", "\\centering", sprintf("\\caption{%s}", cap),
    if (!is.null(lab)) sprintf("\\label{%s}", lab), "\\footnotesize",
    sprintf("\\setlength{\\tabcolsep}{%s}", if (nc - 1 <= 9) "4pt" else "3pt"),
    sprintf("\\begin{tabular}{l%s}", strrep("c", nc - 1)), "\\toprule", table_head(cols1, EXTRAS), "\\midrule", body,
    "\\bottomrule", "\\end{tabular}",
    if (!is.null(notes)) c("\\par\\smallskip",
                           sprintf("\\begin{minipage}{\\linewidth}\\footnotesize\\textit{Notes:} %s\\end{minipage}", notes)),
    "\\end{table}")
}

write_table_tex <- function(file) {
  writeLines(unlist(lapply(seq_along(FLOATS), function(f) c(if (f > 1) "", float_tex(f)))), file)
  invisible(file)
}

# Every rate in the table, a row per (size or power, setting, S, effect), with its Monte Carlo
# standard error and the run's diagnostics of the critical value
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
        failed = rate_of(rt$test, bl$row, bl$tau, S, e, "failed"), reps = reps,
        E_share = rate_of(rt$test, bl$row, bl$tau, S, e, "E_share"),
        crit_boot = rate_of(rt$test, bl$row, bl$tau, S, e, "crit_boot"),
        sqrt_n_E = rate_of(rt$test, bl$row, bl$tau, S, e, "sqrt_n_E"),
        E = rt$E, E_closed = V$E_closed[match(rt$test, V$id)], secs_one_core = rt$secs,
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

# The table in the console: each block, with a column per n and distribution of H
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

# For the text: the sizes above the Monte Carlo band (bold in the table)
over <- CSV[CSV$block == "size" & is.finite(CSV$rate) & CSV$rate > CFG$alpha + HALF,
            c("setting", "effect", "S", "rate", "mc_se"), drop = FALSE]
if (nrow(over) > 0) {
  message(sprintf("Size above %.4f (bold in the table):", CFG$alpha + HALF))
  print(over, row.names = FALSE, digits = 3)
} else {
  message(sprintf("No size above %.4f.", CFG$alpha + HALF))
}

# For the text: the share of the critical value due to sqrt(n) E in the size columns, which explains
# the conservative settings (small J0, coarse or narrow grids) and why size falls with n
if (any(is.finite(CSV$E_share))) {
  sz  <- CSV[CSV$block == "size", , drop = FALSE]
  ids <- ROWS_TAB$test[ROWS_TAB$test %in% V$id]
  W   <- data.frame(setting = ROWS_TAB$txt[ROWS_TAB$test %in% V$id], stringsAsFactors = FALSE)
  for (e in EFFECTS) for (S in S_VALUES) {
    W[[sprintf("%s.n%d", e, as.integer(S))]] <- vapply(ids, function(tn) {
      x <- sz$E_share[sz$test == tn & sz$effect == e & sz$S == S]
      if (length(x) == 0 || !is.finite(x[1])) "" else sprintf("%.2f", x[1])
    }, "")
  }
  message("Share of the critical value due to sqrt(n) E (size columns):")
  print(W, row.names = FALSE)
}

# For the text: largest size and smallest power of each setting over every design and n
size <- CSV[CSV$tau == 0, , drop = FALSE]
pow  <- CSV[CSV$tau > 0, , drop = FALSE]
message("Over every design and n:")
print(data.frame(setting   = ROWS_TAB$txt,
                 max_size  = vapply(ROWS_TAB$test, function(tn) suppressWarnings(max(size$rate[size$test == tn], na.rm = TRUE)), 0),
                 min_power = vapply(ROWS_TAB$test, function(tn) suppressWarnings(min(pow$rate[pow$test == tn], na.rm = TRUE)), 0),
                 secs      = ROWS_TAB$secs, row.names = NULL), digits = 3, row.names = FALSE)
message(if (length(FLOATS) > 1) "Tables" else "Table", " written to ", file.path(RUN_DIR, paste0(STEM, ".tex")),
        "; labels: ", paste(unlist(lapply(seq_along(FLOATS), float_label)), collapse = ", "))