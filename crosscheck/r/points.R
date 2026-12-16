## points.R -- builds crosscheck/r/points.csv, the list of points evaluated by both
## python_values.py (the library, float and mp) and r_values.R (MPFR).
##
## Three sets:
##   key           the reference values named in the cross-verification task
##   verification  every deterministic numeric field of results/verification_results.csv
##                 that is a function of the implemented quantities, with its printed string
##   sample        a seeded stratified sample of the (function, orders, s) points of
##                 results/calibration/ (grid, near-diagonal and large orders, extended cases)
##
## Run from the repository root:  Rscript crosscheck/r/points.R
## Number formats: n, m, k, l, s and parent parameters are written as decimal strings and
## read by both evaluators as the nearest binary double; t is an exact decimal (both mp
## backends read it as a decimal string). t may be "sqrt(x)" (check C7).

OUT <- "crosscheck/r/points.csv"
SEED <- 20261201L
`%||%` <- function(a, b) if (is.null(a)) b else a

rows <- list()
add <- function(set, quantity, n = NA, m = NA, k = NA, l = NA, s = NA, parent = "", t = "",
                extra = "", regime = "", check = "", csv_line = NA, field = "", printed = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    set = set, regime = regime, quantity = quantity,
    n = as.character(n), m = as.character(m), k = as.character(k), l = as.character(l),
    s = as.character(s), parent = parent, t = t, extra = extra,
    check = check, csv_line = csv_line, field = field, printed = printed, stringsAsFactors = FALSE)
}

## ------------------------------------------------------------------ key values
add("key", "residual_kl", 3, 1, 2, parent = "exp:1.5", t = "0.7", regime = "key",
    printed = "0.2146304054363382513020238457212441919838", field = "library mp (task)")
add("key", "Htot", 3, 1, regime = "key", printed = "1.15242148964", field = "H_tot(3,1)")
add("key", "Htot", 2, 1, regime = "key", printed = "0.4227843351", field = "H_tot(2,1) = 1 - Euler gamma")
add("key", "thm22:eq25_printed", 3, 1, 2, parent = "weibull:2", t = "0.7", regime = "key",
    printed = "4.229774557", field = "(2.5) as printed")
add("key", "thm22:eq25_restored", 3, 1, 2, parent = "weibull:2", t = "0.7", regime = "key",
    printed = "1.815336706", field = "(2.5) bracket restored")
add("key", "thm22:d2H", 3, 1, 2, parent = "weibull:2", t = "0.7", regime = "key",
    printed = "1.815336706", field = "H'' (true second derivative)")
add("key", "kappa", 3, 2, 1, s = "1e-07", regime = "key", printed = "2296373.846",
    field = "condition number (3,2,1), s = 1e-7")

## ------------------------------------------------------------------ verification rows
V <- read.csv("results/verification_results.csv", colClasses = "character", check.names = FALSE)
V$csv_line <- seq_len(nrow(V)) + 1L                      # line number in the file (header = 1)

parent_spec <- function(p) {
  p <- sub("\\s*\\[.*\\]$", "", trimws(p))
  if (grepl("^exponential\\(a=|^exp\\(a=", p)) return(paste0("exp:", sub(".*a=([0-9.]+)\\).*", "\\1", p)))
  if (grepl("^finite-range", p)) return(sub("finite-range\\(a=([0-9.]+),b=([0-9.]+)\\).*", "finite:\\1,\\2", p))
  if (grepl("^weibull\\(c=", p)) return(paste0("weibull:", sub(".*c=([0-9.]+)\\).*", "\\1", p)))
  if (grepl("^f\\(x\\)=2x|^2x", p)) return("power:2")
  NA_character_
}
## split "PARENT,n=..,m=..,..." into the parent spec and named parameters
parse_params <- function(x) {
  x <- sub("\\s*;.*$", "", x)
  par <- list()
  for (nm in c("n", "m", "k", "l", "t", "s")) {
    mm <- regmatches(x, regexec(paste0("(^|,)", nm, "=([^,;]+)"), x))[[1]]
    if (length(mm)) par[[nm]] <- trimws(mm[3])
  }
  head <- sub(",(n|m|k|l|t|s)=.*$", "", x)
  head <- sub("^(n|m|k|l|t|s)=.*$", "", head)
  par$parent <- if (nzchar(head)) parent_spec(head) else NA_character_
  par
}
numtok <- "[-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?"
lastnum <- function(x) { z <- regmatches(x, gregexpr(numtok, x, perl = TRUE))[[1]]; z[length(z)] }
after <- function(x, key) {           # number following "key" in x
  mm <- regmatches(x, regexec(paste0(key, "\\s*(", numtok, ")"), x, perl = TRUE))[[1]]
  if (length(mm)) mm[2] else NA_character_
}
listvals <- function(x) regmatches(x, gregexpr("'[^']*'", x))[[1]] |> gsub(pattern = "'", replacement = "")

not_covered <- list()
nc <- function(r, why) not_covered[[length(not_covered) + 1L]] <<-
  data.frame(check = r$check, csv_line = r$csv_line, paper_item = r$paper_item, params = r$params,
             reason = why, stringsAsFactors = FALSE)

for (i in seq_len(nrow(V))) {
  r <- V[i, ]; ck <- r$check; it <- r$paper_item; p <- parse_params(r$params)
  A <- function(q, printed, field, ...) {
    a <- list(...)
    args <- modifyList(list(n = p$n %||% NA, m = p$m %||% NA, k = p$k %||% NA, l = p$l %||% NA,
                            s = p$s %||% NA, parent = p$parent %||% "", t = p$t %||% ""), a)
    if (is.na(args$parent)) args$parent <- ""
    do.call(add, c(list(set = "verification", quantity = q, regime = paste0("verification ", ck),
                        check = ck, csv_line = r$csv_line, field = field, printed = printed), args))
  }
  if (ck == "C1") { nc(r, "simulation (Kolmogorov-Smirnov p-values), not deterministic"); next }
  if (ck == "C2") {
    A("residual_kl", r$paper_value, "paper_value"); A("residual_kl", r$direct_value, "direct_value")
    A("residual_kl", after(r$note, "psi\\(s\\)="), "note psi(s)"); next }
  if (ck == "C3") {
    rd <- if (grepl("partial", r$params)) "partial" else if (grepl("conditional", r$params)) "conditional" else
          if (grepl("scale s", r$params)) "scale" else "rate"
    A(paste0("eq42:", rd), after(r$paper_value, "\\(4\\.2\\):"), "paper_value (4.2)")
    A(paste0("eq44:", rd), after(r$paper_value, "\\(4\\.4\\):"), "paper_value (4.4)")
    A("residual_kl", r$direct_value, "direct_value"); next }
  if (ck == "C4") {
    if (grepl("at t=0", it)) { A("Dkvl", r$paper_value, "paper_value", s = "0"); A("Dkvl", r$direct_value, "direct_value", s = "0") }
    else { A("k_vs_l_kl", r$paper_value, "paper_value"); A("k_vs_l_kl", r$direct_value, "direct_value") }
    next }
  if (ck == "C5") {
    nmk <- list(n = "3", m = "1", k = "2")              # all C5 rows use (3, 1, 2), docs/verification.md
    if (grepl("^H' identity", it)) {
      do.call(A, c(list("thm22:first", r$paper_value, "paper_value"), nmk))
      do.call(A, c(list("dHdt", r$direct_value, "direct_value"), nmk))
    } else if (grepl("^c\\(t\\) as printed", it)) {
      do.call(A, c(list("thm22:c_printed", r$paper_value, "paper_value"), nmk))
      do.call(A, c(list("thm22:c", r$direct_value, "direct_value"), nmk))
      do.call(A, c(list("thm22:c", after(r$note, "Gu\\(n,s\\) ="), "note true c"), nmk))
      do.call(A, c(list("thm22:c_ratio", after(r$note, "paper/true ="), "note printed/true"), nmk))
    } else if (grepl("bracket restored", it)) {
      do.call(A, c(list("thm22:eq25_restored", r$paper_value, "paper_value"), nmk))
      do.call(A, c(list("thm22:d2H", r$direct_value, "direct_value"), nmk))
    } else if (grepl("^f\\(t,y\\)", it)) {
      do.call(A, c(list("thm22:f_printed", r$paper_value, "paper_value"), nmk))
      do.call(A, c(list("thm22:dlam_m", r$direct_value, "direct_value"), nmk))
      do.call(A, c(list("thm22:f_corrected", lastnum(r$note), "note corrected f"), nmk))
    } else if (grepl("depends on F", it)) {
      lv <- listvals(r$direct_value)
      A("thm22:c", lv[2], "direct_value exponential(1.5)", parent = "exp:1.5")
      A("thm22:c", lv[4], "direct_value weibull(2)", parent = "weibull:2")
    }
    next }
  if (ck == "C6") {
    if (grepl("^monotonicity of H", it)) {
      A("D", after(r$direct_value, "psi\\(0\\.001\\)="), "direct_value D(0.001)", s = "0.001")
      A("D", after(r$direct_value, "psi\\(100\\)="), "direct_value D(100)", s = "100")
      A("Htot", after(r$note, "\\|\\|Gamma\\(m\\)\\)="), "note H_tot")
      A("s2D", after(r$note, "at s=100:"), "note s^2 D(100)", s = "100")
      A("s2D", after(r$note, "at s=1000:"), "note s^2 D(1000)", s = "1000")
      A("twoterm", after(r$note, "rel\\. error at s=1000:"), "note two-term rel. error", s = "1000")
    } else if (grepl("inverting", it)) nc(r, "error of the library's own root-finding run (method-specific)")
    else nc(r, "aggregate count over an internal grid (no single value)")
    next }
  if (ck == "C7") {
    tt <- sub(".*t=([0-9.]+).*", "\\1", r$params)
    A("residual_kl", r$paper_value, "paper_value X ~ Exp(1) at sqrt(t)", n = "3", m = "1", k = "2", parent = "exp:1", t = paste0("sqrt(", tt, ")"))
    A("residual_kl", r$direct_value, "direct_value Y = X^2 at t", n = "3", m = "1", k = "2", parent = "weibull:0.5", t = tt)
    next }
  if (ck == "C8") {
    if (grepl("^Property 3", it)) {
      nn <- as.integer(strsplit(sub(".*=\\(([0-9,]+)\\).*", "\\1", r$params), ",")[[1]])
      A("residual_kl", after(r$paper_value, "H\\(n1/n3\\)="), "paper_value H(n1/n3)", n = nn[1], m = nn[3])
      A("residual_kl", after(r$direct_value, "H\\(n2/n3\\)="), "direct_value H(n2/n3)", n = nn[2], m = nn[3])
    } else { lv <- listvals(r$direct_value)
      for (j in seq_along(lv)) A("record_hazard", lv[j], paste0("direct_value lambda_", j), n = j) }
    next }
  if (ck == "C9") { A("loghr_t", lastnum(r$paper_value), "paper_value ln(lambda_n/lambda_m)")
    A("residual_kl", r$direct_value, "direct_value H"); next }
  if (ck == "C10") { A("logrhr_t", lastnum(r$paper_value), "paper_value ln(r_n/r_m)")
    A("past_kl", r$direct_value, "direct_value Hbar"); next }
  if (ck == "C11") {
    nmk <- list(n = "3", m = "1", k = "2")
    if (grepl("^\\(4\\.6\\)", it)) {
      do.call(A, c(list("eq46", r$paper_value, "paper_value (4.6) right side"), nmk))
      do.call(A, c(list("Htot", r$direct_value, "direct_value H_tot"), nmk))
    } else { A("Htot", r$paper_value, "paper_value"); A("Htot", r$direct_value, "direct_value") }
    next }
  if (ck == "C12") {
    if (grepl("^Bound 3", it)) { A("bound3_t", lastnum(r$paper_value), "paper_value ln(f_n/f_m)"); A("Htot", r$direct_value, "direct_value H_tot") }
    else { A("loghr_t", lastnum(r$paper_value), "paper_value claimed bound"); A("residual_kl", r$direct_value, "direct_value H") }
    next }
  if (ck == "C13") {
    A("Dkvl", r$paper_value, "paper_value ln(k/l) + l/k - 1", n = "1", s = "0", t = "", parent = "")
    tv <- strsplit(sub(".*t=", "", r$params), "/")[[1]]; lv <- listvals(r$direct_value)
    for (j in seq_along(tv)) A("k_vs_l_kl", lv[j], paste0("direct_value t=", tv[j]), n = "1", t = tv[j])
    next }
  if (ck == "C14") {
    if (grepl("5\\.1 second", it)) {
      A("Htot", after(r$direct_value, "KL="), "direct_value H_tot")
      A("thr51", after(r$direct_value, "t >"), "direct_value threshold e^psi(n)/(ka)")
    } else if (grepl("5\\.2 second", it)) A("thr52", after(r$direct_value, "t <"), "direct_value threshold")
    else { A("loghr_t", lastnum(r$paper_value), "paper_value ln(t/(1+t))"); A("residual_kl", r$direct_value, "direct_value H") }
    next }
  if (ck == "C15") { A("past_kl", r$paper_value, "paper_value"); A("past_kl", r$direct_value, "direct_value"); next }
  if (ck == "C16") {
    A("exp_psi", after(r$paper_value, "s\\*="), "paper_value s* = e^psi(n)")
    A("bound3_margin", sub(".*0\\.99 s\\*: (True|False).*", "\\1", r$direct_value), "direct_value holds at 0.99 s*", extra = "0.99")
    A("bound3_margin", sub(".*1\\.01 s\\*: (True|False).*", "\\1", r$direct_value), "direct_value holds at 1.01 s*", extra = "1.01")
    next }
  if (ck == "C17") { nc(r, "maximum difference over 24 internal cases (no single value)"); next }
  if (ck == "C18") { lv <- listvals(r$direct_value)
    for (j in seq_along(lv)) A("record_rhazard", lv[j], paste0("direct_value r_", j), n = j); next }
  if (ck == "C19") { A("D", r$paper_value, "paper_value"); A("D", r$direct_value, "direct_value")
    A("twoterm", lastnum(r$note), "note two-term rel. error"); next }
  if (ck == "C20") { A("D", r$direct_value, "direct_value")
    nc(r, "paper_value and note: output of a double-precision method (only the reference value is covered)"); next }
  if (ck == "C21") {
    s <- sub("s=", "", r$params)
    A("D", after(r$direct_value, "D_31="), "direct_value D_31", n = "3", m = "1", s = s)
    A("D", after(r$direct_value, "D_21="), "direct_value D_21", n = "2", m = "1", s = s)
    next }
  if (ck == "C22") {
    A("Dpast0", after(r$paper_value, "lim0="), "paper_value limit at 0")
    A("Htot", after(r$paper_value, "H_tot="), "paper_value H_tot")
    A("Dpast", after(r$direct_value, "Hpast\\(1e-8\\)="), "direct_value Hbar(1e-8)", s = "1e-8")
    A("Dpast", after(r$direct_value, "Hpast\\(80\\)="), "direct_value Hbar(80)", s = "80")
    next }
  if (ck == "C23") { A("Dprime", r$direct_value, "direct_value"); next }
  if (ck == "C24") {
    if (grepl("closed form", it)) { A("D", r$direct_value, "direct_value (library float)")
      nc(r, "paper_value and note: plain closed form in double precision (method-specific rounding)") }
    else nc(r, "aggregate accuracy summary over the calibration grid (covered by the sample set instead)")
    next }
  nc(r, "no rule")
}

## ------------------------------------------------------------------ calibration sample
set.seed(SEED)
G <- read.csv("results/calibration/calibration_grid.csv", colClasses = "character", check.names = FALSE)
names(G)[1] <- "fn"
fmap <- c(D = "D", D_prime = "Dprime", D_past = "Dpast", D_past_prime = "Dpast_prime", D_kvl = "Dkvl",
          gamma_hazard = "hazard", gamma_reverse_hazard = "rhazard")
take <- c(D = 24, D_prime = 24, D_past = 24, D_past_prime = 24, D_kvl = 24, gamma_hazard = 12, gamma_reverse_hazard = 12)
for (f in names(take)) {
  X <- G[G$fn == f, ]
  idx <- sort(sample(nrow(X), take[[f]]))
  for (j in idx) {
    x <- X[j, ]
    if (f == "D_kvl") { kl <- regmatches(x$m, regexec("k=([0-9.]+),l=([0-9.]+)", x$m))[[1]]
      add("sample", "Dkvl", x$n, NA, kl[2], kl[3], x$s, regime = "grid", field = f) }
    else if (f %in% c("gamma_hazard", "gamma_reverse_hazard")) add("sample", fmap[[f]], x$n, s = x$s, regime = "grid", field = f)
    else add("sample", fmap[[f]], x$n, x$m, s = x$s, regime = "grid", field = f)
  }
}
N <- read.csv("results/calibration/near_diagonal_and_large_orders.csv", colClasses = "character")
for (j in sort(sample(nrow(N), 45))) {
  x <- N[j, ]
  reg <- if (max(as.numeric(x$n), as.numeric(x$m)) > 60) "large orders" else "near-diagonal"
  add("sample", "D", x$n, x$m, s = x$s, regime = reg, field = "D")
  add("sample", "Dprime", x$n, x$m, s = x$s, regime = reg, field = "D_prime")
}
E <- read.csv("results/calibration/extended_cases.csv", colClasses = "character", check.names = FALSE)
names(E)[2] <- "fn"
emap <- c(D = "D", D_prime = "Dprime", D_past = "Dpast", D_past_prime = "Dpast_prime", D_kvl = "Dkvl", total_kl = "Htot")
force <- function(X) {               # rows that must be in the sample: s = 1e-300 and the largest orders
  big <- vapply(X$args, function(a) max(as.numeric(strsplit(gsub("[() ]", "", a), ",")[[1]])), 0)
  which(X$s == "1e-300" | big >= 1000)
}
for (g in unique(E$group)) {
  X <- E[E$group == g, ]
  f <- force(X); f <- if (length(f) > 6) f[sort(sample(length(f), 6))] else f
  rest <- setdiff(seq_len(nrow(X)), f)
  idx <- sort(unique(c(f, rest[sample(length(rest), min(length(rest), 14 - length(f)))])))
  for (j in idx) {
    x <- X[j, ]; a <- strsplit(gsub("[() ]", "", x$args), ",")[[1]]
    q <- emap[[x$fn]]
    if (q == "Dkvl") add("sample", q, a[1], NA, a[2], a[3], x$s, regime = paste0("extended: ", g), field = x$fn)
    else if (q == "Htot") add("sample", q, a[1], a[2], regime = paste0("extended: ", g), field = x$fn)
    else add("sample", q, a[1], a[2], s = x$s, regime = paste0("extended: ", g), field = x$fn)
  }
}

P <- do.call(rbind, rows)
P$id <- sprintf("P%04d", seq_len(nrow(P)))
P <- P[, c("id", setdiff(names(P), "id"))]
P[is.na(P)] <- ""
P[P == "NA"] <- ""
con <- file(OUT, "wb"); write.csv(P, con, row.names = FALSE, eol = "\n"); close(con)
NC <- do.call(rbind, not_covered)
con <- file("crosscheck/r/verification_not_covered.csv", "wb"); write.csv(NC, con, row.names = FALSE, eol = "\n"); close(con)
cat(sprintf("points.csv: %d points (key %d, verification %d, sample %d); verification rows not covered: %d\n",
            nrow(P), sum(P$set == "key"), sum(P$set == "verification"), sum(P$set == "sample"), nrow(NC)))
