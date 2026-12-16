## r_values.R -- MPFR values (krecord_mpfr.R) for every point of crosscheck/r/points.csv.
##
## Run from the repository root:
##   Rscript crosscheck/r/r_values.R [PART NPARTS]
## With PART and NPARTS the unique point specifications are split round-robin and only part
## PART (1-based) is evaluated, so that the work can run in a few processes; the output is
## crosscheck/r/r_values_partPART.csv (crosscheck/r/r_values_part1.csv without arguments).
## Each value is computed to a target of PREC = 256 bits with the two-precision error
## control of kr_adaptive; the value is written with 70 significant digits.

args <- commandArgs(trailingOnly = TRUE)
PART <- if (length(args) >= 2) as.integer(args[1]) else 1L
NPARTS <- if (length(args) >= 2) as.integer(args[2]) else 1L
PREC <- 256L

source("crosscheck/r/krecord_mpfr.R")
P <- read.csv("crosscheck/r/points.csv", colClasses = "character")

dbl <- function(x) if (nzchar(x)) kr_dbl(x) else NULL
tval <- function(t) if (startsWith(t, "sqrt(")) sqrt(mpfr(substr(t, 6, nchar(t) - 1), 1024)) else t

evalR <- function(p) {
  q <- p$quantity
  n <- dbl(p$n); m <- dbl(p$m); k <- dbl(p$k); l <- dbl(p$l); s <- dbl(p$s)
  Pa <- if (nzchar(p$parent)) kr_parent(p$parent) else NULL
  t <- tval(p$t)
  d <- if (!is.null(n) && !is.null(m)) .dd(n, m) else NULL
  switch(sub(":.*$", "", q),
    D = kr_D(n, m, s, PREC),
    Dprime = kr_Dprime(n, m, s, PREC),
    Dpast = kr_Dpast(n, m, s, PREC),
    Dpast_prime = kr_Dpast_prime(n, m, s, PREC),
    Dpast0 = kr_Dpast0(n, m, PREC),
    Dkvl = kr_Dkvl(n, k, l, s, PREC),
    Htot = kr_Htot(n, m, PREC),
    hazard = kr_hazard(n, s, PREC),
    rhazard = kr_rhazard(n, s, PREC),
    kappa = kr_kappa(n, m, k, s, PREC),
    s2D = kr_adaptive(function(wp) kr_num(s, wp)^2 * .D_wp(n, m, s, wp), PREC, .guard(s, d, list(n, m))),
    twoterm = {
      cq <- kr_asym_coeffs(n, m, 3L)
      kr_adaptive(function(wp) { S <- kr_num(s, wp); Dv <- .D_wp(n, m, s, wp)
        abs(Dv - (.bigq2mpfr(cq[3], wp) / S^2 + .bigq2mpfr(cq[4], wp) / S^3)) / Dv }, PREC, .guard(s, d, list(n, m)))
    },
    exp_psi = kr_exp_psi(n, PREC),
    bound3_margin = kr_adaptive(function(wp) {
      N <- kr_num(n, wp); M <- kr_num(m, wp); S <- mpfr(p$extra, wp) * exp(digamma(N))
      lgamma(M) - lgamma(N) + (N - M) * log(S) - .htot_wp(N, M, wp) }, PREC, 64L),
    thr51 = kr_adaptive(function(wp) exp(digamma(kr_num(n, wp))) / (kr_num(k, wp) * kr_num(Pa$par[1], wp)), PREC, 32L),
    thr52 = kr_adaptive(function(wp) sqrt(1 - exp(-exp(digamma(kr_num(n, wp))) / kr_num(k, wp))), PREC, 32L),
    s_of_t = kr_s_of_t(Pa, k, t, PREC),
    residual_kl = kr_residual_kl(Pa, n, m, k, t, PREC),
    past_kl = kr_past_kl(Pa, n, m, k, t, PREC),
    k_vs_l_kl = kr_k_vs_l_kl(Pa, n, k, l, t, PREC),
    dHdt = kr_residual_kl_derivative(Pa, n, m, k, t, PREC),
    record_hazard = kr_record_hazard(Pa, n, k, t, PREC),
    record_rhazard = kr_record_rhazard(Pa, n, k, t, PREC),
    loghr_t = kr_adaptive(function(wp) .loghr_wp(n, m, .s_wp(Pa, k, t, wp), wp), PREC, 64L),
    logrhr_t = kr_adaptive(function(wp) .logrhr_wp(n, m, .s_wp(Pa, k, t, wp), wp), PREC, 64L),
    bound3_t = kr_adaptive(function(wp) { N <- kr_num(n, wp); M <- kr_num(m, wp)
      lgamma(M) - lgamma(N) + (N - M) * log(.s_wp(Pa, k, t, wp)) }, PREC, 64L),
    eq46 = kr_eq46(Pa, n, m, k, t, PREC),
    eq42 = kr_eq4x(Pa, n, m, k, t, sub("^.*:", "", q), "4.2", PREC),
    eq44 = kr_eq4x(Pa, n, m, k, t, sub("^.*:", "", q), "4.4", PREC),
    thm22 = kr_thm22(Pa, n, m, k, t, sub("^.*:", "", q), PREC),
    stop("unknown quantity ", q))
}

key <- apply(P[, c("quantity", "n", "m", "k", "l", "s", "parent", "t", "extra")], 1, paste, collapse = "|")
ukeys <- unique(key)
mine <- ukeys[seq_along(ukeys) %% NPARTS == (PART %% NPARTS)]
out <- vector("list", length(mine))
t_start <- proc.time()[["elapsed"]]
for (i in seq_along(mine)) {
  p <- P[match(mine[i], key), ]
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    v <- evalR(p)
    list(val = kr_fmt(v, 70), err = attr(v, "rel_err_est") %||% NA_real_, wp = attr(v, "wp") %||% NA_integer_, st = "ok")
  }, error = function(e) list(val = "", err = NA_real_, wp = NA_integer_, st = paste("error:", conditionMessage(e))))
  out[[i]] <- data.frame(key = mine[i], r_value = res$val, r_rel_err_est = res$err, r_wp = res$wp,
                         r_status = res$st, r_seconds = round(proc.time()[["elapsed"]] - t0, 3),
                         stringsAsFactors = FALSE)
  if (i %% 25 == 0) {
    msg <- sprintf("part %d: %d/%d  %.0fs\n", PART, i, length(mine), proc.time()[["elapsed"]] - t_start)
    cat(msg); flush.console()
    if (nzchar(pf <- Sys.getenv("KR_PROGRESS"))) cat(msg, file = pf, append = TRUE)
  }
  if (length(ls(.ig_cache)) > 4000) kr_clear_cache()
}
R <- do.call(rbind, out)
R <- merge(data.frame(id = P$id, key = key, stringsAsFactors = FALSE), R, by = "key")
R <- R[order(R$id), c("id", "r_value", "r_rel_err_est", "r_wp", "r_status", "r_seconds")]
f <- sprintf("crosscheck/r/r_values_part%d.csv", PART)
con <- file(f, "wb"); write.csv(R, con, row.names = FALSE, eol = "\n"); close(con)
cat(sprintf("wrote %s: %d points (%d unique specifications) in %.0f s; errors: %d\n", f, nrow(R), length(mine),
            proc.time()[["elapsed"]] - t_start, sum(R$r_status != "ok")))
