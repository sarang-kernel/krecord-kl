## selftest.R -- internal checks of krecord_mpfr.R that do not involve the Python library.
##
## Run from the repository root:  Rscript crosscheck/r/selftest.R
## Writes crosscheck/r/selftest.csv (one row per check, with value, reference, relative
## difference, tolerance and pass flag). Exit status 1 if any check fails.
##
##  T1  Gamma(a, s) from the series / continued fraction against MPFR's own incomplete gamma
##      (mpfr_gamma_inc through Rmpfr::igamma), at arguments where that routine is fast.
##  T2  J_n(s) for integer n against the exact recurrence
##        J_1 = e^-s ln s + E_1(s),   J_{n+1} = s^n e^-s ln s + n J_n + Gamma(n, s)
##      (integration by parts), with E_1 from MPFR.
##  T3  D' in the two algebraically equal forms of docs/theory.md section 4.
##  T4  D', D'', Dbar' and dH/dt against central differences of D, D', Dbar and H at
##      high precision (step 2^-90 s; truncation error O(2^-180)).
##  T5  asymptotic coefficients: c_2 = d^2/2 and c_3 = d^2 (n - 3) - d^3/3 exactly; the (2, 1)
##      coefficients 1/2, -4/3, 13/4, -46/5 (docs/theory.md section 4); the series against D
##      at s = 10^6 and 10^8.
##  T6  limits: D(10^-60) -> H_tot, Dbar(10^-60) -> ln(n/m) + m/n - 1, Dbar(5000) -> H_tot.
##  T7  the decomposition (4.6) at three t for two parents.
##  T8  Proposition B and Corollary D on a grid: D strictly decreasing, D' < 0 and
##      D <= rho - 1 - ln rho (rho = h_m/h_n) at every grid point.
##  T9  k versus l with n = 1: the value r - 1 - ln r for every s.

source("crosscheck/r/krecord_mpfr.R")
PREC <- 256L
res <- list()
rec <- function(test, detail, value, ref, tol, pass = NULL) {
  rd <- if (is.null(ref)) NA_real_ else kr_reldiff(value, ref)
  if (is.null(pass)) pass <- isTRUE(rd <= tol)
  res[[length(res) + 1L]] <<- data.frame(test = test, detail = detail,
    value = if (inherits(value, "mpfr")) kr_fmt(value, 25) else as.character(value),
    reference = if (is.null(ref)) "" else if (inherits(ref, "mpfr")) kr_fmt(ref, 25) else as.character(ref),
    rel_diff = rd, tol = tol, pass = pass, stringsAsFactors = FALSE)
}
E1f <- function(x) if (exists("E1", mode = "function")) E1(x) else -Ei(-x)

## T1
for (p in list(c(3, 0.7), c(0.5, 2.5), c(10, 30), c(2.5, 1e-5), c(100, 90), c(20, 150), c(1000, 1100),
               c(2, 500), c(1, 1000), c(3, 100), c(2.5, 30), c(0.5, 20))) {
  G <- exp(kr_ig(p[1], p[2], 300)$lnG)
  ref <- igamma(mpfr(p[1], 400), mpfr(p[2], 400))
  rec("T1 Gamma(a,s) vs mpfr_gamma_inc", sprintf("a=%g s=%g (%s)", p[1], p[2], kr_ig(p[1], p[2], 300)$method), G, ref, 1e-85)
}
## T2
for (s in c(1e-6, 0.3, 2, 7.5, 40, 300, 2000)) {
  w <- 420; S <- mpfr(s, w)
  J <- exp(-S) * log(S) + E1f(S); G <- exp(-S)            # J_1, Gamma(1, s)
  for (nn in 1:6) {
    if (nn %in% c(1, 3, 6)) {
      I <- kr_ig(nn, s, 300)
      rec("T2 J_n(s) vs integer recurrence", sprintf("n=%d s=%g (%s)", nn, s, I$method), exp(I$lnG) * I$mu, J, 1e-80)
    }
    J <- S^nn * exp(-S) * log(S) + nn * J + G               # J_{n+1}
    G <- nn * G + S^nn * exp(-S)                            # Gamma(n+1, s)
  }
}
## T3
for (p in list(c(3, 1, 0.5), c(2, 5, 3), c(3, 1, 1e4), c(2.0001, 2, 0.5), c(10, 3, 150), c(1, 100, 2), c(5, 4.999, 1e6))) {
  a <- kr_Dprime(p[1], p[2], p[3], PREC); b <- kr_Dprime_alt(p[1], p[2], p[3], PREC)
  rec("T3 D' closed form vs h_n[D - (r-1-ln r)]", sprintf("(n,m,s)=(%g,%g,%g)", p[1], p[2], p[3]), a, b, 1e-70)
}
## T4
cdiff <- function(f, x, w = 700) { X <- mpfr(x, w); h <- X * mpfr(2, w)^-90; (f(X + h, w) - f(X - h, w)) / (2 * h) }
for (p in list(c(3, 1, 0.5), c(2, 5, 3), c(3, 1, 200), c(0.5, 20, 1e-3), c(2.0001, 2, 5))) {
  nn <- p[1]; mm <- p[2]
  rec("T4 D' vs central difference of D", sprintf("(n,m,s)=(%g,%g,%g)", nn, mm, p[3]),
      kr_Dprime(nn, mm, p[3], PREC), cdiff(function(x, w) .D_wp(nn, mm, x, w), p[3]), 1e-45)
  rec("T4 D'' vs central difference of D'", sprintf("(n,m,s)=(%g,%g,%g)", nn, mm, p[3]),
      kr_Dpp(nn, mm, p[3], PREC), cdiff(function(x, w) .Dp_wp(nn, mm, x, w), p[3]), 1e-45)
  rec("T4 Dbar' vs central difference of Dbar", sprintf("(n,m,s)=(%g,%g,%g)", nn, mm, p[3]),
      kr_Dpast_prime(nn, mm, p[3], PREC), cdiff(function(x, w) .Dpast_wp(nn, mm, x, w), p[3]), 1e-45)
}
for (pp in list(list("weibull:2", "0.7"), list("finite:2,3", "1.4"), list("power:2", "0.5"))) {
  Pa <- kr_parent(pp[[1]])
  rec("T4 dH/dt vs central difference of H(t)", sprintf("%s (3,1,2) t=%s", pp[[1]], pp[[2]]),
      kr_residual_kl_derivative(Pa, 3, 1, 2, pp[[2]], PREC),
      cdiff(function(x, w) .D_wp(3, 1, .s_wp(Pa, 2, x, w), w), mpfr(pp[[2]], 700)), 1e-45)
}
## T5
for (p in list(c(2, 1), c(3, 1), c(1, 3), c(2, 5), c(10, 3), c(0.5, 20), c(2.0001, 2))) {
  cq <- kr_asym_coeffs(p[1], p[2], 12L)
  n <- as.bigq(p[1]); d <- n - as.bigq(p[2])
  ok <- cq[1] == 0 && cq[2] == 0 && cq[3] == d^2 / 2 && cq[4] == d^2 * (n - 3) - d^3 / 3
  rec("T5 c0 = c1 = 0, c2 = d^2/2, c3 = d^2(n-3) - d^3/3 (exact)", sprintf("(n,m)=(%g,%g)", p[1], p[2]),
      paste(as.character(cq[3]), as.character(cq[4])), NULL, 0, pass = ok)
}
cq <- kr_asym_coeffs(2, 1, 12L)
rec("T5 (2,1) coefficients c2..c5", "theory.md: 1/2, -4/3, 13/4, -46/5",
    paste(as.character(cq[3:6]), collapse = ", "), NULL, 0,
    pass = all(cq[3:6] == as.bigq(c(1, -4, 13, -46), c(2, 3, 4, 5))))
for (p in list(c(3, 1, 1e6), c(2, 5, 1e6), c(10, 3, 1e8), c(5, 4.999, 1e8))) {
  cq <- kr_asym_coeffs(p[1], p[2], 12L)
  Dv <- kr_D(p[1], p[2], p[3], PREC)
  ## truncation error of the asymptotic series: of the order of the last kept term (x 100)
  tol <- max(1e-70, 100 * asNumeric(abs(.bigq2mpfr(cq[13], PREC)) / mpfr(p[3], PREC)^12 / Dv))
  rec("T5 series sum_{j<=12} c_j s^-j vs D (tol: 100 x last term)", sprintf("(n,m,s)=(%g,%g,%g)", p[1], p[2], p[3]),
      kr_asym_D(cq, p[3], PREC), Dv, tol)
}
## T6
for (p in list(c(3, 1), c(2, 5), c(0.5, 3), c(20, 10))) {
  rec("T6 D(1e-60) vs H_tot", sprintf("(n,m)=(%g,%g)", p[1], p[2]), kr_D(p[1], p[2], 1e-60, PREC), kr_Htot(p[1], p[2], PREC), 1e-25)
  rec("T6 Dbar(1e-60) vs ln(n/m)+m/n-1", sprintf("(n,m)=(%g,%g)", p[1], p[2]), kr_Dpast(p[1], p[2], 1e-60, PREC), kr_Dpast0(p[1], p[2], PREC), 1e-25)
  rec("T6 Dbar(5000) vs H_tot", sprintf("(n,m)=(%g,%g)", p[1], p[2]), kr_Dpast(p[1], p[2], 5000, PREC), kr_Htot(p[1], p[2], PREC), 1e-70)
}
## T7
for (pp in c("exp:1.5", "power:2")) for (t in c("0.2", "0.6", "0.9")) {
  rec("T7 (4.6) right side vs H_tot", sprintf("%s (3,1,2) t=%s", pp, t), kr_eq46(kr_parent(pp), 3, 1, 2, t, PREC), kr_Htot(3, 1, PREC), 1e-70)
}
## T8
sg <- 10^seq(-4, 4, length.out = 33)
for (p in list(c(2, 1), c(3, 1), c(1, 3), c(2, 5), c(10, 3), c(3, 2))) {
  Dv <- lapply(sg, function(s) kr_D(p[1], p[2], s, 128L))
  Dp <- vapply(sg, function(s) asNumeric(kr_Dprime(p[1], p[2], s, 128L)), 0)
  cD <- lapply(sg, function(s) kr_corollaryD(p[1], p[2], s, 128L))
  dec <- all(vapply(seq_len(length(sg) - 1), function(i) Dv[[i + 1]] < Dv[[i]], TRUE))
  cor <- all(vapply(seq_along(sg), function(i) Dv[[i]] <= cD[[i]], TRUE))
  rec("T8 D strictly decreasing, D' < 0, D <= rho-1-ln rho (33 s in [1e-4, 1e4])", sprintf("(n,m)=(%g,%g)", p[1], p[2]),
      sprintf("decreasing=%s max D'=%.3e CorD=%s", dec, max(Dp), cor), NULL, 0, pass = dec && all(Dp < 0) && cor)
}
## T9
for (s in c(1e-8, 0.5, 30, 1e5)) {
  rec("T9 D_kvl(1, k=2, l=5, s) = r - 1 - ln r", sprintf("s=%g", s), kr_Dkvl(1, 2, 5, s, PREC),
      kr_adaptive(function(wp) { r <- mpfr(5, wp) / 2; r - 1 - log(r) }, PREC), 1e-70)
}

R <- do.call(rbind, res)
con <- file("crosscheck/r/selftest.csv", "wb"); write.csv(R, con, row.names = FALSE, eol = "\n"); close(con)
cat(sprintf("selftest: %d checks, %d failed\n", nrow(R), sum(!R$pass)))
if (any(!R$pass)) { print(R[!R$pass, c("test", "detail", "rel_diff", "tol")]); quit(status = 1) }
