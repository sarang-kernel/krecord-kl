## krecord_mpfr.R
##
## Independent arbitrary-precision evaluation, in R with MPFR (package Rmpfr),
## of the gamma-scale quantities of the residual Kullback-Leibler measure of
## k-record values. Every formula is taken from docs/theory.md (section numbers
## below refer to it); no code of the Python library is translated.
##
##   Gamma(a, s) = int_s^inf u^(a-1) e^-u du          gamma(a, s) = Gamma(a) - Gamma(a, s)
##   J_a(s)      = int_s^inf u^(a-1) e^-u ln u du     L_a(s)      = int_0^s u^(a-1) e^-u ln u du
##   D_{n,m}(s)  = ln[Gamma(m,s)/Gamma(n,s)] + (n-m) J_n(s)/Gamma(n,s)            (Prop. A)
##   Dbar(s)     = ln[gamma(m,s)/gamma(n,s)] + (n-m) L_n(s)/gamma(n,s)            (2(d))
##   D_kvl(s)    = ln[Gamma(n,rs)/Gamma(n,s)] - n ln r + (r-1) Gamma(n+1,s)/Gamma(n,s), r = l/k  (2(c))
##   H_tot       = ln Gamma(m) - ln Gamma(n) + (n-m) psi(n)                        (2(b))
##   h_a(s) = s^(a-1) e^-s / Gamma(a,s),   rho_a(s) = s^(a-1) e^-s / gamma(a,s)
##
## Numerical method (section "Method" of REPORT.md):
##  * gamma(a, s) and L_a(s) by the positive-term series
##      gamma(a,s) = s^a e^-s sum_j t_j,     t_j = s^j / (a (a+1) ... (a+j)),
##      L_a(s)     = ln(s) gamma(a,s) - s^a e^-s sum_j t_j H_j,   H_j = sum_{i<=j} 1/(a+i),
##    the second being the term-wise derivative of the first with respect to a;
##    then Gamma = Gamma(a) - gamma and J = Gamma(a) psi(a) - L, with extra bits for
##    the cancellation (used for s <= a + 1, and beyond while Q(a, s) >= 2^-512).
##    The number of terms is chosen in double precision from the log-terms, and the
##    sums are formed with MPFR vector cumprod/cumsum.
##  * Gamma(a, s) by the Legendre continued fraction, with the derivative with
##    respect to a carried through the Wallis recurrence (forward-mode
##    differentiation), giving J_a(s) = Gamma(a,s) (ln s - K'/K) (used beyond).
##  * Every exported quantity is evaluated at two working precisions, p + g and
##    p + g + 64 bits; the guard g is raised until the two agree to 2^-p
##    relative. The returned value carries attribute "rel_err_est" = |v1 - v2|/|v2|,
##    an upper estimate of the error of the less precise evaluation.

suppressPackageStartupMessages({
  library(Rmpfr)
  library(gmp)
})

KR_PREC <- 256L                 # default target precision, bits (about 77 digits)
SERIES_MAX_LOSS <- 512          # the series is used while Gamma = Gamma(a) - gamma cancels by <= 2^512

## ------------------------------------------------------------------ inputs
## A double is taken as that binary double, exactly. A character string is read
## as a decimal number, correctly rounded at the working precision; to read a
## string as the double nearest to it, use kr_dbl().
kr_num <- function(x, wp) {
  if (inherits(x, "mpfr")) return(roundMpfr(x, wp))
  if (is.character(x)) return(mpfr(x, precBits = wp))
  mpfr(x, precBits = wp)
}
## the double nearest to a decimal string (MPFR rounds correctly at 53 bits)
kr_dbl <- function(str) mpfr(str, precBits = 53)

.is_zero <- function(x) mpfrIs0(x)
.l2 <- function(x) {             # log2 |x| as a double, for guard-bit estimates
  x <- asNumeric(abs(x)); if (x == 0) 0 else log2(x)
}

## ------------------------------------------------------------------ incomplete gamma core
.ig_cache <- new.env(hash = TRUE)
.key <- function(...) paste(vapply(list(...), function(z)
  if (inherits(z, "mpfr")) paste0(formatMpfr(z, base = 16), "@", getPrec(z)) else format(z, digits = 17), ""),
  collapse = "|")

## Number of series terms. In double precision, log t_j = j ln s - [lgamma(a+j+1) - lgamma(a)];
## the series is cut at the first N beyond the largest term with
##   log t_N + log H_N + log(tail factor) < log t_max - (wp + 16) ln 2 - log(N + 1),
## where the tail factor bounds sum_{i>N} t_i H_i / (t_N H_N) by a geometric series
## (ratio r = s/(a+N+1) < 1). Error terms of this choice are covered by the
## two-precision check of kr_adaptive.
.series_terms <- function(ad, sd, wp) {
  B <- (wp + 16) * log(2)
  jpk <- max(0, sd - ad)
  cap <- ceiling(jpk + sqrt(2 * (ad + jpk + 1) * (B + 50)) + B + 64)
  j <- 0:cap
  lt <- j * log(sd) - (lgamma(ad + j + 1) - lgamma(ad))
  H <- cumsum(1 / (ad + j))
  lmax <- max(lt)
  r <- sd / (ad + j + 1)
  tailf <- rep(Inf, length(j)); u <- r < 1
  tailf[u] <- -log1p(-r[u]) + log1p(r[u] / ((1 - r[u]) * (ad + j[u]))) + log(1 + 1 / (1 - r[u]))
  ok <- (j > jpk) & (r < 1) & (lt + log(H / H[1]) + tailf < lmax - B - log(j + 1))
  N <- which(ok)[1]
  if (is.na(N)) stop("series term count not found: a=", ad, " s=", sd)
  j[N]
}
## positive-term series for gamma(a, s) and L_a(s), vectorised over the terms:
##   t_0 = 1/a, t_j = t_{j-1} s/(a+j);  H_j = sum_{i<=j} 1/(a+i);  S0 = sum t_j, S1 = sum t_j H_j.
.lower_series <- function(a, s, wp) {
  ad <- asNumeric(a); sd <- asNumeric(s)
  N <- .series_terms(ad, sd, wp)
  w2 <- wp + 8L + as.integer(ceiling(log2(N + 2)))      # rounding of the cumulative product and sums
  a2 <- roundMpfr(a, w2); s2 <- roundMpfr(s, w2)
  aj <- a2 + mpfr(0:N, w2)
  t <- if (N > 0) cumprod(c(1 / a2, s2 / aj[-1])) else 1 / a2
  H <- cumsum(1 / aj)
  list(S0 = roundMpfr(sum(t), wp), S1 = roundMpfr(sum(t * H), wp), iters = N)
}

## Legendre continued fraction K = b0 + a1/(b1 + a2/(b2 + ...)), b_i = s + 2i + 1 - a,
## a_i = -i (i - a), Gamma(a, s) = s^a e^-s / K, with dK/da by the Wallis recurrence
##   A_i = b_i A_{i-1} + a_i A_{i-2},  B_i likewise,  A_{-1} = 1, B_{-1} = 0, A_0 = b_0, B_0 = 1.
## The state is kept as length-2 MPFR vectors X = (A_i, B_i), Y = (A_{i-1}, B_{i-1}) and their
## derivatives with respect to a (b_i' = -1, a_i' = i); MPFR's exponent range makes rescaling
## unnecessary. Convergence of K = A/B and of K' = (A' B - A B')/B^2 is tested every 4 steps.
.upper_cf <- function(a, s, wp, maxit = 20000L) {
  ## the convergents carry rounding noise of a few units in 2^-wp, so convergence is declared
  ## at 2^-(wp - 12); kr_ig calls this with 16 guard bits above its own target precision
  leps <- -(wp - 12)
  Y <- mpfr(c(1, 0), wp); dY <- mpfr(c(0, 0), wp)
  X <- c(s + 1 - a, mpfr(1, wp)); dX <- mpfr(c(-1, 0), wp)
  Kd <- function(X, dX) { K <- X[1] / X[2]; c(K, (dX[1] - K * dX[2]) / X[2]) }
  prev <- Kd(X, dX)
  quiet <- 0L; i <- 0L
  while (i < maxit) {
    for (q in 1:4) {
      i <- i + 1L
      ai <- -i * (i - a); bi <- s + (2 * i + 1) - a
      Xn <- bi * X + ai * Y
      dXn <- (bi * dX + ai * dY) + (i * Y - X)
      Y <- X; dY <- dX; X <- Xn; dX <- dXn
    }
    cur <- Kd(X, dX)
    ## relative changes in log2 (no underflow of the threshold at high precision)
    e <- asNumeric(log2(abs(cur - prev)) - log2(c(abs(cur[1]), abs(cur[2]) + abs(cur[1]))))
    prev <- cur
    quiet <- if (max(e) <= leps) quiet + 1L else 0L
    if (quiet >= 2L) break
  }
  if (i >= maxit) stop("continued fraction did not converge: a=", asNumeric(a), " s=", asNumeric(s))
  list(K = cur[1], dK = cur[2], iters = i)
}

## All four incomplete functions at working precision wp, in log / conditional-mean form:
##   lnG = ln Gamma(a,s), mu = J_a(s)/Gamma(a,s) = E[ln U | U > s],
##   lng = ln gamma(a,s), lam = L_a(s)/gamma(a,s) = E[ln U | U < s],  U ~ Gamma(a, 1).
kr_ig <- function(a, s, wp) {
  key <- .key(a, s, wp)
  if (!is.null(v <- .ig_cache[[key]])) return(v)
  a <- kr_num(a, wp); s <- kr_num(s, wp)
  if (.is_zero(s)) {
    out <- list(lnG = lgamma(a), mu = digamma(a), lng = mpfr(-Inf, wp), lam = mpfr(NaN, wp),
                method = "s=0", iters = 0L)
  } else {
    ad <- asNumeric(a); sd <- asNumeric(s)
    lq <- pgamma(sd, ad, lower.tail = FALSE, log.p = TRUE) / log(2)     # log2 Q(a, s), an estimate
    if (sd <= ad + 1 || -lq <= SERIES_MAX_LOSS) {
      ## series; extra bits for Gamma = Gamma(a) - gamma and J = Gamma(a) psi(a) - L
      xb <- 16L + as.integer(ceiling(max(0, -lq))) +
            as.integer(ceiling(max(0, log2(abs(asNumeric(digamma(mpfr(ad, 64)))) + 1)))) +
            as.integer(ceiling(max(0, log2(abs(log(sd)) + 1))))
      w2 <- wp + xb
      a2 <- roundMpfr(a, w2); s2 <- roundMpfr(s, w2)
      ser <- .lower_series(a2, s2, w2)
      lns <- log(s2)
      lpre <- a2 * lns - s2
      lng <- lpre + log(ser$S0)
      g <- exp(lng)
      L <- lns * g - exp(lpre) * ser$S1
      Ga <- exp(lgamma(a2)); pa <- digamma(a2)
      G <- Ga - g
      J <- Ga * pa - L
      out <- list(lnG = roundMpfr(log(G), wp), mu = roundMpfr(J / G, wp),
                  lng = roundMpfr(lng, wp), lam = roundMpfr(L / g, wp),
                  method = "series", iters = ser$iters)
    } else {
      w2 <- wp + 16L
      a2 <- roundMpfr(a, w2); s2 <- roundMpfr(s, w2)
      cf <- .upper_cf(a2, s2, w2)
      lns <- log(s2)
      lnG <- a2 * lns - s2 - log(cf$K)
      mu <- lns - cf$dK / cf$K
      Ga <- exp(lgamma(a2)); pa <- digamma(a2)
      G <- exp(lnG); J <- G * mu
      g <- Ga - G; L <- Ga * pa - J
      out <- list(lnG = roundMpfr(lnG, wp), mu = roundMpfr(mu, wp),
                  lng = roundMpfr(log(g), wp), lam = roundMpfr(L / g, wp),
                  method = "contfrac", iters = cf$iters)
    }
  }
  assign(key, out, envir = .ig_cache)
  out
}
kr_clear_cache <- function() rm(list = ls(.ig_cache), envir = .ig_cache)

## ------------------------------------------------------------------ adaptive precision
## f(wp) must return an mpfr value computed at working precision wp.
kr_adaptive <- function(f, prec = KR_PREC, guard0 = 32L, max_tries = 6L) {
  g <- as.integer(guard0); rel <- NA_real_
  for (i in seq_len(max_tries)) {
    v1 <- f(prec + g); v2 <- f(prec + g + 64L)
    n1 <- asNumeric(v1); n2 <- asNumeric(v2)
    if (is.na(n2) || is.na(n1)) { g <- 2L * g + 64L; next }
    if (is.infinite(n2) && identical(n1, n2))
      return(structure(roundMpfr(v2, prec), rel_err_est = 0, wp = prec + g + 64L))
    if (.is_zero(v2)) {
      if (.is_zero(v1)) return(structure(roundMpfr(v2, prec), rel_err_est = 0, wp = prec + g + 64L))
      g <- 2L * g + 64L; next
    }
    rel <- asNumeric(abs(v2 - v1) / abs(v2))
    if (rel <= 2^(-prec)) return(structure(roundMpfr(v2, prec), rel_err_est = rel, wp = prec + g + 64L))
    g <- 2L * g + 64L + as.integer(ceiling(max(0, log2(rel) + prec)))
  }
  warning("precision control did not converge; returning the last value")
  structure(roundMpfr(v2, prec), rel_err_est = rel, wp = prec + g + 64L)
}
## a-priori guard bits: scale of s, closeness of the orders, size of the orders
.guard <- function(s = NULL, d = NULL, orders = NULL) {
  g <- 32
  if (!is.null(s)) { sd <- asNumeric(s); if (sd > 0 && is.finite(sd)) g <- g + 2 * ceiling(abs(log2(sd))) }
  if (!is.null(d)) { dd <- abs(asNumeric(d)); if (dd > 0 && dd < 1) g <- g + 2 * ceiling(-log2(dd)) }
  if (!is.null(orders)) g <- g + 2 * ceiling(log2(1 + max(abs(vapply(orders, asNumeric, 0)))))
  as.integer(g)
}
.dd <- function(n, m) kr_num(n, 64) - kr_num(m, 64)

## ------------------------------------------------------------------ fixed-precision kernels
.htot_wp <- function(n, m, wp) { n <- kr_num(n, wp); m <- kr_num(m, wp)
  lgamma(m) - lgamma(n) + (n - m) * digamma(n) }
.D_wp <- function(n, m, s, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  if (.is_zero(s)) return(.htot_wp(n, m, wp))
  In <- kr_ig(n, s, wp); Im <- kr_ig(m, s, wp)
  Im$lnG - In$lnG + (n - m) * In$mu
}
.h_wp <- function(a, s, wp) { a <- kr_num(a, wp); s <- kr_num(s, wp); I <- kr_ig(a, s, wp)
  exp((a - 1) * log(s) - s - I$lnG) }
.rho_wp <- function(a, s, wp) { a <- kr_num(a, wp); s <- kr_num(s, wp); I <- kr_ig(a, s, wp)
  exp((a - 1) * log(s) - s - I$lng) }
## D'(s) = h_n - h_m + d h_n (mu - ln s)      (section 4, derivative formula, step 1)
.Dp_wp <- function(n, m, s, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  In <- kr_ig(n, s, wp)
  hn <- .h_wp(n, s, wp); hm <- .h_wp(m, s, wp)
  hn - hm + (n - m) * hn * (In$mu - log(s))
}
## the second form D' = h_n [D - (r - 1 - ln r)], r = h_m/h_n (used as an internal check)
.Dp_alt_wp <- function(n, m, s, wp) {
  hn <- .h_wp(n, s, wp); hm <- .h_wp(m, s, wp); r <- hm / hn
  hn * (.D_wp(n, m, s, wp) - (r - 1 - log(r)))
}
## D''(s), by differentiating D' with mu' = h_n (mu - ln s), h_a' = h_a [(a-1)/s - 1 + h_a]
.Dpp_wp <- function(n, m, s, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  In <- kr_ig(n, s, wp)
  hn <- .h_wp(n, s, wp); hm <- .h_wp(m, s, wp)
  dhn <- hn * ((n - 1) / s - 1 + hn); dhm <- hm * ((m - 1) / s - 1 + hm)
  w <- In$mu - log(s); dw <- hn * w - 1 / s
  dhn - dhm + (n - m) * (dhn * w + hn * dw)
}
.Dpast_wp <- function(n, m, s, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  In <- kr_ig(n, s, wp); Im <- kr_ig(m, s, wp)
  Im$lng - In$lng + (n - m) * In$lam
}
## Dbar'(s) = rho_m - rho_n + d rho_n (ln s - lam)
.Dpastp_wp <- function(n, m, s, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  In <- kr_ig(n, s, wp)
  rn <- .rho_wp(n, s, wp); rm <- .rho_wp(m, s, wp)
  rm - rn + (n - m) * rn * (log(s) - In$lam)
}
.Dpast0_wp <- function(n, m, wp) { n <- kr_num(n, wp); m <- kr_num(m, wp); log(n / m) + m / n - 1 }
## k versus l: E[U | U > s] = Gamma(n+1,s)/Gamma(n,s) = n + s h_n(s)
.Dkvl_wp <- function(n, k, l, s, wp) {
  n <- kr_num(n, wp); k <- kr_num(k, wp); l <- kr_num(l, wp); s <- kr_num(s, wp)
  r <- l / k
  if (.is_zero(s)) return(n * (r - 1 - log(r)))
  I1 <- kr_ig(n, s, wp); I2 <- kr_ig(n, r * s, wp)
  I2$lnG - I1$lnG - n * log(r) + (r - 1) * (n + s * .h_wp(n, s, wp))
}
.loghr_wp <- function(n, m, s, wp) { n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  (n - m) * log(s) - kr_ig(n, s, wp)$lnG + kr_ig(m, s, wp)$lnG }
.logrhr_wp <- function(n, m, s, wp) { n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
  (n - m) * log(s) - kr_ig(n, s, wp)$lng + kr_ig(m, s, wp)$lng }
## Corollary D: rho - 1 - ln rho with rho = h_m/h_n = exp(-ln(h_n/h_m))
.corD_wp <- function(n, m, s, wp) { x <- -.loghr_wp(n, m, s, wp); exp(x) - 1 - x }

## ------------------------------------------------------------------ exported gamma-scale functions
kr_D <- function(n, m, s, prec = KR_PREC) {
  if (.is_zero(.dd(n, m))) return(structure(mpfr(0, prec), rel_err_est = 0))
  kr_adaptive(function(wp) .D_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)))
}
kr_Dprime <- function(n, m, s, prec = KR_PREC) {
  if (.is_zero(kr_num(s, 64))) {                     # right limit at s = 0 (section 4)
    nn <- asNumeric(n); mm <- asNumeric(m)
    v <- if (nn > 1 && mm > 1) 0 else if (mm == 1 && nn > 1) -1 else -Inf
    return(structure(mpfr(v, prec), rel_err_est = 0))
  }
  kr_adaptive(function(wp) .Dp_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)) + 32L)
}
kr_Dprime_alt <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .Dp_alt_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)) + 32L)
kr_Dpp <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .Dpp_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)) + 48L)
kr_Dpast <- function(n, m, s, prec = KR_PREC) {
  if (.is_zero(kr_num(s, 64))) return(kr_Dpast0(n, m, prec))
  if (is.infinite(asNumeric(s))) return(kr_Htot(n, m, prec))
  kr_adaptive(function(wp) .Dpast_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)))
}
kr_Dpast_prime <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .Dpastp_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)) + 32L)
kr_Dpast0 <- function(n, m, prec = KR_PREC)
  kr_adaptive(function(wp) .Dpast0_wp(n, m, wp), prec, .guard(NULL, .dd(n, m)))
kr_Dkvl <- function(n, k, l, s, prec = KR_PREC) {
  rm1 <- kr_num(l, 128) / kr_num(k, 128) - 1
  kr_adaptive(function(wp) .Dkvl_wp(n, k, l, s, wp), prec, .guard(s, rm1, list(n)))
}
kr_Htot <- function(n, m, prec = KR_PREC)
  kr_adaptive(function(wp) .htot_wp(n, m, wp), prec, .guard(NULL, .dd(n, m), list(n, m)))
kr_hazard <- function(a, s, prec = KR_PREC) kr_adaptive(function(wp) .h_wp(a, s, wp), prec, .guard(s, NULL, list(a)))
kr_rhazard <- function(a, s, prec = KR_PREC) kr_adaptive(function(wp) .rho_wp(a, s, wp), prec, .guard(s, NULL, list(a)))
## right sides of the corrected bounds (section 6): ln(h_n/h_m) (Bound 1), ln(rho_n/rho_m) (Bound 2)
kr_log_hazard_ratio <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .loghr_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)))
kr_log_rhazard_ratio <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .logrhr_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)))
kr_corollaryD <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) .corD_wp(n, m, s, wp), prec, .guard(s, .dd(n, m), list(n, m)))
## Bound 3 right side ln(f_n/f_m) on the gamma scale, and its threshold e^psi(n) (section 6)
kr_bound3_rhs <- function(n, m, s, prec = KR_PREC)
  kr_adaptive(function(wp) { n <- kr_num(n, wp); m <- kr_num(m, wp); s <- kr_num(s, wp)
    lgamma(m) - lgamma(n) + (n - m) * log(s) }, prec, .guard(s, NULL, list(n, m)))
kr_exp_psi <- function(n, prec = KR_PREC) kr_adaptive(function(wp) exp(digamma(kr_num(n, wp))), prec)
## condition number of Corollary C: kappa = h / (k |D'(s)|), h = D(s)        (section 5)
kr_kappa <- function(n, m, k, s, prec = KR_PREC)
  kr_adaptive(function(wp) .D_wp(n, m, s, wp) / (kr_num(k, wp) * abs(.Dp_wp(n, m, s, wp))), prec,
              .guard(s, .dd(n, m), list(n, m)) + 32L)

## ------------------------------------------------------------------ asymptotic coefficients (section 4)
## D ~ sum_j c_j s^-j, by exact rational power-series arithmetic in eps = 1/s:
##   E[V^j] = sum_i C(n-1,i) eps^i (i+j)! / sum_i C(n-1,i) eps^i i!,
##   D = ln E[(1 + eps V)^-d] + d E[ln(1 + eps V)].
## n and m are taken as the exact binary rationals of the given doubles.
.binomq <- function(alpha, i) {           # C(alpha, i) for rational alpha
  r <- as.bigq(1)
  if (i > 0) for (j in 0:(i - 1)) r <- r * (alpha - j) / (j + 1)
  r
}
.ps_zero <- function(K) as.bigq(rep(0L, K + 1))
.ps_mul <- function(a, b, K) {            # truncated product of coefficient vectors (index 1 = eps^0)
  out <- .ps_zero(K)
  for (i in 0:K) { acc <- as.bigq(0)
    for (j in 0:i) acc <- acc + a[j + 1] * b[i - j + 1]
    out[i + 1] <- acc }
  out
}
.ps_inv <- function(a, K) {               # 1/a
  b <- .ps_zero(K); b[1] <- 1 / a[1]
  if (K >= 1) for (k in 1:K) { acc <- as.bigq(0)
    for (i in 1:k) acc <- acc + a[i + 1] * b[k - i + 1]
    b[k + 1] <- -acc / a[1] }
  b
}
.ps_log1 <- function(p, K) {              # ln p, p[1] = 1:  L_k = p_k - (1/k) sum_{i<k} i L_i p_{k-i}
  L <- .ps_zero(K)
  if (K >= 1) for (k in 1:K) { acc <- as.bigq(0)
    if (k > 1) for (i in 1:(k - 1)) acc <- acc + i * L[i + 1] * p[k - i + 1]
    L[k + 1] <- p[k + 1] - acc / k }
  L
}
kr_asym_coeffs <- function(n, m, K = 12L) {
  if (inherits(n, "mpfr")) n <- asNumeric(n)      # exact for the 53-bit inputs of kr_dbl
  if (inherits(m, "mpfr")) m <- asNumeric(m)
  n <- as.bigq(n); m <- as.bigq(m); d <- n - m
  fact <- function(x) as.bigq(factorialZ(x))
  cn <- lapply(0:K, function(i) .binomq(n - 1, i))
  A <- .ps_zero(K); for (i in 0:K) A[i + 1] <- cn[[i + 1]] * fact(i)
  Ainv <- .ps_inv(A, K)
  P <- .ps_zero(K); Q <- .ps_zero(K)
  for (j in 0:K) {
    num <- .ps_zero(K)
    for (i in 0:(K - j)) num[i + 1] <- cn[[i + 1]] * fact(i + j)
    Mj <- .ps_mul(num, Ainv, K)                     # E[V^j] to order K
    sh <- .ps_zero(K)                               # eps^j E[V^j]
    for (i in 0:(K - j)) sh[i + j + 1] <- Mj[i + 1]
    P <- P + .binomq(-d, j) * sh
    if (j >= 1) Q <- Q + as.bigq((-1)^(j + 1), j) * sh
  }
  .ps_log1(P, K) + d * Q                            # c_0, ..., c_K (exact rationals)
}
.bigq2mpfr <- function(q, prec) mpfr(numerator(q), precBits = prec) / mpfr(denominator(q), precBits = prec)
kr_asym_D <- function(cq, s, prec = KR_PREC) {     # sum_{j>=2} c_j s^-j at precision prec
  s <- kr_num(s, prec + 32L); v <- mpfr(0, prec + 32L)
  for (j in seq_along(cq)) if (j > 2) v <- v + .bigq2mpfr(cq[j], prec + 32L) / s^(j - 1)
  roundMpfr(v, prec)
}

## ------------------------------------------------------------------ parents (section 9)
## spec strings as in the library's command line: exp:RATE, weibull:C[,SCALE], finite:A,B,
## uniform:B, power:C[,B]  (power:2 is f(x) = 2x on (0, 1]). Parameters are binary doubles.
kr_parent <- function(spec) {
  p <- strsplit(spec, ":", fixed = TRUE)[[1]]
  par <- if (length(p) > 1) as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]]) else numeric(0)
  type <- p[1]
  if (type == "uniform") { type <- "finite"; par <- c(1, par[1]) }
  if (type == "weibull" && length(par) == 1) par <- c(par, 1)
  if (type == "power" && length(par) == 1) par <- c(par, 1)
  list(type = type, par = par, spec = spec)
}
## cumulative hazard Lambda(t) = -ln Fbar(t), hazard lambda_F(t) and its derivative
kr_Lambda <- function(P, t, wp) {
  t <- kr_num(t, wp); q <- lapply(P$par, kr_num, wp = wp)
  switch(P$type,
    exp = q[[1]] * t,
    weibull = (t / q[[2]])^q[[1]],
    finite = -q[[1]] * log1p(-t / q[[2]]),
    power = -log1p(-(t / q[[2]])^q[[1]]),
    stop("unknown parent ", P$type))
}
kr_lamF <- function(P, t, wp) {
  t <- kr_num(t, wp); q <- lapply(P$par, kr_num, wp = wp)
  switch(P$type,
    exp = q[[1]] + 0 * t,
    weibull = (q[[1]] / q[[2]]) * (t / q[[2]])^(q[[1]] - 1),
    finite = q[[1]] / (q[[2]] - t),
    power = { u <- (t / q[[2]])^q[[1]]; (q[[1]] / t) * u / (1 - u) })
}
kr_dlamF <- function(P, t, wp) {
  t <- kr_num(t, wp); q <- lapply(P$par, kr_num, wp = wp)
  switch(P$type,
    exp = 0 * t,
    weibull = (q[[1]] * (q[[1]] - 1) / q[[2]]^2) * (t / q[[2]])^(q[[1]] - 2),
    finite = q[[1]] / (q[[2]] - t)^2,
    power = { u <- (t / q[[2]])^q[[1]]; (q[[1]] / t^2) * u / (1 - u) * (-1 + q[[1]] / (1 - u)) })
}
.s_wp <- function(P, k, t, wp) kr_num(k, wp) * kr_Lambda(P, t, wp)
kr_s_of_t <- function(P, k, t, prec = KR_PREC) kr_adaptive(function(wp) .s_wp(P, k, t, wp), prec, 32L)

## ------------------------------------------------------------------ t-scale measures
kr_residual_kl <- function(P, n, m, k, t, prec = KR_PREC)
  kr_adaptive(function(wp) .D_wp(n, m, .s_wp(P, k, t, wp), wp), prec,
              .guard(.s_wp(P, k, t, 64), .dd(n, m), list(n, m)))
kr_past_kl <- function(P, n, m, k, t, prec = KR_PREC)
  kr_adaptive(function(wp) .Dpast_wp(n, m, .s_wp(P, k, t, wp), wp), prec,
              .guard(.s_wp(P, k, t, 64), .dd(n, m), list(n, m)))
kr_k_vs_l_kl <- function(P, n, k, l, t, prec = KR_PREC)
  kr_adaptive(function(wp) .Dkvl_wp(n, k, l, .s_wp(P, k, t, wp), wp), prec,
              .guard(.s_wp(P, k, t, 64), kr_num(l, 64) / kr_num(k, 64) - 1, list(n)))
## dH/dt = D'(s) s'(t), s' = k lambda_F(t)
kr_residual_kl_derivative <- function(P, n, m, k, t, prec = KR_PREC)
  kr_adaptive(function(wp) .Dp_wp(n, m, .s_wp(P, k, t, wp), wp) * kr_num(k, wp) * kr_lamF(P, t, wp), prec,
              .guard(.s_wp(P, k, t, 64), .dd(n, m), list(n, m)) + 32L)
## record hazard lambda_{a,k}(t) = k lambda_F(t) h_a(s) and reverse hazard r_{a,k}(t) = k lambda_F(t) rho_a(s)
kr_record_hazard <- function(P, a, k, t, prec = KR_PREC)
  kr_adaptive(function(wp) kr_num(k, wp) * kr_lamF(P, t, wp) * .h_wp(a, .s_wp(P, k, t, wp), wp), prec, 48L)
kr_record_rhazard <- function(P, a, k, t, prec = KR_PREC)
  kr_adaptive(function(wp) kr_num(k, wp) * kr_lamF(P, t, wp) * .rho_wp(a, .s_wp(P, k, t, wp), wp), prec, 48L)

## ------------------------------------------------------------------ the proof of Theorem 2.2 (paper lines 199-231)
## All derivatives analytic: s' = k lambda_F, s'' = k lambda_F', H' = D' s', H'' = D'' s'^2 + D' s'',
## lambda_a = s' h_a(s), lambda_a' = s'' h_a + s'^2 h_a', c = lambda_n/lambda_m = h_n/h_m,
## c' = c s' [(n-m)/s + h_n - h_m].
.thm22_wp <- function(P, n, m, k, t, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp)
  s <- .s_wp(P, k, t, wp); sp <- kr_num(k, wp) * kr_lamF(P, t, wp); spp <- kr_num(k, wp) * kr_dlamF(P, t, wp)
  H <- .D_wp(n, m, s, wp); Dp <- .Dp_wp(n, m, s, wp); Dpp <- .Dpp_wp(n, m, s, wp)
  dH <- Dp * sp; d2H <- Dpp * sp^2 + Dp * spp
  hn <- .h_wp(n, s, wp); hm <- .h_wp(m, s, wp)
  dhm <- hm * ((m - 1) / s - 1 + hm)
  ln_ <- sp * hn; lm <- sp * hm; dlm <- spp * hm + sp^2 * dhm
  cc <- hn / hm; dc <- cc * sp * ((n - m) / s + hn - hm)
  Lam <- kr_Lambda(P, t, wp)
  cpr <- exp((n - m) * log(Lam) + lgamma(n) - lgamma(m) + kr_ig(m, s, wp)$lnG - kr_ig(n, s, wp)$lnG)
  list(
    s = s, H = H, dH = dH, d2H = d2H, lam_m = lm, dlam_m = dlm, c = cc, dc = dc,
    ## first-derivative identity, lines 201-202
    first = ln_ - lm + ln_ * log(lm / ln_) + ln_ * H,
    ## (2.5) as printed, lines 216-218: c - 1 + c(-ln c + H) lambda_m' + lambda_m (c' + c'(-ln c + H) + c(-c'/c + H'))
    eq25_printed = cc - 1 + cc * (-log(cc) + H) * dlm + lm * (dc + dc * (-log(cc) + H) + cc * (-dc / cc + dH)),
    ## (2.5) with the bracket restored: lambda_m' [c - 1 - c ln c + c H] + lambda_m (-c' ln c + c' H + c H')
    eq25_restored = dlm * (cc - 1 - cc * log(cc) + cc * H) + lm * (-dc * log(cc) + dc * H + cc * dH),
    ## f(t, y) at y = lambda_m, as printed (line 231) and with the corrected numerator
    f_printed = (d2H - lm * (dc - dc * log(cc) + dc * H)) / (cc - 1 - cc * log(cc) + cc * H),
    f_corrected = (d2H - lm * (-dc * log(cc) + dc * H + cc * dH)) / (cc - 1 - cc * log(cc) + cc * H),
    ## c(t) as printed (line 211): Lambda^(n-m) Gamma(n) Gamma(m, s) / (Gamma(m) Gamma(n, s))
    c_printed = cpr,
    c_ratio = cpr / cc
  )
}
kr_thm22 <- function(P, n, m, k, t, what, prec = KR_PREC)
  kr_adaptive(function(wp) .thm22_wp(P, n, m, k, t, wp)[[what]], prec, 96L)

## ------------------------------------------------------------------ Section 4 printed formulas
## (4.2): ln[Gamma(m,s)/Gamma(n,s)] + (n-m)/Qn E ;  (4.4): ln[Gamma(m,s)/Gamma(n,s)] + (n-m)/Gamma(n,s) E,
## Qn = Gamma(n,s)/Gamma(n), with E(ln nu*) under the five readings of docs/theory.md section 8.
.eq4x_wp <- function(P, n, m, k, t, reading, which, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- .s_wp(P, k, t, wp)
  In <- kr_ig(n, s, wp); Im <- kr_ig(m, s, wp)
  Gn <- exp(In$lnG); J <- Gn * In$mu
  E <- switch(reading, partial = J / gamma(n), conditional = In$mu, scale = digamma(n) + log(s),
              rate = digamma(n) - log(s), unnormalised = J)
  base <- Im$lnG - In$lnG
  if (which == "4.2") base + (n - m) / (Gn / gamma(n)) * E else base + (n - m) / Gn * E
}
kr_eq4x <- function(P, n, m, k, t, reading, which, prec = KR_PREC)
  kr_adaptive(function(wp) .eq4x_wp(P, n, m, k, t, reading, which, wp), prec, 64L)
## (4.6), right side: F_n Hbar + F_n ln(F_n/F_m) + Fbar_n H + Fbar_n ln(Fbar_n/Fbar_m)
.eq46_wp <- function(P, n, m, k, t, wp) {
  n <- kr_num(n, wp); m <- kr_num(m, wp); s <- .s_wp(P, k, t, wp)
  In <- kr_ig(n, s, wp); Im <- kr_ig(m, s, wp)
  Sn <- exp(In$lnG - lgamma(n)); Sm <- exp(Im$lnG - lgamma(m))
  Fn <- exp(In$lng - lgamma(n)); Fm <- exp(Im$lng - lgamma(m))
  Fn * .Dpast_wp(n, m, s, wp) + Fn * log(Fn / Fm) + Sn * .D_wp(n, m, s, wp) + Sn * log(Sn / Sm)
}
kr_eq46 <- function(P, n, m, k, t, prec = KR_PREC) kr_adaptive(function(wp) .eq46_wp(P, n, m, k, t, wp), prec, 64L)

## ------------------------------------------------------------------ helpers
## relative difference |x - y| / |y| as a double (0 when both are zero)
kr_reldiff <- function(x, y) {
  x <- kr_num(x, 400L); y <- kr_num(y, 400L)
  if (.is_zero(y)) return(if (.is_zero(x)) 0 else Inf)
  asNumeric(abs(x - y) / abs(y))
}
kr_fmt <- function(x, digits = 60) formatMpfr(x, digits = digits, drop0trailing = FALSE)
