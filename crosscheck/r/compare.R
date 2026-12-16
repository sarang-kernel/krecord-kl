## compare.R -- compares the MPFR values (r_values_part*.csv) with the library's values
## (python_values.csv) and with the printed values of results/verification_results.csv,
## writes comparison.csv, the summary tables, two figures and REPORT.md, and exits with
## status 1 on any disagreement beyond tolerance.
##
## Run from the repository root (after points.R, python_values.py, r_values.R, selftest.R):
##   Rscript crosscheck/r/compare.R [--allow-known]
## By default every disagreement gives exit status 1. With --allow-known, disagreements whose
## quantity and comparison are listed in known_issues.csv are reported but do not set the exit
## status (use it to watch for new disagreements while a known library issue is open).
##
## Tolerances
##   mp     the library's mp backend at 40 digits against MPFR (256-bit target):
##          relative difference <= TOL_MP = 1e-36, i.e. at least 36 matching significant digits.
##          For the two-term diagnostic |D - (c2/s^2 + c3/s^3)|/D (checks C6, C19), formed here
##          from the library's 40-digit D, the tolerance is TOL_MP divided by the diagnostic's
##          value, the factor by which that difference amplifies the error of D.
##   float  the double-precision backend against MPFR: relative difference <= TOL_FLOAT = 1e-10,
##          the target of docs/numerics.md for every function. Points whose reference value is
##          below 1e-290 in magnitude are excluded, as docs/numerics.md section 1 does.
##   printed  values printed in results/verification_results.csv (and the task's reference
##          values): |R - printed| <= half a unit in the last printed digit, where the number of
##          printed digits is the largest in the same (check, field) group (the CSV drops
##          trailing zeros), plus 4e-16 relative for values printed with at most 16 digits.

suppressPackageStartupMessages({ library(Rmpfr); library(ggplot2) })
source("crosscheck/r/krecord_mpfr.R")
TOL_MP <- 1e-36
TOL_FLOAT <- 1e-10
TINY_REF <- 1e-290
DIR <- "crosscheck/r"
wcsv <- function(x, f) { con <- file(file.path(DIR, f), "wb"); write.csv(x, con, row.names = FALSE, eol = "\n"); close(con) }

P  <- read.csv(file.path(DIR, "points.csv"), colClasses = "character")
PY <- read.csv(file.path(DIR, "python_values.csv"), colClasses = "character")
RV <- do.call(rbind, lapply(sort(Sys.glob(file.path(DIR, "r_values_part*.csv"))), read.csv, colClasses = "character"))
ST <- read.csv(file.path(DIR, "selftest.csv"), colClasses = "character")
NC <- read.csv(file.path(DIR, "verification_not_covered.csv"), colClasses = "character")
META <- read.csv(file.path(DIR, "python_values_meta.csv"), colClasses = "character")
KNOWN <- read.csv(file.path(DIR, "known_issues.csv"), colClasses = "character")
CP <- if (file.exists(file.path(DIR, "claim_precision.csv"))) read.csv(file.path(DIR, "claim_precision.csv"), colClasses = "character", check.names = FALSE) else NULL
ALLOW_KNOWN <- "--allow-known" %in% commandArgs(trailingOnly = TRUE)
meta <- setNames(META$value, META$key)
M <- merge(merge(P, PY, by = "id", all.x = TRUE), RV, by = "id", all.x = TRUE)
M <- M[order(M$id), ]

## ------------------------------------------------------------------ helpers
mp_parse <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) return(NULL)
  if (tolower(x) %in% c("inf", "+inf")) return(mpfr(Inf, 300))
  if (tolower(x) == "-inf") return(mpfr(-Inf, 300))
  if (tolower(x) == "nan") return(mpfr(NaN, 300))
  mpfr(x, 300)
}
reld <- function(a, b) {                    # relative difference |a - b| / |b|, b = reference
  if (is.null(a) || is.null(b)) return(NA_real_)
  if (is.infinite(asNumeric(b)) || is.infinite(asNumeric(a))) return(if (identical(asNumeric(a), asNumeric(b))) 0 else Inf)
  kr_reldiff(a, b)
}
digits_of <- function(rd, cap) ifelse(is.na(rd), NA_real_, ifelse(rd == 0, cap, pmin(cap, -log10(rd))))
sigdig <- function(x) {                      # significant digits printed in a decimal string
  m <- sub("[eE].*$", "", sub("^[-+]", "", trimws(x)))
  m <- sub("\\.0$", "", m)                   # mpmath prints integers as "529.0": the 0 is not a digit
  m <- gsub(".", "", m, fixed = TRUE)
  m <- sub("^0+", "", m)
  max(1L, nchar(m))
}
`%|%` <- function(a, b) ifelse(is.na(a), b, a)      # element-wise fallback for unmapped labels
fmtE <- function(x, d = 2) ifelse(is.na(x), "", ifelse(x == 0, "0", formatC(x, format = "e", digits = d - 1)))
fmtD <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 1))

## ------------------------------------------------------------------ per-point comparison
n <- nrow(M)
M$r_num <- NA_real_; M$rd_mp <- NA_real_; M$rd_float <- NA_real_; M$rd_printed <- NA_real_
M$printed_tol <- NA_real_; M$printed_digits <- NA_integer_; M$mp_tol <- NA_real_
M$mp_status <- ""; M$float_status <- ""; M$printed_status <- ""
## printed digits per (check, quantity, field) group
grp <- paste(M$set, M$check, M$quantity, M$field)
pd <- vapply(seq_len(n), function(i) if (nzchar(M$printed[i]) && !M$printed[i] %in% c("True", "False")) sigdig(M$printed[i]) else NA_integer_, 0L)
pgrp <- tapply(pd, grp, function(z) if (all(is.na(z))) NA_integer_ else max(z, na.rm = TRUE))
for (i in seq_len(n)) {
  r <- if (identical(M$r_status[i], "ok")) mp_parse(M$r_value[i]) else NULL
  if (!is.null(r)) M$r_num[i] <- asNumeric(r)
  ## mp
  if (is.null(r)) M$mp_status[i] <- "R error"
  else if (M$py_mp_status[i] == "ok") {
    M$rd_mp[i] <- reld(mp_parse(M$py_mp[i]), r)
    tolm <- if (M$quantity[i] == "twoterm") TOL_MP / abs(asNumeric(r)) else TOL_MP
    M$mp_tol[i] <- tolm
    M$mp_status[i] <- if (isTRUE(M$rd_mp[i] <= tolm)) "ok" else "DISAGREE"
  } else if (M$py_mp_status[i] == "n/a") M$mp_status[i] <- "n/a"
  else M$mp_status[i] <- "library error"
  ## float
  if (!is.null(r)) {
    if (M$py_float_status[i] == "ok") {
      fv <- mp_parse(M$py_float[i])
      M$rd_float[i] <- reld(fv, r)
      if (abs(asNumeric(r)) < TINY_REF && !is.infinite(asNumeric(r))) M$float_status[i] <- "excluded (reference < 1e-290)"
      else M$float_status[i] <- if (isTRUE(M$rd_float[i] <= TOL_FLOAT)) "ok" else "DISAGREE"
    } else if (M$py_float_status[i] == "n/a") M$float_status[i] <- "n/a"
    else M$float_status[i] <- "library error"
  }
  ## printed
  if (nzchar(M$printed[i]) && !is.null(r)) {
    if (M$printed[i] %in% c("True", "False")) {
      holds <- asNumeric(r) >= 0
      M$printed_status[i] <- if (holds == (M$printed[i] == "True")) "ok" else "DISAGREE"
    } else {
      pv <- mpfr(M$printed[i], 300)
      p <- max(pd[i], pgrp[[grp[i]]], na.rm = TRUE)
      E <- floor(log10(abs(asNumeric(pv))))
      tol <- 0.5 * 10^(E - p + 1) + (if (p <= 16) 4e-16 * abs(asNumeric(pv)) else 0)
      M$printed_digits[i] <- p
      M$printed_tol[i] <- tol / abs(asNumeric(pv))
      M$rd_printed[i] <- asNumeric(abs(r - pv) / abs(pv))
      M$printed_status[i] <- if (asNumeric(abs(r - pv)) <= tol) "ok" else "DISAGREE"
    }
  }
}
M$digits_mp <- digits_of(M$rd_mp, 45)
M$digits_float <- digits_of(M$rd_float, 17)
M$s_num <- suppressWarnings(as.numeric(M$s))
kn <- function(cmp, st) M$quantity %in% KNOWN$quantity[KNOWN$comparison == cmp] & st == "DISAGREE"
M$known_issue <- kn("mp", M$mp_status) | kn("float", M$float_status) | kn("printed", M$printed_status)
keep <- c("id", "set", "regime", "quantity", "n", "m", "k", "l", "s", "parent", "t", "extra", "check", "csv_line", "field",
          "printed", "r_value", "r_rel_err_est", "r_wp", "r_seconds", "py_mp", "py_mp_ms", "py_float", "py_float_ms",
          "rd_mp", "mp_tol", "digits_mp", "mp_status", "rd_float", "float_status", "rd_printed", "printed_digits",
          "printed_status", "known_issue")
wcsv(M[, keep], "comparison.csv")

fails <- M[M$mp_status %in% c("DISAGREE", "library error", "R error") | M$float_status %in% c("DISAGREE", "library error") |
           M$printed_status == "DISAGREE", ]
unexpected <- fails[!fails$known_issue, ]
st_fail <- ST[ST$pass != "TRUE", ]

## ------------------------------------------------------------------ tables
md_table <- function(df) {
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  rows <- apply(df, 1, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  paste(c(hdr, sep, rows), collapse = "\n")
}
cnt <- function(x, v) sum(x == v)
summ <- function(D, by) {
  sp <- split(D, D[[by]])
  do.call(rbind, lapply(names(sp), function(g) { d <- sp[[g]]
    data.frame(group = g, points = nrow(d),
      `mp compared` = sum(!is.na(d$rd_mp)),
      `min mp digits` = fmtD(suppressWarnings(min(d$digits_mp, na.rm = TRUE))),
      `median mp digits` = fmtD(suppressWarnings(median(d$digits_mp, na.rm = TRUE))),
      `mp > 1e-36` = cnt(d$mp_status, "DISAGREE"),
      `float compared` = cnt(d$float_status, "ok") + cnt(d$float_status, "DISAGREE"),
      `max float rel. error` = fmtE(suppressWarnings(max(d$rd_float[d$float_status %in% c("ok", "DISAGREE")], na.rm = TRUE))),
      `float > 1e-10` = cnt(d$float_status, "DISAGREE"),
      `float excluded` = sum(grepl("^excluded", d$float_status)),
      check.names = FALSE, stringsAsFactors = FALSE) }))
}
S <- M[M$set == "sample", ]
tab_regime <- summ(S, "regime")
tab_quant <- summ(S, "quantity")
tab_set <- summ(M, "set")
wcsv(tab_regime, "table_sample_by_regime.csv"); wcsv(tab_quant, "table_sample_by_quantity.csv")

K <- M[M$set == "key", ]
tab_key <- data.frame(quantity = paste0(K$field, " (", K$quantity, ")"),
  `reference (task)` = K$printed,
  `R / MPFR (45 digits)` = vapply(K$r_value, function(v) kr_fmt(mpfr(v, 300), 45), ""),
  `digits vs library mp` = fmtD(K$digits_mp),
  `vs reference` = K$printed_status, check.names = FALSE, stringsAsFactors = FALSE)
wcsv(tab_key, "table_key_values.csv")

Vf <- M[M$set == "verification", ]
Vall <- read.csv("results/verification_results.csv", colClasses = "character")
Vall$csv_line <- as.character(seq_len(nrow(Vall)) + 1L)
cks <- unique(Vall$check)
tab_ver <- do.call(rbind, lapply(cks, function(ck) {
  rows <- Vall[Vall$check == ck, ]; f <- Vf[Vf$check == ck, ]
  cov <- length(unique(f$csv_line)); ncv <- sum(NC$check == ck)
  data.frame(check = ck, `CSV rows` = nrow(rows), `rows covered` = cov,
    `rows partly or not covered` = ncv,
    `fields compared` = nrow(f),
    `printed agree` = sprintf("%d/%d", cnt(f$printed_status, "ok"), sum(nzchar(f$printed_status))),
    `min mp digits` = fmtD(suppressWarnings(min(f$digits_mp, na.rm = TRUE))),
    `max float rel. error` = fmtE(suppressWarnings(max(f$rd_float[f$float_status %in% c("ok", "DISAGREE")], na.rm = TRUE))),
    check.names = FALSE, stringsAsFactors = FALSE) }))
tab_ver[tab_ver == "Inf" | tab_ver == "-Inf"] <- ""
wcsv(tab_ver, "table_verification_coverage.csv")
nc_tab <- aggregate(csv_line ~ check + reason, data = NC, FUN = function(z) paste(z, collapse = ", "))
names(nc_tab)[3] <- "CSV lines"

worst_mp <- head(M[order(-M$rd_mp), c("id", "set", "regime", "quantity", "n", "m", "k", "l", "s", "parent", "t", "rd_mp", "digits_mp")], 10)
worst_mp$rd_mp <- fmtE(worst_mp$rd_mp); worst_mp$digits_mp <- fmtD(worst_mp$digits_mp)
fl <- M[M$float_status %in% c("ok", "DISAGREE"), ]
worst_fl <- head(fl[order(-fl$rd_float), c("id", "set", "regime", "quantity", "n", "m", "k", "l", "s", "rd_float")], 10)
worst_fl$rd_float <- fmtE(worst_fl$rd_float)
excl <- M[grepl("^excluded", M$float_status), c("id", "regime", "quantity", "n", "m", "s", "r_value", "py_float")]
if (nrow(excl)) excl$r_value <- vapply(excl$r_value, function(v) kr_fmt(mpfr(v, 300), 6), "")

st_desc <- c(T1 = "T1 Gamma(a, s) against MPFR's mpfr_gamma_inc",
             T2 = "T2 J_n(s) against the exact integer recurrence (E_1 from MPFR)",
             T3 = "T3 D' closed form against h_n [D - (r - 1 - ln r)]",
             T4 = "T4 D', D'', Dbar' and dH/dt against central differences",
             T5 = "T5 exact c_2, c_3 and (2,1) coefficients; series against D at s = 1e6, 1e8",
             T6 = "T6 limits: D and Dbar at s = 1e-60, Dbar at s = 5000",
             T7 = "T7 (4.6) right side against H_tot",
             T8 = "T8 D decreasing, D' < 0, D <= rho - 1 - ln rho on a grid",
             T9 = "T9 k versus l with n = 1 equals r - 1 - ln r")
st_groups <- do.call(rbind, lapply(split(ST, sub(" .*$", "", ST$test)), function(d)
  data.frame(test = st_desc[[sub(" .*$", "", d$test[1])]], checks = nrow(d), passed = sum(d$pass == "TRUE"),
             `max rel. diff` = fmtE(suppressWarnings(max(as.numeric(d$rel_diff), na.rm = TRUE))),
             check.names = FALSE, stringsAsFactors = FALSE)))
st_groups[st_groups == "-Inf"] <- "(logical check)"
rerr <- suppressWarnings(as.numeric(M$r_rel_err_est)); rwp <- suppressWarnings(as.integer(M$r_wp))
rsec <- suppressWarnings(as.numeric(M$r_seconds))
uspec <- !duplicated(paste(M$quantity, M$n, M$m, M$k, M$l, M$s, M$parent, M$t, M$extra, sep = "|"))

## ------------------------------------------------------------------ figures (okabe-ito palette; three font sizes)
oi <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000")
theme_k <- theme_classic(base_size = 9) +
  theme(plot.title = element_text(size = 9, hjust = 0), axis.title = element_text(size = 9),
        axis.text = element_text(size = 7), legend.text = element_text(size = 8),
        legend.title = element_text(size = 8), plot.title.position = "plot")
D1 <- M[!is.na(M$digits_mp), ]
D1$panel <- ifelse(D1$set == "sample", D1$regime, paste0(D1$set, " values"))
D1$panel <- factor(D1$panel, levels = rev(c("key values", "verification values", sort(unique(D1$panel[D1$set == "sample"])))))
lvl_n <- table(D1$panel)
levels(D1$panel) <- paste0(levels(D1$panel), " (n = ", lvl_n[levels(D1$panel)], ")")
D1$cls <- ifelse(D1$mp_status == "DISAGREE",
                 ifelse(D1$known_issue, "below tolerance: known library issue", "below tolerance"),
                 ifelse(D1$quantity == "twoterm", "within tolerance (derived diagnostic, scaled tolerance)", "within tolerance (1e-36)"))
cls_lv <- c("within tolerance (1e-36)", "within tolerance (derived diagnostic, scaled tolerance)",
            "below tolerance: known library issue", "below tolerance")
D1$cls <- factor(D1$cls, levels = cls_lv[cls_lv %in% D1$cls])
ndis <- sum(D1$mp_status == "DISAGREE")
## The title states what was measured (smallest and median agreement, and how many values fall outside the
## tolerance), not a fixed verdict.
dig_min <- min(D1$digits_mp, na.rm = TRUE); dig_med <- median(D1$digits_mp, na.rm = TRUE)
title1 <- sprintf("mp backend against MPFR, %d values:\nagreement %.1f to %.1f digits (median %.1f); %d outside tolerance%s",
                  nrow(D1), dig_min, max(D1$digits_mp, na.rm = TRUE), dig_med, ndis,
                  if (ndis == 0) "" else paste0(" (", paste(unique(D1$quantity[D1$mp_status == "DISAGREE"]), collapse = ", "), ")"))
set.seed(1)
p1 <- ggplot(D1, aes(x = digits_mp, y = panel)) +
  geom_vline(xintercept = -log10(TOL_MP), linetype = "dashed", colour = "grey40") +
  geom_jitter(aes(colour = cls, shape = cls), height = 0.18, width = 0, size = 1.1, alpha = 0.75) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 4, colour = "black") +
  scale_colour_manual(values = c("within tolerance (1e-36)" = oi[1], "within tolerance (derived diagnostic, scaled tolerance)" = oi[2],
                                 "below tolerance: known library issue" = oi[6], "below tolerance" = "black"), name = NULL) +
  scale_shape_manual(values = c("within tolerance (1e-36)" = 16, "within tolerance (derived diagnostic, scaled tolerance)" = 2,
                                "below tolerance: known library issue" = 4, "below tolerance" = 8), name = NULL) +
  scale_x_continuous(limits = c(floor(min(D1$digits_mp, na.rm = TRUE)) - 0.5, 45.5), breaks = seq(10, 45, 5)) +
  labs(x = "significant digits matched (dashed line: 36)", y = NULL, title = title1) +
  theme_k + theme(legend.position = "bottom", legend.direction = "vertical")
ggsave(file.path(DIR, "fig_mp_agreement_by_regime.png"), plot = p1, width = 7.2, height = 5.0, dpi = 200)

D2 <- M[M$set == "sample" & M$float_status %in% c("ok", "DISAGREE") & !is.na(M$s_num) & M$s_num > 0, ]
D2$err <- pmax(D2$rd_float, 1e-18)
D2$fn <- factor(D2$quantity, levels = c("D", "Dprime", "Dpast", "Dpast_prime", "Dkvl", "hazard", "rhazard"),
                labels = c("D", "D'", "past D", "past D'", "k vs l", "gamma hazard", "reverse hazard"))
p2 <- ggplot(D2, aes(x = s_num, y = err, colour = fn, shape = fn)) +
  geom_hline(yintercept = TOL_FLOAT, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 1e-290, y = TOL_FLOAT * 3, label = "documented target 1e-10", hjust = 0, vjust = 0, size = 2.6, colour = "grey30") +
  geom_point(size = 1.3, alpha = 0.8) +
  scale_x_log10(breaks = 10^c(-300, -200, -100, -20, 0, 8), labels = c("1e-300", "1e-200", "1e-100", "1e-20", "1", "1e8")) +
  scale_y_log10(breaks = 10^c(-18, -16, -14, -12, -10), labels = c("<=1e-18", "1e-16", "1e-14", "1e-12", "1e-10")) +
  scale_colour_manual(values = oi[c(1:6, 8)], name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18, 1, 2, 0), name = NULL) +
  labs(x = "s (gamma-scale point)", y = "relative error of the double-precision backend",
       title = sprintf("Double-precision backend against MPFR, %d sample points:\nlargest relative error %.2g; %d above the 1e-10 target",
                       nrow(D2), max(D2$rd_float, na.rm = TRUE), sum(D2$rd_float > TOL_FLOAT, na.rm = TRUE))) +
  theme_k + theme(legend.position = "right")
ggsave(file.path(DIR, "fig_float_error_vs_s.png"), plot = p2, width = 7.2, height = 3.8, dpi = 200)

## ------------------------------------------------------------------ REPORT.md
nver_rows <- nrow(Vall); ncov <- length(unique(Vf$csv_line))
ok_all <- nrow(fails) == 0 && nrow(st_fail) == 0
ok_known <- nrow(unexpected) == 0 && nrow(st_fail) == 0
outcome <- if (ok_all) "all comparisons within tolerance" else if (ok_known)
  sprintf("%d disagreements, all from the known library issue listed in known_issues.csv; no other disagreement", nrow(fails)) else
  sprintf("%d disagreements, %d of them not explained by a known issue (see Disagreements)", nrow(fails), nrow(unexpected))
fail_by <- if (nrow(fails)) aggregate(id ~ check + quantity + mp_status + printed_status + known_issue, data = transform(fails, check = ifelse(nzchar(check), check, set)),
                                      FUN = length) else NULL
if (!is.null(fail_by)) names(fail_by)[names(fail_by) == "id"] <- "points"
L <- c(
"# Cross-verification in R with MPFR",
"",
"This report is generated by `crosscheck/r/compare.R`; every number in it is read from the CSV files of this directory. Do not edit it by hand.",
"",
"## Result",
"",
sprintf("- **Outcome: %s.** %d points were compared: %d reference values named in the task, %d numeric fields of %d of the %d rows of `results/verification_results.csv`, and %d points sampled from `results/calibration/`.",
        outcome, nrow(M), nrow(K), nrow(Vf), ncov, nver_rows, nrow(S)),
sprintf("- **mp backend (40 digits) against MPFR:** %d values compared; the smallest agreement is %s significant digits and the median %s; %d exceed the tolerance of 1e-36.",
        sum(!is.na(M$rd_mp)), fmtD(min(M$digits_mp, na.rm = TRUE)), fmtD(median(M$digits_mp, na.rm = TRUE)), cnt(M$mp_status, "DISAGREE")),
sprintf("- **double-precision backend against MPFR:** %d values compared; the largest relative error is %s; %d exceed the documented target of 1e-10; points excluded because the reference value is below 1e-290 (as in `docs/numerics.md`): %d.",
        cnt(M$float_status, "ok") + cnt(M$float_status, "DISAGREE"), fmtE(max(M$rd_float[M$float_status %in% c("ok", "DISAGREE")], na.rm = TRUE)),
        cnt(M$float_status, "DISAGREE"), sum(grepl("^excluded", M$float_status))),
sprintf("- **printed values:** %d of %d printed numbers of the verification CSV and the task agree with MPFR to all printed digits.",
        cnt(M$printed_status, "ok"), sum(nzchar(M$printed_status))),
sprintf("- **R self-tests** (`selftest.R`, no use of the Python library): %d of %d passed.", sum(ST$pass == "TRUE"), nrow(ST)),
sprintf("- Library errors: %d (mp), %d (float). R evaluation errors: %d.", cnt(M$mp_status, "library error"), cnt(M$float_status, "library error"), cnt(M$mp_status, "R error")),
"",
if (nrow(fails)) c("Disagreements by check and quantity:", "", md_table(fail_by), "") else character(0),
"## Precision of the paper-claim functions",
"",
"`probe_claim_precision.py` calls the paper functions of `krecord_kl.paper` with dps = 40, once from mpmath's default 15-digit context (as `python_values.py` calls them) and once from a 60-digit context, and counts the digits on which the two results agree ('all': identical):",
"",
if (!is.null(CP)) md_table(CP) else "(claim_precision.csv not found: run python crosscheck/r/probe_claim_precision.py)",
"",
if (!is.null(CP)) {
  td <- CP$true_digits_at_default_context
  low <- CP[nzchar(td) & td != "all" & suppressWarnings(as.numeric(td)) < 40, "function"]
  if (length(low) == 0)
    "Every function whose digits could be measured keeps at least the requested 40 digits when it is called from the default context (a blank cell: the function returns one value, which is in the first column). (An earlier version of bound1_claim, bound2_claim, bound3_claim, example_5_1 and example_5_2 applied the unary plus after leaving its `workdps` block and so rounded to the caller's 15 digits; the library now rounds inside the block, as `divergence` does, docs/numerics.md section 7.)"
  else sprintf("Functions that keep fewer than the requested 40 digits when called from the default context: %s. No claim decision in `results/verification_results.csv` depends on it: every decision is made at 12 digits or fewer.", paste(low, collapse = ", "))
} else "",
"",
"## Reference values named in the task",
"",
md_table(tab_key),
"",
"The (2.5) values are for the Weibull(2) parent with (n, m, k) = (3, 1, 2) at t = 0.7: the printed form (paper lines 216-218, transcribed from `reference/paper_source.tex`) and the form with the bracket restored, which equals H''(t). The condition number is kappa = D/(k |D'|) of Corollary C at s = 1e-7. The residual value is for Exponential(1.5), (n, m, k) = (3, 1, 2), t = 7/10 exactly.",
"",
"## Coverage of results/verification_results.csv",
"",
"Each numeric field of a row (paper value, direct value, and numbers quoted in the note) is recomputed from its definition and compared with the printed string. `printed agree` counts the fields that agree to all printed digits; `min mp digits` and `max float rel. error` compare the same quantities with the library.",
"",
md_table(tab_ver),
"",
"Rows not covered, or covered only in part, and why:",
"",
md_table(nc_tab),
"",
"## Calibration sample",
"",
sprintf("The sample has %d points drawn with seed 20261201 from the three calibration files: the grid (`calibration_grid.csv`, all seven functions), near-diagonal pairs and large orders (`near_diagonal_and_large_orders.csv`, D and D'), and every group of `extended_cases.csv`, with the points at s = 1e-300 and the orders of 1000 and above taken first. Orders run to %s and s from %s to %s.",
        nrow(S), format(max(as.numeric(c(S$n, S$m)), na.rm = TRUE)), format(min(S$s_num[S$s_num > 0], na.rm = TRUE)), format(max(S$s_num, na.rm = TRUE))),
"",
"By regime:",
"",
md_table(tab_regime),
"",
"By quantity:",
"",
md_table(tab_quant),
"",
"![Agreement digits of the library's mp backend with MPFR, by regime](fig_mp_agreement_by_regime.png)",
"",
"*Figure 1. Matching significant digits between the library's mp backend (40 digits requested) and the R/MPFR value, for every compared point; a vertical tick marks the median of each group, and the dashed line the tolerance of 36 digits. Open triangles: the two-term diagnostic of C6 and C19, formed from the library's 40-digit D, whose tolerance is scaled by its cancellation factor. Crosses: values from `paper.bound3_claim` (library finding above). Values that agree in all 45 printed digits are drawn at 45.*",
"",
"![Relative error of the double-precision backend against s](fig_float_error_vs_s.png)",
"",
"*Figure 2. Relative error of the library's double-precision backend against the MPFR value, for the sample points with s > 0; errors below 1e-18 (including exact agreement) are drawn at 1e-18.*",
"",
"Ten largest mp differences:",
"",
md_table(worst_mp),
"",
"Ten largest double-precision errors:",
"",
md_table(worst_fl),
"",
if (nrow(excl)) c("Points excluded from the double-precision comparison (reference value below 1e-290; `docs/numerics.md` section 1):", "", md_table(excl), "") else character(0),
"## R self-tests",
"",
"`selftest.R` checks the MPFR implementation without the Python library: the incomplete gamma function against MPFR's own `mpfr_gamma_inc`, J_n against the exact integer recurrence with E_1 from MPFR, the two forms of D', every derivative against high-precision central differences, the exact asymptotic coefficients, the limits, the decomposition (4.6), Proposition B and Corollary D on a grid, and the n = 1 case of the k-versus-l measure.",
"",
md_table(st_groups),
"",
"## Method",
"",
"`krecord_mpfr.R` implements the definitions of `docs/theory.md` directly in MPFR (Rmpfr). It does not translate the library's code.",
"",
"- **Incomplete gamma functions.** gamma(a, s) and L_a(s) = int_0^s u^(a-1) e^-u ln u du come from the positive-term series gamma(a, s) = s^a e^-s sum_j t_j, t_j = s^j/(a (a+1) ... (a+j)), and its term-wise derivative in a, L_a(s) = ln(s) gamma(a, s) - s^a e^-s sum_j t_j H_j with H_j = sum_{i<=j} 1/(a+i). Then Gamma(a, s) = Gamma(a) - gamma(a, s) and J_a(s) = Gamma(a) psi(a) - L_a(s), with extra bits for the cancellation. This is used while Q(a, s) >= 2^-512. Beyond that, Gamma(a, s) comes from the Legendre continued fraction, and J_a(s) = Gamma(a, s)(ln s - K'/K) from the derivative in a carried through the Wallis recurrence. The series length is chosen from the log-terms in double precision; the sums use MPFR vector operations.",
"- **Measures.** D, D', D'', the past measure and its derivative, the k-versus-l measure, H_tot, the gamma hazard and reverse hazard, the corrected bounds (ln(h_n/h_m), ln(rho_n/rho_m), rho - 1 - ln rho), Bound 3 and its threshold e^psi(n), the condition number of Corollary C, and the five parents' maps s = -k ln Fbar(t) all follow the formulas of `docs/theory.md`. The printed formulas of the proof of Theorem 2.2 and of (4.2), (4.4) and (4.6) are transcribed from `reference/paper_source.tex`. The t-derivatives are analytic: s' = k lambda_F(t), H'' = D'' s'^2 + D' s''.",
"- **Asymptotic coefficients** c_0..c_12 come from exact rational power-series arithmetic (package gmp), following the derivation of `docs/theory.md` section 4.",
"- **Error control.** Every value is computed at two working precisions, p + g and p + g + 64 bits, with target p = 256 bits. The guard g is raised until the two agree to 2^-256 relative. The a-priori guard grows with |log2 s|, with -log2|n - m| near the diagonal and with log2 of the orders.",
sprintf("- **Inputs.** Orders, k, l, s and parent parameters are the binary doubles nearest to the decimal strings of `points.csv`, as in the library (docs/numerics.md section 7). t is an exact decimal in both mp evaluations; the double-precision backend receives float(t)."),
"",
"Error-control statistics over all evaluated points:",
"",
sprintf("- largest estimated relative error of the less precise of the two evaluations: %s;", fmtE(max(rerr, na.rm = TRUE))),
sprintf("- final working precision from %d to %d bits;", min(rwp, na.rm = TRUE), max(rwp, na.rm = TRUE)),
sprintf("- R time per unique point specification (%d): median %.2f s, maximum %.1f s, total %.0f s (two processes in parallel).",
        sum(uspec), median(rsec[uspec], na.rm = TRUE), max(rsec[uspec], na.rm = TRUE), sum(rsec[uspec], na.rm = TRUE)),
"",
"## Environment",
"",
sprintf("- %s; Rmpfr %s; MPFR %s; GMP %s; gmp (R) %s; ggplot2 %s.", R.version.string, as.character(packageVersion("Rmpfr")),
        format(mpfrVersion()), format(gmp::gmpVersion()), as.character(packageVersion("gmp")), as.character(packageVersion("ggplot2"))),
sprintf("- Library krecord_kl %s, evaluated by `python_values.py` with Python %s, mpmath %s, numpy %s, scipy %s; mp backend at %s digits.",
        meta[["krecord_kl"]], meta[["python"]], meta[["mpmath"]], meta[["numpy"]], meta[["scipy"]], meta[["mp_dps"]]),
"",
"## Reproduction",
"",
"From the repository root:",
"",
"```text",
"Rscript crosscheck/r/points.R              # points.csv, verification_not_covered.csv",
"python  crosscheck/r/python_values.py      # python_values.csv, python_values_meta.csv",
"Rscript crosscheck/r/r_values.R 1 2        # r_values_part1.csv  (the two parts may run in parallel)",
"Rscript crosscheck/r/r_values.R 2 2        # r_values_part2.csv",
"Rscript crosscheck/r/selftest.R            # selftest.csv (exit status 1 on a failed check)",
"python  crosscheck/r/probe_claim_precision.py   # claim_precision.csv (precision of the paper-claim functions)",
"Rscript crosscheck/r/compare.R             # comparison.csv, tables, figures, REPORT.md (exit status 1 on a disagreement)",
"Rscript crosscheck/r/compare.R --allow-known   # the same; exit status 0 if every disagreement is in known_issues.csv",
"```",
"",
"The scripts need R with Rmpfr, gmp and ggplot2, and the library's Python environment (numpy, scipy, mpmath). With the sandboxed shell of this project, Rscript and python were started by full path with the conda environment's `Library\\bin` on PATH.",
"",
"Files: `comparison.csv` holds one row per point, with both values, the relative differences and the status of each comparison. `table_*.csv` hold the tables of this report.",
""
)
if (!ok_all) {
  L <- c(L, "## Disagreements", "",
         sprintf("compare.R exits with status 1 %s.", if (ok_known) "by default; with --allow-known it exits with status 0, because every disagreement is listed in known_issues.csv" else "with or without --allow-known"), "")
  if (nrow(fails)) {
    F <- fails[, c("id", "set", "check", "quantity", "n", "m", "k", "s", "parent", "t", "digits_mp", "mp_status", "float_status", "printed_status", "known_issue")]
    F$digits_mp <- fmtD(F$digits_mp)
    L <- c(L, md_table(F), "")
  }
  if (nrow(st_fail)) L <- c(L, md_table(st_fail[, c("test", "detail", "rel_diff", "tol")]), "")
}
con <- file(file.path(DIR, "REPORT.md"), "wb"); writeLines(L, con, sep = "\n"); close(con)

cat(sprintf("compare: %d points; mp disagreements %d; float disagreements %d; printed disagreements %d; library errors %d/%d; R errors %d; selftest failures %d; not explained by known_issues.csv %d\n",
            nrow(M), cnt(M$mp_status, "DISAGREE"), cnt(M$float_status, "DISAGREE"), cnt(M$printed_status, "DISAGREE"),
            cnt(M$mp_status, "library error"), cnt(M$float_status, "library error"), cnt(M$mp_status, "R error"), nrow(st_fail),
            nrow(unexpected)))
if (!(if (ALLOW_KNOWN) ok_known else ok_all)) quit(status = 1)
