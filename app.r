########################################################################
# Machine Performance Tool — by calibrationsupport.com
#
# A machine performance study calculator following the procedure described
# in ISO 22514-3:2020(E), Statistical methods in process management —
# Capability and performance — Part 3: Machine performance studies for
# measured data on discrete parts.
#
# Covers:
#   Clause 5   - Pre-condition checks: sample size (5.2/5.5), resolution
#                lower than 1/20 of the specification interval and
#                measurement uncertainty limits (5.4)
#   Clause 7.2 - Run chart with individuals (I-MR) limits and basic
#                control-chart tests (ISO 7870-2)
#   Clause 7.3 - Histogram with classes per 7.3.4; statistics per 7.3.3
#   Clause 7.4 - Probability plot on a normal probability scale
#   Clause 7.5 - Skewed / bimodal data: distribution identified and fitted
#   Clause 7.6 - Pm, PmkU, PmkL, Pmk (7.6.2 normal; 7.6.1 percentiles of the
#                fitted distribution otherwise)
#   Clause 8   - Report with the 8.1 items, confidence intervals (8.2.2;
#                parametric bootstrap for non-normal models, see 8.2.3)
#   Clause 9   - Optional acceptance check using the confidence interval
#
# Example datasets are synthetic, generated for this tool; they are not
# taken from the standard.
#
# Required packages: shiny (>= 1.8), bslib (>= 0.6), ggplot2
# Recommended: svglite (sharp vector plots; without it the app uses bitmaps)
#
# Run locally with:  shiny::runApp()   (from the folder containing app.R)
#   (svglite draws sharp vector plots; without it the app falls back to bitmaps)
#   (base64enc and htmltools are installed with shiny)
#
# Calibration Support LLC | www.calibrationsupport.com
#
# Disclaimer: This tool implements calculation methods described in
# ISO 22514-3:2020 but is not affiliated with, endorsed by, or reviewed
# by ISO. It does not reproduce the standard itself; consult the official
# ISO 22514-3:2020 document (available for purchase from ISO or your
# national standards body) for authoritative guidance. Provided as-is,
# for educational and reference use.
########################################################################

library(shiny)
library(bslib)
library(ggplot2)


P_LO <- 0.00135
P_HI <- 0.99865

# =====================================================================
# Data parsing and resolution (6.3, 7.3.3)
# =====================================================================

# Returns numeric values plus the original text tokens (kept so that the
# recorded resolution, including trailing zeros, can be detected).
parse_tokens <- function(tokens, decimal = ".") {
  tokens <- trimws(tokens)
  tokens <- tokens[nchar(tokens) > 0]
  if (decimal == ",") tokens <- gsub(",", ".", tokens, fixed = TRUE)
  num <- suppressWarnings(as.numeric(tokens))
  list(values = num[!is.na(num)], tokens = tokens[!is.na(num)],
       bad = tokens[is.na(num)])
}

parse_pasted <- function(txt, decimal = ".") {
  sep <- if (decimal == ",") "[;\n\r\t ]+" else "[,;\n\r\t ]+"
  parse_tokens(unlist(strsplit(txt, sep)), decimal)
}

parse_csv <- function(path, decimal = ".") {
  df <- if (decimal == ",") {
    read.csv2(path, header = FALSE, colClasses = "character", strip.white = TRUE)
  } else {
    read.csv(path, header = FALSE, colClasses = "character", strip.white = TRUE)
  }
  col <- df[[1]]
  p <- parse_tokens(col, decimal)
  # A non-numeric first cell is treated as a header row, not as a
  # bad value, so the first measurement is never silently dropped.
  first <- trimws(col[nchar(trimws(col)) > 0][1])
  if (length(p$bad) > 0 && identical(p$bad[1], if (decimal == ",") gsub(",", ".", first) else first)) {
    p$header <- p$bad[1]
    p$bad <- p$bad[-1]
  }
  p
}

decimals_of <- function(tokens) {
  t <- sub("[eE].*$", "", tokens)
  d <- ifelse(grepl(".", t, fixed = TRUE), nchar(sub("^[^.]*\\.", "", t)), 0L)
  max(d)
}

res_decimals <- function(res) max(0L, as.integer(ceiling(-log10(res) - 1e-9)))

fmt_dec <- function(v, d) {
  if (length(v) == 0 || is.na(v)) return("-")
  sprintf("%.*f", d, v)
}

# =====================================================================
# Histogram classes per 7.3.4
# =====================================================================
iso_classes <- function(x, res) {
  n   <- length(x)
  rng <- diff(range(x))
  steps <- round(rng / res) + 1           # number of possible recorded values
  if (steps <= 20) {
    width <- res
    basis <- "one class per resolution step (classes pre-determined by resolution)"
  } else {
    k <- min(max(round(sqrt(n)), 5), 20)
    width <- ceiling(rng / k / res - 1e-9) * res
    basis <- sprintf("about sqrt(n) = %d classes, width rounded up to a multiple of the resolution", k)
  }
  lower  <- min(x) - 0.5 * res
  nb     <- max(1, ceiling((max(x) - lower) / width - 1e-9))
  breaks <- lower + width * (0:nb)
  if (max(breaks) < max(x)) breaks <- c(breaks, max(breaks) + width)
  list(breaks = breaks, width = width, k = length(breaks) - 1, basis = basis)
}

# =====================================================================
# Distribution models (7.3.2, 7.5, 7.6.1.1)
# Each fit returns cdf/quantile/density/random functions so 7.6.1
# percentiles, proportions out of spec and bootstrap CIs can be derived.
# =====================================================================

MODEL_LABELS <- c(
  normal     = "Normal",
  lognormal  = "Lognormal",
  weibull    = "Weibull (2-parameter)",
  gumbel_max = "Extreme value, largest (right-skewed)",
  gumbel_min = "Extreme value, smallest (left-skewed)",
  mix2       = "Mixture of two normals (bimodal)"
)

# Only these two models are named in ISO 22514-3:2020 (7.6.2 and Example 3).
# The others are permitted by the general wording of 7.5.1 / 7.6.1.1 but are
# not named, and are labelled as such in the app and report.
NAMED_IN_STD <- c("normal", "gumbel_max")
model_label_full <- function(key) {
  paste0(MODEL_LABELS[[key]], if (key %in% NAMED_IN_STD) "" else " - not named in ISO 22514-3")
}

fit_fail <- function(model, msg) {
  list(model = model, label = MODEL_LABELS[[model]], ok = FALSE, msg = msg)
}

fit_normal <- function(x) {
  m <- mean(x); s <- sd(x); n <- length(x)
  if (!is.finite(s) || s <= 0) return(fit_fail("normal", "zero spread"))
  s_mle <- s * sqrt((n - 1) / n)
  list(model = "normal", label = MODEL_LABELS[["normal"]], ok = TRUE, k = 2,
       params = c(mean = m, sd = s),
       loglik = sum(dnorm(x, m, s_mle, log = TRUE)),
       cdf = function(q) pnorm(q, m, s), qf = function(p) qnorm(p, m, s),
       pdf = function(v) dnorm(v, m, s), rng = function(k) rnorm(k, m, s))
}

fit_lognormal <- function(x) {
  if (any(x <= 0)) return(fit_fail("lognormal", "needs all values > 0"))
  lx <- log(x); ml <- mean(lx); sl <- sqrt(mean((lx - ml)^2))
  if (!is.finite(sl) || sl <= 0) return(fit_fail("lognormal", "zero spread"))
  list(model = "lognormal", label = MODEL_LABELS[["lognormal"]], ok = TRUE, k = 2,
       params = c(meanlog = ml, sdlog = sl),
       loglik = sum(dlnorm(x, ml, sl, log = TRUE)),
       cdf = function(q) plnorm(q, ml, sl), qf = function(p) qlnorm(p, ml, sl),
       pdf = function(v) dlnorm(v, ml, sl), rng = function(k) rlnorm(k, ml, sl))
}

fit_weibull <- function(x) {
  if (any(x <= 0)) return(fit_fail("weibull", "needs all values > 0"))
  if (sd(x) <= 0) return(fit_fail("weibull", "zero spread"))
  # Profile likelihood in the shape, on data scaled to max 1 (avoids overflow
  # when the coefficient of variation is tiny and the shape is very large).
  sc <- max(x); xs <- x / sc; lxs <- log(xs); n <- length(x)
  prof <- function(lk) {
    k <- exp(lk); lam_k <- mean(xs^k)
    if (!is.finite(lam_k) || lam_k <= 0) return(-Inf)
    n * log(k) - n * log(lam_k) + (k - 1) * sum(lxs) - n
  }
  o <- tryCatch(optimize(prof, c(log(0.05), log(1e7)), maximum = TRUE),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o$objective)) return(fit_fail("weibull", "fit did not converge"))
  k <- exp(o$maximum); lam <- mean(xs^k)^(1 / k) * sc
  ll <- sum(dweibull(x, k, lam, log = TRUE))
  if (!is.finite(ll)) return(fit_fail("weibull", "fit did not converge"))
  list(model = "weibull", label = MODEL_LABELS[["weibull"]], ok = TRUE, k = 2,
       params = c(shape = k, scale = lam), loglik = ll,
       cdf = function(q) pweibull(q, k, lam), qf = function(p) qweibull(p, k, lam),
       pdf = function(v) dweibull(v, k, lam), rng = function(m) rweibull(m, k, lam))
}

# Largest-extreme-value (Gumbel) MLE, solved on standardized data.
gumbel_max_mle <- function(x) {
  m <- mean(x); s <- sd(x)
  if (!is.finite(s) || s <= 0) return(NULL)
  z <- (x - m) / s
  g <- function(b) { w <- exp(-(z - max(z)) / b); b - mean(z) + sum(z * w) / sum(w) }
  r <- tryCatch(uniroot(g, c(0.02, 20), tol = 1e-10), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  b <- r$root
  mu <- -b * (log(mean(exp(-(z - max(z)) / b))) - max(z) / b)
  c(mu = m + mu * s, beta = b * s)
}

make_gumbel_max <- function(mu, b) {
  list(cdf = function(q) exp(-exp(-(q - mu) / b)),
       qf  = function(p) mu - b * log(-log(p)),
       pdf = function(v) { z <- (v - mu) / b; exp(-(z + exp(-z))) / b },
       rng = function(k) mu - b * log(-log(runif(k))))
}

fit_gumbel_max <- function(x) {
  p <- gumbel_max_mle(x)
  if (is.null(p)) return(fit_fail("gumbel_max", "fit did not converge"))
  f <- make_gumbel_max(p[["mu"]], p[["beta"]])
  c(list(model = "gumbel_max", label = MODEL_LABELS[["gumbel_max"]], ok = TRUE, k = 2,
         params = c(location = p[["mu"]], scale = p[["beta"]]),
         loglik = sum(log(f$pdf(x)))), f)
}

fit_gumbel_min <- function(x) {
  p <- gumbel_max_mle(-x)
  if (is.null(p)) return(fit_fail("gumbel_min", "fit did not converge"))
  g <- make_gumbel_max(p[["mu"]], p[["beta"]])
  f <- list(cdf = function(q) 1 - g$cdf(-q), qf = function(pr) -g$qf(1 - pr),
            pdf = function(v) g$pdf(-v), rng = function(k) -g$rng(k))
  list(model = "gumbel_min", label = MODEL_LABELS[["gumbel_min"]], ok = TRUE, k = 2,
       params = c(location = -p[["mu"]], scale = p[["beta"]]),
       loglik = sum(log(f$pdf(x))),
       cdf = f$cdf, qf = f$qf, pdf = f$pdf, rng = f$rng)
}

# Two-component normal mixture by EM (7.5.2 bimodal data). Component SDs are
# floored at one resolution step so a component cannot collapse onto a single
# tied value.
fit_mix2 <- function(x, res) {
  n <- length(x); s <- sd(x)
  if (n < 20 || !is.finite(s) || s <= 0) return(fit_fail("mix2", "needs n >= 20"))
  sfloor <- max(res, s * 1e-3)
  g <- x > median(x); if (!any(g) || all(g)) g <- x >= median(x)
  if (!any(g) || all(g)) return(fit_fail("mix2", "data not separable"))
  w <- mean(g); m1 <- mean(x[!g]); m2 <- mean(x[g])
  s1 <- max(sd(x[!g]), sfloor, na.rm = TRUE); s2 <- max(sd(x[g]), sfloor, na.rm = TRUE)
  ll_old <- -Inf
  for (it in 1:1000) {
    d1 <- (1 - w) * dnorm(x, m1, s1); d2 <- w * dnorm(x, m2, s2)
    tot <- d1 + d2
    if (any(!is.finite(tot)) || any(tot <= 0)) return(fit_fail("mix2", "EM failed"))
    r <- d2 / tot
    ll <- sum(log(tot))
    w  <- mean(r)
    if (w < 0.02 || w > 0.98) return(fit_fail("mix2", "one component vanished (data look unimodal)"))
    m1 <- sum((1 - r) * x) / sum(1 - r); m2 <- sum(r * x) / sum(r)
    s1 <- max(sqrt(sum((1 - r) * (x - m1)^2) / sum(1 - r)), sfloor)
    s2 <- max(sqrt(sum(r * (x - m2)^2) / sum(r)), sfloor)
    if (abs(ll - ll_old) < 1e-9 * (1 + abs(ll))) break
    ll_old <- ll
  }
  cdf <- function(q) (1 - w) * pnorm(q, m1, s1) + w * pnorm(q, m2, s2)
  lo <- min(m1 - 12 * s1, m2 - 12 * s2); hi <- max(m1 + 12 * s1, m2 + 12 * s2)
  qf <- function(p) vapply(p, function(pp)
    uniroot(function(q) cdf(q) - pp, c(lo, hi), tol = 1e-12 * (abs(hi) + 1))$root, 0)
  list(model = "mix2", label = MODEL_LABELS[["mix2"]], ok = TRUE, k = 5,
       params = c(weight2 = w, mean1 = m1, sd1 = s1, mean2 = m2, sd2 = s2),
       loglik = sum(log((1 - w) * dnorm(x, m1, s1) + w * dnorm(x, m2, s2))),
       cdf = cdf, qf = qf,
       pdf = function(v) (1 - w) * dnorm(v, m1, s1) + w * dnorm(v, m2, s2),
       rng = function(k) { c2 <- runif(k) < w; ifelse(c2, rnorm(k, m2, s2), rnorm(k, m1, s1)) })
}

fit_model <- function(model, x, res) {
  switch(model,
         normal     = fit_normal(x),
         lognormal  = fit_lognormal(x),
         weibull    = fit_weibull(x),
         gumbel_max = fit_gumbel_max(x),
         gumbel_min = fit_gumbel_min(x),
         mix2       = fit_mix2(x, res))
}

# Anderson-Darling statistic against a fully specified (fitted) cdf.
ad_stat <- function(x, cdf) {
  n <- length(x); u <- pmin(pmax(cdf(sort(x)), 1e-12), 1 - 1e-12)
  i <- seq_len(n)
  -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u))))
}

# Anderson-Darling normality test with estimated mean/sd (Stephens 1974/86).
ad_normal_test <- function(x) {
  n <- length(x)
  A <- ad_stat(x, function(q) pnorm(q, mean(x), sd(x)))
  A2 <- A * (1 + 0.75 / n + 2.25 / n^2)
  p <- if (A2 < 0.2) 1 - exp(-13.436 + 101.14 * A2 - 223.73 * A2^2)
       else if (A2 < 0.34) 1 - exp(-8.318 + 42.796 * A2 - 59.938 * A2^2)
       else if (A2 < 0.6) exp(0.9177 - 4.279 * A2 - 1.38 * A2^2)
       else exp(1.2937 - 5.709 * A2 + 0.0186 * A2^2)
  list(statistic = A, p.value = min(max(p, 0), 1))
}

compare_models <- function(x, res) {
  fits <- lapply(names(MODEL_LABELS), fit_model, x = x, res = res)
  names(fits) <- names(MODEL_LABELS)
  tab <- do.call(rbind, lapply(fits, function(f) {
    if (!isTRUE(f$ok)) {
      return(data.frame(key = f$model, Model = f$label, Parameters = paste("not fitted:", f$msg),
                        LogLik = NA_real_, AIC = NA_real_, BIC = NA_real_, AD = NA_real_,
                        stringsAsFactors = FALSE))
    }
    data.frame(key = f$model, Model = f$label,
               Parameters = paste(sprintf("%s = %.8g", names(f$params), f$params), collapse = ", "),
               LogLik = f$loglik, AIC = 2 * f$k - 2 * f$loglik,
               BIC = log(length(x)) * f$k - 2 * f$loglik,
               AD = ad_stat(x, f$cdf), stringsAsFactors = FALSE)
  }))
  list(fits = fits, table = tab)
}

# =====================================================================
# Indices (7.6), proportion out of spec (7.6.2.3), CIs (8.2)
# =====================================================================

safe_div <- function(a, b) if (is.na(a) || is.na(b) || b <= 0) NA_real_ else a / b

# use_pct = TRUE applies the 7.6.1 percentile formulas, taking the percentiles
# from the fitted distribution; for a fitted normal this matches 7.6.2 to about
# five significant figures.
indices_for <- function(fit, x, L, U, use_pct = fit$model != "normal") {
  if (!use_pct) {
    # 7.6.2: sample mean and sample standard deviation S
    xbar <- mean(x); s <- sd(x)
    Pm   <- if (!is.na(L) && !is.na(U)) safe_div(U - L, 6 * s) else NA_real_
    PmkU <- if (!is.na(U)) safe_div(U - xbar, 3 * s) else NA_real_
    PmkL <- if (!is.na(L)) safe_div(xbar - L, 3 * s) else NA_real_
    q <- c(xbar - 3 * s, xbar, xbar + 3 * s)
  } else {
    # 7.6.1: percentiles of the identified (fitted) distribution
    q <- fit$qf(c(P_LO, 0.5, P_HI))
    Pm   <- if (!is.na(L) && !is.na(U)) safe_div(U - L, q[3] - q[1]) else NA_real_
    PmkU <- if (!is.na(U)) safe_div(U - q[2], q[3] - q[2]) else NA_real_
    PmkL <- if (!is.na(L)) safe_div(q[2] - L, q[2] - q[1]) else NA_real_
  }
  Pmk <- suppressWarnings(min(c(PmkU, PmkL), na.rm = TRUE))
  if (!is.finite(Pmk)) Pmk <- NA_real_
  list(Pm = Pm, PmkU = PmkU, PmkL = PmkL, Pmk = Pmk,
       X0135 = q[1], X50 = q[2], X99865 = q[3])
}

prop_out <- function(fit, L, U) {
  lo <- if (!is.na(L)) fit$cdf(L) else 0
  hi <- if (!is.na(U)) 1 - fit$cdf(U) else 0
  c(below = lo, above = hi, total = lo + hi)
}

# 8.2.2 approximate (1 - alpha) intervals for normal data
ci_normal <- function(n, idx, alpha) {
  z <- qnorm(1 - alpha / 2)
  gen <- function(P) if (is.na(P)) c(NA_real_, NA_real_) else
    P + c(-1, 1) * z * sqrt(1 / (9 * n) + P^2 / (2 * n - 2))
  pm <- if (is.na(idx$Pm)) c(NA_real_, NA_real_) else
    idx$Pm * sqrt(c(qchisq(alpha / 2, n - 1), qchisq(1 - alpha / 2, n - 1)) / (n - 1))
  list(Pm = pm, PmkU = gen(idx$PmkU), PmkL = gen(idx$PmkL), Pmk = gen(idx$Pmk),
       method = "8.2.2 approximate formulas")
}

# Non-normal: 8.2.3 says a CI requires the distribution to be established; it
# gives no formula. A parametric bootstrap from the fitted distribution is
# used (simulated samples rounded to the measurement resolution and refitted).
ci_bootstrap <- function(fit, n, L, U, alpha, B, res) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(22514)
  sims <- vapply(seq_len(B), function(b) {
    xs <- round(fit$rng(n) / res) * res
    f2 <- tryCatch(fit_model(fit$model, xs, res), error = function(e) list(ok = FALSE))
    if (!isTRUE(f2$ok)) return(rep(NA_real_, 4))
    i2 <- tryCatch(indices_for(f2, xs, L, U), error = function(e) NULL)
    if (is.null(i2)) return(rep(NA_real_, 4))
    c(i2$Pm, i2$PmkU, i2$PmkL, i2$Pmk)
  }, numeric(4))
  qs <- function(v) if (all(is.na(v))) c(NA_real_, NA_real_) else
    unname(quantile(v, c(alpha / 2, 1 - alpha / 2), na.rm = TRUE))
  failed <- sum(is.na(sims[4, ]))
  list(Pm = qs(sims[1, ]), PmkU = qs(sims[2, ]), PmkL = qs(sims[3, ]), Pmk = qs(sims[4, ]),
       method = sprintf("parametric bootstrap, B = %d%s", B,
                        if (failed > 0) sprintf(" (%d refits failed)", failed) else ""))
}

# Clause 9: decide using the confidence interval, not the point estimate.
verdict <- function(ci, minval) {
  if (is.na(minval) || any(is.na(ci))) return("")
  if (ci[1] >= minval) "meets minimum (whole CI above)"
  else if (ci[2] < minval) "does NOT meet minimum (whole CI below)"
  else "inconclusive (CI spans minimum)"
}

# =====================================================================
# Run chart stability tests (7.2.2, ISO 7870-2 style)
# =====================================================================
run_tests <- function(x) {
  n <- length(x); cl <- mean(x)
  mr <- abs(diff(x)); mrbar <- mean(mr)
  ucl <- cl + 2.66 * mrbar; lcl <- cl - 2.66 * mrbar
  flag <- character(n)
  beyond <- which(x > ucl | x < lcl)
  flag[beyond] <- "beyond limits"
  side <- sign(x - cl)
  r <- rle(side)
  ends <- cumsum(r$lengths)
  for (j in which(r$lengths >= 9 & r$values != 0)) {
    idx <- (ends[j] - r$lengths[j] + 1):ends[j]
    flag[idx[9:length(idx)]] <- ifelse(flag[idx[9:length(idx)]] == "", "9 on one side", flag[idx[9:length(idx)]])
  }
  d <- sign(diff(x)); rd <- rle(d); ed <- cumsum(rd$lengths)
  for (j in which(rd$lengths >= 5 & rd$values != 0)) {
    last <- ed[j] + 1
    flag[last] <- ifelse(flag[last] == "", "6 trending", flag[last])
  }
  mr_ucl <- 3.267 * mrbar
  mr_flag <- which(mr > mr_ucl) + 1
  list(cl = cl, ucl = ucl, lcl = lcl, mrbar = mrbar, mr_ucl = mr_ucl,
       flag = flag, mr_flag = mr_flag)
}

# =====================================================================
# Demo datasets — SYNTHETIC, generated for this tool (simulated with a
# fixed seed, then rounded to the stated resolution). Not from ISO 22514-3.
#   A: shaft diameter, mm, resolution 0.0001, L = 24.990, U = 25.010 (normal)
#   B: radial runout, um, resolution 0.1, U = 25 only (right-skewed)
#   C: moulded length from a 2-cavity tool, mm, resolution 0.001,
#      L = 49.800, U = 50.200; cavities interleaved (bimodal)
# =====================================================================
DEMO_NORMAL <- c(25.0038, 24.9996, 25.0017, 25.0022, 24.9979, 25.0041, 25.0019, 25.0020, 24.9994, 25.0008,
25.0010, 24.9997, 25.0018, 24.9966, 24.9972, 25.0035, 25.0026, 25.0030, 24.9995, 25.0027,
25.0003, 25.0003, 24.9993, 25.0015, 25.0048, 25.0013, 24.9993, 25.0016, 25.0023, 25.0050,
25.0040, 25.0024, 24.9996, 25.0043, 25.0004, 25.0043, 25.0020, 25.0014, 25.0015, 24.9975,
25.0000, 24.9982, 24.9987, 25.0009, 25.0039, 25.0016, 25.0005, 24.9983, 24.9999, 25.0047,
25.0062, 25.0006, 25.0005, 24.9993, 25.0032, 25.0014, 25.0022, 25.0010, 25.0029, 25.0029,
24.9991, 25.0013, 25.0026, 24.9990, 25.0034, 25.0037, 25.0020, 25.0020, 25.0026, 25.0021,
24.9996, 24.9997, 25.0025, 25.0014, 24.9997, 25.0012, 25.0027, 25.0037, 25.0004, 25.0003,
24.9995, 25.0040, 25.0004, 25.0046, 25.0018, 25.0018, 24.9978, 25.0015, 24.9979, 24.9977,
25.0009, 25.0017, 25.0016, 24.9965, 25.0026, 24.9998, 25.0039, 24.9997, 25.0030, 25.0057)

DEMO_SKEWED <- c(6.3, 10.5, 10.0, 5.5, 8.3, 9.5, 6.3, 3.5, 4.7, 3.1,
5.4, 8.0, 6.6, 5.4, 7.3, 6.8, 11.8, 7.8, 4.4, 3.8,
11.2, 10.7, 9.7, 7.6, 8.8, 8.5, 13.2, 9.5, 4.3, 5.8,
2.8, 7.4, 3.4, 9.7, 6.2, 4.6, 3.8, 5.3, 5.1, 10.7,
5.0, 5.9, 6.3, 6.5, 6.4, 8.3, 2.8, 4.6, 4.0, 6.7,
4.5, 7.5, 5.9, 9.9, 12.6, 11.2, 7.5, 8.3, 5.4, 3.8,
9.8, 6.9, 6.2, 5.9, 6.4, 4.4, 6.1, 5.5, 12.6, 8.8,
6.3, 5.8, 8.0, 6.9, 4.4, 4.9, 5.1, 4.3, 5.7, 6.9,
5.6, 5.8, 7.9, 6.7, 4.9, 8.4, 4.5, 10.9, 3.5, 6.0,
6.6, 10.4, 7.3, 3.8, 3.8, 9.5, 10.2, 6.3, 4.0, 2.5)

DEMO_BIMODAL <- c(49.950, 50.004, 49.993, 50.078, 50.000, 50.021, 49.989, 50.012, 49.961, 50.041,
49.984, 50.052, 49.961, 50.025, 49.981, 50.035, 49.955, 50.063, 49.981, 50.038,
49.955, 50.037, 49.967, 50.027, 49.974, 50.040, 49.957, 50.018, 49.971, 50.026,
49.978, 50.023, 49.996, 50.043, 49.991, 50.026, 49.964, 50.076, 49.982, 50.044,
49.939, 50.058, 49.958, 50.041, 49.964, 50.051, 49.957, 50.048, 49.975, 50.043,
49.948, 50.064, 49.988, 50.030, 49.977, 50.052, 49.955, 50.041, 49.936, 50.030,
49.936, 50.027, 49.956, 50.064, 49.967, 50.048, 49.975, 50.031, 49.970, 50.028,
49.956, 50.075, 49.967, 50.037, 49.957, 50.022, 49.986, 50.042, 49.962, 50.008,
49.954, 50.057, 49.969, 50.020, 49.963, 50.020, 49.961, 50.063, 49.939, 50.029,
49.924, 50.034, 49.946, 50.043, 49.973, 50.028, 49.972, 50.047, 49.962, 50.026)

DEMOS <- list(
  A = list(label = "A \u00b7 Normal", text = paste(sprintf("%.4f", DEMO_NORMAL), collapse = "\n"),
           L = 24.990, U = 25.010, model = "pct_auto",
           part = "Demo A - drive shaft (synthetic data)", characteristic = "Diameter (mm)"),
  B = list(label = "B \u00b7 Skewed", text = paste(sprintf("%.1f", DEMO_SKEWED), collapse = "\n"),
           L = NA, U = 25, model = "pct_auto",
           part = "Demo B - spindle hub (synthetic data)", characteristic = "Radial runout (um)"),
  C = list(label = "C \u00b7 Bimodal", text = paste(sprintf("%.3f", DEMO_BIMODAL), collapse = "\n"),
           L = 49.800, U = 50.200, model = "pct_auto",
           part = "Demo C - 2-cavity moulded clip (synthetic data)", characteristic = "Length (mm)")
)

# =====================================================================
# Analysis: everything computed once per Analyze click
# =====================================================================
analyze_study <- function(x, tokens, L, U, res_in, model_in, conf, B,
                          trunc_cens, uMS, UMP, min_Pm, min_Pmk, header = NULL, bad = character()) {
  n <- length(x)
  res_detected <- 10^(-decimals_of(tokens))
  res <- if (!is.na(res_in) && res_in > 0) res_in else res_detected
  d <- res_decimals(res)
  xbar <- mean(x); s <- sd(x)
  alpha <- 1 - conf

  cmp <- compare_models(x, res)
  # BIC (stronger penalty on extra parameters) so the 5-parameter mixture is
  # only suggested when the data are clearly bimodal.
  okr <- !is.na(cmp$table$BIC)
  best <- if (any(okr)) cmp$table$key[okr][which.min(cmp$table$BIC[okr])] else "normal"
  model <- if (model_in %in% c("auto", "pct_auto")) best else model_in
  use_pct <- model_in == "pct_auto" || model != "normal"
  fit <- cmp$fits[[model]]

  checks <- list()
  add <- function(status, text) checks[[length(checks) + 1]] <<- list(status = status, text = text)

  # 5.2 / 5.5 sample size
  if (n < 30) add("FAIL", sprintf("n = %d. Fewer than 30 consecutive results shall not be used to conclude acceptance of machine performance (5.5); 30 is the minimum this document recommends (5.2). Results below are NOT VALID for acceptance.", n))
  else if (n < 100) add("CAUTION", sprintf("n = %d. The number specified is usually 100 (5.2); confidence intervals are wider than the about +/-12%% (90%% confidence) quoted for n = 100. Smaller numbers, e.g. 50, may be used for process audits.", n))
  else add("OK", sprintf("n = %d meets the usual number of 100 parts (5.2).", n))
  if (model != "normal" && n < 100) add("CAUTION", "A non-normal model is in use: for non-normal patterns the number of parts should be at least 100 (5.2).")
  add("INFO", "Results must be consecutive parts from an uninterrupted run under repeatability conditions (5.5).")

  # 5.4 resolution
  res_txt <- sprintf("Measurement resolution used: %s (%s).", format(res, scientific = FALSE),
                     if (!is.na(res_in) && res_in > 0) "entered" else "detected from the number of recorded decimals")
  if (!is.na(L) && !is.na(U)) {
    lim20 <- (U - L) / 20
    if (res < lim20 * (1 - 1e-9)) add("OK", paste(res_txt, sprintf("Resolution is lower than 1/20 of the specification interval (%s) (5.4).", format(signif(lim20, 6), scientific = FALSE))))
    else add("FAIL", paste(res_txt, sprintf("The resolution shall be lower than 1/20 of the specification interval (%s) (5.4); this is not met.", format(signif(lim20, 6), scientific = FALSE))))
  } else {
    add("INFO", paste(res_txt, "One-sided specification: check the 1/20 resolution rule (5.4) against the applicable interval yourself."))
  }

  # 5.4 measurement uncertainty
  if (!is.na(uMS)) {
    r <- uMS / s
    add(if (r < 0.10) "OK" else "CAUTION",
        sprintf("u_MS / S = %.1f%%. Ideally u_MS should be less than 10%% of the standard deviation of the characteristic (5.4).", 100 * r))
  } else add("INFO", "u_MS not entered: the measurement system should ideally have u_MS < 10% of the characteristic's standard deviation (5.4).")
  if (!is.na(UMP) && !is.na(L) && !is.na(U)) {
    r <- UMP / (U - L)
    add(if (r <= 0.15) "OK" else "FAIL",
        sprintf("U_MP / tolerance = %.1f%%. Up to 15%% may be regarded as acceptable, dependent on application; above 15%% the measurement process should be regarded as inappropriate (5.4).", 100 * r))
  } else if (is.na(UMP)) add("INFO", "U_MP not entered: expanded measurement-process uncertainty should not exceed 15% of the tolerance (5.4; see ISO 22514-7).")

  # 7.3.2 normality and discreteness
  sw <- if (n >= 3 && n <= 5000) shapiro.test(x) else NULL
  adn <- if (n >= 8) ad_normal_test(x) else NULL
  coarse <- res > s / 5

  # 7.5.3 / 7.5.4
  if (trunc_cens) add("FAIL", "Data marked as truncated or censored: the formulae from 7.6 should not be applied (7.5.3 / 7.5.4). Indices are withheld; seek specialist advice.")

  if (!isTRUE(fit$ok)) {
    add("FAIL", sprintf("Selected model '%s' could not be fitted (%s). Choose another model.", MODEL_LABELS[[model]], fit$msg))
    idx <- NULL; ci <- NULL; prop <- NULL
  } else if (trunc_cens) {
    idx <- NULL; ci <- NULL; prop <- prop_out(fit, L, U)
  } else {
    idx <- indices_for(fit, x, L, U, use_pct)
    ci <- if (model == "normal") ci_normal(n, idx, alpha) else ci_bootstrap(fit, n, L, U, alpha, B, res)
    prop <- prop_out(fit, L, U)
  }

  if (!is.null(header)) add("INFO", sprintf("CSV header row '%s' detected and skipped.", header))
  if (length(bad)) add("CAUTION", sprintf("%d non-numeric entr%s ignored: %s", length(bad), if (length(bad) == 1) "y" else "ies",
                                          paste(head(bad, 5), collapse = ", ")))

  list(x = x, n = n, L = L, U = U, res = res, d = d, xbar = xbar, s = s,
       conf = conf, alpha = alpha, model = model, model_in = model_in, best = best, use_pct = use_pct,
       fit = fit, cmp = cmp, idx = idx, ci = ci, prop = prop,
       sw = sw, adn = adn, coarse = coarse, checks = checks,
       classes = iso_classes(x, res), runs = run_tests(x),
       trunc_cens = trunc_cens, valid = n >= 30 && !trunc_cens && isTRUE(fit$ok),
       min_Pm = min_Pm, min_Pmk = min_Pmk)
}


# =====================================================================
# Theme palette and plots (shared by the app and the HTML report)
# =====================================================================
PAL <- list(
  dark  = list(fg = "#E6EEF6", muted = "#A9BCCF", grid = "#1C3550", data = "#19C3B1",
               fit = "#F5A623", limit = "#F1F5F9", ctrl = "#FF6B7A", ref = "#5E7690", edge = "#0F2236"),
  light = list(fg = "#13263A", muted = "#46596D", grid = "#E2E9F0", data = "#0E9384",
               fit = "#D97706", limit = "#13263A", ctrl = "#D92D20", ref = "#94A3B8", edge = "#FFFFFF")
)

# Transparent background in the app (plots take the card colour in both
# light and dark mode); white in the report.
theme_tool <- function(pc, transparent = TRUE, base_size = if (transparent) 15 else 13) {
  bg <- if (transparent) element_blank() else element_rect(fill = "white", colour = NA)
  theme_minimal(base_size = base_size) +
    theme(plot.background = bg, panel.background = element_blank(),
          panel.grid.major = element_line(colour = pc$grid, linewidth = 0.4),
          panel.grid.minor = element_blank(),
          text = element_text(colour = pc$fg), axis.text = element_text(colour = pc$muted),
          axis.title = element_text(colour = pc$muted),
          plot.title = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(colour = pc$muted, size = rel(0.82), lineheight = 1.15),
          plot.caption = element_text(colour = pc$muted, size = rel(0.75)),
          plot.title.position = "plot", legend.position = "none")
}

# ---- Vector (SVG) rendering ---------------------------------------------
# Plots are drawn as inline SVG so text stays sharp at any screen scaling or
# zoom (bitmap PNGs look soft, especially light text on a dark background).
# Width/height are chosen so 1 pt in the plot is about 1 px on screen at the
# typical card width; the SVG then scales to fit its container.
HAS_SVG <- requireNamespace("svglite", quietly = TRUE)

svg_html <- function(p, w_px = 1030, h_px = 430, bg = "transparent") {
  s <- svglite::svgstring(width = w_px / 72, height = h_px / 72, bg = bg, standalone = FALSE)
  on.exit(if (dev.cur() > 1) try(dev.off(), silent = TRUE))
  print(p)
  dev.off(); on.exit()
  svg <- paste(s(), collapse = "\n")
  svg <- sub("width='[0-9.]+pt' height='[0-9.]+pt'", "width='100%' preserveAspectRatio='xMidYMid meet'", svg)
  paste0("<div class='svg-plot'>", svg, "</div>")
}

x_range_with_limits <- function(st, extra = numeric()) {
  range(c(st$x, st$L, st$U, extra), na.rm = TRUE)
}

add_limits <- function(p, st, y, pc) {
  if (!is.na(st$L)) p <- p + geom_vline(xintercept = st$L, linewidth = 1.1, colour = pc$limit) +
      annotate("text", x = st$L, y = y, label = "L", hjust = -0.6, fontface = "bold.italic", colour = pc$limit)
  if (!is.na(st$U)) p <- p + geom_vline(xintercept = st$U, linewidth = 1.1, colour = pc$limit) +
      annotate("text", x = st$U, y = y, label = "U", hjust = 1.6, fontface = "bold.italic", colour = pc$limit)
  p
}

plot_run <- function(st, pc = PAL$light, title = TRUE, transparent = TRUE) {
  rt <- st$runs
  df <- data.frame(i = seq_along(st$x), value = st$x, sig = rt$flag != "")
  ggplot(df, aes(i, value)) +
    geom_hline(yintercept = c(rt$lcl, rt$ucl), linetype = "22", colour = pc$ctrl, linewidth = 0.6) +
    geom_hline(yintercept = rt$cl, linetype = "dashed", colour = pc$muted, linewidth = 0.5) +
    geom_line(colour = pc$data, linewidth = 0.6, alpha = 0.85) +
    geom_point(aes(colour = sig), size = 1.9) +
    scale_colour_manual(values = c(`FALSE` = pc$data, `TRUE` = pc$ctrl)) +
    labs(title = if (title) "Run chart (7.2)", x = "Observation number (i)", y = "Measured value",
         subtitle = "Dashed: mean \u00b7 dotted: I-MR control limits \u00b7 red: signals") +
    theme_tool(pc, transparent)
}

plot_hist <- function(st, pc = PAL$light, title = TRUE, transparent = TRUE) {
  cl <- st$classes
  xr <- x_range_with_limits(st, cl$breaks)
  pad <- 0.03 * diff(xr); xr <- xr + c(-pad, pad)
  counts <- hist(st$x, breaks = cl$breaks, plot = FALSE, right = TRUE)$counts
  y_max <- max(counts) * 1.15
  p <- ggplot(data.frame(x = st$x), aes(x)) +
    geom_histogram(breaks = cl$breaks, closed = "right", fill = pc$data, colour = pc$edge, linewidth = 0.4, alpha = 0.9) +
    coord_cartesian(xlim = xr, ylim = c(0, y_max)) +
    labs(title = if (title) "Histogram (7.3)", x = "Measured value", y = "Absolute frequency (f)",
         subtitle = sprintf("%d classes \u00b7 width %s (7.3.4)", cl$k, format(cl$width, scientific = FALSE))) +
    theme_tool(pc, transparent)
  if (isTRUE(st$fit$ok)) {
    gx <- seq(xr[1], xr[2], length.out = 600)
    gy <- st$fit$pdf(gx) * st$n * cl$width
    gy[!is.finite(gy)] <- NA
    p <- p + geom_line(data = data.frame(gx, gy), aes(gx, gy), inherit.aes = FALSE,
                       colour = pc$fit, linewidth = 1.1, na.rm = TRUE) +
      labs(caption = paste("Curve: fitted", st$fit$label))
  }
  add_limits(p, st, y_max * 0.97, pc)
}

PROB_TICKS <- c(0.1, 1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 99, 99.9)

plot_prob <- function(st, pc = PAL$light, title = TRUE, transparent = TRUE) {
  xs <- sort(st$x); n <- st$n
  df <- data.frame(x = xs, y = qnorm((seq_len(n) - 0.5) / n))
  ext <- if (!is.null(st$idx)) c(st$idx$X0135, st$idx$X99865) else numeric()
  xr <- x_range_with_limits(st, ext); pad <- 0.03 * diff(xr); xr <- xr + c(-pad, pad)
  p <- ggplot(df, aes(x, y)) +
    geom_hline(yintercept = qnorm(c(P_LO, P_HI)), linetype = "22", colour = pc$ref)
  if (isTRUE(st$fit$ok)) {
    gx <- seq(xr[1], xr[2], length.out = 800)
    gy <- qnorm(pmin(pmax(st$fit$cdf(gx), 1e-6), 1 - 1e-6))
    p <- p + geom_line(data = data.frame(gx, gy), aes(gx, gy), colour = pc$fit, linewidth = 1)
  }
  p <- p + geom_point(colour = pc$data, size = 1.9) +
    scale_y_continuous(breaks = qnorm(PROB_TICKS / 100), labels = PROB_TICKS) +
    coord_cartesian(xlim = xr, ylim = qnorm(c(0.0005, 0.9995))) +
    labs(title = if (title) "Probability plot (7.4)", x = "Measured value", y = "Probability (P) in percent",
         subtitle = sprintf("Normal probability scale \u00b7 line: fitted %s \u00b7 dotted: 0.135%% / 99.865%%",
                            if (isTRUE(st$fit$ok)) st$fit$label else "model")) +
    theme_tool(pc, transparent)
  add_limits(p, st, qnorm(0.998), pc)
}

indices_df <- function(st) {
  if (is.null(st$idx)) return(NULL)
  f  <- function(v) if (is.na(v)) "-" else sprintf("%.3f", v)
  fc <- function(ci) if (any(is.na(ci))) "-" else sprintf("[%.3f, %.3f]", ci[1], ci[2])
  keys <- c("Pm", "PmkU", "PmkL", "Pmk")
  mins <- c(st$min_Pm, st$min_Pmk, st$min_Pmk, st$min_Pmk)
  df <- data.frame(
    Index = c("Pm", "Pmk (U)", "Pmk (L)", "Pmk (min)"),
    Estimate = vapply(keys, function(k) f(st$idx[[k]]), ""),
    CI = vapply(keys, function(k) fc(st$ci[[k]]), ""),
    stringsAsFactors = FALSE, check.names = FALSE)
  names(df)[3] <- sprintf("%g%% CI", 100 * st$conf)
  if (!is.na(st$min_Pm) || !is.na(st$min_Pmk)) {
    df$`Clause 9 check` <- vapply(seq_along(keys), function(i)
      if (keys[i] %in% c("PmkU", "PmkL")) "" else verdict(st$ci[[keys[i]]], mins[i]), "")
  }
  if (!st$valid) df$Estimate <- paste(df$Estimate, "(NOT VALID)")
  rownames(df) <- NULL
  df
}

summary_lines <- function(st) {
  c(sprintf("n                       = %d", st$n),
    sprintf("Resolution              = %s", format(st$res, scientific = FALSE)),
    sprintf("Mean (X-bar)            = %s", fmt_dec(st$xbar, st$d + 1)),
    sprintf("Std dev (S)             = %s", fmt_dec(st$s, st$d + 3)),
    sprintf("Min / Max               = %s / %s", fmt_dec(min(st$x), st$d), fmt_dec(max(st$x), st$d)),
    sprintf("Distinct values         = %d", length(unique(st$x))),
    "",
    "Rounding per 7.3.3: mean to one decimal place more than the resolution,",
    "standard deviation to three more digits.")
}


STATUS_CLASS <- c(OK = "ok", CAUTION = "caution", FAIL = "fail", INFO = "info")

check_html <- function(checks, inline_style = FALSE) {
  st <- vapply(checks, `[[`, "", "status")
  tx <- htmltools::htmlEscape(vapply(checks, `[[`, "", "text"))
  if (inline_style) {
    col <- c(OK = "#067647", CAUTION = "#B54708", FAIL = "#B42318", INFO = "#475467")
    return(paste0("<p><b style='color:", col[st], "'>", st, ":</b> ", tx, "</p>", collapse = "\n"))
  }
  paste0("<div class='check-row'><span class='pill pill-", STATUS_CLASS[st], "'>", st,
         "</span><span>", tx, "</span></div>", collapse = "\n")
}

# ---- Readout tiles -------------------------------------------------------
GAUGE_MAX <- 3

tile_html <- function(label, value, sub = "", gauge = NULL, state = "neutral", icon = NULL) {
  g <- if (!is.null(gauge) && !is.na(gauge$v)) {
    w <- max(0, min(100, 100 * gauge$v / GAUGE_MAX))
    mk <- if (!is.null(gauge$min) && !is.na(gauge$min))
      sprintf("<i class='gauge-min' style='left:%.1f%%' title='agreed minimum'></i>", 100 * min(gauge$min, GAUGE_MAX) / GAUGE_MAX) else ""
    ticks <- paste0(sprintf("<b style='left:%.1f%%'></b>", 100 * (1:2) / GAUGE_MAX), collapse = "")
    sprintf("<div class='gauge'><span style='width:%.1f%%'></span>%s%s</div>", w, ticks, mk)
  } else "<div class='gauge gauge-empty'></div>"
  sprintf("<div class='readout readout-%s'><div class='readout-label'>%s%s</div><div class='readout-value'>%s</div><div class='readout-sub'>%s</div>%s</div>",
          state, if (is.null(icon)) "" else as.character(icon), label, value, sub, g)
}

tile_state <- function(ci, minval) {
  if (is.na(minval) || any(is.na(ci))) return("neutral")
  if (ci[1] >= minval) "pass" else if (ci[2] < minval) "fail" else "warn"
}

ppm_text <- function(p) {
  ppm <- p * 1e6
  if (ppm < 0.01) "< 0.01" else if (ppm < 10) sprintf("%.2f", ppm) else if (ppm < 1000) sprintf("%.0f", ppm) else format(round(ppm), big.mark = ",")
}


STATUS_CLASS <- c(OK = "ok", CAUTION = "caution", FAIL = "fail", INFO = "info")

check_html <- function(checks, inline_style = FALSE) {
  st <- vapply(checks, `[[`, "", "status")
  tx <- htmltools::htmlEscape(vapply(checks, `[[`, "", "text"))
  if (inline_style) {
    col <- c(OK = "#067647", CAUTION = "#B54708", FAIL = "#B42318", INFO = "#475467")
    return(paste0("<p><b style='color:", col[st], "'>", st, ":</b> ", tx, "</p>", collapse = "\n"))
  }
  paste0("<div class='check-row'><span class='pill pill-", STATUS_CLASS[st], "'>", st,
         "</span><span>", tx, "</span></div>", collapse = "\n")
}

# ---- Readout tiles -------------------------------------------------------
GAUGE_MAX <- 3

tile_html <- function(label, value, sub = "", gauge = NULL, state = "neutral") {
  g <- if (!is.null(gauge) && !is.na(gauge$v)) {
    w <- max(0, min(100, 100 * gauge$v / GAUGE_MAX))
    mk <- if (!is.null(gauge$min) && !is.na(gauge$min))
      sprintf("<i class='gauge-min' style='left:%.1f%%' title='agreed minimum'></i>", 100 * min(gauge$min, GAUGE_MAX) / GAUGE_MAX) else ""
    ticks <- paste0(sprintf("<b style='left:%.1f%%'></b>", 100 * (1:2) / GAUGE_MAX), collapse = "")
    sprintf("<div class='gauge'><span style='width:%.1f%%'></span>%s%s</div>", w, ticks, mk)
  } else "<div class='gauge gauge-empty'></div>"
  sprintf("<div class='readout readout-%s'><div class='readout-label'>%s</div><div class='readout-value'>%s</div><div class='readout-sub'>%s</div>%s</div>",
          state, label, value, sub, g)
}

tile_state <- function(ci, minval) {
  if (is.na(minval) || any(is.na(ci))) return("neutral")
  if (ci[1] >= minval) "pass" else if (ci[2] < minval) "fail" else "warn"
}

ppm_text <- function(p) {
  ppm <- p * 1e6
  if (ppm < 0.01) "&lt; 0.01" else if (ppm < 10) sprintf("%.2f", ppm) else if (ppm < 1000) sprintf("%.0f", ppm) else format(round(ppm), big.mark = ",")
}


# =====================================================================
# Theme: "instrument panel" - deep navy, precision teal, amber accents.
# Brand colours live here so they can be changed in one place.
# =====================================================================
BRAND <- list(
  navy = "#0B1A2B", panel_dark = "#0F2236", line_dark = "#1E3A57",
  teal = "#19C3B1", teal_deep = "#0E9384", amber = "#F5A623",
  red = "#FF6B7A", green = "#3DD68C",
  bg_light = "#EEF3F7", panel_light = "#FFFFFF", line_light = "#D5DFE9", ink = "#13263A"
)

TOOL_CSS <- sprintf("
:root, [data-bs-theme='light'] {
  --tool-bg: %s; --tool-panel: %s; --tool-line: %s; --tool-accent: %s; --tool-amber: #C77700;
  --tool-glow: rgba(14,147,132,.18); --tool-readout: %s;
}
[data-bs-theme='dark'] {
  --tool-bg: %s; --tool-panel: %s; --tool-line: %s; --tool-accent: %s; --tool-amber: %s;
  --tool-glow: rgba(25,195,177,.28); --tool-readout: #F1F7FC;
  --bs-body-bg: %s; --bs-body-color: #DCE7F2; --bs-secondary-color: #8EA3B8;
  --bs-border-color: %s; --bs-emphasis-color: #FFFFFF; --bs-tertiary-bg: #13293F;
  --bs-primary: %s; --bs-primary-rgb: 25,195,177; --bs-link-color: %s; --bs-link-hover-color: #7FE6DA;
  --bs-link-color-rgb: 25,195,177;
}
body { background: var(--tool-bg); }
.brand { display:flex; align-items:center; gap:.85rem; width:100%%; padding:.7rem 1.25rem; min-height:64px;
  background: linear-gradient(90deg, #0B1A2B 0%%, #10273F 60%%, #0B1A2B 100%%);
  border-bottom: 1px solid #1E3A57; box-shadow: 0 1px 0 rgba(25,195,177,.35); position:relative; z-index:2; }
.brand-mark { width:34px; height:34px; border-radius:50%%; border:2px solid %s; position:relative;
  box-shadow: 0 0 12px rgba(25,195,177,.55), inset 0 0 8px rgba(25,195,177,.35); flex:none; }
.brand-mark::before, .brand-mark::after { content:''; position:absolute; background:%s; }
.brand-mark::before { left:50%%; top:3px; bottom:3px; width:1.5px; transform:translateX(-50%%); }
.brand-mark::after { top:50%%; left:3px; right:3px; height:1.5px; transform:translateY(-50%%); }
.brand-dot { position:absolute; width:7px; height:7px; border-radius:50%%; background:%s;
  left:50%%; top:50%%; transform:translate(-50%%,-50%%); box-shadow:0 0 8px %s; z-index:1; }
.brand-title { font-family: var(--bs-headings-font-family); font-weight:700; letter-spacing:.14em;
  text-transform:uppercase; color:#F1F7FC; font-size:1.08rem; line-height:1.1; }
.brand-sub { font-size:.74rem; color:#8EA3B8; letter-spacing:.06em; }
.brand-by { margin-left:auto; font-size:.8rem; color:#8EA3B8; white-space:nowrap; }
.brand-by a { color:%s; text-decoration:none; font-weight:600; }
.brand-by a:hover { text-decoration:underline; }
.brand bslib-input-dark-mode { --text-1:#F1F7FC !important; --text-2:#F1F7FC !important; color:#F1F7FC; margin-left:.6rem; }
.bslib-sidebar-layout { --_sidebar-bg: var(--tool-panel); --bslib-sidebar-bg: var(--tool-panel);
  --_main-bg: var(--tool-bg); --bslib-sidebar-main-bg: var(--tool-bg); border:none; }
.bslib-sidebar-layout > .sidebar { border-right:1px solid var(--tool-line) !important; }
.card, .accordion-item { background-color: var(--tool-panel); border-color: var(--tool-line); }
.accordion { --bs-accordion-bg: var(--tool-panel); --bs-accordion-border-color: var(--tool-line);
  --bs-accordion-active-bg: transparent; --bs-accordion-active-color: var(--tool-accent);
  --bs-accordion-btn-focus-box-shadow: none; }
.accordion-button { font-family: var(--bs-headings-font-family); font-size:.78rem; font-weight:700;
  letter-spacing:.12em; text-transform:uppercase; }
.form-label, .control-label { font-size:.82rem; font-weight:600; color: var(--bs-secondary-color); }
textarea.form-control, .form-control.mono { font-family: var(--bs-font-monospace); font-size:.82rem; }
.form-control, .form-select { background-color: var(--tool-bg); border-color: var(--tool-line); }
.btn-primary { --bs-btn-bg: var(--tool-accent); --bs-btn-border-color: var(--tool-accent);
  --bs-btn-hover-bg: var(--tool-accent); --bs-btn-hover-border-color: var(--tool-accent);
  --bs-btn-color:#06121F; --bs-btn-hover-color:#06121F; font-weight:700; letter-spacing:.08em;
  text-transform:uppercase; box-shadow: 0 0 0 0 var(--tool-glow); transition: box-shadow .2s; }
.btn-primary:hover { box-shadow: 0 0 0 4px var(--tool-glow); filter:brightness(1.05); }
[data-bs-theme='light'] .btn-primary { --bs-btn-color:#FFFFFF; --bs-btn-hover-color:#FFFFFF; }
.btn-demo { font-size:.74rem; padding:.3rem .2rem; border:1px solid var(--tool-line);
  background: var(--tool-bg); color: var(--bs-body-color); width:100%%; }
.btn-demo:hover { border-color: var(--tool-accent); color: var(--tool-accent); }
.readouts { display:grid; grid-template-columns: repeat(4, minmax(0,1fr)); gap: 1rem; margin-bottom:1rem; }
@media (max-width: 1100px) { .readouts { grid-template-columns: repeat(2, minmax(0,1fr)); } }
.readout { background: var(--tool-panel); border:1px solid var(--tool-line); border-radius:.7rem;
  padding: .85rem 1rem .8rem; position:relative; overflow:hidden; }
.readout::before { content:''; position:absolute; left:0; top:0; bottom:0; width:3px; background: var(--tool-accent); }
.readout-pass::before { background:%s; } .readout-warn::before { background:%s; } .readout-fail::before { background:%s; }
.readout-label { font-family: var(--bs-headings-font-family); font-size:.8rem; font-weight:700;
  letter-spacing:.08em; color: var(--bs-secondary-color); }
.readout-value { font-family: var(--bs-font-monospace); font-size:2.05rem; font-weight:600; line-height:1.15;
  color: var(--tool-readout); font-variant-numeric: tabular-nums; }
[data-bs-theme='dark'] .readout-value { text-shadow: 0 0 14px rgba(25,195,177,.25); }
.readout-pass .readout-value { color:%s; } .readout-fail .readout-value { color:%s; } .readout-warn .readout-value { color: var(--tool-amber); }
.readout-sub { font-family: var(--bs-font-monospace); font-size:.74rem; color: var(--bs-secondary-color); min-height:1.1em; }
.gauge { position:relative; height:6px; border-radius:3px; background: var(--tool-line); margin-top:.55rem; }
.gauge > span { position:absolute; left:0; top:0; bottom:0; border-radius:3px;
  background: linear-gradient(90deg, var(--tool-accent), #7FE6DA); }
.gauge > b { position:absolute; top:-2px; bottom:-2px; width:1px; background: var(--bs-secondary-color); opacity:.5; }
.gauge-min { position:absolute; top:-5px; bottom:-5px; width:3px; margin-left:-1px; background:%s; border-radius:2px; }
.gauge-empty { opacity:.25; }
.nav-underline .nav-link { font-family: var(--bs-headings-font-family); font-size:.8rem; font-weight:600;
  letter-spacing:.08em; text-transform:uppercase; color: var(--bs-secondary-color); }
.nav-underline .nav-link.active { color: var(--tool-accent); border-bottom-color: var(--tool-accent); }
.check-row { display:flex; gap:.75rem; align-items:flex-start; padding:.55rem 0; border-bottom:1px dashed var(--tool-line); }
.pill { font-family: var(--bs-font-monospace); font-size:.68rem; font-weight:700; letter-spacing:.06em;
  padding:.18rem .5rem; border-radius:999px; flex:none; min-width:4.9rem; text-align:center; }
.pill-ok { background: rgba(61,214,140,.15); color:#1C9D63; border:1px solid rgba(61,214,140,.45); }
.pill-caution { background: rgba(245,166,35,.15); color:#C77700; border:1px solid rgba(245,166,35,.5); }
.pill-fail { background: rgba(255,107,122,.15); color:#D92D3F; border:1px solid rgba(255,107,122,.5); }
.pill-info { background: rgba(142,163,184,.14); color: var(--bs-secondary-color); border:1px solid var(--tool-line); }
[data-bs-theme='dark'] .pill-ok { color:%s; } [data-bs-theme='dark'] .pill-caution { color:%s; } [data-bs-theme='dark'] .pill-fail { color:%s; }
.note { font-size:.86rem; color: var(--bs-secondary-color); }
.note b { color: var(--bs-body-color); }
.banner-invalid { border:1px solid rgba(255,107,122,.6); background: rgba(255,107,122,.10); color: var(--bs-body-color);
  padding:.6rem .9rem; border-radius:.5rem; margin-bottom:1rem; font-weight:600; }
table.shiny-table, .table { --bs-table-bg: transparent; font-size:.88rem; }
.table td:nth-child(n+2) { font-family: var(--bs-font-monospace); font-variant-numeric: tabular-nums; }
pre.shiny-text-output { background: var(--tool-bg); border:1px solid var(--tool-line); color: var(--bs-body-color);
  font-size:.82rem; border-radius:.5rem; }
.svg-plot svg { width:100%%; height:auto; display:block; }
.svg-plot text { font-family: var(--bs-body-font-family) !important; }
.tool-footer { font-size:.72rem; color: var(--bs-secondary-color); padding:.75rem .25rem 0; border-top:1px solid var(--tool-line); margin-top:1rem; }
.tool-footer a { color: var(--tool-accent); }
",
  BRAND$bg_light, BRAND$panel_light, BRAND$line_light, BRAND$teal_deep, BRAND$ink,
  BRAND$navy, BRAND$panel_dark, BRAND$line_dark, BRAND$teal, BRAND$amber,
  BRAND$navy, BRAND$line_dark, BRAND$teal, BRAND$teal,
  BRAND$teal, BRAND$teal, BRAND$amber, BRAND$amber, BRAND$teal,
  BRAND$green, BRAND$amber, BRAND$red, BRAND$green, BRAND$red,
  BRAND$amber,
  BRAND$green, BRAND$amber, BRAND$red)

tool_theme <- bs_theme(
  version = 5, bg = BRAND$bg_light, fg = BRAND$ink,
  primary = BRAND$teal_deep, secondary = "#5B6E82", success = "#12B76A",
  warning = BRAND$amber, danger = "#E5484D", info = BRAND$teal,
  base_font = font_collection(font_google("Inter", local = FALSE), "system-ui", "-apple-system", "Segoe UI", "sans-serif"),
  heading_font = font_collection(font_google("Space Grotesk", local = FALSE), "Inter", "sans-serif"),
  code_font = font_collection(font_google("JetBrains Mono", local = FALSE), "ui-monospace", "Consolas", "monospace"),
  "border-radius" = "0.55rem", "navbar-bg" = BRAND$navy
)
tool_theme <- bs_add_rules(tool_theme, TOOL_CSS)

MODEL_SHORT <- c(normal = "normal", lognormal = "lognormal", weibull = "Weibull",
                 gumbel_max = "extreme value", gumbel_min = "extreme value (min)", mix2 = "2-normal mixture")

# Every choice except the last group uses the 7.6.1 percentile method, with the
# percentiles taken from the fitted distribution (7.6.1.1).
MODEL_CHOICES <- list(
  "Percentile method (7.6.1)" = c(
    "Best-fit distribution (recommended)" = "pct_auto",
    "Extreme value, largest (right-skewed)" = "gumbel_max",
    "Lognormal (not named in the standard)" = "lognormal",
    "Weibull (not named in the standard)" = "weibull",
    "Extreme value, smallest (not named in the standard)" = "gumbel_min",
    "Mixture of two normals (not named in the standard)" = "mix2"),
  "Normal method (7.6.2)" = c("Normal: mean and standard deviation" = "normal")
)

brand_header <- tags$div(
  class = "brand",
  tags$div(class = "brand-mark", tags$span(class = "brand-dot")),
  tags$div(tags$div(class = "brand-title", "Machine Performance Tool"),
           tags$div(class = "brand-sub", "Machine performance study \u00b7 ISO 22514-3:2020 method")),
  tags$div(class = "brand-by", "by ",
           tags$a(href = "https://www.calibrationsupport.com", target = "_blank", "calibrationsupport.com")),
  input_dark_mode(id = "dark_mode", mode = "dark")
)

plot_card <- function(id, note_id, height = "430px") {
  tagList(if (HAS_SVG) uiOutput(id) else plotOutput(id, height = height), uiOutput(note_id))
}

# Renders a ggplot as sharp inline SVG when svglite is installed, otherwise
# falls back to a normal (bitmap) plot.
render_tool_plot <- function(expr_fun, h_px = 430) {
  if (HAS_SVG) renderUI(HTML(svg_html(expr_fun(), h_px = h_px)))
  else renderPlot(expr_fun(), bg = "transparent", res = 96)
}

# =====================================================================
# UI
# =====================================================================
ui <- page_sidebar(
  title = brand_header,
  window_title = "Machine Performance Tool | calibrationsupport.com",
  theme = tool_theme,
  fillable = FALSE,
  sidebar = sidebar(
    width = 330,
    accordion(
      id = "acc", open = c("Data", "Specification & model"), multiple = TRUE,
      accordion_panel(
        "Data", icon = icon("database"),
        radioButtons("input_mode", NULL, inline = TRUE,
                     choices = c("Paste" = "paste", "Upload CSV" = "file")),
        conditionalPanel(
          "input.input_mode == 'paste'",
          textAreaInput("pasted_data", "Measured values, in production order",
                        value = DEMOS$A$text, rows = 7),
          tags$div(class = "form-label", "Load a demo dataset (synthetic)"),
          fluidRow(class = "g-1",
            column(4, actionButton("load_A", DEMOS$A$label, class = "btn-demo")),
            column(4, actionButton("load_B", DEMOS$B$label, class = "btn-demo")),
            column(4, actionButton("load_C", DEMOS$C$label, class = "btn-demo"))),
          tags$div(style = "margin-top:.4rem",
                   actionLink("clear_data", "Clear data", icon = icon("eraser")))
        ),
        conditionalPanel(
          "input.input_mode == 'file'",
          fileInput("file_data", "CSV, values in the first column", accept = ".csv"),
          helpText("A header row is detected automatically.")
        )
      ),
      accordion_panel(
        "Specification & model", icon = icon("ruler-horizontal"),
        helpText("Leave a limit blank if one-sided."),
        fluidRow(class = "g-2",
          column(6, numericInput("LSL", "Lower limit L", value = DEMOS$A$L)),
          column(6, numericInput("USL", "Upper limit U", value = DEMOS$A$U))),
        selectInput("dist_model", "Method and distribution", choices = MODEL_CHOICES, selected = "pct_auto"),
        numericInput("conf_level", "Confidence level", value = 0.90, min = 0.5, max = 0.999, step = 0.01)
      ),
      accordion_panel(
        "Advanced", icon = icon("sliders"),
        radioButtons("decimal", "Decimal separator", inline = TRUE,
                     choices = c("Point" = ".", "Comma" = ",")),
        numericInput("res", "Resolution (blank = detect from data)", value = NA, min = 0),
        checkboxInput("trunc_cens", "Data are truncated or censored (7.5.3/7.5.4)", FALSE),
        numericInput("boot_B", "Bootstrap resamples (non-normal CIs)", value = 1000, min = 200, max = 10000, step = 100),
        tags$div(class = "form-label", "Acceptance minimums (Clause 9)"),
        fluidRow(class = "g-2",
          column(6, numericInput("min_Pm", "Pm", value = NA)),
          column(6, numericInput("min_Pmk", "Pmk", value = NA))),
        tags$div(class = "form-label", "Measurement system (5.4)"),
        fluidRow(class = "g-2",
          column(6, numericInput("uMS", "u_MS", value = NA, min = 0)),
          column(6, numericInput("UMP", "U_MP", value = NA, min = 0)))
      )
    ),
    actionButton("analyze", "Analyze", icon = icon("play"), class = "btn-primary w-100 mt-2")
  ),

  uiOutput("tiles"),
  navset_card_underline(
    id = "tabs",
    nav_panel("Checks", icon = icon("list-check"), uiOutput("valid_banner_checks"), uiOutput("precheck_text")),
    nav_panel("Run chart", icon = icon("chart-line"), plot_card("run_chart", "run_chart_note")),
    nav_panel("Histogram", icon = icon("chart-column"), plot_card("histogram", "hist_note")),
    nav_panel("Probability", icon = icon("chart-simple"), plot_card("prob_plot", "normality_text", "460px")),
    nav_panel("Model", icon = icon("bezier-curve"), uiOutput("model_text"), tableOutput("model_table")),
    nav_panel("Indices", icon = icon("gauge-high"), uiOutput("valid_banner"), tableOutput("indices_table"), uiOutput("indices_notes")),
    nav_panel("Report", icon = icon("file-lines"),
      tags$p(class = "note", "Study information required by clause 8.1. It is included in the downloaded report."),
      layout_columns(col_widths = c(6, 6),
        tagList(
          textInput("meta_place", "a) Place of study"),
          textInput("meta_process", "a) Type of process the machine is part of"),
          textInput("meta_persons", "b) Persons performing study / measuring"),
          textInput("meta_dates", "c) Date, start/finish times, interruptions"),
          textInput("meta_machine", "d) Machine reference number", value = "Demo machine")),
        tagList(
          textInput("meta_part", "e) Part name and reference number", value = DEMOS$A$part),
          textInput("meta_characteristic", "f) Characteristic measured (incl. units)", value = DEMOS$A$characteristic),
          textAreaInput("meta_constant", "g) Factors held constant", rows = 2),
          textInput("meta_ambient", "h) Ambient conditions"),
          textAreaInput("meta_nonstandard", "j) Non-standard conditions", rows = 2))
      ),
      uiOutput("report_missing"),
      tags$div(class = "d-flex gap-2 flex-wrap",
        downloadButton("download_report", "Download report (.html)", class = "btn-primary"),
        downloadButton("download_data", "Download data (.csv)", class = "btn-outline-secondary"))
    )
  ),
  tags$div(class = "tool-footer",
    "Machine Performance Tool by ",
    tags$a(href = "https://www.calibrationsupport.com", target = "_blank", "calibrationsupport.com"),
    " \u00b7 Calibration Support LLC. Implements calculation methods described in ISO 22514-3:2020; ",
    "not affiliated with or endorsed by ISO. Consult the standard for authoritative guidance. Demo data are synthetic. Provided as-is.")
)

# =====================================================================
# Server
# =====================================================================
server <- function(input, output, session) {

  load_demo <- function(d) {
    updateRadioButtons(session, "input_mode", selected = "paste")
    updateRadioButtons(session, "decimal", selected = ".")
    updateTextAreaInput(session, "pasted_data", value = d$text)
    updateNumericInput(session, "LSL", value = d$L)
    updateNumericInput(session, "USL", value = d$U)
    updateSelectInput(session, "dist_model", selected = d$model)
    updateTextInput(session, "meta_part", value = d$part)
    updateTextInput(session, "meta_characteristic", value = d$characteristic)
  }
  observeEvent(input$load_A, load_demo(DEMOS$A))
  observeEvent(input$load_B, load_demo(DEMOS$B))
  observeEvent(input$load_C, load_demo(DEMOS$C))
  observeEvent(input$clear_data, updateTextAreaInput(session, "pasted_data", value = ""))

  pal <- reactive(if (identical(input$dark_mode, "light")) PAL$light else PAL$dark)

  # All analysis inputs are captured together when Analyze is clicked (and
  # once at start-up for the demo data), so every tab and the report always
  # describe the same analysis.
  study <- eventReactive(input$analyze, ignoreNULL = FALSE, {
    if (input$input_mode == "paste") {
      validate(need(nchar(trimws(input$pasted_data)) > 0, "Paste some data, or load a demo dataset."))
      p <- parse_pasted(input$pasted_data, input$decimal)
    } else {
      validate(need(!is.null(input$file_data), "Upload a CSV file."))
      p <- parse_csv(input$file_data$datapath, input$decimal)
    }
    validate(need(length(p$values) >= 3, "At least 3 numeric values are needed (30 for a valid study)."))
    validate(need(sd(p$values) > 0, "All values are identical; spread cannot be estimated."))
    L <- input$LSL; U <- input$USL
    validate(need(!(is.na(L) && is.na(U)), "Provide at least one specification limit."))
    if (!is.na(L) && !is.na(U)) validate(need(U > L, "U must be greater than L."))
    validate(need(!is.na(input$conf_level) && input$conf_level > 0 && input$conf_level < 1,
                  "Confidence level must be between 0 and 1."))
    withProgress(message = "Analysing", value = 0.5, {
      analyze_study(p$values, p$tokens, L, U, input$res, input$dist_model, input$conf_level,
                    max(200, min(10000, if (is.na(input$boot_B)) 1000 else input$boot_B)),
                    input$trunc_cens, input$uMS, input$UMP, input$min_Pm, input$min_Pmk,
                    header = p$header, bad = p$bad)
    })
  })

  # ---- Readout tiles ----
  output$tiles <- renderUI({
    st <- study()
    nstate <- if (st$n < 30) "fail" else if (st$n < 100) "warn" else "pass"
    nsub <- if (st$valid) "valid study" else "NOT VALID"
    ci_txt <- function(ci) if (is.null(ci) || any(is.na(ci))) "&nbsp;" else
      sprintf("%g%% CI %.3f &ndash; %.3f", 100 * st$conf, ci[1], ci[2])
    val <- function(v) if (is.null(v) || is.na(v)) "&ndash;" else sprintf("%.3f", v)
    idx <- st$idx
    pm_tile <- tile_html("Pm", val(idx$Pm),
                         if (!is.null(idx) && is.na(idx$Pm)) "needs both L and U" else ci_txt(st$ci$Pm),
                         list(v = idx$Pm %||% NA, min = st$min_Pm),
                         tile_state(st$ci$Pm %||% NA, st$min_Pm))
    pmk_tile <- tile_html("Pmk", val(idx$Pmk), ci_txt(st$ci$Pmk),
                          list(v = idx$Pmk %||% NA, min = st$min_Pmk),
                          tile_state(st$ci$Pmk %||% NA, st$min_Pmk))
    oos <- if (is.null(st$prop)) "&ndash;" else ppm_text(st$prop[["total"]])
    HTML(paste0("<div class='readouts'>",
      tile_html("Sample size", st$n, nsub, NULL, nstate),
      pm_tile, pmk_tile,
      tile_html("Out of spec (ppm)", oos,
                if (is.null(st$prop)) "&nbsp;" else sprintf("from %s model", MODEL_SHORT[[st$model]]),
                NULL, "neutral"),
      "</div>"))
  })

  output$precheck_text <- renderUI({
    st <- study()
    HTML(paste0(check_html(st$checks),
      "<div class='note mt-3'><b>Also confirm (Clause 5):</b> factors other than the machine held constant ",
      "(same operator, same material batch); measurement system calibrated, with bias, linearity and discrimination ",
      "addressed; machine warmed up and set at nominal; each fixture, cavity or stream treated as a separate machine; ",
      "no tool wear or autocorrelation expected.</div>"))
  })

  output$run_chart <- render_tool_plot(function() plot_run(study(), pal(), title = FALSE))

  output$run_chart_note <- renderUI({
    st <- study(); rt <- st$runs
    sig <- which(rt$flag != "")
    head_ <- if (length(sig) == 0 && length(rt$mr_flag) == 0) {
      "<div class='check-row'><span class='pill pill-ok'>STABLE</span><span>No control-chart signals: no point beyond the limits, no run of 9 on one side, no 6 trending, no large moving range.</span></div>"
    } else {
      items <- c(if (length(sig)) sprintf("obs %d (%s)", sig, rt$flag[sig]),
                 if (length(rt$mr_flag)) sprintf("obs %d (large moving range)", rt$mr_flag))
      paste0("<div class='check-row'><span class='pill pill-caution'>SIGNALS</span><span>",
             paste(items, collapse = "; "), ". Investigate before proceeding (7.2).</span></div>")
    }
    HTML(paste0(head_, "<p class='note mt-2'>Look for step changes, drift and outliers. If a systematic influence is proven, ",
                "repeat the study, analyse the data in separate parts or eliminate results as appropriate (7.2). ",
                "Limits use the moving range (individuals chart, ISO 7870-2), not the overall S.</p>"))
  })

  output$histogram <- render_tool_plot(function() plot_hist(study(), pal(), title = FALSE))
  output$hist_note <- renderUI({
    st <- study()
    HTML(paste0("<pre class='shiny-text-output'>", htmltools::htmlEscape(paste(summary_lines(st), collapse = "\n")), "</pre>",
                "<p class='note'>Classes: ", htmltools::htmlEscape(st$classes$basis), ".</p>"))
  })

  output$prob_plot <- render_tool_plot(function() plot_prob(study(), pal(), title = FALSE), h_px = 460)

  output$normality_text <- renderUI({
    st <- study(); rows <- c()
    pv <- c(st$adn$p.value, st$sw$p.value)
    tests <- paste(c(if (!is.null(st$adn)) sprintf("Anderson-Darling A&sup2; = %.3f, p = %.3g", st$adn$statistic, st$adn$p.value),
                     if (!is.null(st$sw)) sprintf("Shapiro-Wilk W = %.4f, p = %.3g", st$sw$statistic, st$sw$p.value)), collapse = " &middot; ")
    if (length(pv) && min(pv) < 0.05) {
      rows <- c(rows, sprintf("<div class='check-row'><span class='pill pill-caution'>NON-NORMAL</span><span>%s. Check the plot for curvature (skew, 7.5.1) or an S-shape (bimodal, 7.5.2), and see the Model tab.</span></div>", tests))
    } else if (length(pv)) {
      rows <- c(rows, sprintf("<div class='check-row'><span class='pill pill-ok'>NORMAL</span><span>%s. No significant departure from normality.</span></div>", tests))
    }
    if (st$coarse) rows <- c(rows, sprintf(
      "<div class='check-row'><span class='pill pill-info'>RESOLUTION</span><span>Resolution is %.0f%% of S (%d distinct values). Rounding alone makes formal tests reject too often; give priority to the straight-line check on the plot (7.3.4).</span></div>",
      100 * st$res / st$s, length(unique(st$x))))
    HTML(paste0(paste(rows, collapse = ""),
                "<p class='note mt-2'>If a straight line can be laid through the points without constraint, the data may be ",
                "considered normal and the 7.6.2 formulas used. ISO 5479 gives formal tests.</p>"))
  })

  output$model_text <- renderUI({
    st <- study()
    HTML(paste0(
      "<p><b>Model used:</b> ", htmltools::htmlEscape(model_label_full(st$model)),
      if (st$model_in %in% c("auto", "pct_auto")) " <span class='note'>(chosen automatically: lowest BIC)</span>" else "",
      "<br><b>Method:</b> ", if (st$use_pct) "percentile method (7.6.1), percentiles from the fitted distribution" else "normal method (7.6.2), mean and standard deviation",
      "<br><b>Lowest BIC:</b> ", htmltools::htmlEscape(MODEL_LABELS[[st$best]]), "</p>",
      "<p class='note'>The distribution function shall be identified and the 0.135% and 99.865% percentiles estimated ",
      "from it (7.6.1.1). Lower BIC, AIC and Anderson-Darling values indicate a better fit, but treat them as a guide: ",
      "engineering knowledge and previous studies also count (7.3.2). A natural limit, such as runout &ge; 0, suggests a ",
      "skewed model (7.5.1). Only the normal and extreme value models are named in ISO 22514-3.</p>",
      if (st$model == "mix2") "<div class='check-row'><span class='pill pill-caution'>BIMODAL</span><span>First establish the assignable cause. If the data come from different tools or cavities, segregate them and analyse each set separately (7.5.2, 5.6). The mixture model is a fallback.</span></div>" else ""))
  })

  output$model_table <- renderTable({
    t <- study()$cmp$table
    t$Model <- vapply(t$key, model_label_full, "")
    for (k in c("LogLik", "AIC", "BIC")) t[[k]] <- ifelse(is.na(t[[k]]), "-", sprintf("%.2f", t[[k]]))
    t$AD <- ifelse(is.na(t$AD), "-", sprintf("%.3f", t$AD))
    names(t)[names(t) == "AD"] <- "Anderson-Darling"
    t[, -1]
  })

  invalid_banner <- function() {
    st <- study()
    if (st$valid) return(NULL)
    HTML("<div class='banner-invalid'>NOT VALID FOR ACCEPTANCE &mdash; see the Checks tab.</div>")
  }
  output$valid_banner <- renderUI(invalid_banner())
  output$valid_banner_checks <- renderUI(invalid_banner())

  output$indices_table <- renderTable({
    st <- study()
    validate(need(!is.null(st$idx), "Indices withheld - see the Checks tab."))
    indices_df(st)
  })

  output$indices_notes <- renderUI({
    st <- study()
    if (is.null(st$prop)) return(NULL)
    d <- st$d
    pct <- if (!is.null(st$idx)) sprintf(
      "<p class='note'><b>Percentiles</b> (%s): X<sub>0.135%%</sub> = %s, X<sub>50%%</sub> = %s, X<sub>99.865%%</sub> = %s</p>",
      if (!st$use_pct) "mean &minus;/+ 3S, 7.6.2" else if (st$model == "normal") "fitted normal distribution, 7.6.1" else "fitted distribution, 7.6.1",
      fmt_dec(st$idx$X0135, d + 2), fmt_dec(st$idx$X50, d + 2), fmt_dec(st$idx$X99865, d + 2)) else ""
    HTML(paste0(
      pct,
      sprintf("<p class='note'><b>Estimated proportion out of specification</b> (fitted %s): below L %.3g, above U %.3g, total %.3g (%s ppm)</p>",
              htmltools::htmlEscape(st$fit$label), st$prop[["below"]], st$prop[["above"]], st$prop[["total"]], ppm_text(st$prop[["total"]])),
      if (!is.null(st$ci)) sprintf("<p class='note'><b>Confidence intervals:</b> %g%%, %s.%s</p>", 100 * st$conf, st$ci$method,
        if (st$model != "normal") " ISO 22514-3 (8.2.3) gives no formula for non-normal data; the bootstrap simulates from the fitted distribution, rounds to the resolution and refits." else "") else "",
      "<p class='note'><b>Clause 9:</b> judge acceptability from the confidence interval, not the point estimate alone. ",
      "Minimum index values shall be agreed between supplier and customer before an acceptance study ",
      "(enter them under Advanced to check them here).</p>"))
  })

  # ---- Clause 8.1 report ----
  meta <- function() {
    list(place = input$meta_place, process = input$meta_process, persons = input$meta_persons,
         dates = input$meta_dates, machine = input$meta_machine, part = input$meta_part,
         characteristic = input$meta_characteristic, constant = input$meta_constant,
         ambient = input$meta_ambient, nonstandard = input$meta_nonstandard,
         uMS = input$uMS, UMP = input$UMP)
  }

  output$report_missing <- renderUI({
    m <- meta()
    req_items <- c(place = "a) place", process = "a) type of process", persons = "b) persons",
                   dates = "c) dates/times", machine = "d) machine reference", part = "e) part",
                   characteristic = "f) characteristic", constant = "g) factors held constant",
                   ambient = "h) ambient conditions")
    miss <- req_items[vapply(names(req_items), function(k) !nzchar(trimws(m[[k]] %||% "")), TRUE)]
    rows <- if (length(miss)) sprintf("<div class='check-row'><span class='pill pill-caution'>8.1</span><span>Not yet filled in: %s.</span></div>", paste(miss, collapse = ", ")) else
      "<div class='check-row'><span class='pill pill-ok'>8.1</span><span>All required study information is filled in.</span></div>"
    if (is.na(m$uMS) && is.na(m$UMP)) rows <- paste0(rows, "<div class='check-row'><span class='pill pill-info'>8.1</span><span>Measurement uncertainty should also be reported: enter u_MS or U_MP under Advanced.</span></div>")
    HTML(paste0("<div class='mb-3'>", rows, "</div>"))
  })

  output$download_report <- downloadHandler(
    filename = function() sprintf("machine_performance_report_%s.html", Sys.Date()),
    content = function(file) writeLines(build_report_html(study(), meta()), file, useBytes = TRUE)
  )

  output$download_data <- downloadHandler(
    filename = function() sprintf("machine_performance_data_%s.csv", Sys.Date()),
    content = function(file) {
      st <- study()
      write.csv(data.frame(observation = seq_along(st$x), value = fmt_vec(st$x, st$d),
                           run_chart_signal = st$runs$flag), file, row.names = FALSE)
    }
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

fmt_vec <- function(x, d) sprintf("%.*f", d, x)

report_plot <- function(p, h = 4.5) {
  if (HAS_SVG) svg_html(p, w_px = 9 * 96, h_px = h * 96, bg = "white") else plot_png_base64(p, h = h)
}

plot_png_base64 <- function(p, w = 9, h = 4.5) {
  f <- tempfile(fileext = ".png"); on.exit(unlink(f))
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(f, width = w, height = h, units = "in", res = 120)
  else if (capabilities("cairo")) png(f, width = w, height = h, units = "in", res = 120, type = "cairo")
  else png(f, width = w, height = h, units = "in", res = 120)
  print(p); dev.off()
  paste0("<img style='max-width:100%' src='data:image/png;base64,", base64enc::base64encode(f), "'>")
}

build_report_html <- function(st, m) {
  e <- function(v) htmltools::htmlEscape(if (is.null(v) || length(v) == 0 || is.na(v) || !nzchar(v)) "(not recorded)" else as.character(v))
  row <- function(k, v) sprintf("<tr><th>%s</th><td>%s</td></tr>", k, v)
  spec <- sprintf("L = %s, U = %s",
                  if (is.na(st$L)) "(none)" else format(st$L, scientific = FALSE),
                  if (is.na(st$U)) "(none)" else format(st$U, scientific = FALSE))
  meas <- paste(c(if (!is.na(m$uMS)) sprintf("u_MS = %s (u_MS/S = %.1f%%)", format(m$uMS, scientific = FALSE), 100 * m$uMS / st$s),
                  if (!is.na(m$UMP)) sprintf("U_MP = %s%s", format(m$UMP, scientific = FALSE),
                                             if (!is.na(st$L) && !is.na(st$U)) sprintf(" (%.1f%% of tolerance)", 100 * m$UMP / (st$U - st$L)) else "")),
                collapse = "; ")
  idx_tab <- indices_df(st)
  idx_html <- if (is.null(idx_tab)) "<p><b>Indices withheld</b> (see pre-checks).</p>" else
    paste0("<table class='t'><tr>", paste0("<th>", names(idx_tab), "</th>", collapse = ""), "</tr>",
           paste0(apply(idx_tab, 1, function(r) paste0("<tr>", paste0("<td>", htmltools::htmlEscape(r), "</td>", collapse = ""), "</tr>")), collapse = ""),
           "</table>")
  params <- if (isTRUE(st$fit$ok)) paste(sprintf("%s = %.6g", names(st$fit$params), st$fit$params), collapse = ", ") else "-"
  pc <- PAL$light
  tile <- function(lbl, v, sub) sprintf("<div class='tile'><div class='tl'>%s</div><div class='tv'>%s</div><div class='ts'>%s</div></div>", lbl, v, sub)
  vv <- function(v) if (is.null(v) || is.na(v)) "&ndash;" else sprintf("%.3f", v)
  cc <- function(ci) if (is.null(ci) || any(is.na(ci))) "&nbsp;" else sprintf("%g%% CI %.3f&ndash;%.3f", 100 * st$conf, ci[1], ci[2])
  paste0(
    "<!DOCTYPE html><html><head><meta charset='utf-8'><title>Machine Performance Tool report</title>",
    "<style>body{font-family:Inter,Segoe UI,Arial,sans-serif;max-width:980px;margin:0 auto 40px;color:#13263A;background:#fff}",
    ".hdr{background:linear-gradient(90deg,#0B1A2B,#10273F);color:#F1F7FC;padding:18px 24px;border-bottom:3px solid #19C3B1;display:flex;align-items:center;gap:14px}",
    ".mark{width:28px;height:28px;border-radius:50%;border:2px solid #19C3B1;position:relative;flex:none}",
    ".mark i{position:absolute;width:6px;height:6px;border-radius:50%;background:#F5A623;left:50%;top:50%;transform:translate(-50%,-50%)}",
    ".ttl{font-weight:700;letter-spacing:.14em;text-transform:uppercase;font-size:17px}.sub{font-size:12px;color:#8EA3B8}",
    ".by{margin-left:auto;font-size:12px;color:#8EA3B8}.by a{color:#19C3B1;text-decoration:none;font-weight:600}",
    ".wrap{padding:0 24px}h2{font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:#0E9384;border-bottom:1px solid #D5DFE9;padding-bottom:4px;margin-top:28px}",
    "table.t{border-collapse:collapse;width:100%}table.t th,table.t td{border:1px solid #D5DFE9;padding:5px 9px;text-align:left;vertical-align:top;font-size:13px}",
    "table.t th{background:#F3F7FA;width:34%}.raw{font-family:'JetBrains Mono',Consolas,monospace;font-size:11.5px;word-wrap:break-word;color:#334155}",
    "svg{width:100%;height:auto;display:block}svg text{font-family:Inter,'Segoe UI',Arial,sans-serif !important}pre{background:#F3F7FA;border:1px solid #D5DFE9;padding:10px;border-radius:6px;font-size:12px}",
    ".tiles{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin-top:18px}",
    ".tile{border:1px solid #D5DFE9;border-left:3px solid #0E9384;border-radius:8px;padding:10px 12px}",
    ".tl{font-size:11.5px;letter-spacing:.06em;color:#5B6E82;font-weight:700}",
    ".tv{font-family:'JetBrains Mono',Consolas,monospace;font-size:24px;font-weight:600}.ts{font-family:Consolas,monospace;font-size:11px;color:#5B6E82}",
    ".bad{background:#FDECEA;border:1px solid #E5484D;padding:8px 12px;border-radius:6px;font-weight:600}p{font-size:13.5px}",
    "</style></head><body>",
    "<div class='hdr'><div class='mark'><i></i></div><div><div class='ttl'>Machine Performance Tool</div>",
    "<div class='sub'>Machine performance study report &middot; ISO 22514-3:2020 method</div></div>",
    "<div class='by'>by <a href='https://www.calibrationsupport.com'>calibrationsupport.com</a><br>",
    format(Sys.time(), "%Y-%m-%d %H:%M"), "</div></div><div class='wrap'>",
    if (!st$valid) "<p class='bad' style='margin-top:18px'>NOT VALID FOR ACCEPTANCE &mdash; see pre-checks.</p>" else "",
    "<div class='tiles'>",
    tile("Sample size", st$n, if (st$valid) "valid study" else "NOT VALID"),
    tile("Pm", vv(st$idx$Pm), cc(st$ci$Pm)),
    tile("Pmk", vv(st$idx$Pmk), cc(st$ci$Pmk)),
    tile("Out of spec (ppm)", if (is.null(st$prop)) "&ndash;" else ppm_text(st$prop[["total"]]), e(st$fit$label)),
    "</div>",
    "<h2>Study information (8.1)</h2><table class='t'>",
    row("a) Place of study", e(m$place)), row("a) Type of process", e(m$process)),
    row("b) Persons (study / measurements)", e(m$persons)), row("c) Date, times, interruptions", e(m$dates)),
    row("d) Machine reference number", e(m$machine)), row("e) Part name and reference", e(m$part)),
    row("f) Characteristic measured", e(m$characteristic)), row("g) Specification", e(spec)),
    row("g) Factors held constant", e(m$constant)), row("h) Ambient conditions", e(m$ambient)),
    row("j) Non-standard conditions", e(m$nonstandard)),
    row("Measurement uncertainty / capability", e(meas)),
    row("Measurement resolution", e(format(st$res, scientific = FALSE))), "</table>",
    "<h2>Pre-checks (Clause 5)</h2>", check_html(st$checks, inline_style = TRUE),
    "<h2>Summary statistics (7.3.3)</h2><pre>", htmltools::htmlEscape(paste(summary_lines(st), collapse = "\n")), "</pre>",
    "<h2>Distribution model</h2>",
    sprintf("<p><b>Method:</b> %s<br><b>Model estimated:</b> %s<br><b>Parameters:</b> %s</p>",
            if (st$use_pct) "percentile method (7.6.1), percentiles from the fitted distribution" else "normal method (7.6.2), mean and standard deviation",
            if (isTRUE(st$fit$ok)) e(model_label_full(st$model)) else e(st$fit$label), e(params)),
    "<h2>Machine performance indices (7.6) and confidence intervals (8.2)</h2>", idx_html,
    if (!is.null(st$idx)) sprintf("<p>Percentiles: X0.135%% = %s, X50%% = %s, X99.865%% = %s (%s).</p>",
                                  fmt_dec(st$idx$X0135, st$d + 2), fmt_dec(st$idx$X50, st$d + 2), fmt_dec(st$idx$X99865, st$d + 2),
                                  if (!st$use_pct) "mean -/+ 3S, 7.6.2" else if (st$model == "normal") "fitted normal distribution, 7.6.1" else "fitted distribution, 7.6.1") else "",
    if (!is.null(st$ci)) sprintf("<p>Confidence level %g%%; method: %s.</p>", 100 * st$conf, e(st$ci$method)) else "",
    if (!is.null(st$prop)) sprintf("<p><b>Estimated percentage out of specification:</b> %.4g%% (below L %.3g, above U %.3g).</p>",
                                   100 * st$prop[["total"]], st$prop[["below"]], st$prop[["above"]]) else "",
    "<p><i>Clause 9: acceptability should be judged from the confidence intervals, not the point estimates alone.</i></p>",
    "<h2>Run chart (7.2)</h2>", report_plot(plot_run(st, pc, transparent = FALSE)),
    "<h2>Histogram (7.3)</h2>", report_plot(plot_hist(st, pc, transparent = FALSE)),
    "<h2>Probability plot (7.4)</h2>", report_plot(plot_prob(st, pc, transparent = FALSE), h = 5),
    "<h2>Raw data (8.1 i), in production order</h2><p class='raw'>",
    paste(sprintf("%d: %s", seq_along(st$x), fmt_vec(st$x, st$d)), collapse = " &nbsp; "), "</p>",
    "<hr><p style='font-size:11px;color:#5B6E82'>Generated by the Machine Performance Tool &middot; calibrationsupport.com. ",
    "Calculated per the methods described in ISO 22514-3:2020. Not affiliated with or endorsed by ISO; consult the standard for authoritative guidance.</p>",
    "</div></body></html>")
}

shinyApp(ui, server)
