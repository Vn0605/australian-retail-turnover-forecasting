rm(list = ls())

## Packages 
needed <- c("TSA","tseries","forecast","lmtest","e1071")
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org/")

suppressPackageStartupMessages({
  library(TSA)
  library(tseries)
  library(forecast)
  library(lmtest)
  library(e1071)
})

## Colour Palette 
col.primary  <- "#2A6F77"   
col.accent   <- "#C8821E"   
col.emphasis <- "#C25B56"   
col.neutral  <- "#3D4A53"   
col.band     <- "#8E9BC4"   
col.ref      <- "#A23B3B"   

## Helper Functions 
sort.score <- function(x, score = c("bic", "aic")) {
  score <- match.arg(score)
  if (score == "aic") x[order(x$AIC), ] else x[order(x$BIC), ]
}

# Six-panel Residual Diagnostic Dashboard. 
residual.analysis <- function(model, title = "") {
  k   <- length(model$coef)
  res <- rstandard(model)
  lags_used <- (k + 1):36
  lb <- sapply(lags_used, function(L)
    Box.test(residuals(model), lag = L, type = "Ljung-Box", fitdf = k)$p.value)
  op <- par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(3, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.8, 0))
  plot(res, type = 'o', ylab = "Std. Residuals", xlab = "Time",
       main = paste0("Standardised Residuals ", title)); abline(h = 0, col = col.ref, lty = 2)
  hist(res, col = col.primary, xlab = "Std. Residuals",
       main = paste0("Histogram ", title))
  qqnorm(res, main = paste0("Normal Q-Q ", title)); qqline(res, col = col.ref, lwd = 2)
  acf(res, lag.max = 48, main = paste0("ACF of Residuals ", title))
  sw <- shapiro.test(res)
  plot.new(); text(0.5, 0.5, paste0("Shapiro-Wilk\nW = ", round(sw$statistic, 4),
                                    "\np = ", signif(sw$p.value, 3)), cex = 1.2)
  plot(lags_used, lb, pch = 16, ylim = c(0, 1), xlab = "Lag (Months)", ylab = "p-value",
       main = paste0("Ljung-Box p-values (fitdf = ", k, ")"));
  abline(h = 0.05, col = col.ref, lty = 2)
  invisible(sw)
}

# Ljung-Box Plot 
ljungbox.plot <- function(model, lags = NULL, title = "") {
  k  <- length(model$coef)
  if (is.null(lags)) lags <- (k + 1):36
  rs <- residuals(model)
  pv <- sapply(lags, function(L) Box.test(rs, lag = L, type = "Ljung-Box", fitdf = k)$p.value)
  op <- par(no.readonly = TRUE); on.exit(par(op))
  par(mar = c(4, 4, 2.5, 1), mgp = c(2.4, 0.8, 0))
  plot(lags, pv, type = "p", pch = 16, cex = 1.1, col = col.primary,
       xlab = "Lag (months)", ylab = "Ljung-Box p-value",
       ylim = c(0, 1), main = title)
  abline(h = 0.05, col = col.ref, lty = 2, lwd = 1.5)
  text(max(lags), 0.07, "0.05", col = col.ref, pos = 2, cex = 0.9)
  invisible(pv)
}

model.accuracy.table <- function(model.list) {
  df <- as.data.frame(do.call(rbind, lapply(model.list, function(m) accuracy(m)[1:7])))
  colnames(df) <- c("ME","RMSE","MAE","MPE","MAPE","MASE","ACF1")
  rownames(df) <- names(model.list); round(df, 4)
}

seasonal_correlogram <- function(x, type = c("acf","pacf"), lag.max = 48, main = "") {
  type <- match.arg(type)
  v <- if (type == "acf") acf(x, lag.max = lag.max, plot = FALSE)
  else              pacf(x, lag.max = lag.max, plot = FALSE)
  lags <- round(v$lag * frequency(x))
  acfs <- as.numeric(v$acf)
  ylab <- if (type == "acf") "ACF" else "Partial ACF"
  plot(lags, acfs, type = "h", xlab = "Lag (months)", ylab = ylab, main = main,
       ylim = range(c(acfs, -0.6, 0.4)))
  abline(h = 0)
  abline(h = c(-1, 1) * 1.96 / sqrt(v$n.used), col = col.neutral, lty = 2)
  seas <- lags %% frequency(x) == 0 & lags > 0
  segments(lags[seas], 0, lags[seas], acfs[seas], col = col.emphasis, lwd = 2)
}

fit_sarima <- function(series, ns, s, period = 12, method = "ML")
  Arima(series, order = ns, seasonal = list(order = s, period = period), method = method)

## 1. Load Data 
# The ABS file (catalogue 8501.0) holds many turnover series split by state
# and by industry. The series chosen here is the national headline figure:
# A3348582J = Total (State); Total (Industry).
retail.raw <- read.csv("C:/Users/evlal/Downloads/AUS_Retail_Turnover_Monthly.csv", header = TRUE)
turnover   <- ts(retail.raw[[2]], start = c(1982, 4), frequency = 12)
dates      <- as.Date(retail.raw$Date)

cat("Observations:", length(turnover), "\n")
cat("Span        :", format(min(dates)), "to", format(max(dates)), "\n")


# SECTION 1: DESCRIPTIVE ANALYSIS
cat("\n Summary statistics \n")
print(summary(turnover))
cat("SD       :", round(sd(turnover), 2), "\n")
cat("Skewness :", round(skewness(turnover), 4), "\n")
cat("Kurtosis :", round(kurtosis(turnover), 4), "\n")

# Figure 1
plot(turnover, type = "l", col = col.neutral, lwd = 1,
     ylab = "Retail Turnover (A$ million)", xlab = "Year",
     main = "Figure 1: Monthly Australian Retail Turnover, Apr 1982 - Jun 2025")
points(time(turnover)[cycle(turnover) == 12], turnover[cycle(turnover) == 12],
       pch = 16, col = col.emphasis, cex = 0.8)
legend("topleft", "December (Seasonal Peak)", pch = 16, col = col.emphasis, bty = "n", cex = 0.8)
grid()

# Figure 2 - Distribution
op <- par(no.readonly = TRUE)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.8, 0))
boxplot(turnover, col = col.primary, ylab = "Turnover (A$ million)",
        main = "Figure 2a: Boxplot")
hist(turnover, breaks = 20, col = col.primary, border = "white",
     xlab = "Turnover (A$ million)", main = "Figure 2b: Histogram")
qqnorm(turnover, pch = 16, col = col.primary, cex = 0.5, main = "Figure 2c: Normal Q-Q")
qqline(turnover, col = col.ref, lwd = 2)
par(op)

# Mean-Variance Relationship and Figure 3
yr  <- floor(time(turnover))
agg <- aggregate(as.numeric(turnover), list(yr), function(z) c(mean(z), sd(z)))
msc <- cor(agg$x[, 1], agg$x[, 2])
cat("\nCorrelation(annual mean, annual SD):", round(msc, 3), "\n")
plot(agg$x[, 1], agg$x[, 2], pch = 16, col = col.emphasis,
     xlab = "Annual Mean (A$ million)", ylab = "Annual SD (A$ million)",
     main = paste0("Figure 3: Annual Mean vs SD (r = ", round(msc, 3), ")"))
abline(lm(agg$x[, 2] ~ agg$x[, 1]), col = col.primary, lwd = 2, lty = 2); grid()

# Figures 4 and 5 - ACF and PACF of the Raw Series.
seasonal_correlogram(turnover, "acf", 48, "Figure 4: ACF of Raw Turnover")
seasonal_correlogram(turnover, "pacf", 48, "Figure 5: PACF of Raw Turnover")

# Figure 6 - lag-1 Scatter.
yv <- as.numeric(turnover); xv <- as.numeric(zlag(turnover)); idx <- 2:length(yv)
plot(xv[idx], yv[idx], pch = 16, cex = 0.5, col = col.primary,
     xlab = expression(Y[t-1]), ylab = expression(Y[t]),
     main = paste0("Figure 6: Lag-1 Scatter (r = ", round(cor(yv[idx], xv[idx]), 3), ")"))
grid()


# SECTION 2: TRANSFORMATION & STATIONARITY
BC <- BoxCox.ar(turnover, lambda = seq(0, 1, 0.01), method = "yule-walker")
cat("\nBox-Cox MLE lambda:", round(BC$lambda[which.max(BC$loglike)], 2),
    "  95% CI: [", round(min(BC$ci), 3), ",", round(max(BC$ci), 3), "]\n")
lambda <- 0.2
cat("Adopted lambda:", lambda, "\n")
retail.bc <- (turnover^lambda - 1) / lambda

# Figure 7
plot(retail.bc, col = col.primary, lwd = 1, xlab = "Year",
     ylab = "Box-Cox Transformed Turnover",
     main = paste0("Figure 7: Box-Cox Transformed Series (lambda = ", lambda, ")")); grid()

cat("\nndiffs (regular):", ndiffs(retail.bc),
    "  nsdiffs (seasonal):", nsdiffs(retail.bc), "\n")

st <- function(x, lab) data.frame(Series = lab,
                                  ADF_p  = round(suppressWarnings(adf.test(x))$p.value, 4),
                                  PP_p   = round(suppressWarnings(pp.test(x))$p.value, 4),
                                  KPSS_p = round(suppressWarnings(kpss.test(x))$p.value, 4))
diff1   <- diff(retail.bc)
sdiff   <- diff(retail.bc, lag = 12)
d1D1    <- diff(diff1, lag = 12)
cat("\n Stationarity Tests at each Differencing Stage \n")
print(rbind(
  st(retail.bc, "BC (Raw)"),
  st(diff1,     "d=1"),
  st(sdiff,     "D=1"),
  st(d1D1,      "d=1, D=1")), row.names = FALSE)

# Figure 8 - Working Series with ACF and PACF.
op <- par(no.readonly = TRUE)
par(mfrow = c(3, 1), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.8, 0))
plot(d1D1, col = col.primary, xlab = "Year", ylab = "(1-B)(1-B^12) BC",
     main = "Figure 8a: Doubly-Differenced Series"); abline(h = 0, col = col.ref, lty = 2)
seasonal_correlogram(d1D1, "acf", 48, "Figure 8b: ACF of Differenced Series")
seasonal_correlogram(d1D1, "pacf", 48, "Figure 8c: PACF of Differenced Series")
par(op)


# SECTION 3: MODEL SPECIFICATION
cat("\n EACF of the Differenced Series \n")
eacf(d1D1, ar.max = 6, ma.max = 6)

plot(armasubsets(y = d1D1, nar = 6, nma = 6, y.name = "p", ar.method = "ols"))
title(main = "Figure 9: BIC Subset Selection", line = 3)

# auto.arima Cross-Check.
cat("\n auto.arima Cross-Check \n")
aa <- auto.arima(retail.bc, max.p = 3, max.q = 3, max.P = 2, max.Q = 2,
                 d = 1, D = 1, stepwise = FALSE, approximation = FALSE)
cat("auto.arima Order:", paste(arimaorder(aa), collapse = ","),
    "  AIC =", round(aa$aic, 2), " BIC =", round(aa$bic, 2), "\n")


# SECTION 4: MODEL FITTING & SELECTION  (CSS and ML)
# Extended candidate grid: varies both non-seasonal and seasonal orders.
candidates <- list(
  "(0,1,1)(0,1,1)[12]" = list(c(0,1,1), c(0,1,1)),
  "(2,1,1)(0,1,1)[12]" = list(c(2,1,1), c(0,1,1)),
  "(2,1,1)(0,1,2)[12]" = list(c(2,1,1), c(0,1,2)),
  "(0,1,1)(1,1,1)[12]" = list(c(0,1,1), c(1,1,1)),
  "(0,1,1)(2,1,1)[12]" = list(c(0,1,1), c(2,1,1)),
  "(1,1,1)(1,1,1)[12]" = list(c(1,1,1), c(1,1,1)),
  "(2,1,1)(1,1,1)[12]" = list(c(2,1,1), c(1,1,1)),
  "(0,1,1)(2,1,2)[12]" = list(c(0,1,1), c(2,1,2)),
  "(1,1,1)(2,1,2)[12]" = list(c(1,1,1), c(2,1,2)),
  "(0,1,2)(2,1,2)[12]" = list(c(0,1,2), c(2,1,2)),
  "(2,1,1)(2,1,2)[12]" = list(c(2,1,1), c(2,1,2)),
  "(2,1,2)(2,1,2)[12]" = list(c(2,1,2), c(2,1,2)),
  "(1,1,3)(2,1,2)[12]" = list(c(1,1,3), c(2,1,2))
)

ml.models  <- list(); css.models <- list()
for (nm in names(candidates)) {
  o <- candidates[[nm]]
  cat("\n SARIMA", nm, "\n")
  m.ml  <- tryCatch(fit_sarima(retail.bc, o[[1]], o[[2]], method = "ML"),
                    error = function(e) NULL)
  m.css <- tryCatch(fit_sarima(retail.bc, o[[1]], o[[2]], method = "CSS"),
                    error = function(e) NULL)
  if (is.null(m.ml)) {
    cat("** ML estimation did not converge. Model excluded from selection. **\n")
  } else {
    ml.models[[nm]] <- m.ml
    cat(" ML \n");  print(coeftest(m.ml))
  }
  if (!is.null(m.css)) { css.models[[nm]] <- m.css; cat(" CSS \n"); print(coeftest(m.css)) }
}

ic <- data.frame(
  Model = names(ml.models),
  k     = sapply(ml.models, function(m) length(m$coef)),
  AIC   = round(sapply(ml.models, AIC), 2),
  AICc  = round(sapply(ml.models, function(m) m$aicc), 2),
  BIC   = round(sapply(ml.models, BIC), 2))
cat("\n AIC Ranking \n"); print(sort.score(ic, "aic"), row.names = FALSE)
cat("\n BIC Ranking \n"); print(sort.score(ic, "bic"), row.names = FALSE)

cat("\n Accuracy Metrics (ML Models) \n")
print(model.accuracy.table(ml.models))

lr_test <- function(big, small, df) {
  s <- ml.models[[small]]; b <- ml.models[[big]]
  stat <- 2 * (b$loglik - s$loglik)
  cat(sprintf("LR test %s vs %s: LR = %.2f, df = %d, p = %.4f\n",
              big, small, stat, df, 1 - pchisq(stat, df)))
}
cat("\n")
lr_test("(2,1,1)(2,1,2)[12]", "(0,1,1)(2,1,2)[12]", 2)
lr_test("(2,1,2)(2,1,2)[12]", "(2,1,1)(2,1,2)[12]", 1)

# Chosen Baseline Model.
best <- ml.models[["(2,1,1)(2,1,2)[12]"]]
cat("\n CHOSEN MODEL: SARIMA(2,1,1)(2,1,2)[12], ML \n")
print(coeftest(best))
cat("sigma^2 =", round(best$sigma2, 5), " logLik =", round(best$loglik, 2),
    " AIC =", round(best$aic, 2), " BIC =", round(best$bic, 2), "\n")


# SECTION 5: RESIDUAL DIAGNOSTICS - BASELINE MODEL
cat("\n Residual Diagnostics: Baseline Model \n")
residual.analysis(best, "(Baseline)")   # Figure 10

# Figure 11 (Ljung-Box at proper fitdf for the baseline)
ljungbox.plot(best, lags = (length(best$coef) + 1):36,
              title = "Figure 11: Ljung-Box p-values, Baseline Model (fitdf = 7)")

# Formal Tests and Largest Residuals.
r  <- residuals(best); sr <- (r - mean(r)) / sd(r)
cat("Shapiro-Wilk p:", signif(shapiro.test(r)$p.value, 3), "\n")
for (L in c(12, 24, 36))
  cat("Ljung-Box(", L, ") p:",
      signif(Box.test(r, L, "Ljung-Box", fitdf = length(best$coef))$p.value, 3), "\n")
ord <- which(abs(sr) > 3); ord <- ord[order(abs(sr[ord]), decreasing = TRUE)]
cat("All", length(ord), "Standardised Residuals with |sr| > 3:\n")
print(data.frame(Date = dates[ord], Std.Residual = round(sr[ord], 2)), row.names = FALSE)


# SECTION 6: INTERVENTION MODEL
# The nine outlier months identified in Section 5 (every |sr| > 3 in the
# baseline) are all documented economic shocks: the introduction of the GST
# in mid-2000, and the COVID-19 disruptions of 2020 and 2021. We refit the
# chosen orders with a dummy regressor (an impulse / additive outlier) for
# each of those nine months, which absorbs the shocks rather than letting
# them distort the residual diagnostics.
shock_dates <- as.Date(c("2000-06-01","2000-07-01","2020-03-01","2020-04-01","2020-07-01",
                         "2020-11-01","2021-07-01","2021-08-01","2021-11-01"))
shock_names <- c("Jun2000_GST","Jul2000_GST","Mar2020_panic","Apr2020_lockdown","Jul2020_rebound",
                 "Nov2020_recovery","Jul2021_delta","Aug2021_lockdown","Nov2021_reopen")
xreg <- matrix(0, nrow = length(turnover), ncol = length(shock_dates))
colnames(xreg) <- shock_names
for (j in seq_along(shock_dates)) xreg[which(dates == shock_dates[j]), j] <- 1

# Pass lambda directly so forecast() can compute bias-adjusted means on the
# original scale.
best.int <- Arima(turnover, order = c(2,1,1),
                  seasonal = list(order = c(2,1,2), period = 12),
                  method = "ML", xreg = xreg, lambda = lambda)
cat("\n INTERVENTION MODEL: SARIMA(2,1,1)(2,1,2)[12] + 9 Outlier Dummies \n")
print(coeftest(best.int))
cat("AIC =", round(best.int$aic, 2), " BIC =", round(best.int$bic, 2),
    " logLik =", round(best.int$loglik, 2), "\n")
cat("LR test, Intervention vs Baseline: LR =", round(2 * (best.int$loglik - best$loglik), 2),
    " df = 9  p =", signif(1 - pchisq(2 * (best.int$loglik - best$loglik), 9), 4), "\n")

# Figure 12 - Intervention Residual Dashboard.
cat("\n Residual diagnostics: Intervention Model \n")
residual.analysis(best.int, "(Intervention)")

# Figure 13 - Ljung-Box for the Intervention Model (fitdf = 16).
ljungbox.plot(best.int,
              title = "Figure 13: Ljung-Box p-values, Intervention Model (fitdf = 16)")

# Formal tests for the iIntervention Model.
r.i  <- residuals(best.int); sr.i <- (r.i - mean(r.i)) / sd(r.i)
cat("\nIntervention Model:\n")
cat("Shapiro-Wilk p:", signif(shapiro.test(r.i)$p.value, 3), "\n")
for (L in c(18, 24, 36))
  cat("Ljung-Box(", L, ") p:",
      signif(Box.test(r.i, L, "Ljung-Box", fitdf = length(best.int$coef))$p.value, 3), "\n")
cat("|sr| > 3 count:", sum(abs(sr.i) > 3), "of", length(sr.i), "\n")


# SECTION 7: FORECASTING
xfut <- matrix(0, nrow = 10, ncol = ncol(xreg)); colnames(xfut) <- colnames(xreg)
# Median Back-Transform (default) and Bias-Adjusted Mean.
fc.median <- forecast(best.int, h = 10, level = c(80, 95), xreg = xfut, biasadj = FALSE)
fc.mean   <- forecast(best.int, h = 10, level = c(80, 95), xreg = xfut, biasadj = TRUE)

fc.dates <- seq(as.Date("2025-07-01"), by = "month", length.out = 10)
fc.table <- data.frame(
  Month        = format(fc.dates, "%b %Y"),
  Median       = round(as.numeric(fc.median$mean), 1),
  Mean_biasadj = round(as.numeric(fc.mean$mean),   1),
  Lo80 = round(as.numeric(fc.median$lower[, 1]), 1),
  Hi80 = round(as.numeric(fc.median$upper[, 1]), 1),
  Lo95 = round(as.numeric(fc.median$lower[, 2]), 1),
  Hi95 = round(as.numeric(fc.median$upper[, 2]), 1))
cat("\n 10-Month Forecast, Intervention Model (A$ million) \n")
print(fc.table, row.names = FALSE)

# Figure 14 - Forecast Plot.
ft <- seq(time(turnover)[length(turnover)] + 1/12, by = 1/12, length.out = 10)
plot(turnover, col = col.neutral, lwd = 1.2, xlim = c(2015, max(ft) + 0.2),
     ylim = range(c(window(turnover, start = 2015), fc.median$upper[, 2])),
     xlab = "Year", ylab = "Retail Turnover (A$ million)",
     main = "Figure 14: Intervention SARIMA(2,1,1)(2,1,2)[12] - 10-Month Forecast")
polygon(c(ft, rev(ft)), c(fc.median$lower[, 2], rev(fc.median$upper[, 2])),
        col = adjustcolor(col.band, alpha.f = 0.25), border = NA)
polygon(c(ft, rev(ft)), c(fc.median$lower[, 1], rev(fc.median$upper[, 1])),
        col = adjustcolor(col.band, alpha.f = 0.50), border = NA)
lines(window(turnover, start = 2015), col = col.neutral, lwd = 1.4)
lines(ts(as.numeric(fitted(best.int)), start = start(turnover), frequency = 12),
      col = col.accent, lty = 2, lwd = 1.1)
lines(ft, as.numeric(fc.median$mean), col = col.primary, lwd = 2)
legend("topleft", c("Observed","Fitted","Forecast","80% PI","95% PI"),
       col = c(col.neutral, col.accent, col.primary,
               adjustcolor(col.band,alpha.f=0.7), adjustcolor(col.band,alpha.f=0.4)),
       lwd = c(1.4,1.1,2,8,8), lty = c(1,2,1,1,1), bty = "n", cex = 0.85)
grid()


# SECTION 8: OUT-OF-SAMPLE TEST  
# OOS check. Orders chosen on the training set only, then 10-step
# forecasts compared with the held-out values.
n <- length(turnover); split <- n - 10
y.tr <- window(turnover, end = time(turnover)[split])
y.te <- tail(as.numeric(turnover), 10)
xreg.tr <- xreg[1:split, ]
aa.tr <- auto.arima(y.tr, xreg = xreg.tr, lambda = lambda,
                    max.p = 3, max.q = 3, max.P = 2, max.Q = 2, d = 1, D = 1,
                    stepwise = FALSE, approximation = FALSE)
cat("\nauto.arima on training set:", paste(arimaorder(aa.tr), collapse = ","), "\n")
fc.oos <- forecast(aa.tr, h = 10, xreg = matrix(0, nrow = 10, ncol = ncol(xreg)))
pred <- as.numeric(fc.oos$mean)
cat("Out-of-Sample MAPE:", round(mean(abs(pred - y.te) / y.te) * 100, 2), "%\n")

