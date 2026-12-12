# ==============================================================================
# فایل: codes_paper/04_real_bladder_mars.R
# اجرای MARS-AUC (D=3 و الگوریتم 1 دقیق) روی 43 بیمار و بررسی کشیدگی پسماندها
# ==============================================================================

source("codes_paper/00_mars_auc_core.R")

data("ACGH", package = "ecp")
mat <- ACGH$data
N_real <- nrow(mat)

iv_real <- make_seeded_intervals(N_real)
set.seed(202600L)
thrs_real <- calibrate_thresholds(N_real, iv_real, alpha_fwer = 0.05, B = 400L, eps0 = 0.15)

k_names <- c("AUC", "Laplace", "Cauchy")

excess_kurt <- function(x) {
  xc <- x - mean(x)
  mean(xc^4) / (mean(xc^2)^2) - 3
}

real_rows <- lapply(seq_len(ncol(mat)), function(j) {
  y <- as.numeric(mat[, j])
  f_m <- detect_mars_suite(y, iv_real, thrs_real, eps0 = 0.15)
  f_w <- detect_wang2020(y, L0 = 40L, K = 20L)
  set.seed(700000L + j)
  f_n <- detect_not_ht(y)

  # محاسبه پسماندهای درون‌قطعه‌ای نسبت به میانه قطعه برای ارزیابی سنگینی دم واقعی داده
  bounds <- c(0L, f_m$mars$cps, N_real)
  resids <- unlist(lapply(seq_len(length(bounds) - 1L), function(g) {
    seg <- y[(bounds[g] + 1L):bounds[g + 1L]]
    seg - median(seg)
  }))

  data.frame(
    patient = j,
    n_mars = length(f_m$mars$cps),
    n_seeded_auc = length(f_m$seeded_auc$cps),
    n_wang = length(f_w),
    n_not_ht = length(f_n),
    n_lap_cauchy = sum(f_m$mars$kernels %in% c(2L, 3L)),
    resid_kurt_excess = excess_kurt(resids)
  )
})

df_real <- do.call(rbind, real_rows)
print(summary(df_real[, -1]))
cat("تعداد بیماران با کشیدگی اضافی پسماند بزرگ‌تر از 3:",
    sum(df_real$resid_kurt_excess > 3), "از", nrow(df_real), "\n")
write.csv(df_real, "results_paper/table5_real_bladder_mars.csv", row.names = FALSE)

# رسم نمودار تمیز بیمار اول (با تیک‌های کامل محور عمودی و پله‌بندی برچسب‌های نزدیک)
y1 <- as.numeric(mat[, 1])
fit1 <- detect_mars_suite(y1, iv_real, thrs_real, eps0 = 0.15)
k_names_plot <- c("AUC", "Lap", "Cau")

pdf("results_paper/fig_real_bladder_mars.pdf", width = 9.5, height = 4.5)
par(mar = c(4.2, 4.2, 2.5, 1))
plot(y1, type = "p", pch = 20, cex = 0.55, col = "gray50",
     ylim = c(-1.6, 1.55), yaxt = "n",
     xlab = "BAC Probe Index", ylab = expression(log[2] ~ "Ratio"),
     main = "Bladder Tumor Patient 1: Breakpoints Detected by MARS-AUC")
axis(2, at = seq(-1.5, 1.5, by = 0.5))
abline(v = fit1$mars$cps, col = "firebrick", lwd = 1.2, lty = 2)
y_lbl <- rep(0.95, length(fit1$mars$cps))
for (g in seq_along(y_lbl)[-1]) {
  if ((fit1$mars$cps[g] - fit1$mars$cps[g - 1]) < 45 && y_lbl[g - 1] < 1.2) {
    y_lbl[g] <- 1.25
  }
}
text(fit1$mars$cps, y_lbl,
     labels = k_names_plot[fit1$mars$kernels], cex = 0.65, col = "navy", srt = 90, adj = 0)
dev.off()