# ==============================================================================
# فایل: codes_paper/04b_cgh_sensitivity.R
# آزمون حساسیت به همبستگی فضایی AR(1) و پراکندگی وابسته به حالت (ناهمواریانس)
# ==============================================================================

source("codes_paper/00_mars_auc_core.R")

N <- 600L
iv <- make_seeded_intervals(N)
set.seed(202600L)
thrs <- calibrate_thresholds(N, iv, alpha_fwer = 0.05, B = 400L, eps0 = 0.15)

# مولد سری AR(1) مانا (حفظ واریانس برای Normal/t3 و حفظ مقیاس پایدار برای Cauchy)
r_ar1 <- function(dist, N, rho, burn = 100L) {
  tot <- N + burn
  eta <- rnoise_paper(dist, tot)
  if (abs(rho) < 1e-12) return(eta[(burn + 1L):tot])
  sc <- if (dist == "Cauchy") (1 - abs(rho)) else sqrt(1 - rho^2)
  e <- numeric(tot)
  e[1L] <- eta[1L]
  for (i in 2:tot) {
    e[i] <- rho * e[i - 1L] + sc * eta[i]
  }
  e[(burn + 1L):tot]
}

# --- بخش الف: حساسیت به همبستگی فضایی AR(1) تحت M=0 و M=3 ---
rhos <- c(0.0, 0.1, 0.2, 0.3)
ar_dists <- c("Normal", "t3", "Cauchy")
R_null_ar <- 150L
R_alt_ar  <- 100L
cps_ar <- c(150L, 300L, 450L)
jumps_ar <- c(1.2, -1.5, 1.2)

ar_rows <- list(); idx <- 1L
for (d_i in seq_along(ar_dists)) {
  d <- ar_dists[d_i]
  for (r_i in seq_along(rhos)) {
    rho <- rhos[r_i]

    # نرخ خطای کل تحت M=0
    fwer_vec <- vapply(seq_len(R_null_ar), function(r) {
      set.seed(7700000L + d_i * 10000L + r_i * 1000L + r)
      S <- r_ar1(d, N, rho)
      sc <- mars_scan_cpp(S, iv$s, iv$e, 0.15)
      as.numeric(max(sc$max_adapt) > thrs["adapt"])
    }, numeric(1))

    # دقت مکان‌یابی تحت M=3
    alt_mat <- vapply(seq_len(R_alt_ar), function(r) {
      set.seed(7800000L + d_i * 10000L + r_i * 1000L + r)
      S <- r_ar1(d, N, rho)
      for (j in seq_along(cps_ar)) S[(cps_ar[j] + 1L):N] <- S[(cps_ar[j] + 1L):N] + jumps_ar[j]
      fit <- detect_mars_suite(S, iv, thrs, eps0 = 0.15)
      eval_multi_paper(fit$mars$cps, cps_ar, tol = 20L)
    }, numeric(4))

    ar_rows[[idx]] <- data.frame(
      dist = d, rho = rho,
      FWER_M0 = mean(fwer_vec),
      exact_M3 = mean(alt_mat[1, ]),
      F1_M3 = mean(alt_mat[3, ]),
      Hausdorff_M3 = mean(alt_mat[4, ], na.rm = TRUE)
    )
    idx <- idx + 1L
  }
}
df_ar <- do.call(rbind, ar_rows)
print(df_ar)
write.csv(df_ar, "results_paper/table7_sensitivity_ar1.csv", row.names = FALSE)

# --- بخش ب: حساسیت به پراکندگی وابسته به حالت (دو برابر شدن مقیاس در قطعه میانی) ---
disp_dists <- c("Normal", "Laplace_v1", "Cauchy")
R_disp <- 150L
disp_rows <- list(); idx <- 1L

for (d_i in seq_along(disp_dists)) {
  d <- disp_dists[d_i]

  # ب-1: تغییر صرف در مقیاس (1 -> 2 در t=300 بدون تغییر مکان)
  pure_scale_alarm <- vapply(seq_len(R_disp), function(r) {
    set.seed(7900000L + d_i * 1000L + r)
    S <- rnoise_paper(d, N)
    S[301L:N] <- 2.0 * S[301L:N]
    sc <- mars_scan_cpp(S, iv$s, iv$e, 0.15)
    as.numeric(max(sc$max_adapt) > thrs["adapt"])
  }, numeric(1))

  # ب-2: تغییر هم‌زمان مکان (+1.5, -1.5 در 200 و 400) و مقیاس (1 -> 2 -> 1)
  both_mat <- vapply(seq_len(R_disp), function(r) {
    set.seed(7950000L + d_i * 1000L + r)
    S <- rnoise_paper(d, N)
    S[201L:400L] <- 2.0 * S[201L:400L] + 1.5
    fit <- detect_mars_suite(S, iv, thrs, eps0 = 0.15)
    eval_multi_paper(fit$mars$cps, c(200L, 400L), tol = 20L)
  }, numeric(4))

  disp_rows[[idx]] <- data.frame(
    dist = d,
    pure_scale_FWER = mean(pure_scale_alarm),
    loc_scale_exact_M2 = mean(both_mat[1, ]),
    loc_scale_F1 = mean(both_mat[3, ]),
    loc_scale_Hausdorff = mean(both_mat[4, ], na.rm = TRUE)
  )
  idx <- idx + 1L
}
df_disp <- do.call(rbind, disp_rows)
print(df_disp)
write.csv(df_disp, "results_paper/table7b_sensitivity_disp.csv", row.names = FALSE)