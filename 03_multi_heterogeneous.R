# ==============================================================================
# فایل: codes_paper/03_multi_heterogeneous.R
# آزمون چندنقطه‌ای ناهمگن با اجرای عینی الگوریتم 1 اثبات‌شده (بدون هیچ تغییری)
# ==============================================================================

source("codes_paper/00_mars_auc_core.R")

N <- 1200L
# قطعات کوتاه (80 و 85) در کنار قطعات بلند (360 و 335) -- نسبت ناهمگنی 4.5 برابر
true_cps <- c(120L, 200L, 560L, 645L, 980L)
jumps    <- c(1.7, -1.9, 1.7, -1.9, 1.7)

iv <- make_seeded_intervals(N)
set.seed(202600L)
thrs <- calibrate_thresholds(N, iv, alpha_fwer = 0.05, B = 400L, eps0 = 0.15)

dists <- c("Normal", "Laplace_v1", "t3", "t2", "Cauchy", "LogNormal")
w_rep <- 150L
res_multi <- list()

for (d_idx in seq_along(dists)) {
  d <- dists[d_idx]
  cat("اجرای سناریوی چندنقطه‌ای ناهمگن برای:", d, "\n")
  m_mars <- m_sauc <- m_wang90 <- m_wang40 <- m_not <- m_dais <- matrix(0, 4, w_rep)

  for (r in seq_len(w_rep)) {
    set.seed(3026000L + d_idx * 1000L + r)
    S <- rnoise_paper(d, N)
    for (j in seq_along(true_cps)) {
      S[(true_cps[j] + 1L):N] <- S[(true_cps[j] + 1L):N] + jumps[j]
    }

    fit_m <- detect_mars_suite(S, iv, thrs, eps0 = 0.15)
    m_mars[, r]   <- eval_multi_paper(fit_m$mars$cps, true_cps, tol = 20L)
    m_sauc[, r]   <- eval_multi_paper(fit_m$seeded_auc$cps, true_cps, tol = 20L)
    m_wang90[, r] <- eval_multi_paper(detect_wang2020(S, L0 = 90L, K = 40L), true_cps, tol = 20L)
    m_wang40[, r] <- eval_multi_paper(detect_wang2020(S, L0 = 40L, K = 20L), true_cps, tol = 20L)

    set.seed(8026000L + d_idx * 1000L + r)
    m_not[, r]    <- eval_multi_paper(detect_not_ht(S), true_cps, tol = 20L)

    set.seed(8526000L + d_idx * 1000L + r)
    m_dais[, r]   <- eval_multi_paper(detect_dais_preavg(S, s_pre = 5L), true_cps, tol = 20L)
  }

  agg <- function(mat, name) {
    data.frame(dist = d, method = name,
               exact_M = mean(mat[1, ]), abs_M_err = mean(mat[2, ]),
               F1 = mean(mat[3, ]), Hausdorff = mean(mat[4, ], na.rm = TRUE))
  }
  res_multi[[d_idx]] <- rbind(
    agg(m_mars,   "MARS-AUC"),
    agg(m_sauc,   "Seeded-AUC"),
    agg(m_wang90, "Wang2020 (L0=90)"),
    agg(m_wang40, "Wang2020 (L0=40)"),
    agg(m_not,    "NOT-HT"),
    agg(m_dais,   "DAIS-PreAvg")
  )
}

df_multi <- do.call(rbind, res_multi)
print(df_multi)
write.csv(df_multi, "results_paper/table4_multi_heterogeneous.csv", row.names = FALSE)