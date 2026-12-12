# ==============================================================================
# فایل: codes_paper/02_pitman_triangle_and_single.R
# بخش الف: آزمایش مثلث کارایی پیتمن روی جهش‌های کوچک/متوسط (نمودار 3 پنلی)
# بخش ب: مقایسه منصفانه با رقبا از جمله changeAUC چندمقیاسی کالیبره‌شده
# ==============================================================================

source("codes_paper/00_mars_auc_core.R")

N <- 400L
t_true <- 200L
iv <- make_seeded_intervals(N)
iv_cauc <- make_seeded_intervals(N, a = sqrt(2), n_min = 40L, step_div = 4)

set.seed(202600L)
thrs <- calibrate_thresholds(N, iv, alpha_fwer = 0.05, B = 500L, eps0 = 0.15)
set.seed(202601L)
thr_cauc <- calibrate_changeAUC(N, iv_cauc, alpha_fwer = 0.05, B = 200L)
cat(sprintf("Thresholds (N=400): MARS=%.3f | AUC=%.3f | changeAUC=%.3f\n",
            thrs["adapt"], thrs["auc"], thr_cauc))

# --- بخش الف: مثلث برتری غیرغالب در سه توزیع مرجع (بدون برخورد به سقف توان) ---
tri_specs <- list(
  list(dist = "Normal",     deltas = c(0.30, 0.40, 0.50, 0.60, 0.70)),
  list(dist = "Laplace_v1", deltas = c(0.20, 0.28, 0.36, 0.44, 0.52)),
  list(dist = "Cauchy",     deltas = c(0.55, 0.75, 0.95, 1.15, 1.35))
)

w_tri <- 200L
tri_list <- list(); t_idx <- 1L

for (sp_i in seq_along(tri_specs)) {
  d <- tri_specs[[sp_i]]$dist
  for (del_i in seq_along(tri_specs[[sp_i]]$deltas)) {
    del <- tri_specs[[sp_i]]$deltas[del_i]
    f1_mat <- matrix(0, 4, w_tri)
    for (r in seq_len(w_tri)) {
      set.seed(400000L + sp_i * 10000L + del_i * 1000L + r)
      S <- rnoise_paper(d, N)
      S[(t_true + 1L):N] <- S[(t_true + 1L):N] + del
      fit <- detect_mars_suite(S, iv, thrs, eps0 = 0.15)
      f1_mat[1, r] <- eval_multi_paper(fit$mars$cps,       t_true, tol = 20L)["F1"]
      f1_mat[2, r] <- eval_multi_paper(fit$seeded_auc$cps, t_true, tol = 20L)["F1"]
      f1_mat[3, r] <- eval_multi_paper(fit$seeded_lap$cps, t_true, tol = 20L)["F1"]
      f1_mat[4, r] <- eval_multi_paper(fit$seeded_cau$cps, t_true, tol = 20L)["F1"]
    }
    tri_list[[t_idx]] <- data.frame(
      dist = d, delta = del,
      MARS_AUC = mean(f1_mat[1, ]),
      Seeded_AUC = mean(f1_mat[2, ]),
      Seeded_Laplace = mean(f1_mat[3, ]),
      Seeded_Cauchy = mean(f1_mat[4, ])
    )
    t_idx <- t_idx + 1L
  }
}
df_tri <- do.call(rbind, tri_list)
print(df_tri)
write.csv(df_tri, "results_paper/table_pitman_triangle.csv", row.names = FALSE)

# رسم نمودار سه‌پنلی مثلث کارایی
pdf("results_paper/fig_pitman_triangle.pdf", width = 10.5, height = 3.9)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 0.8))
titles <- c(Normal = "Normal N(0,1)", Laplace_v1 = "Laplace (Unit Var)", Cauchy = "Cauchy(0,1)")
for (d in c("Normal", "Laplace_v1", "Cauchy")) {
  sub <- subset(df_tri, dist == d)
  plot(sub$delta, sub$MARS_AUC, type = "b", pch = 16, lwd = 2.0, col = "black",
       ylim = c(0, 1.02), xlab = expression(delta), ylab = expression(F[1] ~ "Score"),
       main = titles[d])
  lines(sub$delta, sub$Seeded_AUC,     type = "b", pch = 1, lwd = 1.5, lty = 2, col = "blue3")
  lines(sub$delta, sub$Seeded_Laplace, type = "b", pch = 2, lwd = 1.5, lty = 3, col = "darkgreen")
  lines(sub$delta, sub$Seeded_Cauchy,  type = "b", pch = 4, lwd = 1.5, lty = 4, col = "firebrick")
  if (d == "Normal") {
    legend("topleft",
           legend = c("MARS-AUC", "Seeded-AUC", "Seeded-Laplace", "Seeded-Cauchy"),
           col = c("black", "blue3", "darkgreen", "firebrick"),
           pch = c(16, 1, 2, 4), lty = 1:4, lwd = c(2.0, 1.5, 1.5, 1.5),
           cex = 0.78, bg = "white")
  }
  grid()
}
dev.off()

# --- بخش ب: بنچمارک تک‌تغییر روی 7 توزیع با changeAUC چندمقیاسی عادلانه ---
scenarios <- list(
  list(dist = "Normal",     delta = 0.50),
  list(dist = "Laplace_v1", delta = 0.40),
  list(dist = "t3",         delta = 0.65),
  list(dist = "t2",         delta = 0.80),
  list(dist = "Cauchy",     delta = 1.00),
  list(dist = "t0.5",       delta = 1.80),
  list(dist = "LogNormal",  delta = 0.50)
)

w_rep <- 200L
res_single <- list(); kernel_share_list <- list()

for (idx in seq_along(scenarios)) {
  d <- scenarios[[idx]]$dist; del <- scenarios[[idx]]$delta
  cat("اجرای بنچمارک تک‌تغییر:", d, "با جهش", del, "\n")
  m_mars <- m_sauc <- m_wang <- m_not <- m_dais <- m_cauc <- matrix(0, 4, w_rep)
  k_sel <- integer(0)

  for (r in seq_len(w_rep)) {
    set.seed(2026000L + idx * 1000L + r)
    S <- rnoise_paper(d, N)
    S[(t_true + 1L):N] <- S[(t_true + 1L):N] + del

    fit_m <- detect_mars_suite(S, iv, thrs, eps0 = 0.15)
    m_mars[, r] <- eval_multi_paper(fit_m$mars$cps, t_true, tol = 20L)
    m_sauc[, r] <- eval_multi_paper(fit_m$seeded_auc$cps, t_true, tol = 20L)
    if (length(fit_m$mars$kernels) > 0L) k_sel <- c(k_sel, fit_m$mars$kernels)

    m_wang[, r] <- eval_multi_paper(detect_wang2020(S, L0 = 50L, K = 25L), t_true, tol = 20L)
    m_cauc[, r] <- eval_multi_paper(detect_changeAUC_fair(S, iv_cauc, thr_cauc), t_true, tol = 20L)

    set.seed(9026000L + idx * 1000L + r)
    m_not[, r]  <- eval_multi_paper(detect_not_ht(S), t_true, tol = 20L)

    set.seed(9526000L + idx * 1000L + r)
    m_dais[, r] <- eval_multi_paper(detect_dais_preavg(S, s_pre = 5L), t_true, tol = 20L)
  }

  agg <- function(mat, name) {
    data.frame(dist = d, delta = del, method = name,
               exact_M = mean(mat[1, ]), abs_M_err = mean(mat[2, ]),
               F1 = mean(mat[3, ]), Hausdorff = mean(mat[4, ], na.rm = TRUE))
  }
  res_single[[idx]] <- rbind(
    agg(m_mars, "MARS-AUC"), agg(m_sauc, "Seeded-AUC"),
    agg(m_wang, "Wang2020"), agg(m_not, "NOT-HT"),
    agg(m_dais, "DAIS-PreAvg"), agg(m_cauc, "changeAUC")
  )
  tab_k <- as.numeric(prop.table(table(factor(k_sel, levels = 1:3))))
  kernel_share_list[[idx]] <- data.frame(
    dist = d, delta = del, AUC = tab_k[1], Laplace = tab_k[2], Cauchy = tab_k[3]
  )
}

df_single <- do.call(rbind, res_single)
df_shares <- do.call(rbind, kernel_share_list)
print(df_single)
print(df_shares)
write.csv(df_single, "results_paper/table3_single_comparison.csv", row.names = FALSE)
write.csv(df_shares, "results_paper/table3b_kernel_shares.csv", row.names = FALSE)