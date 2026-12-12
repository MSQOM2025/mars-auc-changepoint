# ==============================================================================
# فایل: codes_paper/01_pitman_and_null.R
# محاسبه جدول 1 (D=3 کرنل) و تایید کنترل FWER تحت فرض صفر (قضیه 2)
# ==============================================================================

source("codes_paper/00_mars_auc_core.R")

phi_fn <- function(k, u) {
  switch(k,
    AUC     = 2 * u - 1,
    Laplace = ifelse(abs(u - 0.5) < 1e-12, 0, ifelse(u > 0.5, 1, -1)),
    Cauchy  = sin(2 * pi * (u - 0.5))
  )
}
sigma2_phi <- c(AUC = 1 / 3, Laplace = 1, Cauchy = 0.5)

compute_tau_kernel <- function(kernel, dist) {
  score_dist <- function(x) {
    if (dist == "Normal")     return(x)
    if (dist == "Laplace_v1") return(sqrt(2) * sign(x))
    if (dist == "Cauchy")     return(2 * x / (1 + x^2))
    if (dist == "t3")         return(4 * x / (3 + x^2))
  }
  cdf_dist <- function(x) {
    switch(dist, Normal = pnorm(x),
      Laplace_v1 = ifelse(x < 0, 0.5 * exp(sqrt(2) * x), 1 - 0.5 * exp(-sqrt(2) * x)),
      Cauchy = pcauchy(x), t3 = pt(x, df = 3))
  }
  pdf_dist <- function(x) {
    switch(dist, Normal = dnorm(x),
      Laplace_v1 = (sqrt(2) / 2) * exp(-sqrt(2) * abs(x)),
      Cauchy = dcauchy(x), t3 = dt(x, df = 3))
  }
  eff <- integrate(function(x) {
    u <- pmin(1 - 1e-7, pmax(1e-7, cdf_dist(x)))
    phi_fn(kernel, u) * score_dist(x) * pdf_dist(x)
  }, lower = -Inf, upper = Inf, rel.tol = 1e-6, subdivisions = 1000L)$value
  sigma2_phi[kernel] / (eff^2)
}

tab1 <- outer(c("AUC", "Laplace", "Cauchy"),
              c("Normal", "Laplace_v1", "t3", "Cauchy"),
              Vectorize(compute_tau_kernel))
dimnames(tab1) <- list(c("AUC", "Laplace", "Cauchy"),
                       c("Normal", "Laplace_v1", "t3", "Cauchy"))
print(round(tab1, 4))
write.csv(round(tab1, 4), "results_paper/table1_pitman_tau.csv")

N_grid <- c(300L, 600L, 1000L)
null_dists <- c("Normal", "Laplace_v1", "t3", "t2", "Cauchy", "t0.5", "LogNormal")
R_null <- 300L

fwer_res <- list(); idx <- 1L
for (n_idx in seq_along(N_grid)) {
  N <- N_grid[n_idx]
  iv <- make_seeded_intervals(N)
  set.seed(10000L + n_idx)
  thrs <- calibrate_thresholds(N, iv, alpha_fwer = 0.05, B = 400L, eps0 = 0.15)
  cat(sprintf("N=%d | zeta_adapt=%.3f | zeta_auc=%.3f\n", N, thrs["adapt"], thrs["auc"]))

  for (d_idx in seq_along(null_dists)) {
    d <- null_dists[d_idx]
    alarms <- vapply(seq_len(R_null), function(r) {
      set.seed(100000L * n_idx + 1000L * d_idx + r)
      S <- rnoise_paper(d, N)
      sc <- mars_scan_cpp(S, iv$s, iv$e, 0.15)
      c(MARS_FWER = as.numeric(max(sc$max_adapt) > thrs["adapt"]),
        SeedAUC_FWER = as.numeric(max(sc$max_auc) > thrs["auc"]))
    }, numeric(2))
    fwer_res[[idx]] <- data.frame(
      N = N, dist = d, zeta_adapt = round(thrs["adapt"], 3),
      zeta_auc = round(thrs["auc"], 3),
      MARS_FWER = mean(alarms["MARS_FWER", ]),
      SeedAUC_FWER = mean(alarms["SeedAUC_FWER", ])
    )
    idx <- idx + 1L
  }
}
df_fwer <- do.call(rbind, fwer_res)
print(df_fwer)
write.csv(df_fwer, "results_paper/table2_null_fwer.csv", row.names = FALSE)