# ==============================================================================
# فایل: codes_paper/00_mars_auc_core.R
# هسته C++ سه کرنلی MARS-AUC، شبکه چگال Seeded، الگوریتم 1 و رقبای استاندارد
# ==============================================================================

ensure_packages <- function(pkgs) {
  options(timeout = max(600, getOption("timeout")))
  if (is.null(getOption("repos")) || identical(getOption("repos")["CRAN"], "@CRAN@")) {
    options(repos = c(CRAN = "https://cloud.r-project.org"))
  }
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message("در حال نصب بسته مورد نیاز: ", p)
      install.packages(p, dependencies = TRUE)
    }
  }
}

ensure_packages(c("Rcpp", "matrixStats", "not", "ecp"))

suppressPackageStartupMessages({
  library(Rcpp)
  library(matrixStats)
  library(not)
  library(ecp)
})

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
if (!dir.exists("results_paper")) dir.create("results_paper", recursive = TRUE)

# --- 1. هسته سریع C++ برای سه کرنل پادمتقارن [-1, 1] ---
cppFunction('
DataFrame mars_scan_cpp(NumericVector S, IntegerVector s_idx, IntegerVector e_idx,
                        double eps0) {
  int M_int = s_idx.size();
  NumericVector max_adapt(M_int), max_auc(M_int), max_lap(M_int), max_cau(M_int);
  IntegerVector best_k_adapt(M_int), best_d_adapt(M_int);
  IntegerVector best_k_auc(M_int), best_k_lap(M_int), best_k_cau(M_int);

  for (int m = 0; m < M_int; m++) {
    int s = s_idx[m];
    int e = e_idx[m];
    int nI = e - s;
    int m0 = (int)std::ceil(eps0 * (double)nI);
    if (m0 < 1) m0 = 1;
    if (2 * m0 >= nI) {
      max_adapt[m] = 0.0; max_auc[m] = 0.0; max_lap[m] = 0.0; max_cau[m] = 0.0;
      best_k_adapt[m] = s + 1; best_d_adapt[m] = 1;
      best_k_auc[m] = s + 1; best_k_lap[m] = s + 1; best_k_cau[m] = s + 1;
      continue;
    }

    // Sort interval observations to get exact average ranks
    std::vector<std::pair<double, int>> vals(nI);
    for (int t = 0; t < nI; t++) vals[t] = std::make_pair(S[s + t], t);
    std::sort(vals.begin(), vals.end(),
              [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                return a.first < b.first;
              });

    std::vector<double> u(nI);
    int i = 0;
    while (i < nI) {
      int j = i + 1;
      while (j < nI && vals[j].first == vals[i].first) j++;
      double avg_rk = 0.5 * ((double)(i + 1) + (double)j);
      double u_val = avg_rk / (double)(nI + 1);
      for (int q = i; q < j; q++) u[vals[q].second] = u_val;
      i = j;
    }

    // Exact finite-population SD on grid r = 1..nI (mean is 0 by antisymmetry)
    double sum_sq[3] = {0.0, 0.0, 0.0};
    for (int r = 1; r <= nI; r++) {
      double ur = (double)r / (double)(nI + 1);
      double f0 = 2.0 * ur - 1.0;
      double f1 = (std::abs(ur - 0.5) < 1e-12) ? 0.0 : ((ur > 0.5) ? 1.0 : -1.0);
      double f2 = std::sin(2.0 * M_PI * (ur - 0.5));
      sum_sq[0] += f0 * f0;
      sum_sq[1] += f1 * f1;
      sum_sq[2] += f2 * f2;
    }
    double sd_g[3];
    for (int d = 0; d < 3; d++) {
      double var = sum_sq[d] / (double)(nI - 1);
      sd_g[d] = (var > 1e-15) ? std::sqrt(var) : 1.0;
    }

    std::vector<double> phi0(nI), phi1(nI), phi2(nI);
    double tot[3] = {0.0, 0.0, 0.0};
    for (int t = 0; t < nI; t++) {
      double ut = u[t];
      phi0[t] = 2.0 * ut - 1.0;
      phi1[t] = (std::abs(ut - 0.5) < 1e-12) ? 0.0 : ((ut > 0.5) ? 1.0 : -1.0);
      phi2[t] = std::sin(2.0 * M_PI * (ut - 0.5));
      tot[0] += phi0[t]; tot[1] += phi1[t]; tot[2] += phi2[t];
    }

    double pref[3] = {0.0, 0.0, 0.0};
    double b_adapt = -1.0, b_auc = -1.0, b_lap = -1.0, b_cau = -1.0;
    int bk_adapt = s + m0, bd_adapt = 1, bk_auc = s + m0, bk_lap = s + m0, bk_cau = s + m0;

    for (int nL = 1; nL < nI; nL++) {
      int idx = nL - 1;
      pref[0] += phi0[idx]; pref[1] += phi1[idx]; pref[2] += phi2[idx];
      if (nL < m0 || nL > nI - m0) continue;

      int nR = nI - nL;
      double fac = std::sqrt((double)nL * (double)nR / (double)nI);
      double st[3];
      st[0] = std::abs(fac * ((tot[0] - pref[0]) / nR - pref[0] / nL) / sd_g[0]);
      st[1] = std::abs(fac * ((tot[1] - pref[1]) / nR - pref[1] / nL) / sd_g[1]);
      st[2] = std::abs(fac * ((tot[2] - pref[2]) / nR - pref[2] / nL) / sd_g[2]);

      int split_1based = s + nL;
      if (st[0] > b_auc) { b_auc = st[0]; bk_auc = split_1based; }
      if (st[1] > b_lap) { b_lap = st[1]; bk_lap = split_1based; }
      if (st[2] > b_cau) { b_cau = st[2]; bk_cau = split_1based; }

      for (int d = 0; d < 3; d++) {
        if (st[d] > b_adapt) {
          b_adapt = st[d];
          bk_adapt = split_1based;
          bd_adapt = d + 1;
        }
      }
    }

    max_adapt[m] = b_adapt; best_k_adapt[m] = bk_adapt; best_d_adapt[m] = bd_adapt;
    max_auc[m]   = b_auc;   best_k_auc[m]   = bk_auc;
    max_lap[m]   = b_lap;   best_k_lap[m]   = bk_lap;
    max_cau[m]   = b_cau;   best_k_cau[m]   = bk_cau;
  }

  return DataFrame::create(
    Named("s") = s_idx, Named("e") = e_idx, Named("len") = e_idx - s_idx,
    Named("max_adapt") = max_adapt, Named("best_k_adapt") = best_k_adapt,
    Named("best_d_adapt") = best_d_adapt,
    Named("max_auc") = max_auc, Named("best_k_auc") = best_k_auc,
    Named("max_lap") = max_lap, Named("best_k_lap") = best_k_lap,
    Named("max_cau") = max_cau, Named("best_k_cau") = best_k_cau
  );
}
')

# --- 2. شبکه چگال Seeded (مطابق بخش 2.3 مقاله: a = 2^(1/3) و گام nl / 8) ---
make_seeded_intervals <- function(N, a = 2^(1/3), n_min = NULL, step_div = 8) {
  if (is.null(n_min)) n_min <- max(16L, as.integer(floor(2.2 * log(3 * N))))
  s_vec <- integer(0); e_vec <- integer(0)
  L_max <- ceiling(log(N / n_min, base = a)) + 1L

  for (l in seq_len(L_max)) {
    nl <- as.integer(floor(N * a^(-(l - 1))))
    if (nl < n_min) break
    step <- max(1L, as.integer(floor(nl / step_div)))
    starts <- seq.int(0L, N - nl, by = step)
    if (tail(starts, 1L) != (N - nl)) starts <- c(starts, N - nl)
    s_vec <- c(s_vec, starts)
    e_vec <- c(e_vec, starts + nl)
  }
  df <- unique(data.frame(s = s_vec, e = e_vec))
  df[order(df$e - df$s, df$s), ]
}

# --- 3. الگوریتم دقیق NOT (الگوریتم 1 اثبات‌شده در قضیه 3: بازگشت روی (s, s*] و (e*, e]) ---
run_not_exact <- function(scan_df, thr, stat_col, k_col, d_col = NULL) {
  cps <- integer(0)
  ker <- integer(0)
  not_rec <- function(s_bound, e_bound) {
    idx <- which(scan_df$s >= s_bound & scan_df$e <= e_bound & scan_df[[stat_col]] > thr)
    if (length(idx) == 0L) return()
    pick <- idx[1L]
    cps <<- c(cps, scan_df[[k_col]][pick])
    if (!is.null(d_col)) ker <<- c(ker, scan_df[[d_col]][pick])
    not_rec(s_bound, scan_df$s[pick])
    not_rec(scan_df$e[pick], e_bound)
  }
  not_rec(0L, max(scan_df$e))
  ord <- order(cps)
  list(cps = cps[ord], kernels = if (!is.null(d_col)) ker[ord] else NULL)
}

calibrate_thresholds <- function(N, intervals_df, alpha_fwer = 0.05, B = 400L, eps0 = 0.15) {
  max_stats <- vapply(seq_len(B), function(b) {
    S <- rnorm(N)
    sc <- mars_scan_cpp(S, intervals_df$s, intervals_df$e, eps0)
    c(adapt = max(sc$max_adapt), auc = max(sc$max_auc),
      lap = max(sc$max_lap), cau = max(sc$max_cau))
  }, numeric(4))
  apply(max_stats, 1L, function(v) unname(quantile(v, 1 - alpha_fwer)))
}

detect_mars_suite <- function(S, intervals_df, thrs, eps0 = 0.15) {
  sc <- mars_scan_cpp(S, intervals_df$s, intervals_df$e, eps0)
  list(
    mars       = run_not_exact(sc, thrs["adapt"], "max_adapt", "best_k_adapt", "best_d_adapt"),
    seeded_auc = run_not_exact(sc, thrs["auc"],   "max_auc",   "best_k_auc"),
    seeded_lap = run_not_exact(sc, thrs["lap"],   "max_lap",   "best_k_lap"),
    seeded_cau = run_not_exact(sc, thrs["cau"],   "max_cau",   "best_k_cau")
  )
}

# --- 4. رقیب Wang2020 (پنجره لغزان متقارن ثابت) ---
cppFunction('
NumericVector wang_slide_cpp(NumericVector S, int L0) {
  int T = S.size();
  int K_len = T - 2 * L0 + 1;
  NumericVector th(K_len);
  double U = 0.0;
  for (int i = L0; i < 2 * L0; i++) {
    for (int j = 0; j < L0; j++) {
      if (S[i] > S[j]) U += 1.0;
      else if (S[i] == S[j]) U += 0.5;
    }
  }
  th[0] = U;
  for (int s = 1; s < K_len; s++) {
    int a = s - 1, b = s - 1 + L0, c = s - 1 + 2 * L0;
    double sa = S[a], sb = S[b], sc = S[c];
    for (int j = a; j < b; j++) {
      if (sb > S[j]) U -= 1.0; else if (sb == S[j]) U -= 0.5;
    }
    for (int i = b + 1; i < c; i++) {
      if (S[i] > sa) U -= 1.0; else if (S[i] == sa) U -= 0.5;
      if (S[i] > sb) U += 1.0; else if (S[i] == sb) U += 0.5;
    }
    for (int j = a + 1; j <= b; j++) {
      if (sc > S[j]) U += 1.0; else if (sc == S[j]) U += 0.5;
    }
    th[s] = U;
  }
  return th / (double)(L0 * L0);
}
')

detect_wang2020 <- function(S, L0 = 50L, alpha = 0.05, K = 25L) {
  N <- length(S)
  if (N < 2L * L0) return(integer(0))
  th <- wang_slide_cpp(S, L0)
  k_idx <- seq.int(L0, N - L0)
  sd0 <- sqrt((2 * L0 + 1) / (12 * L0^2))
  z <- qnorm(1 - alpha / 2)
  thr1 <- 0.5 + z * sd0; thr2 <- 0.5 - z * sd0
  ext <- function(flag, mode) {
    r <- rle(flag)
    if (!any(r$values)) return(integer(0))
    ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
    keep <- which(r$values & r$lengths >= K)
    vapply(keep, function(g) {
      seg <- starts[g]:ends[g]; v <- th[seg]
      opt <- if (mode == "max") which(v == max(v)) else which(v == min(v))
      k_idx[seg[as.integer(round(median(opt)))]]
    }, integer(1))
  }
  sort(c(ext(th > thr1, "max"), ext(th < thr2, "min")))
}

# --- 5. رقیب NOT-HT و DAIS-PreAvg ---
detect_not_ht <- function(S) {
  w <- tryCatch(not::not(S, contrast = "pcwsConstMeanHT"), error = function(e) NULL)
  if (is.null(w)) return(integer(0))
  cpts <- tryCatch(not::features(w)$cpt, error = function(e) integer(0))
  if (is.null(cpts) || length(cpts) == 0L || all(is.na(cpts))) return(integer(0))
  as.integer(sort(cpts))
}

detect_dais_preavg <- function(S, s_pre = 5L) {
  N <- length(S)
  n_blk <- floor(N / s_pre)
  S_avg <- colMeans(matrix(S[seq_len(n_blk * s_pre)], nrow = s_pre))
  w <- tryCatch(not::not(S_avg, contrast = "pcwsConstMean"), error = function(e) NULL)
  if (is.null(w)) return(integer(0))
  cpts <- tryCatch(not::features(w)$cpt, error = function(e) integer(0))
  if (is.null(cpts) || length(cpts) == 0L || all(is.na(cpts))) return(integer(0))
  as.integer(pmin(N - 1L, cpts * s_pre))
}

# --- 6. نسخه عادلانه و چندمقیاسی changeAUC (کالیبره‌شده در سطح FWER = 0.05) ---
changeAUC_interval_stat <- function(sub_S, gamma = 0.15, eta = 0.05) {
  nI <- length(sub_S)
  n0 <- as.integer(floor(gamma * nI))
  m_trim <- as.integer(floor((gamma + eta) * nI))
  if (n0 < 6L || (nI - 2L * m_trim) < 6L) return(c(stat = 0, k_rel = 1L))

  x_tr <- c(sub_S[1:n0], sub_S[(nI - n0 + 1L):nI])
  y_tr <- c(rep(0, n0), rep(1, n0))
  fit <- suppressWarnings(glm.fit(cbind(1, x_tr), y_tr, family = binomial()))
  beta1 <- fit$coefficients[2L]
  if (is.na(beta1) || abs(beta1) < 1e-12) beta1 <- 1.0
  sc_mid <- sign(beta1) * sub_S[(n0 + 1L):(nI - n0)]

  n_mid <- length(sc_mid)
  rk_mid <- rank(sc_mid, ties.method = "average")
  pref_rk <- cumsum(rk_mid)
  k_rel_grid <- seq.int(m_trim, nI - m_trim)

  stats <- vapply(k_rel_grid, function(k_rel) {
    nL <- k_rel - n0; nR <- (nI - n0) - k_rel
    W_R <- pref_rk[n_mid] - pref_rk[nL]
    U <- W_R - nR * (nR + 1) / 2
    auc <- U / (nL * nR)
    sqrt((nL * nR) / n_mid) * abs(auc - 0.5) * sqrt(12)
  }, numeric(1))

  best_i <- which.max(stats)
  c(stat = stats[best_i], k_rel = k_rel_grid[best_i])
}

changeAUC_scan <- function(S, iv_cauc) {
  n_int <- nrow(iv_cauc)
  st <- numeric(n_int); kk <- integer(n_int)
  for (m in seq_len(n_int)) {
    s <- iv_cauc$s[m]; e <- iv_cauc$e[m]
    res <- changeAUC_interval_stat(S[(s + 1L):e])
    st[m] <- res["stat"]
    kk[m] <- s + as.integer(res["k_rel"])
  }
  data.frame(s = iv_cauc$s, e = iv_cauc$e, len = iv_cauc$e - iv_cauc$s,
             stat = st, best_k = kk)
}

calibrate_changeAUC <- function(N, iv_cauc, alpha_fwer = 0.05, B = 200L) {
  mx <- vapply(seq_len(B), function(b) {
    max(changeAUC_scan(rnorm(N), iv_cauc)$stat)
  }, numeric(1))
  unname(quantile(mx, 1 - alpha_fwer))
}

detect_changeAUC_fair <- function(S, iv_cauc, thr_cauc) {
  sc <- changeAUC_scan(S, iv_cauc)
  run_not_exact(sc, thr_cauc, "stat", "best_k")$cps
}

# --- 7. مولد توزیع‌ها و معیارهای ارزیابی ---
rnoise_paper <- function(dist, k) {
  switch(dist,
    Normal     = rnorm(k),
    Laplace_v1 = (rexp(k, 1) - rexp(k, 1)) / sqrt(2),
    t5         = rt(k, df = 5),
    t3         = rt(k, df = 3),
    t2         = rt(k, df = 2),
    Cauchy     = rcauchy(k),
    t0.5       = rt(k, df = 0.5),
    LogNormal  = rlnorm(k, 0, 1),
    stop("توزیع ناشناخته: ", dist)
  )
}

hausdorff_dist <- function(est, truth) {
  if (length(est) == 0L && length(truth) == 0L) return(0)
  if (length(est) == 0L || length(truth) == 0L) return(NA_real_)
  d1 <- max(vapply(truth, function(t) min(abs(est - t)), numeric(1)))
  d2 <- max(vapply(est,   function(e) min(abs(truth - e)), numeric(1)))
  max(d1, d2)
}

eval_multi_paper <- function(est, truth, tol = 20L) {
  tp <- 0L
  used <- rep(FALSE, length(est))
  for (tc in truth) {
    cand <- which(!used & abs(est - tc) <= tol)
    if (length(cand) > 0L) {
      best <- cand[which.min(abs(est[cand] - tc))]
      used[best] <- TRUE
      tp <- tp + 1L
    }
  }
  prec <- if (length(est) > 0L) tp / length(est) else 0
  rec  <- tp / length(truth)
  f1   <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0
  c(exact_M = as.numeric(length(est) == length(truth)),
    abs_M_err = abs(length(est) - length(truth)),
    F1 = f1,
    hausdorff = hausdorff_dist(est, truth))
}