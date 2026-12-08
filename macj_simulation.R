##### Multidimensional ACJ (mACJ) Production Simulation #####
#
# Evaluates seven pairwise-comparison pairing policies across discrete judging
# camps (2D/3D), continuous trade-off spectra (2D/3D), and two 1D null models
# (homogeneous slopes and varying judge consistency).
#
# Production grid (fixed):
#   - 199 independent null_slopes calibration panels per (N, K, budget) cell
#   - 100 evaluation panels per condition (25 with retrospective 5-fold CV)
#   - 18,185 latent panels x 7 paired policies = 127,295 ACJ sessions
#
# Command-line usage (GitHub Actions or HPC Slurm array):
#   Rscript macj_simulation.R --shard=1 --n-shards=150 --cores=4
#   Rscript macj_simulation.R --merge-only --n-shards=150
#
# Figures, APA tables, and joint calibration/evaluation bootstraps are generated
# downstream by macj_uncertainty_checks.R and make_macj_figures.R.

##### 1. Load libraries #####

suppressPackageStartupMessages({
  library(sirt)
  library(igraph)
  library(parallel)
  library(dplyr)
  library(tidyr)
})


##### 2. Parse arguments and freeze study settings #####

parse_cli_args <- function(args) {
  out <- list(shard = NULL, n_shards = NULL, cores = NULL, merge_only = FALSE, summarize_only = FALSE)
  for (a in args) {
    if (grepl("^--shard=", a))            out$shard          <- as.integer(sub("^--shard=", "", a))
    if (grepl("^--n-shards=", a))         out$n_shards       <- as.integer(sub("^--n-shards=", "", a))
    if (grepl("^--cores=", a))            out$cores          <- as.integer(sub("^--cores=", "", a))
    if (identical(a, "--merge-only"))     out$merge_only     <- TRUE
    if (identical(a, "--summarize-only")) out$summarize_only <- TRUE
  }
  out
}

# Hash the active script file so stale shards or checkpoints cannot be mixed
get_script_md5 <- function() {
  cmd      <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd, value = TRUE)
  if (length(file_arg) > 0L) {
    fpath <- sub("^--file=", "", file_arg[1L])
    if (file.exists(fpath)) return(unname(tools::md5sum(fpath)))
  }
  if (file.exists("macj_simulation.R")) {
    return(unname(tools::md5sum("macj_simulation.R")))
  }
  "interactive_unsaved"
}

CLI              <- parse_cli_args(commandArgs(trailingOnly = TRUE))
OUT_DIR          <- "macj_sim_results"
MASTER_SEED      <- 20261207L
N_CV_FOLDS       <- 5L
SHARD_CHUNK_SIZE <- 20L   # Save resumable checkpoints every 20 panels within a shard
LOCAL_BATCH_SIZE <- 40L   # Save local checkpoints every 40 panels if run without sharding

# Fixed production design parameters
N_REPS       <- 100L      # Evaluation panels per cell (4.0 pp MCSE at 80% power)
N_CALIB_REPS <- 199L      # Independent null_slopes calibration panels (exact p = 10/200 = .05)
CV_REPS      <- 25L       # Retrospective within-judge 5-fold CV on the first 25 eval panels

NK_2D   <- data.frame(N = c(40L, 40L, 80L), K = c(20L, 40L, 40L))
NK_3D   <- data.frame(N = c(40L, 80L),      K = c(20L, 40L))
MULT_2D <- c(10, 15, 20, 30, 40)
MULT_3D <- c(10, 20, 30, 40)
RHO_2D  <- c(0.0, 0.4, 0.7)
RHO_3D  <- c(0.0, 0.4)

# Regularisation penalties calibrated during pilot testing
PENALTIES <- list(
  camps_lambda   = 0.15,  # Ridge penalty on latent-class portfolio scales
  camps_alpha_pi = 0.05,  # Weak Dirichlet smoothing on camp proportions
  prov_lam_diff  = 1.50,  # Hierarchical shrinkage towards 1D pooled scale in provisional 2-camp fits
  spec_lambda_th = 2.00,  # Quadratic ridge on portfolio coordinates (D = 1, 2, 3)
  spec_lambda_a  = 2.00   # Quadratic ridge on judge weight vectors (D = 1, 2, 3)
)

# Study recovery thresholds evaluated for sensitivity reporting (0.70 is primary)
USABLE_LEVELS <- c(0.60, 0.70, 0.80)

# Seven pairing policies applied to each simulated panel
ARMS_GRID <- c(
  "random",
  "openacj_adaptive",
  "bayesian_active",
  "per_judge_adaptive",
  "shared_adaptive",
  "arm6_weight_zero",
  "disagreement_adaptive"
)

N_CORES    <- if (!is.null(CLI$cores)) CLI$cores else max(1L, parallel::detectCores(logical = TRUE) - 2L)
SCRIPT_MD5 <- get_script_md5()

# Fingerprint combining source hash and full experimental grid
CONFIG_FINGERPRINT <- paste(
  "macj_prod_v3_2", SCRIPT_MD5, MASTER_SEED, N_REPS, N_CALIB_REPS, CV_REPS, N_CV_FOLDS,
  paste(ARMS_GRID, collapse = ","),
  paste(unlist(PENALTIES), collapse = ","),
  paste(USABLE_LEVELS, collapse = ","),
  paste(MULT_2D, collapse = ","),
  paste(MULT_3D, collapse = ","),
  paste(RHO_2D, collapse = ","),
  paste(RHO_3D, collapse = ","),
  paste(NK_2D$N, NK_2D$K, sep = "x", collapse = ","),
  paste(NK_3D$N, NK_3D$K, sep = "x", collapse = ","),
  sep = "|"
)

CKPT_DIR  <- file.path(OUT_DIR, "checkpoints")
SHARD_DIR <- file.path(OUT_DIR, "shards")
dir.create(CKPT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(SHARD_DIR, showWarnings = FALSE, recursive = TRUE)


##### 3. Core maths, alignment, and summary helpers #####

# Numerically stable log(1 + exp(x)) for logistic log-likelihoods
softplus   <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
isTRUE_vec <- function(x) !is.na(x) & as.logical(x)
safe_mean  <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

safe_quant <- function(x, prob) {
  v <- x[is.finite(x)]
  if (length(v) == 0L) NA_real_ else as.numeric(quantile(v, probs = prob, names = FALSE))
}

# Binary Shannon entropy in nats
bin_entropy <- function(p) {
  pc <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  -(pc * log(pc) + (1 - pc) * log1p(-pc))
}

# Wilson 95% binomial interval (returned in percentage points, 0 to 100)
wilson_ci_pct <- function(k, n, z = 1.95996398454) {
  if (is.na(n) || n <= 0L) return(c(lo = NA_real_, hi = NA_real_))
  p      <- k / n
  denom  <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half   <- (z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n)) / denom
  c(lo = 100 * pmax(0, center - half), hi = 100 * pmin(1, center + half))
}

# Spearman correlation returning NA rather than warning on constant vectors
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3L || sd(x) < 1e-10 || sd(y) < 1e-10) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman"))
}

# Adjusted Rand Index for discrete judge-camp recovery
calc_ari <- function(z_true, z_est) {
  tab <- table(z_true, z_est)
  n   <- sum(tab)
  if (n < 2L) return(NA_real_)
  sum_comb <- sum(choose(tab, 2))
  sum_rows <- sum(choose(rowSums(tab), 2))
  sum_cols <- sum(choose(colSums(tab), 2))
  expected <- (sum_rows * sum_cols) / choose(n, 2)
  max_idx  <- 0.5 * (sum_rows + sum_cols)
  if (abs(max_idx - expected) < 1e-12) return(0)
  (sum_comb - expected) / (max_idx - expected)
}

# Sparse-style incidence matrices (+1/-1 for pairs; indicator for judges)
build_pair_matrix <- function(a_idx, b_idx, N) {
  M <- length(a_idx)
  X <- matrix(0, nrow = M, ncol = N)
  X[cbind(seq_len(M), a_idx)] <-  1
  X[cbind(seq_len(M), b_idx)] <- -1
  X
}

build_judge_matrix <- function(j_idx, K) {
  M <- length(j_idx)
  Z <- matrix(0, nrow = M, ncol = K)
  Z[cbind(seq_len(M), j_idx)] <- 1
  Z
}

# All label permutations for resolving mixture label switching (C = 2 or 3)
get_perms <- function(C) {
  if (C == 2L) {
    matrix(c(1L, 2L, 2L, 1L), ncol = 2L, byrow = TRUE)
  } else if (C == 3L) {
    matrix(c(1L, 2L, 3L, 1L, 3L, 2L, 2L, 1L, 3L,
             2L, 3L, 1L, 3L, 1L, 2L, 3L, 2L, 1L),
           ncol = 3L, byrow = TRUE)
  } else {
    stop("get_perms only supports C = 2 or 3")
  }
}

# Match estimated camp columns to true camp scales by maximising summed Spearman r
align_camps_to_truth <- function(th_est, tau_est, th_true) {
  C     <- ncol(th_true)
  perms <- get_perms(C)
  best_score <- -Inf
  best_perm  <- seq_len(C)
  
  for (r in seq_len(nrow(perms))) {
    p  <- perms[r, ]
    sc <- sum(vapply(seq_len(C), function(c) {
      cr <- safe_spearman(th_est[, p[c]], th_true[, c])
      ifelse(is.na(cr), -1, cr)
    }, numeric(1)))
    if (sc > best_score) {
      best_score <- sc
      best_perm  <- p
    }
  }
  list(
    perm  = best_perm,
    theta = th_est[, best_perm, drop = FALSE],
    tau   = tau_est[, best_perm, drop = FALSE]
  )
}

# Basis-invariant subspace recovery: minimum principal-angle cosine between
# centred estimated and true portfolio spaces (any collapsed 1D fit scores 0)
calc_subspace_cosine <- function(H, Th_true) {
  D    <- ncol(Th_true)
  sv_h <- svd(scale(H, center = TRUE, scale = FALSE))
  sv_t <- svd(scale(Th_true, center = TRUE, scale = FALSE))
  if (length(sv_h$d) < D || max(sv_h$d) < 1e-10 || min(sv_h$d[seq_len(D)]) <= 1e-6 * max(sv_h$d)) {
    return(list(min_cos = 0, rank_deficient = 1L))
  }
  if (length(sv_t$d) < D || max(sv_t$d) < 1e-10 || min(sv_t$d[seq_len(D)]) <= 1e-6 * max(sv_t$d)) {
    return(list(min_cos = NA_real_, rank_deficient = 0L))
  }
  Uh <- sv_h$u[, seq_len(D), drop = FALSE]
  Ut <- sv_t$u[, seq_len(D), drop = FALSE]
  sc <- min(svd(crossprod(Uh, Ut), nu = 0, nv = 0)$d)
  list(min_cos = pmin(1, pmax(0, sc)), rank_deficient = 0L)
}

# Mean Spearman correlation of pairwise dimension contrasts (e.g., theta_1 - theta_2)
calc_contrast_r <- function(aligned_th, true_th) {
  pairs <- combn(ncol(true_th), 2L)
  vals  <- vapply(seq_len(ncol(pairs)), function(m) {
    c1 <- pairs[1, m]
    c2 <- pairs[2, m]
    safe_spearman(aligned_th[, c1] - aligned_th[, c2], true_th[, c1] - true_th[, c2])
  }, numeric(1))
  safe_mean(vals)
}

# Panel-level disagreement strength computed directly from generating probabilities
compute_panel_signal <- function(truth) {
  N <- length(truth$portfolios)
  U <- if (truth$family == "camps") {
    truth$theta[, truth$judge_camp, drop = FALSE]
  } else {
    truth$theta %*% t(truth$judge_weights)
  }
  ij <- which(upper.tri(matrix(FALSE, N, N)), arr.ind = TRUE)
  P  <- plogis(U[ij[, 1], , drop = FALSE] - U[ij[, 2], , drop = FALSE])
  
  # Extra expected accuracy from knowing judge identity vs best single consensus winner
  gain <- rowMeans(abs(P - 0.5)) - abs(rowMeans(P) - 0.5)
  ss   <- svd(scale(U, center = TRUE, scale = FALSE), nu = 0, nv = 0)$d^2
  list(
    ij                 = ij,
    P_true             = P,
    share_beyond_first = if (sum(ss) > 0) 1 - max(ss) / sum(ss) else 0,
    reversed_pair_frac = mean(gain > 1e-12),
    oracle_acc_gain    = mean(gain),
    ideal_common_acc   = mean(0.5 + abs(rowMeans(P) - 0.5)),
    ideal_personal_acc = mean(0.5 + rowMeans(abs(P - 0.5)))
  )
}

# Collective ordering target: each portfolio's expected win probability against a
# uniformly chosen opponent, weighting all participating judges equally
collective_ranking_metrics <- function(P, ij, theta) {
  N   <- length(theta)
  p   <- rowMeans(P)
  win <- matrix(0, N, N)
  win[ij]                      <- p
  win[ij[, 2:1, drop = FALSE]] <- 1 - p
  target <- rowSums(win) / (N - 1)
  
  d     <- theta[ij[, 1]] - theta[ij[, 2]]
  hit   <- mean(ifelse(d > 0, p, ifelse(d < 0, 1 - p, 0.5)))
  ideal <- mean(pmax(p, 1 - p))
  c(
    rank_rho            = safe_spearman(theta, target),
    rank_mae            = mean(abs(rank(theta) - rank(target))),
    rank_accuracy       = hit,
    ideal_pair_accuracy = ideal,
    rank_regret_pp      = 100 * (ideal - hit)
  )
}

# Session-level collective ranking accuracy and true post-warm-up preference reversals
extra_session_metrics <- function(sim_df = NULL, truth = NULL, panel_sig = NULL,
                                  pooled_fit = NULL, warm_n = NULL) {
  out <- c(
    rank_rho              = NA_real_,
    rank_mae              = NA_real_,
    rank_accuracy         = NA_real_,
    ideal_pair_accuracy   = NA_real_,
    rank_regret_pp        = NA_real_,
    post_reversal_rate    = NA_real_,
    post_value_pp         = NA_real_,
    final_pooled_fallback = NA_real_
  )
  if (is.null(sim_df)) return(out)
  
  ij <- panel_sig$ij
  P  <- panel_sig$P_true
  N  <- length(truth$portfolios)
  stopifnot(nrow(P) == nrow(ij), length(warm_n) == 1L, warm_n >= 0L, warm_n < nrow(sim_df))
  
  out["final_pooled_fallback"] <- as.numeric(isTRUE(pooled_fit$fallback))
  if (!isTRUE(pooled_fit$fallback) && length(pooled_fit$theta) == N && all(is.finite(pooled_fit$theta))) {
    v <- collective_ranking_metrics(P, ij, pooled_fit$theta)
    out[names(v)] <- v
  }
  
  # Score only comparisons collected after the shared warm-up block
  m <- matrix(NA_integer_, N, N)
  m[ij] <- m[ij[, 2:1, drop = FALSE]] <- seq_len(nrow(ij))
  idx <- m[cbind(match(sim_df$portfolio.a, truth$portfolios),
                 match(sim_df$portfolio.b, truth$portfolios))]
  stopifnot(!anyNA(idx))
  idx <- idx[seq.int(warm_n + 1L, nrow(sim_df))]
  
  opp  <- rowSums(P > 0.5) > 0 & rowSums(P < 0.5) > 0
  gain <- rowMeans(abs(P - 0.5)) - abs(rowMeans(P) - 0.5)
  out["post_reversal_rate"] <- mean(opp[idx])
  out["post_value_pp"]      <- 100 * mean(gain[idx])
  out
}


##### 4. Data-generating models (signal-calibrated across dimensions) #####

make_corr_matrix <- function(D, rho) {
  S <- matrix(rho, nrow = D, ncol = D)
  diag(S) <- 1
  S
}

make_correlated_theta <- function(N, D, rho, sd_theta = 1.5) {
  if (D == 1L) {
    th <- rnorm(N, 0, sd_theta)
    return(matrix(th - mean(th), ncol = 1L))
  }
  L  <- t(chol(make_corr_matrix(D, rho)))
  Th <- (matrix(rnorm(N * D), nrow = N, ncol = D) %*% t(L)) * sd_theta
  sweep(Th, 2, colMeans(Th), "-")
}

# Generate latent portfolio quality and judge weights/camps with matched logit SD (~2.12)
make_truth <- function(scenario, N, K, rho = 0.0, sd_theta = 1.5, sd_log_r = 0.25) {
  portfolios <- sprintf("P%03d", seq_len(N))
  judges     <- sprintf("J%03d", seq_len(K))
  
  if (scenario == "null_pooled") {
    return(list(
      scenario = scenario, family = "camps", true_dim = 1L, rho = 0.0,
      portfolios = portfolios, judges = judges,
      theta = make_correlated_theta(N, 1L, 0.0, sd_theta),
      judge_camp = rep(1L, K), judge_weights = matrix(1, nrow = K, ncol = 1L)
    ))
  }
  
  if (scenario == "null_slopes") {
    # Shared single ordering with log-normal judge consistency differences (mean-square = 1)
    a <- rlnorm(K, meanlog = -(sd_log_r^2), sdlog = sd_log_r)
    return(list(
      scenario = scenario, family = "spectrum", true_dim = 1L, rho = 0.0,
      portfolios = portfolios, judges = judges,
      theta = make_correlated_theta(N, 1L, 0.0, sd_theta),
      judge_camp = rep(1L, K), judge_weights = matrix(a, ncol = 1L)
    ))
  }
  
  if (scenario %in% c("camps_2d", "camps_3d")) {
    C <- ifelse(scenario == "camps_2d", 2L, 3L)
    return(list(
      scenario = scenario, family = "camps", true_dim = C, rho = rho,
      portfolios = portfolios, judges = judges,
      theta = make_correlated_theta(N, C, rho, sd_theta),
      judge_camp = rep(seq_len(C), length.out = K)
    ))
  }
  
  if (scenario %in% c("spectrum_2d", "spectrum_3d")) {
    D  <- ifelse(scenario == "spectrum_2d", 2L, 3L)
    S  <- make_corr_matrix(D, rho)
    Th <- make_correlated_theta(N, D, rho, sd_theta)
    
    # Positive-orthant judge preference directions normalised for correlation S
    if (D == 2L) {
      angles <- runif(K, min = 5 * pi / 180, max = 85 * pi / 180)
      U <- cbind(cos(angles), sin(angles))
    } else {
      raw <- matrix(rgamma(K * D, shape = 1.2, rate = 1), nrow = K, ncol = D)
      U   <- raw / sqrt(rowSums(raw^2))
    }
    quad <- rowSums((U %*% S) * U)
    W    <- (U / sqrt(quad)) * rlnorm(K, meanlog = -(sd_log_r^2), sdlog = sd_log_r)
    
    return(list(
      scenario = scenario, family = "spectrum", true_dim = D, rho = rho,
      portfolios = portfolios, judges = judges,
      theta = Th, judge_weights = W, judge_unit_dir = U
    ))
  }
  
  stop("Unknown scenario: ", scenario)
}

# Simulate Bernoulli pairwise outcomes given latent truth
simulate_choices <- function(pairs_df, judge_ids, truth) {
  idx_a <- match(pairs_df$portfolio.a, truth$portfolios)
  idx_b <- match(pairs_df$portfolio.b, truth$portfolios)
  j_idx <- match(judge_ids, truth$judges)
  if (truth$family == "camps") {
    camp     <- truth$judge_camp[j_idx]
    lin_pred <- truth$theta[cbind(idx_a, camp)] - truth$theta[cbind(idx_b, camp)]
  } else {
    diff_mat <- truth$theta[idx_a, , drop = FALSE] - truth$theta[idx_b, , drop = FALSE]
    lin_pred <- rowSums(diff_mat * truth$judge_weights[j_idx, , drop = FALSE])
  }
  rbinom(nrow(pairs_df), size = 1L, prob = plogis(lin_pred))
}

# Counterbalance left/right presentation order
randomize_sides <- function(df) {
  flip <- rbinom(nrow(df), 1L, 0.5) == 1L
  if (any(flip)) {
    tmp <- df$portfolio.a[flip]
    df$portfolio.a[flip] <- df$portfolio.b[flip]
    df$portfolio.b[flip] <- tmp
  }
  df
}


##### 5. Statistical estimators (1D, latent-class camps, and continuous spectrum) #####

# Weighted ridge-penalised 1D Bradley-Terry-Luce fit (analytical gradient via BFGS)
fit_btl_1d_weighted <- function(X, y, w, lambda = 0.15, init_theta = NULL,
                                anchor_theta = NULL, maxit = 150L) {
  N <- ncol(X)
  if (is.null(init_theta))   init_theta   <- rep(0, N)
  if (is.null(anchor_theta)) anchor_theta <- rep(0, N)
  
  fn <- function(th) {
    eta <- as.vector(X %*% th)
    sum(w * (softplus(eta) - y * eta)) + 0.5 * lambda * sum((th - anchor_theta)^2)
  }
  gr <- function(th) {
    eta <- as.vector(X %*% th)
    as.vector(crossprod(X, w * (plogis(eta) - y))) + lambda * (th - anchor_theta)
  }
  
  opt   <- optim(init_theta, fn = fn, gr = gr, method = "BFGS", control = list(maxit = maxit))
  theta <- opt$par - mean(opt$par)
  eta   <- as.vector(X %*% theta)
  ll    <- -sum(w * (softplus(eta) - y * eta))
  list(
    theta       = theta,
    loglik      = ll,
    pen_loglik  = ll - 0.5 * lambda * sum((theta - anchor_theta)^2),
    convergence = opt$convergence
  )
}

# Multi-start EM estimator for C-camp mixture BTL model (C = 1, 2, or 3)
fit_macj_camps <- function(df, portfolios, judges, n_classes = 2L,
                           lambda = PENALTIES$camps_lambda,
                           alpha_pi = PENALTIES$camps_alpha_pi,
                           n_starts = 6L, max_iter = 45L, tol = 1e-4,
                           warm_start = NULL) {
  N     <- length(portfolios)
  K     <- length(judges)
  M     <- nrow(df)
  a_idx <- match(df$portfolio.a, portfolios)
  b_idx <- match(df$portfolio.b, portfolios)
  j_idx <- match(df$judge_id, judges)
  y     <- df$result
  X     <- build_pair_matrix(a_idx, b_idx, N)
  
  if (n_classes == 1L) {
    fit1 <- fit_btl_1d_weighted(X, y, rep(1, M), lambda = lambda)
    p    <- N - 1L
    return(list(
      theta = matrix(fit1$theta, ncol = 1L), pi = 1, tau = matrix(1, nrow = K, ncol = 1L),
      loglik = fit1$loglik, pen_loglik = fit1$pen_loglik,
      aic = -2 * fit1$loglik + 2 * p, bic = -2 * fit1$loglik + p * log(M),
      icl = -2 * fit1$loglik + p * log(M), converged = (fit1$convergence == 0L),
      entropy = 0, min_class_prop = 1, start_spread = 0,
      max_abs_logit = max(abs(as.vector(X %*% fit1$theta)))
    ))
  }
  
  Z <- build_judge_matrix(j_idx, K)
  
  eval_estep <- function(theta_mat, pi_c) {
    eta_mat  <- X %*% theta_mat
    pair_ll  <- -(softplus(eta_mat) - y * eta_mat)
    judge_ll <- crossprod(Z, pair_ll)
    
    log_num <- sweep(judge_ll, 2, log(pmax(pi_c, 1e-12)), "+")
    max_row <- apply(log_num, 1, max)
    lse     <- max_row + log(rowSums(exp(log_num - max_row)))
    obs_ll  <- sum(lse)
    list(
      tau     = exp(log_num - lse),
      obs_ll  = obs_ll,
      map_obj = obs_ll - 0.5 * lambda * sum(theta_mat^2) + alpha_pi * sum(log(pmax(pi_c, 1e-12)))
    )
  }
  
  best_fit   <- NULL
  best_map   <- -Inf
  start_maps <- numeric(n_starts)
  
  for (s in seq_len(n_starts)) {
    if (s == 1L && !is.null(warm_start) && ncol(warm_start$theta) == n_classes) {
      theta_mat <- warm_start$theta; tau <- warm_start$tau; pi_c <- warm_start$pi
    } else {
      tau       <- matrix(rgamma(K * n_classes, shape = 1.5, rate = 1), nrow = K, ncol = n_classes)
      tau       <- tau / rowSums(tau)
      pi_c      <- (colSums(tau) + alpha_pi) / (K + n_classes * alpha_pi)
      theta_mat <- matrix(0, nrow = N, ncol = n_classes)
    }
    
    prev_map <- -Inf; em_conv <- FALSE; e_res <- NULL
    for (iter in seq_len(max_iter)) {
      pi_c <- (colSums(tau) + alpha_pi) / (K + n_classes * alpha_pi)
      for (cc in seq_len(n_classes)) {
        theta_mat[, cc] <- fit_btl_1d_weighted(X, y, tau[j_idx, cc], lambda = lambda,
                                               init_theta = theta_mat[, cc], maxit = 100L)$theta
      }
      e_res <- eval_estep(theta_mat, pi_c)
      tau   <- e_res$tau
      if (iter > 1L && abs(e_res$map_obj - prev_map) < tol) {
        em_conv <- TRUE
        break
      }
      prev_map <- e_res$map_obj
    }
    
    start_maps[s] <- e_res$map_obj
    if (e_res$map_obj > best_map) {
      best_map <- e_res$map_obj
      p        <- n_classes * (N - 1L) + (n_classes - 1L)
      tau_c    <- pmin(pmax(e_res$tau, 1e-12), 1)
      entropy  <- -sum(tau_c * log(tau_c))
      best_fit <- list(
        theta = theta_mat, pi = pi_c, tau = e_res$tau,
        loglik = e_res$obs_ll, pen_loglik = e_res$map_obj,
        aic = -2 * e_res$obs_ll + 2 * p, bic = -2 * e_res$obs_ll + p * log(M),
        icl = -2 * e_res$obs_ll + p * log(M) + 2 * entropy,
        converged = em_conv, entropy = entropy / K,
        min_class_prop = min(pi_c), max_abs_logit = max(abs(X %*% theta_mat))
      )
    }
  }
  best_fit$start_spread <- diff(range(start_maps))
  best_fit
}

# Hierarchically shrunk provisional 2-camp fit used internally by Arms 6 & 7
# (assignments are pairing inputs only, never displayed as substantive camps)
fit_provisional_camps_hier <- function(df, portfolios, judges,
                                       lam_pool = PENALTIES$camps_lambda,
                                       lam_diff = PENALTIES$prov_lam_diff,
                                       n_starts = 3L, max_iter = 25L, tol = 1e-3,
                                       warm_start = NULL) {
  N     <- length(portfolios)
  K     <- length(judges)
  M     <- nrow(df)
  a_idx <- match(df$portfolio.a, portfolios)
  b_idx <- match(df$portfolio.b, portfolios)
  j_idx <- match(df$judge_id, judges)
  y     <- df$result
  X     <- build_pair_matrix(a_idx, b_idx, N)
  Z     <- build_judge_matrix(j_idx, K)
  th0   <- fit_btl_1d_weighted(X, y, rep(1, M), lambda = lam_pool, maxit = 100L)$theta
  
  best_obj <- -Inf
  best_fit <- NULL
  for (s in seq_len(n_starts)) {
    if (s == 1L && !is.null(warm_start)) {
      theta_mat <- warm_start$theta; tau <- warm_start$tau
    } else {
      tau       <- matrix(rgamma(K * 2L, shape = 2.0, rate = 1), nrow = K, ncol = 2L)
      tau       <- tau / rowSums(tau)
      theta_mat <- cbind(th0 + rnorm(N, 0, 0.10), th0 + rnorm(N, 0, 0.10))
    }
    
    prev_obj <- -Inf; cur_obj <- -Inf; em_conv <- FALSE
    for (iter in seq_len(max_iter)) {
      for (cc in 1:2) {
        theta_mat[, cc] <- fit_btl_1d_weighted(X, y, tau[j_idx, cc], lambda = lam_diff,
                                               init_theta = theta_mat[, cc],
                                               anchor_theta = th0, maxit = 80L)$theta
      }
      eta_mat  <- X %*% theta_mat
      pair_ll  <- -(softplus(eta_mat) - y * eta_mat)
      judge_ll <- crossprod(Z, pair_ll)
      log_num  <- judge_ll + log(0.5)
      max_row  <- apply(log_num, 1, max)
      lse      <- max_row + log(rowSums(exp(log_num - max_row)))
      tau      <- exp(log_num - lse)
      cur_obj  <- sum(lse) - 0.5 * lam_diff * sum((theta_mat - th0)^2)
      if (iter > 1L && abs(cur_obj - prev_obj) < tol) {
        em_conv <- TRUE
        break
      }
      prev_obj <- cur_obj
    }
    if (cur_obj > best_obj) {
      best_obj <- cur_obj
      best_fit <- list(theta = theta_mat, tau = tau, th0 = th0, converged = em_conv)
    }
  }
  best_fit
}

# Bilinear continuous-spectrum estimator for D = 1 (positive slopes), 2, or 3
fit_macj_spectrum <- function(df, portfolios, judges, D = 2L,
                              lambda_theta = PENALTIES$spec_lambda_th,
                              lambda_a = PENALTIES$spec_lambda_a,
                              n_starts = 5L, maxit = 250L) {
  N     <- length(portfolios)
  K     <- length(judges)
  M     <- nrow(df)
  a_idx <- match(df$portfolio.a, portfolios)
  b_idx <- match(df$portfolio.b, portfolios)
  j_idx <- match(df$judge_id, judges)
  y     <- df$result
  X     <- build_pair_matrix(a_idx, b_idx, N)
  Z     <- build_judge_matrix(j_idx, K)
  n_th  <- N * D
  n_par <- n_th + K * D
  
  fn_md <- function(par) {
    Th  <- matrix(par[seq_len(n_th)], nrow = N, ncol = D)
    A   <- matrix(par[(n_th + 1L):n_par], nrow = K, ncol = D)
    eta <- rowSums((Th[a_idx, , drop = FALSE] - Th[b_idx, , drop = FALSE]) * A[j_idx, , drop = FALSE])
    sum(softplus(eta) - y * eta) + 0.5 * lambda_theta * sum(Th^2) + 0.5 * lambda_a * sum(A^2)
  }
  gr_md <- function(par) {
    Th  <- matrix(par[seq_len(n_th)], nrow = N, ncol = D)
    A   <- matrix(par[(n_th + 1L):n_par], nrow = K, ncol = D)
    Del <- Th[a_idx, , drop = FALSE] - Th[b_idx, , drop = FALSE]
    W   <- A[j_idx, , drop = FALSE]
    g   <- plogis(rowSums(Del * W)) - y
    c(as.vector(crossprod(X, g * W) + lambda_theta * Th),
      as.vector(crossprod(Z, g * Del) + lambda_a * A))
  }
  
  # Restrict 1D slopes to be positive so S1 represents a shared ordering
  lb      <- if (D == 1L) c(rep(-15, N), rep(0.05, K)) else rep(-15, n_par)
  ub      <- rep(15, n_par)
  pool_th <- if (D == 1L) fit_btl_1d_weighted(X, y, rep(1, M), lambda = PENALTIES$camps_lambda)$theta else NULL
  
  best_opt   <- NULL
  best_val   <- Inf
  start_vals <- numeric(n_starts)
  for (s in seq_len(n_starts)) {
    if (D == 1L) {
      init_Th <- if (s == 1L) pool_th else pool_th + rnorm(N, 0, 0.3)
      init_A  <- if (s == 1L) rep(1.0, K) else pmax(0.1, rnorm(K, 1.0, 0.25))
    } else {
      init_Th <- rnorm(n_th, 0, 0.4)
      init_A  <- rnorm(K * D, 0.3, 0.4)
    }
    opt <- optim(c(init_Th, init_A), fn = fn_md, gr = gr_md, method = "L-BFGS-B",
                 lower = lb, upper = ub, control = list(maxit = maxit))
    start_vals[s] <- opt$value
    if (opt$value < best_val) {
      best_val <- opt$value
      best_opt <- opt
    }
  }
  
  Th_raw <- matrix(best_opt$par[seq_len(n_th)], nrow = N, ncol = D)
  Th     <- sweep(Th_raw, 2, colMeans(Th_raw), "-")
  A      <- matrix(best_opt$par[(n_th + 1L):n_par], nrow = K, ncol = D)
  eta    <- rowSums((Th[a_idx, , drop = FALSE] - Th[b_idx, , drop = FALSE]) * A[j_idx, , drop = FALSE])
  ll     <- -sum(softplus(eta) - y * eta)
  p      <- D * (N + K) - D - D^2
  list(
    theta = Th, A = A, loglik = ll, pen_loglik = -best_val,
    aic = -2 * ll + 2 * p, bic = -2 * ll + p * log(M),
    converged = (best_opt$convergence == 0L),
    start_spread = diff(range(start_vals)), max_abs_logit = max(abs(eta))
  )
}


##### 6. Pairing policies (7 arms sharing a common 6-round warm-up) #####

# Add minimum bridge edges if random pairing produces disconnected components
ensure_connected_pairs <- function(pair_df, portfolios, preserve_rows = FALSE) {
  g     <- igraph::graph_from_data_frame(pair_df[, c("portfolio.a", "portfolio.b")],
                                         directed = FALSE, vertices = data.frame(name = portfolios))
  comps <- igraph::components(g)
  if (comps$no <= 1L) return(pair_df)
  
  reps      <- tapply(names(comps$membership), comps$membership, `[`, 1)
  n_bridges <- length(reps) - 1L
  bridges   <- data.frame(
    portfolio.a = head(reps, -1), portfolio.b = tail(reps, -1),
    round = max(pair_df$round) + 1L, mode = "random_bridge", stringsAsFactors = FALSE
  )
  if (preserve_rows && nrow(pair_df) > n_bridges) {
    pair_df <- rbind(pair_df[seq_len(nrow(pair_df) - n_bridges), ], bridges)
  } else {
    pair_df <- rbind(pair_df, bridges)
  }
  rownames(pair_df) <- NULL
  pair_df
}

generate_random_rounds <- function(portfolios, rounds = 6L, target_cap = NULL) {
  n         <- length(portfolios)
  pair_list <- vector("list", rounds)
  for (r in seq_len(rounds)) {
    shuf    <- sample(portfolios)
    n_pairs <- floor(n / 2)
    pair_list[[r]] <- data.frame(
      portfolio.a = shuf[seq(1, 2 * n_pairs - 1, by = 2)],
      portfolio.b = shuf[seq(2, 2 * n_pairs,     by = 2)],
      round = r, mode = "random", stringsAsFactors = FALSE
    )
  }
  pair_df <- do.call(rbind, pair_list)
  if (!is.null(target_cap) && nrow(pair_df) > target_cap) {
    pair_df <- ensure_connected_pairs(pair_df[seq_len(target_cap), ], portfolios, preserve_rows = TRUE)
  } else {
    pair_df <- ensure_connected_pairs(pair_df, portfolios, preserve_rows = FALSE)
  }
  randomize_sides(pair_df)
}

# Build one shared 6-round connected warm-up used identically by Arms 2 to 7
generate_shared_warmup <- function(truth, warmup_rounds = 6L, target_cap = NULL) {
  portfolios <- truth$portfolios
  judges     <- truth$judges
  warmup     <- generate_random_rounds(portfolios, rounds = warmup_rounds, target_cap = target_cap)
  n_blocks   <- ceiling((nrow(warmup) + length(portfolios)) / length(judges)) + 1L
  j_q        <- unlist(replicate(n_blocks, sample(judges), simplify = FALSE))
  warmup$judge_id <- j_q[seq_len(nrow(warmup))]
  warmup$result   <- simulate_choices(warmup, warmup$judge_id, truth)
  warmup[, c("portfolio.a", "portfolio.b", "round", "mode", "judge_id", "result")]
}

# 5-point Gauss-Hermite expected information gain for Arm 3 (Bayesian active)
bayesian_info_gain <- function(mu, sig) {
  gh_z  <- c(-2.85697001, -1.35562618, 0, 1.35562618, 2.85697001)
  gh_w  <- c( 0.01125741,  0.22207592, 0.53333333, 0.22207592, 0.01125741)
  p_bar <- numeric(length(mu))
  e_ent <- numeric(length(mu))
  for (q in seq_along(gh_z)) {
    pq    <- plogis(mu + sig * gh_z[q])
    p_bar <- p_bar + gh_w[q] * pq
    e_ent <- e_ent + gh_w[q] * bin_entropy(pq)
  }
  pmax(0, bin_entropy(p_bar) - e_ent)
}

# Global no-repeat adaptive pairing (Arms 2 and 3)
select_global_adaptive_round <- function(portfolios, theta, se_theta = NULL,
                                         seen_mat, criterion = c("fisher", "bayesian")) {
  criterion <- match.arg(criterion)
  ord   <- order(theta, decreasing = TRUE)
  p_ord <- portfolios[ord]
  t_ord <- theta[ord]
  n     <- length(p_ord)
  
  if (criterion == "bayesian") {
    s_ord       <- se_theta[ord]
    fallback_se <- if (any(is.finite(s_ord))) max(s_ord[is.finite(s_ord)]) else 1.5
    s_ord[!is.finite(s_ord)] <- fallback_se
  }
  
  idx   <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  i_idx <- idx[, 1]; j_idx <- idx[, 2]
  keep  <- !seen_mat[cbind(p_ord[i_idx], p_ord[j_idx])]
  if (!any(keep)) return(NULL)
  i_idx <- i_idx[keep]; j_idx <- j_idx[keep]
  
  score <- if (criterion == "fisher") {
    pw <- plogis(t_ord[i_idx] - t_ord[j_idx]); pw * (1 - pw)
  } else {
    bayesian_info_gain(t_ord[i_idx] - t_ord[j_idx], sqrt(s_ord[i_idx]^2 + s_ord[j_idx]^2))
  }
  score_ord <- order(score, decreasing = TRUE)
  i_sorted  <- i_idx[score_ord]; j_sorted <- j_idx[score_ord]
  
  used      <- rep(FALSE, n)
  max_pairs <- floor(n / 2)
  sel_a     <- character(max_pairs)
  sel_b     <- character(max_pairs)
  count     <- 0L
  for (m in seq_along(i_sorted)) {
    ii <- i_sorted[m]; jj <- j_sorted[m]
    if (!used[ii] && !used[jj]) {
      count <- count + 1L
      sel_a[count] <- p_ord[ii]; sel_b[count] <- p_ord[jj]
      used[ii] <- TRUE; used[jj] <- TRUE
      if (count == max_pairs) break
    }
  }
  if (count == 0L) return(NULL)
  randomize_sides(data.frame(
    portfolio.a = sel_a[seq_len(count)], portfolio.b = sel_b[seq_len(count)],
    mode = ifelse(criterion == "fisher", "adaptive_fisher", "adaptive_bayesian"),
    stringsAsFactors = FALSE
  ))
}

# Per-judge no-repeat 1D Fisher pairing (Arms 4 and 5)
select_per_judge_adaptive_round <- function(portfolios, theta, judge_batch,
                                            all_judges, judge_seen) {
  ord       <- order(theta, decreasing = TRUE)
  p_ord     <- portfolios[ord]
  t_ord     <- theta[ord]
  n         <- length(p_ord)
  canon_idx <- match(p_ord, dimnames(judge_seen)[[2]])
  
  idx       <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  i_idx     <- idx[, 1]; j_idx <- idx[, 2]
  pw        <- plogis(t_ord[i_idx] - t_ord[j_idx])
  score_ord <- order(pw * (1 - pw), decreasing = TRUE)
  i_sorted  <- i_idx[score_ord]; j_sorted <- j_idx[score_ord]
  ci_sorted <- canon_idx[i_sorted]; cj_sorted <- canon_idx[j_sorted]
  
  k_round       <- min(length(judge_batch), floor(n / 2))
  used_in_round <- rep(FALSE, n)
  sel_a <- character(k_round); sel_b <- character(k_round); sel_j <- character(k_round)
  count <- 0L
  
  for (slot in seq_len(k_round)) {
    j_name <- judge_batch[slot]
    j_num  <- match(j_name, all_judges)
    picked <- NA_integer_
    for (m in seq_along(i_sorted)) {
      ii <- i_sorted[m]; jj <- j_sorted[m]
      if (!used_in_round[ii] && !used_in_round[jj] && !judge_seen[j_num, ci_sorted[m], cj_sorted[m]]) {
        picked <- m; break
      }
    }
    if (is.na(picked)) {
      for (m in seq_along(i_sorted)) {
        if (!used_in_round[i_sorted[m]] && !used_in_round[j_sorted[m]]) { picked <- m; break }
      }
    }
    if (!is.na(picked)) {
      ii <- i_sorted[picked]; jj <- j_sorted[picked]; count <- count + 1L
      sel_a[count] <- p_ord[ii]; sel_b[count] <- p_ord[jj]; sel_j[count] <- j_name
      used_in_round[ii] <- TRUE; used_in_round[jj] <- TRUE
    }
  }
  if (count == 0L) return(NULL)
  randomize_sides(data.frame(
    portfolio.a = sel_a[seq_len(count)], portfolio.b = sel_b[seq_len(count)],
    judge_id = sel_j[seq_len(count)], mode = "adaptive_per_judge", stringsAsFactors = FALSE
  ))
}

# Provisional 2-camp pairing: Arm 6 sets w_dis = 0 (control); Arm 7 sets w_dis = 0.70
select_disagreement_adaptive_round <- function(portfolios, prov_fit, judge_batch,
                                               all_judges, judge_seen,
                                               w_dis = 0.70, explore_floor = 0.10) {
  n   <- length(portfolios)
  idx <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  ii  <- idx[, 1]; jj <- idx[, 2]
  p1  <- plogis(prov_fit$theta[ii, 1] - prov_fit$theta[jj, 1])
  p2  <- plogis(prov_fit$theta[ii, 2] - prov_fit$theta[jj, 2])
  h1  <- bin_entropy(p1); h2 <- bin_entropy(p2)
  f1  <- p1 * (1 - p1);   f2 <- p2 * (1 - p2)
  inv_ln2 <- 1 / log(2)
  
  k_round       <- min(length(judge_batch), floor(n / 2))
  used_in_round <- rep(FALSE, n)
  sel_a <- character(k_round); sel_b <- character(k_round); sel_j <- character(k_round)
  count <- 0L; n_changed <- 0L; n_opposite <- 0L
  
  for (slot in seq_len(k_round)) {
    j_name <- judge_batch[slot]
    j_num  <- match(j_name, all_judges)
    # Dampen membership slightly towards 0.50 so uncertain judges still get diagnostic pairs
    t1 <- (1 - explore_floor) * prov_fit$tau[j_num, 1] + explore_floor * 0.5
    t2 <- 1 - t1
    
    avail <- (!used_in_round[ii]) & (!used_in_round[jj]) & (!judge_seen[cbind(j_num, ii, jj)])
    if (!any(avail)) avail <- (!used_in_round[ii]) & (!used_in_round[jj])
    if (!any(avail)) break
    
    cand <- which(avail)
    pbar <- t1 * p1[cand] + t2 * p2[cand]
    mi   <- pmax(0, bin_entropy(pbar) - (t1 * h1[cand] + t2 * h2[cand])) * inv_ln2
    wf   <- (t1 * f1[cand] + t2 * f2[cand]) * 4.0
    sc   <- w_dis * mi + (1 - w_dis) * wf
    
    pick_sc <- which.max(sc)
    pick_wf <- which.max(wf)
    best_m  <- cand[pick_sc]
    if (pick_sc != pick_wf) n_changed <- n_changed + 1L
    if ((p1[best_m] > 0.5) != (p2[best_m] > 0.5)) n_opposite <- n_opposite + 1L
    
    ia <- ii[best_m]; ib <- jj[best_m]; count <- count + 1L
    sel_a[count] <- portfolios[ia]; sel_b[count] <- portfolios[ib]; sel_j[count] <- j_name
    used_in_round[ia] <- TRUE; used_in_round[ib] <- TRUE
  }
  if (count == 0L) return(NULL)
  list(
    pairs = randomize_sides(data.frame(
      portfolio.a = sel_a[seq_len(count)], portfolio.b = sel_b[seq_len(count)],
      judge_id = sel_j[seq_len(count)],
      mode = ifelse(w_dis > 0, "adaptive_disagreement", "adaptive_provisional_w0"),
      stringsAsFactors = FALSE
    )),
    n_changed  = n_changed,
    n_opposite = n_opposite
  )
}

# Standard OpenACJ pooled 1D fit via sirt::btm (with ridge fallback only if btm errors)
fit_1d_btm_for_pairing <- function(history, all_portfolios) {
  res <- tryCatch({
    btm_input <- history[, c("portfolio.a", "portfolio.b", "result")]
    invisible(capture.output(
      suppressWarnings(fit <- sirt::btm(data = btm_input, judge = history$judge_id))
    ))
    eff <- fit$effects
    th  <- setNames(rep(0, length(all_portfolios)), all_portfolios)
    se  <- setNames(rep(1.5, length(all_portfolios)), all_portfolios)
    idx <- match(as.character(eff$individual), all_portfolios)
    th[idx] <- as.numeric(eff$theta)
    se[idx] <- as.numeric(eff$se.theta)
    list(portfolios = all_portfolios, theta = unname(th), se_theta = unname(se),
         mle_rel = as.numeric(fit$mle.rel), fallback = FALSE)
  }, error = function(e) NULL)
  if (!is.null(res)) return(res)
  
  a_idx <- match(history$portfolio.a, all_portfolios)
  b_idx <- match(history$portfolio.b, all_portfolios)
  X     <- build_pair_matrix(a_idx, b_idx, length(all_portfolios))
  fit1  <- fit_btl_1d_weighted(X, history$result, rep(1, nrow(history)), lambda = 0.15)
  p     <- plogis(as.vector(X %*% fit1$theta))
  list(portfolios = all_portfolios, theta = fit1$theta,
       se_theta = 1 / sqrt(as.vector(crossprod(abs(X), p * (1 - p))) + 0.15),
       mle_rel = NA_real_, fallback = TRUE)
}

# Run one complete ACJ judging session under a specified pairing policy
simulate_acj_session <- function(truth, multiplier = 10, pairing = ARMS_GRID,
                                 shared_warmup = NULL, warmup_rounds = 6L,
                                 shared_frac = 0.20) {
  pairing    <- match.arg(pairing, ARMS_GRID)
  portfolios <- truth$portfolios
  judges     <- truth$judges
  n_port     <- length(portfolios)
  n_judges   <- length(judges)
  target_m   <- round(n_port * multiplier)
  
  fallback_count <- 0L; cycled_global <- FALSE
  prov_warm_tau <- NA_real_; prov_warm_pct95 <- NA_real_
  prov_final_tau <- NA_real_; prov_final_cor12 <- NA_real_
  prov_changed_frac <- NA_real_; prov_opposite_frac <- NA_real_; prov_conv_rate <- NA_real_
  
  # Balanced judge queue so every judge makes nearly identical numbers of decisions
  n_blocks    <- ceiling((target_m + 3 * n_port) / n_judges) + 1L
  judge_queue <- unlist(replicate(n_blocks, sample(judges), simplify = FALSE))
  q_pos       <- 1L
  pull_judges <- function(k) { out <- judge_queue[q_pos:(q_pos + k - 1L)]; q_pos <<- q_pos + k; out }
  
  # Arm 1: Pure random pairing throughout
  if (pairing == "random") {
    all_pairs <- generate_random_rounds(portfolios, rounds = ceiling(target_m / floor(n_port / 2)),
                                        target_cap = target_m)
    all_pairs$judge_id <- pull_judges(nrow(all_pairs))
    all_pairs$result   <- simulate_choices(all_pairs, all_pairs$judge_id, truth)
    return(list(
      data = all_pairs[, c("portfolio.a", "portfolio.b", "round", "mode", "judge_id", "result")],
      fallback_count = 0L, cycled_global = FALSE,
      prov_warm_tau = NA_real_, prov_warm_pct95 = NA_real_,
      prov_final_tau = NA_real_, prov_final_cor12 = NA_real_,
      prov_changed_frac = NA_real_, prov_opposite_frac = NA_real_, prov_conv_rate = NA_real_
    ))
  }
  
  # Start Arms 2 to 7 from the identical 6-round connected warm-up
  if (!is.null(shared_warmup)) {
    history <- if (nrow(shared_warmup) > target_m) shared_warmup[seq_len(target_m), ] else shared_warmup
  } else {
    history <- generate_shared_warmup(truth, warmup_rounds = warmup_rounds,
                                      target_cap = if (warmup_rounds * floor(n_port / 2) > target_m) target_m else NULL)
  }
  current_round <- max(history$round)
  
  # Arms 2 & 3: Global no-repeat adaptive pairing (recycles once all choose(N, 2) pairs are used)
  if (pairing %in% c("openacj_adaptive", "bayesian_active")) {
    seen_mat <- matrix(FALSE, nrow = n_port, ncol = n_port, dimnames = list(portfolios, portfolios))
    seen_mat[cbind(history$portfolio.a, history$portfolio.b)] <- TRUE
    seen_mat[cbind(history$portfolio.b, history$portfolio.a)] <- TRUE
    crit <- ifelse(pairing == "openacj_adaptive", "fisher", "bayesian")
    
    while (nrow(history) < target_m) {
      current_round <- current_round + 1L
      est <- fit_1d_btm_for_pairing(history, portfolios)
      if (est$fallback) fallback_count <- fallback_count + 1L
      next_batch <- select_global_adaptive_round(est$portfolios, est$theta, est$se_theta, seen_mat, crit)
      if (is.null(next_batch)) {
        cycled_global <- TRUE
        seen_mat[]    <- FALSE
        next_batch    <- select_global_adaptive_round(est$portfolios, est$theta, est$se_theta, seen_mat, crit)
      }
      if (is.null(next_batch)) break
      remaining <- target_m - nrow(history)
      if (nrow(next_batch) > remaining) next_batch <- next_batch[seq_len(remaining), ]
      next_batch$round    <- current_round
      next_batch$judge_id <- pull_judges(nrow(next_batch))
      next_batch$result   <- simulate_choices(next_batch, next_batch$judge_id, truth)
      seen_mat[cbind(next_batch$portfolio.a, next_batch$portfolio.b)] <- TRUE
      seen_mat[cbind(next_batch$portfolio.b, next_batch$portfolio.a)] <- TRUE
      history <- rbind(history, next_batch[, names(history)])
    }
    rownames(history) <- NULL
    return(list(
      data = history, fallback_count = fallback_count, cycled_global = cycled_global,
      prov_warm_tau = NA_real_, prov_warm_pct95 = NA_real_,
      prov_final_tau = NA_real_, prov_final_cor12 = NA_real_,
      prov_changed_frac = NA_real_, prov_opposite_frac = NA_real_, prov_conv_rate = NA_real_
    ))
  }
  
  # Per-judge repeat tracking for Arms 4, 5, 6, and 7
  judge_seen <- array(FALSE, dim = c(n_judges, n_port, n_port),
                      dimnames = list(judges, portfolios, portfolios))
  mark_judge_seen <- function(df) {
    ji <- match(df$judge_id, judges)
    ia <- match(df$portfolio.a, portfolios)
    ib <- match(df$portfolio.b, portfolios)
    judge_seen[cbind(ji, ia, ib)] <<- TRUE
    judge_seen[cbind(ji, ib, ia)] <<- TRUE
  }
  mark_judge_seen(history)
  
  # Arm 5: Shared 20% diagnostic block shown to all judges (skipping warm-up repeats)
  if (pairing == "shared_adaptive") {
    remaining <- target_m - nrow(history)
    n_shared  <- min(round((shared_frac * target_m) / n_judges), floor(remaining / n_judges), floor(n_port / 2))
    if (n_shared >= 1L) {
      current_round <- current_round + 1L
      est <- fit_1d_btm_for_pairing(history, portfolios)
      if (est$fallback) fallback_count <- fallback_count + 1L
      warm_seen <- matrix(FALSE, nrow = n_port, ncol = n_port, dimnames = list(portfolios, portfolios))
      warm_seen[cbind(history$portfolio.a, history$portfolio.b)] <- TRUE
      warm_seen[cbind(history$portfolio.b, history$portfolio.a)] <- TRUE
      cand_pairs <- select_global_adaptive_round(est$portfolios, est$theta, seen_mat = warm_seen, criterion = "fisher")
      if (is.null(cand_pairs) || nrow(cand_pairs) < n_shared) {
        empty_seen <- matrix(FALSE, nrow = n_port, ncol = n_port, dimnames = list(portfolios, portfolios))
        cand_pairs <- select_global_adaptive_round(est$portfolios, est$theta, seen_mat = empty_seen, criterion = "fisher")
      }
      avg_th     <- 0.5 * (est$theta[match(cand_pairs$portfolio.a, est$portfolios)] +
                           est$theta[match(cand_pairs$portfolio.b, est$portfolios)])
      cand_pairs <- cand_pairs[order(avg_th), ]
      diag_pairs <- cand_pairs[unique(round(seq(1, nrow(cand_pairs), length.out = n_shared))),
                               c("portfolio.a", "portfolio.b"), drop = FALSE]
      shared_block <- data.frame(
        portfolio.a = rep(diag_pairs$portfolio.a, times = n_judges),
        portfolio.b = rep(diag_pairs$portfolio.b, times = n_judges),
        round = current_round, mode = "shared_diagnostic",
        judge_id = rep(judges, each = nrow(diag_pairs)), stringsAsFactors = FALSE
      )
      ji <- match(shared_block$judge_id, judges)
      ia <- match(shared_block$portfolio.a, portfolios)
      ib <- match(shared_block$portfolio.b, portfolios)
      shared_block <- shared_block[!judge_seen[cbind(ji, ia, ib)], , drop = FALSE]
      if (nrow(shared_block) > 0L) {
        shared_block        <- randomize_sides(shared_block)
        shared_block$result <- simulate_choices(shared_block, shared_block$judge_id, truth)
        mark_judge_seen(shared_block)
        history <- rbind(history, shared_block[, names(history)])
      }
    }
  }
  
  # Arms 4 & 5: Per-judge 1D Fisher adaptive rounds
  if (pairing %in% c("per_judge_adaptive", "shared_adaptive")) {
    while (nrow(history) < target_m) {
      current_round <- current_round + 1L
      est <- fit_1d_btm_for_pairing(history, portfolios)
      if (est$fallback) fallback_count <- fallback_count + 1L
      j_batch    <- pull_judges(min(floor(n_port / 2), target_m - nrow(history)))
      next_batch <- select_per_judge_adaptive_round(est$portfolios, est$theta, j_batch, judges, judge_seen)
      if (is.null(next_batch)) break
      next_batch$round  <- current_round
      next_batch$result <- simulate_choices(next_batch, next_batch$judge_id, truth)
      mark_judge_seen(next_batch)
      history <- rbind(history, next_batch[, names(history)])
    }
    rownames(history) <- NULL
    return(list(
      data = history, fallback_count = fallback_count, cycled_global = FALSE,
      prov_warm_tau = NA_real_, prov_warm_pct95 = NA_real_,
      prov_final_tau = NA_real_, prov_final_cor12 = NA_real_,
      prov_changed_frac = NA_real_, prov_opposite_frac = NA_real_, prov_conv_rate = NA_real_
    ))
  }
  
  # Arms 6 (w_dis = 0 control) & 7 (w_dis = 0.70 disagreement-seeking)
  w_dis_val <- ifelse(pairing == "disagreement_adaptive", 0.70, 0.00)
  prev_prov <- NULL; first_iter <- TRUE; last_prov <- NULL
  tot_sel <- 0L; tot_chg <- 0L; tot_opp <- 0L; n_prov_rounds <- 0L; n_prov_conv <- 0L
  
  while (nrow(history) < target_m) {
    current_round <- current_round + 1L
    prov <- fit_provisional_camps_hier(
      history, portfolios, judges,
      lam_pool = PENALTIES$camps_lambda,
      lam_diff = PENALTIES$prov_lam_diff,
      n_starts = 3L, max_iter = 25L, warm_start = prev_prov
    )
    prev_prov     <- list(theta = prov$theta, tau = prov$tau)
    last_prov     <- prov
    n_prov_rounds <- n_prov_rounds + 1L
    if (isTRUE(prov$converged)) n_prov_conv <- n_prov_conv + 1L
    
    if (first_iter) {
      mt <- apply(prov$tau, 1, max)
      prov_warm_tau   <- mean(mt)
      prov_warm_pct95 <- 100 * mean(mt > 0.95)
      first_iter      <- FALSE
    }
    
    j_batch <- pull_judges(min(floor(n_port / 2), target_m - nrow(history)))
    sel_out <- select_disagreement_adaptive_round(
      portfolios, prov, j_batch, judges, judge_seen,
      w_dis = w_dis_val, explore_floor = 0.10
    )
    if (is.null(sel_out)) break
    next_batch <- sel_out$pairs
    tot_sel    <- tot_sel + nrow(next_batch)
    tot_chg    <- tot_chg + sel_out$n_changed
    tot_opp    <- tot_opp + sel_out$n_opposite
    
    next_batch$round  <- current_round
    next_batch$result <- simulate_choices(next_batch, next_batch$judge_id, truth)
    mark_judge_seen(next_batch)
    history <- rbind(history, next_batch[, names(history)])
  }
  
  if (!is.null(last_prov)) {
    prov_final_tau   <- mean(apply(last_prov$tau, 1, max))
    prov_final_cor12 <- safe_spearman(last_prov$theta[, 1], last_prov$theta[, 2])
  }
  if (tot_sel > 0L) {
    prov_changed_frac  <- tot_chg / tot_sel
    prov_opposite_frac <- tot_opp / tot_sel
  }
  if (n_prov_rounds > 0L) prov_conv_rate <- n_prov_conv / n_prov_rounds
  
  rownames(history) <- NULL
  list(
    data = history, fallback_count = fallback_count, cycled_global = FALSE,
    prov_warm_tau = prov_warm_tau, prov_warm_pct95 = prov_warm_pct95,
    prov_final_tau = prov_final_tau, prov_final_cor12 = prov_final_cor12,
    prov_changed_frac = prov_changed_frac, prov_opposite_frac = prov_opposite_frac,
    prov_conv_rate = prov_conv_rate
  )
}


##### 7. Predictive evaluation (common target, unseen pairs, and 5-fold CV) #####

predict_model_matrix <- function(fit, model_type, ij, K) {
  if (model_type == "camps") {
    if (ncol(fit$theta) == 1L) {
      p_vec <- plogis(fit$theta[ij[, 1], 1L] - fit$theta[ij[, 2], 1L])
      return(matrix(p_vec, nrow = nrow(ij), ncol = K))
    }
    P_c <- plogis(fit$theta[ij[, 1], , drop = FALSE] - fit$theta[ij[, 2], , drop = FALSE])
    return(P_c %*% t(fit$tau))
  }
  del <- fit$theta[ij[, 1], , drop = FALSE] - fit$theta[ij[, 2], , drop = FALSE]
  plogis(del %*% t(fit$A))
}

predict_model_vec <- function(fit, model_type, i_idx, j_idx, k_idx) {
  if (model_type == "camps") {
    if (ncol(fit$theta) == 1L) return(plogis(fit$theta[i_idx, 1L] - fit$theta[j_idx, 1L]))
    p_mat <- plogis(fit$theta[i_idx, , drop = FALSE] - fit$theta[j_idx, , drop = FALSE])
    return(rowSums(p_mat * fit$tau[k_idx, , drop = FALSE]))
  }
  del <- fit$theta[i_idx, , drop = FALSE] - fit$theta[j_idx, , drop = FALSE]
  plogis(rowSums(del * fit$A[k_idx, , drop = FALSE]))
}

# Score fresh responses uniformly across all K x choose(N, 2) combinations (common target)
# alongside the policy-specific unseen subset
compute_oracle_eval <- function(sim_df, truth, panel_sig, fits) {
  N      <- length(truth$portfolios)
  K      <- length(truth$judges)
  ij     <- panel_sig$ij
  P_true <- panel_sig$P_true
  n_up   <- nrow(ij)
  
  pair_row_map <- matrix(0L, nrow = N, ncol = N)
  pair_row_map[cbind(ij[, 1], ij[, 2])] <- seq_len(n_up)
  
  ia <- match(sim_df$portfolio.a, truth$portfolios)
  ib <- match(sim_df$portfolio.b, truth$portfolios)
  jj <- match(sim_df$judge_id, truth$judges)
  pr <- pair_row_map[cbind(pmin(ia, ib), pmax(ia, ib))]
  
  unseen_mat <- matrix(TRUE, nrow = n_up, ncol = K)
  unseen_mat[cbind(pr, jj)] <- FALSE
  
  xent_all <- function(Q) {
    Qc <- pmin(pmax(Q, 1e-12), 1 - 1e-12)
    -mean(P_true * log(Qc) + (1 - P_true) * log1p(-Qc))
  }
  xent_unseen <- function(Q) {
    Qc <- pmin(pmax(Q[unseen_mat], 1e-12), 1 - 1e-12)
    Pt <- P_true[unseen_mat]
    -mean(Pt * log(Qc) + (1 - Pt) * log1p(-Qc))
  }
  acc_all <- function(Q) mean(ifelse(Q > 0.5, P_true, ifelse(Q < 0.5, 1 - P_true, 0.5)))
  pair_sd <- function(Q) { mu <- rowMeans(Q); sqrt(pmax(0, rowMeans(Q^2) - mu^2)) }
  
  Qc1 <- predict_model_matrix(fits$c1, "camps",    ij, K)
  Qs1 <- predict_model_matrix(fits$s1, "spectrum", ij, K)
  Qc2 <- predict_model_matrix(fits$c2, "camps",    ij, K)
  Qs2 <- predict_model_matrix(fits$s2, "spectrum", ij, K)
  Qc3 <- if (!is.null(fits$c3)) predict_model_matrix(fits$c3, "camps",    ij, K) else NULL
  Qs3 <- if (!is.null(fits$s3)) predict_model_matrix(fits$s3, "spectrum", ij, K) else NULL
  
  sd_true  <- pair_sd(P_true)
  true_rev <- (rowSums(P_true > 0.5) > 0) & (rowSums(P_true < 0.5) > 0)
  s2_rev   <- (rowSums(Qs2 > 0.5) > 0)    & (rowSums(Qs2 < 0.5) > 0)
  
  list(
    loss_all_truth  = xent_all(P_true),
    loss_all_c1     = xent_all(Qc1),
    loss_all_s1     = xent_all(Qs1),
    loss_all_c2     = xent_all(Qc2),
    loss_all_s2     = xent_all(Qs2),
    loss_all_c3     = if (!is.null(Qc3)) xent_all(Qc3) else NA_real_,
    loss_all_s3     = if (!is.null(Qs3)) xent_all(Qs3) else NA_real_,
    
    acc_all_c1      = acc_all(Qc1),
    acc_all_c2      = acc_all(Qc2),
    acc_all_s2      = acc_all(Qs2),
    
    loss_uns_truth  = xent_unseen(P_true),
    loss_uns_c1     = xent_unseen(Qc1),
    loss_uns_s1     = xent_unseen(Qs1),
    loss_uns_c2     = xent_unseen(Qc2),
    loss_uns_s2     = xent_unseen(Qs2),
    loss_uns_c3     = if (!is.null(Qc3)) xent_unseen(Qc3) else NA_real_,
    loss_uns_s3     = if (!is.null(Qs3)) xent_unseen(Qs3) else NA_real_,
    
    pair_disagree_r_c2      = safe_spearman(pair_sd(Qc2), sd_true),
    pair_disagree_r_s2      = safe_spearman(pair_sd(Qs2), sd_true),
    pair_disagree_r_c3      = if (!is.null(Qc3)) safe_spearman(pair_sd(Qc3), sd_true) else NA_real_,
    pair_disagree_r_s3      = if (!is.null(Qs3)) safe_spearman(pair_sd(Qs3), sd_true) else NA_real_,
    s2_reversal_rate        = mean(s2_rev),
    s2_reversal_precision   = if (any(s2_rev))   mean(true_rev[s2_rev]) else NA_real_,
    s2_reversal_sensitivity = if (any(true_rev)) mean(s2_rev[true_rev]) else NA_real_
  )
}

# Retrospective within-judge 5-fold cross-validation (secondary empirical check)
compute_judge_cv <- function(sim_df, portfolios, judges, fit_3d = FALSE, n_folds = N_CV_FOLDS) {
  M       <- nrow(sim_df)
  fold_id <- integer(M)
  for (j in judges) {
    idx <- which(sim_df$judge_id == j)
    if (length(idx) > 0L) fold_id[idx] <- sample(rep(seq_len(n_folds), length.out = length(idx)))
  }
  preds <- list(c1 = numeric(M), s1 = numeric(M), c2 = numeric(M), s2 = numeric(M))
  if (fit_3d) { preds$c3 <- numeric(M); preds$s3 <- numeric(M) }
  
  for (f in seq_len(n_folds)) {
    tr <- sim_df[fold_id != f, , drop = FALSE]
    te <- sim_df[fold_id == f, , drop = FALSE]
    ia <- match(te$portfolio.a, portfolios)
    ib <- match(te$portfolio.b, portfolios)
    jj <- match(te$judge_id, judges)
    
    preds$c1[fold_id == f] <- predict_model_vec(fit_macj_camps(tr, portfolios, judges, 1L), "camps", ia, ib, jj)
    preds$s1[fold_id == f] <- predict_model_vec(fit_macj_spectrum(tr, portfolios, judges, 1L, n_starts = 2L, maxit = 150L), "spectrum", ia, ib, jj)
    preds$c2[fold_id == f] <- predict_model_vec(fit_macj_camps(tr, portfolios, judges, 2L, n_starts = 3L, max_iter = 35L), "camps", ia, ib, jj)
    preds$s2[fold_id == f] <- predict_model_vec(fit_macj_spectrum(tr, portfolios, judges, 2L, n_starts = 2L, maxit = 180L), "spectrum", ia, ib, jj)
    if (fit_3d) {
      preds$c3[fold_id == f] <- predict_model_vec(fit_macj_camps(tr, portfolios, judges, 3L, n_starts = 3L, max_iter = 35L), "camps", ia, ib, jj)
      preds$s3[fold_id == f] <- predict_model_vec(fit_macj_spectrum(tr, portfolios, judges, 3L, n_starts = 2L, maxit = 180L), "spectrum", ia, ib, jj)
    }
  }
  
  y     <- sim_df$result
  lloss <- function(p) { pc <- pmin(pmax(p, 1e-12), 1 - 1e-12); -mean(y * log(pc) + (1 - y) * log1p(-pc)) }
  list(
    cv_loss_c1 = lloss(preds$c1), cv_loss_s1 = lloss(preds$s1),
    cv_loss_c2 = lloss(preds$c2), cv_loss_s2 = lloss(preds$s2),
    cv_loss_c3 = if (fit_3d) lloss(preds$c3) else NA_real_,
    cv_loss_s3 = if (fit_3d) lloss(preds$s3) else NA_real_
  )
}


##### 8. Panel bundle runner (all 7 arms paired on one simulated classroom) #####

run_classroom_bundle <- function(task) {
  is_calib <- identical(task$phase, "calibration")
  
  # Stream 1: Latent panel truth
  set.seed(task$truth_seed)
  truth     <- make_truth(scenario = task$scenario, N = task$N, K = task$K, rho = task$rho)
  fit_3d    <- (!is_calib) && (truth$true_dim == 3L)
  do_cv     <- (!is_calib) && isTRUE(task$do_cv)
  panel_sig <- if (!is_calib) compute_panel_signal(truth) else NULL
  
  # Stream 2: Shared 6-round connected warm-up used identically by Arms 2 to 7
  set.seed(task$truth_seed + 1L)
  target_m      <- round(task$N * task$multiplier)
  shared_warmup <- generate_shared_warmup(
    truth, warmup_rounds = 6L,
    target_cap = if (6L * floor(task$N / 2) > target_m) target_m else NULL
  )
  
  arm_rows <- vector("list", length(ARMS_GRID))
  for (a_i in seq_along(ARMS_GRID)) {
    arm <- ARMS_GRID[a_i]
    
    # Stream 3: Per-arm post-warm-up trajectory
    set.seed(task$truth_seed * 10L + a_i)
    sess <- simulate_acj_session(
      truth, multiplier = task$multiplier, pairing = arm,
      shared_warmup = if (arm == "random") NULL else shared_warmup
    )
    sim_df <- sess$data
    
    g_final  <- igraph::graph_from_data_frame(sim_df[, c("portfolio.a", "portfolio.b")],
                                              directed = FALSE, vertices = data.frame(name = truth$portfolios))
    is_conn  <- as.integer(igraph::components(g_final)$no == 1L)
    p_key    <- paste(pmin(sim_df$portfolio.a, sim_df$portfolio.b),
                      pmax(sim_df$portfolio.a, sim_df$portfolio.b), sep = "::")
    jp_key   <- paste(sim_df$judge_id, p_key, sep = "::")
    port_exp <- table(factor(c(sim_df$portfolio.a, sim_df$portfolio.b), levels = truth$portfolios))
    
    # Stream 4: Matched optimisation starts across all 7 policies on this panel
    set.seed(task$truth_seed * 10L + 50L)
    c1 <- fit_macj_camps(sim_df, truth$portfolios, truth$judges, n_classes = 1L)
    s1 <- fit_macj_spectrum(sim_df, truth$portfolios, truth$judges, D = 1L, n_starts = 4L)
    c2 <- fit_macj_camps(sim_df, truth$portfolios, truth$judges, n_classes = 2L, n_starts = 6L)
    s2 <- fit_macj_spectrum(sim_df, truth$portfolios, truth$judges, D = 2L, n_starts = 5L)
    c3 <- if (fit_3d) fit_macj_camps(sim_df, truth$portfolios, truth$judges, n_classes = 3L, n_starts = 6L) else NULL
    s3 <- if (fit_3d) fit_macj_spectrum(sim_df, truth$portfolios, truth$judges, D = 3L, n_starts = 5L) else NULL
    
    # Skip OOS, SSR, and CV on calibration panels (only LR statistics are needed there)
    if (is_calib) {
      pooled_ssr <- NA_real_
      extra      <- extra_session_metrics()
      oos <- list(
        loss_all_truth = NA_real_, loss_all_c1 = NA_real_, loss_all_s1 = NA_real_,
        loss_all_c2 = NA_real_, loss_all_s2 = NA_real_, loss_all_c3 = NA_real_, loss_all_s3 = NA_real_,
        acc_all_c1 = NA_real_, acc_all_c2 = NA_real_, acc_all_s2 = NA_real_,
        loss_uns_truth = NA_real_, loss_uns_c1 = NA_real_, loss_uns_s1 = NA_real_,
        loss_uns_c2 = NA_real_, loss_uns_s2 = NA_real_, loss_uns_c3 = NA_real_, loss_uns_s3 = NA_real_,
        pair_disagree_r_c2 = NA_real_, pair_disagree_r_s2 = NA_real_,
        pair_disagree_r_c3 = NA_real_, pair_disagree_r_s3 = NA_real_,
        s2_reversal_rate = NA_real_, s2_reversal_precision = NA_real_, s2_reversal_sensitivity = NA_real_
      )
      cv <- list(cv_loss_c1 = NA_real_, cv_loss_s1 = NA_real_, cv_loss_c2 = NA_real_,
                 cv_loss_s2 = NA_real_, cv_loss_c3 = NA_real_, cv_loss_s3 = NA_real_)
    } else {
      pooled_fit <- fit_1d_btm_for_pairing(sim_df, truth$portfolios)
      pooled_ssr <- pooled_fit$mle_rel
      extra      <- extra_session_metrics(sim_df, truth, panel_sig, pooled_fit, nrow(shared_warmup))
      fits       <- list(c1 = c1, s1 = s1, c2 = c2, s2 = s2, c3 = c3, s3 = s3)
      oos        <- compute_oracle_eval(sim_df, truth, panel_sig, fits)
      
      # Stream 5: Independent CV fold stream
      cv <- if (do_cv) {
        set.seed(task$truth_seed * 10L + 70L + a_i)
        compute_judge_cv(sim_df, truth$portfolios, truth$judges, fit_3d = fit_3d)
      } else {
        list(cv_loss_c1 = NA_real_, cv_loss_s1 = NA_real_, cv_loss_c2 = NA_real_,
             cv_loss_s2 = NA_real_, cv_loss_c3 = NA_real_, cv_loss_s3 = NA_real_)
      }
    }
    
    # Structural and judge-profile recovery (evaluation panels only)
    pooled_weaker_r <- NA_real_; aligned_weaker_r <- NA_real_; contrast_r <- NA_real_
    min_subspace_cos <- NA_real_; rank_deficient <- NA_integer_
    camp_ari <- NA_real_; camp_acc <- NA_real_; camp_majority_base <- NA_real_
    camp_mean_entropy <- c2$entropy; camp_min_prop <- c2$min_class_prop
    judge_angle_r <- NA_real_; judge_angle_mae <- NA_real_; const_angle_mae <- NA_real_
    judge_angle_skill <- NA_real_; judge_cosine <- NA_real_; const_cosine <- NA_real_
    alignment_failed <- NA_integer_
    
    if (!is_calib) {
      if (truth$true_dim == 1L) {
        pooled_weaker_r  <- safe_spearman(c1$theta[, 1], truth$theta[, 1])
        aligned_weaker_r <- safe_spearman(s1$theta[, 1], truth$theta[, 1])
      } else {
        p_cors <- vapply(seq_len(truth$true_dim),
                         function(d) safe_spearman(c1$theta[, 1], truth$theta[, d]), numeric(1))
        pooled_weaker_r <- if (all(is.na(p_cors))) NA_real_ else min(p_cors, na.rm = TRUE)
        
        if (truth$family == "camps") {
          fit_m  <- if (truth$true_dim == 2L) c2 else c3
          al     <- align_camps_to_truth(fit_m$theta, fit_m$tau, truth$theta)
          m_cors <- vapply(seq_len(truth$true_dim),
                           function(d) safe_spearman(al$theta[, d], truth$theta[, d]), numeric(1))
          aligned_weaker_r   <- if (all(is.na(m_cors))) NA_real_ else min(m_cors, na.rm = TRUE)
          contrast_r         <- calc_contrast_r(al$theta, truth$theta)
          sub_res            <- calc_subspace_cosine(fit_m$theta, truth$theta)
          min_subspace_cos   <- sub_res$min_cos
          rank_deficient     <- sub_res$rank_deficient
          est_camp           <- max.col(al$tau, ties.method = "first")
          camp_ari           <- calc_ari(truth$judge_camp, est_camp)
          camp_acc           <- mean(est_camp == truth$judge_camp)
          camp_majority_base <- max(table(truth$judge_camp)) / length(truth$judge_camp)
          camp_mean_entropy  <- fit_m$entropy
          camp_min_prop      <- fit_m$min_class_prop
        } else {
          fit_m <- if (truth$true_dim == 2L) s2 else s3
          D <- truth$true_dim; H <- fit_m$theta; W <- truth$judge_weights
          sub_res          <- calc_subspace_cosine(H, truth$theta)
          min_subspace_cos <- sub_res$min_cos
          rank_deficient   <- sub_res$rank_deficient
          
          # Panel-specific oracle constant-judge baseline using true judge directions
          U_true  <- W / sqrt(rowSums(W^2))
          mean_u  <- colMeans(U_true)
          mean_u  <- mean_u / sqrt(sum(mean_u^2))
          c_cos_v <- pmin(1, pmax(-1, as.vector(U_true %*% mean_u)))
          const_cosine    <- mean(c_cos_v)
          const_angle_mae <- mean(acos(c_cos_v)) * 180 / pi
          
          # Truth-aligned linear map resolving rotational non-identifiability
          B  <- tryCatch(solve(crossprod(H) + diag(1e-6, D), crossprod(H, truth$theta)), error = function(e) NULL)
          sv <- if (!is.null(B)) svd(B) else NULL
          if (is.null(B) || min(sv$d) <= 1e-4) {
            alignment_failed <- 1L
          } else {
            alignment_failed <- 0L
            Th_al  <- H %*% B
            m_cors <- vapply(seq_len(D), function(d) safe_spearman(Th_al[, d], truth$theta[, d]), numeric(1))
            aligned_weaker_r <- if (all(is.na(m_cors))) NA_real_ else min(m_cors, na.rm = TRUE)
            contrast_r       <- calc_contrast_r(Th_al, truth$theta)
            A_al  <- fit_m$A %*% t(sv$v %*% diag(1 / sv$d, nrow = D) %*% t(sv$u))
            den   <- sqrt(rowSums(A_al^2) * rowSums(W^2))
            valid <- den > 1e-8
            if (any(valid)) {
              cos_v <- pmin(1, pmax(-1, rowSums(A_al[valid, , drop = FALSE] * W[valid, , drop = FALSE]) / den[valid]))
              judge_cosine      <- mean(cos_v)
              judge_angle_mae   <- mean(acos(cos_v)) * 180 / pi
              judge_angle_skill <- 1 - (judge_angle_mae / const_angle_mae)
              if (D == 2L) {
                judge_angle_r <- safe_spearman(atan2(A_al[valid, 2], A_al[valid, 1]),
                                               atan2(W[valid, 2], W[valid, 1]))
              }
            }
          }
        }
      }
    }
    
    base_row <- data.frame(
      config_fp = CONFIG_FINGERPRINT,
      phase = task$phase, scenario = task$scenario, family = truth$family, true_dim = truth$true_dim,
      N = task$N, K = task$K, multiplier = task$multiplier, total_pairs = nrow(sim_df),
      clicks_per_j = round(nrow(sim_df) / task$K, 2), mean_port_appear = round(2 * nrow(sim_df) / task$N, 1),
      rho = task$rho, pairing = arm, rep = task$rep, did_cv = as.integer(do_cv), truth_seed = task$truth_seed,
      
      share_beyond_first = if (!is_calib) panel_sig$share_beyond_first else NA_real_,
      reversed_pair_frac = if (!is_calib) panel_sig$reversed_pair_frac else NA_real_,
      oracle_acc_gain    = if (!is_calib) panel_sig$oracle_acc_gain    else NA_real_,
      ideal_common_acc   = if (!is_calib) panel_sig$ideal_common_acc   else NA_real_,
      ideal_personal_acc = if (!is_calib) panel_sig$ideal_personal_acc else NA_real_,
      
      is_connected = is_conn, unique_pairs = length(unique(p_key)),
      pair_repeat_rate = round(1 - length(unique(p_key)) / nrow(sim_df), 4),
      judge_pair_repeats = nrow(sim_df) - length(unique(jp_key)),
      min_port_exposure = min(port_exp), max_port_exposure = max(port_exp),
      openacj_cycled = as.integer(sess$cycled_global), fallback_1d_count = sess$fallback_count,
      prov_warm_tau = sess$prov_warm_tau, prov_warm_pct95 = sess$prov_warm_pct95,
      prov_final_tau = sess$prov_final_tau, prov_final_cor12 = sess$prov_final_cor12,
      prov_changed_frac = sess$prov_changed_frac, prov_opposite_frac = sess$prov_opposite_frac,
      prov_conv_rate = sess$prov_conv_rate, pooled_ssr = pooled_ssr,
      
      lr_c2_vs_c1 = 2 * (c2$loglik - c1$loglik), lr_s2_vs_s1 = 2 * (s2$loglik - s1$loglik),
      lr_s2_vs_c1 = 2 * (s2$loglik - c1$loglik), pen_lr_c2_vs_c1 = 2 * (c2$pen_loglik - c1$pen_loglik),
      pen_lr_s2_vs_s1 = 2 * (s2$pen_loglik - s1$pen_loglik),
      lr_c3_vs_c2 = if (fit_3d) 2 * (c3$loglik - c2$loglik) else NA_real_,
      lr_s3_vs_s2 = if (fit_3d) 2 * (s3$loglik - s2$loglik) else NA_real_,
      
      loss_all_truth = oos$loss_all_truth, loss_all_c1 = oos$loss_all_c1, loss_all_s1 = oos$loss_all_s1,
      loss_all_c2 = oos$loss_all_c2, loss_all_s2 = oos$loss_all_s2,
      loss_all_c3 = oos$loss_all_c3, loss_all_s3 = oos$loss_all_s3,
      all_gain_c2_vs_c1 = oos$loss_all_c1 - oos$loss_all_c2,
      all_gain_s2_vs_s1 = oos$loss_all_s1 - oos$loss_all_s2,
      all_gain_s2_vs_c1 = oos$loss_all_c1 - oos$loss_all_s2,
      all_gain_c3_vs_c2 = if (fit_3d) oos$loss_all_c2 - oos$loss_all_c3 else NA_real_,
      all_gain_s3_vs_s2 = if (fit_3d) oos$loss_all_s2 - oos$loss_all_s3 else NA_real_,
      acc_all_c1 = oos$acc_all_c1, acc_all_c2 = oos$acc_all_c2, acc_all_s2 = oos$acc_all_s2,
      
      loss_uns_truth = oos$loss_uns_truth, loss_uns_c1 = oos$loss_uns_c1, loss_uns_s1 = oos$loss_uns_s1,
      loss_uns_c2 = oos$loss_uns_c2, loss_uns_s2 = oos$loss_uns_s2,
      uns_gain_c2_vs_c1 = oos$loss_uns_c1 - oos$loss_uns_c2,
      uns_gain_s2_vs_s1 = oos$loss_uns_s1 - oos$loss_uns_s2,
      uns_gain_s2_vs_c1 = oos$loss_uns_c1 - oos$loss_uns_s2,
      uns_gain_c3_vs_c2 = if (fit_3d) oos$loss_uns_c2 - oos$loss_uns_c3 else NA_real_,
      uns_gain_s3_vs_s2 = if (fit_3d) oos$loss_uns_s2 - oos$loss_uns_s3 else NA_real_,
      
      cv_gain_c2_vs_c1 = cv$cv_loss_c1 - cv$cv_loss_c2, cv_gain_s2_vs_s1 = cv$cv_loss_s1 - cv$cv_loss_s2,
      cv_gain_s2_vs_c1 = cv$cv_loss_c1 - cv$cv_loss_s2,
      cv_gain_c3_vs_c2 = if (fit_3d) cv$cv_loss_c2 - cv$cv_loss_c3 else NA_real_,
      cv_gain_s3_vs_s2 = if (fit_3d) cv$cv_loss_s2 - cv$cv_loss_s3 else NA_real_,
      
      pooled_weaker_r = pooled_weaker_r, aligned_weaker_r = aligned_weaker_r,
      contrast_r = contrast_r, min_subspace_cos = min_subspace_cos, rank_deficient = rank_deficient,
      pair_disagree_r_c2 = oos$pair_disagree_r_c2, pair_disagree_r_s2 = oos$pair_disagree_r_s2,
      pair_disagree_r_c3 = oos$pair_disagree_r_c3, pair_disagree_r_s3 = oos$pair_disagree_r_s3,
      s2_reversal_rate = oos$s2_reversal_rate,
      s2_reversal_precision = oos$s2_reversal_precision,
      s2_reversal_sensitivity = oos$s2_reversal_sensitivity,
      
      camp_ari = camp_ari, camp_acc = camp_acc, camp_majority_base = camp_majority_base,
      camp_mean_entropy = camp_mean_entropy, camp_min_prop = camp_min_prop,
      judge_angle_r = judge_angle_r, judge_angle_mae = judge_angle_mae,
      const_angle_mae = const_angle_mae, judge_angle_skill = judge_angle_skill,
      judge_cosine = judge_cosine, const_cosine = const_cosine, alignment_failed = alignment_failed,
      
      conv_c1 = as.integer(c1$converged), conv_c2 = as.integer(c2$converged),
      conv_s1 = as.integer(s1$converged), conv_s2 = as.integer(s2$converged),
      conv_c3 = if (fit_3d) as.integer(c3$converged) else NA_integer_,
      conv_s3 = if (fit_3d) as.integer(s3$converged) else NA_integer_,
      start_spread_c2 = c2$start_spread, start_spread_s2 = s2$start_spread,
      max_abs_logit_c2 = c2$max_abs_logit, max_abs_logit_s2 = s2$max_abs_logit,
      stringsAsFactors = FALSE
    )
    arm_rows[[a_i]] <- cbind(base_row, as.data.frame(as.list(extra)))
  }
  do.call(rbind, arm_rows)
}


##### 9. Production grid, load-balanced sharding, and strict validation #####

# Build all 18,185 latent panels with deterministic seeds
build_classroom_grid <- function() {
  make_block <- function(phase, scenarios, nk_df, mults, rhos, n_reps, cv_reps) {
    do.call(rbind, lapply(seq_len(nrow(nk_df)), function(r) {
      blk <- expand.grid(
        phase = phase, scenario = scenarios, N = nk_df$N[r], K = nk_df$K[r],
        multiplier = mults, rho = rhos, rep = seq_len(n_reps), stringsAsFactors = FALSE
      )
      blk$do_cv <- (blk$rep <= cv_reps)
      blk
    }))
  }
  
  grid <- rbind(
    make_block("calibration", "null_slopes",                   NK_2D, MULT_2D, 0.0,    N_CALIB_REPS, 0L),
    make_block("evaluation",  c("null_pooled", "null_slopes"), NK_2D, MULT_2D, 0.0,    N_REPS,       CV_REPS),
    make_block("evaluation",  c("camps_2d", "spectrum_2d"),    NK_2D, MULT_2D, RHO_2D, N_REPS,       CV_REPS),
    make_block("evaluation",  c("camps_3d", "spectrum_3d"),    NK_3D, MULT_3D, RHO_3D, N_REPS,       CV_REPS)
  )
  rownames(grid)  <- NULL
  grid$task_id    <- seq_len(nrow(grid))
  grid$truth_seed <- ifelse(
    grid$phase == "calibration",
    MASTER_SEED + 10000000L + grid$task_id * 100L,
    MASTER_SEED + grid$task_id * 100L
  )
  grid
}

# Stratified snake assignment distributes heavy N=80/40N, 3D, and CV panels
# evenly across all shards (keeping runtime spread under ~5 minutes)
assign_balanced_shards <- function(grid, n_shards) {
  is_3d <- as.integer(grepl("_3d$", grid$scenario))
  ord   <- order(
    -grid$N, -is_3d, -grid$multiplier, -as.integer(grid$do_cv), -grid$K,
    grid$phase, grid$scenario, grid$rho, grid$rep
  )
  idx0     <- seq_len(nrow(grid)) - 1L
  block    <- idx0 %/% n_shards
  pos      <- idx0 %% n_shards
  shard_id <- ifelse(block %% 2L == 0L, pos + 1L, n_shards - pos)
  
  out          <- grid[ord, , drop = FALSE]
  out$shard_id <- as.integer(shard_id)
  rownames(out) <- NULL
  out
}

# Atomic RDS writer (writes to .tmp then renames so interrupted runs never corrupt checkpoints)
save_rds_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(obj, tmp)
  ok <- file.rename(tmp, path)
  if (!ok) stop("Failed to atomically rename temporary checkpoint: ", tmp)
}

make_worker_cluster <- function(n_cores) {
  if (n_cores <= 1L) return(NULL)
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages({ library(sirt); library(igraph) }))
  parallel::clusterExport(cl, varlist = c(
    "CONFIG_FINGERPRINT", "PENALTIES", "ARMS_GRID", "N_CV_FOLDS",
    "softplus", "isTRUE_vec", "safe_mean", "safe_quant", "bin_entropy", "safe_spearman", "calc_ari",
    "build_pair_matrix", "build_judge_matrix", "get_perms",
    "align_camps_to_truth", "calc_subspace_cosine", "calc_contrast_r", "compute_panel_signal",
    "collective_ranking_metrics", "extra_session_metrics",
    "make_corr_matrix", "make_correlated_theta", "make_truth", "simulate_choices", "randomize_sides",
    "fit_btl_1d_weighted", "fit_macj_camps", "fit_provisional_camps_hier", "fit_macj_spectrum",
    "ensure_connected_pairs", "generate_random_rounds", "generate_shared_warmup", "bayesian_info_gain",
    "select_global_adaptive_round", "select_per_judge_adaptive_round",
    "select_disagreement_adaptive_round", "fit_1d_btm_for_pairing", "simulate_acj_session",
    "predict_model_matrix", "predict_model_vec", "compute_oracle_eval",
    "compute_judge_cv", "run_classroom_bundle"
  ), envir = globalenv())
  cl
}

# Strict key, metadata, and numerical value verification (fails loudly on missing/corrupt data)
verify_complete_dataset <- function(raw_df, expected_grid) {
  expected_n <- nrow(expected_grid) * length(ARMS_GRID)
  if (nrow(raw_df) != expected_n) {
    stop(sprintf("Row count mismatch: found %d sessions, expected %d.", nrow(raw_df), expected_n))
  }
  if (!all(raw_df$config_fp == CONFIG_FINGERPRINT)) {
    stop("Configuration or script hash mismatch across merged records.")
  }
  if (anyDuplicated(raw_df[, c("truth_seed", "pairing")]) > 0L) {
    stop("Duplicate (truth_seed, pairing) keys detected in merged results.")
  }
  if (!setequal(raw_df$truth_seed, expected_grid$truth_seed)) {
    stop("Missing or unexpected truth_seed values relative to the planned grid.")
  }
  tab_arms <- table(raw_df$truth_seed, raw_df$pairing)
  if (!all(tab_arms == 1L) || !setequal(colnames(tab_arms), ARMS_GRID)) {
    stop("Incomplete pairing-arm coverage detected for one or more panels.")
  }
  
  ref <- expected_grid[match(raw_df$truth_seed, expected_grid$truth_seed), ]
  for (col in c("phase", "scenario", "N", "K", "multiplier", "rho", "rep")) {
    if (!all(raw_df[[col]] == ref[[col]])) stop("Metadata mismatch in column: ", col)
  }
  if (!all(raw_df$did_cv == as.integer(ref$do_cv & ref$phase == "evaluation"))) {
    stop("CV execution flag mismatch relative to planned grid.")
  }
  
  # Core numerical checks
  if (!all(raw_df$total_pairs == raw_df$N * raw_df$multiplier)) {
    stop("Comparison count mismatch: total_pairs != N * multiplier.")
  }
  if (!all(is.finite(raw_df$lr_s2_vs_s1)) || !all(is.finite(raw_df$lr_c2_vs_c1))) {
    stop("Non-finite primary or secondary LR statistics detected.")
  }
  
  cc         <- raw_df$phase == "calibration"
  key        <- with(raw_df, paste(N, K, multiplier, pairing, sep = "|"))
  cal_counts <- table(key[cc])
  if (!all(raw_df$scenario[cc] == "null_slopes")) {
    stop("Calibration phase contains unexpected scenarios.")
  }
  if (!all(cal_counts == N_CALIB_REPS) || !setequal(names(cal_counts), unique(key[!cc]))) {
    stop("Calibration sample size or design-cell coverage mismatch.")
  }
  
  # Evaluation outcome checks (prevent silent NAs masquerading as 0% failures)
  e  <- raw_df[!cc, , drop = FALSE]
  md <- e$true_dim > 1L
  for (col in c("loss_all_truth", "loss_all_c1", "loss_all_s1", "loss_all_c2", "loss_all_s2")) {
    if (!all(is.finite(e[[col]]))) stop("Non-finite common-target loss in evaluation column: ", col)
  }
  if (!all(is.finite(e$post_reversal_rate) & e$post_reversal_rate >= 0 & e$post_reversal_rate <= 1)) {
    stop("Missing or out-of-range post_reversal_rate detected on evaluation rows.")
  }
  if (!all(is.finite(e$post_value_pp))) {
    stop("Non-finite post_value_pp detected on evaluation rows.")
  }
  if (!all(is.finite(e$min_subspace_cos[md]) & e$min_subspace_cos[md] >= 0 & e$min_subspace_cos[md] <= 1)) {
    stop("Missing or out-of-range min_subspace_cos detected on multidimensional evaluation rows.")
  }
  
  no_fb <- e$final_pooled_fallback == 0
  for (col in c("rank_rho", "rank_mae", "rank_accuracy", "rank_regret_pp")) {
    if (!all(is.finite(e[[col]][no_fb]))) {
      stop("Non-finite collective ranking metric on non-fallback evaluation rows: ", col)
    }
  }
  if (any(e$true_dim == 3L)) {
    for (col in c("loss_all_c3", "loss_all_s3")) {
      if (!all(is.finite(e[[col]][e$true_dim == 3L]))) stop("Non-finite 3D loss in column: ", col)
    }
  }
  if (any(e$did_cv == 1L)) {
    for (col in c("cv_gain_c2_vs_c1", "cv_gain_s2_vs_s1", "cv_gain_s2_vs_c1")) {
      if (!all(is.finite(e[[col]][e$did_cv == 1L]))) stop("Non-finite CV gain in column: ", col)
    }
  }
  
  n_fb  <- sum(e$final_pooled_fallback == 1, na.rm = TRUE)
  n_ssr <- sum(!is.finite(e$pooled_ssr))
  if (n_fb > 0L || n_ssr > 0L) {
    warning(sprintf("Check pooled 1D fits: %d fallback(s) and %d non-finite SSR(s) across %d evaluation sessions.",
                    n_fb, n_ssr, nrow(e)))
  }
  TRUE
}

# Execute either a single balanced shard or a full local run
run_simulation <- function(shard = NULL, n_shards = NULL) {
  grid <- build_classroom_grid()
  
  ## Sharded execution (GitHub Actions / HPC array) ##
  if (!is.null(shard) && !is.null(n_shards)) {
    stopifnot(shard >= 1L, shard <= n_shards)
    assigned   <- assign_balanced_shards(grid, n_shards)
    sub_grid   <- assigned[assigned$shard_id == shard, , drop = FALSE]
    shard_file <- file.path(SHARD_DIR, sprintf("shard_%04d_of_%04d.rds", shard, n_shards))
    chunk_dir  <- file.path(SHARD_DIR, sprintf("chunks_%04d_of_%04d", shard, n_shards))
    dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
    
    n_sub    <- nrow(sub_grid)
    n_chunks <- ceiling(n_sub / SHARD_CHUNK_SIZE)
    cat(sprintf("mACJ Shard %d/%d | Panels: %d (%d chunks) | Heavy N=80/40N: %d | Sessions: %d | Cores: %d\n",
                shard, n_shards, n_sub, n_chunks,
                sum(sub_grid$N == 80L & sub_grid$multiplier == 40),
                n_sub * length(ARMS_GRID), N_CORES))
    
    t0 <- Sys.time()
    cl <- make_worker_cluster(N_CORES)
    if (!is.null(cl)) on.exit(parallel::stopCluster(cl), add = TRUE)
    
    chunk_list <- vector("list", n_chunks)
    for (ch in seq_len(n_chunks)) {
      i1        <- (ch - 1L) * SHARD_CHUNK_SIZE + 1L
      i2        <- min(ch * SHARD_CHUNK_SIZE, n_sub)
      ch_grid   <- sub_grid[i1:i2, , drop = FALSE]
      ch_file   <- file.path(chunk_dir, sprintf("chunk_%03d.rds", ch))
      exp_seeds <- ch_grid$truth_seed
      
      if (file.exists(ch_file)) {
        obj <- readRDS(ch_file)
        ok_fp   <- is.list(obj) && identical(obj$config_fp, CONFIG_FINGERPRINT)
        ok_keys <- ok_fp && is.data.frame(obj$data) &&
          nrow(obj$data) == nrow(ch_grid) * length(ARMS_GRID) &&
          setequal(obj$data$truth_seed, exp_seeds) &&
          all(table(obj$data$truth_seed, obj$data$pairing) == 1L)
        if (ok_keys) {
          cat(sprintf("  [Shard %d | Chunk %d/%d] Resumed verified checkpoint.\n", shard, ch, n_chunks))
          chunk_list[[ch]] <- obj$data
          next
        } else {
          stop("Stale or corrupted chunk checkpoint detected at ", ch_file)
        }
      }
      
      tasks <- split(ch_grid, seq_len(nrow(ch_grid)))
      tc0   <- Sys.time()
      res_c <- if (!is.null(cl)) parallel::parLapplyLB(cl, tasks, run_classroom_bundle) else lapply(tasks, run_classroom_bundle)
      df_c  <- do.call(rbind, res_c)
      save_rds_atomic(list(config_fp = CONFIG_FINGERPRINT, shard = shard, chunk = ch, data = df_c), ch_file)
      chunk_list[[ch]] <- df_c
      cat(sprintf("  [Shard %d | Chunk %d/%d] Saved %d sessions in %.1f s (Elapsed: %.2f min)\n",
                  shard, ch, n_chunks, nrow(df_c), as.numeric(difftime(Sys.time(), tc0, units = "secs")),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
    
    df_s        <- do.call(rbind, chunk_list); rownames(df_s) <- NULL
    elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    pkg_vers    <- vapply(c("sirt", "igraph", "dplyr", "tidyr"), function(p) as.character(packageVersion(p)), character(1))
    save_rds_atomic(list(
      config_fp        = CONFIG_FINGERPRINT,
      script_md5       = SCRIPT_MD5,
      shard            = shard,
      n_shards         = n_shards,
      expected_rows    = n_sub * length(ARMS_GRID),
      elapsed_min      = elapsed_min,
      r_version        = R.version.string,
      package_versions = pkg_vers,
      data             = df_s
    ), shard_file)
    cat(sprintf("Shard %d/%d complete (%d sessions in %.2f min) -> %s\n",
                shard, n_shards, nrow(df_s), elapsed_min, shard_file))
    return(invisible(df_s))
  }
  
  ## Local checkpointed execution (if run directly without sharding) ##
  n_tasks   <- nrow(grid)
  n_batches <- ceiling(n_tasks / LOCAL_BATCH_SIZE)
  cat(sprintf("mACJ Production Simulation | Panels: %d (Calib: %d, Eval: %d) | Sessions: %d | Cores: %d\n",
              n_tasks, sum(grid$phase == "calibration"), sum(grid$phase == "evaluation"),
              n_tasks * length(ARMS_GRID), N_CORES))
  save_rds_atomic(list(
    config_fp = CONFIG_FINGERPRINT, script_md5 = SCRIPT_MD5, master_seed = MASTER_SEED,
    penalties = PENALTIES, usable_levels = USABLE_LEVELS, arms = ARMS_GRID,
    n_reps = N_REPS, n_calib_reps = N_CALIB_REPS, cv_reps = CV_REPS,
    grid = grid, session = sessionInfo(), started_at = Sys.time()
  ), file.path(OUT_DIR, "metadata.rds"))
  
  t_start <- Sys.time()
  cl <- make_worker_cluster(N_CORES)
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl), add = TRUE)
  
  all_batches <- vector("list", n_batches)
  for (b in seq_len(n_batches)) {
    i1        <- (b - 1L) * LOCAL_BATCH_SIZE + 1L
    i2        <- min(b * LOCAL_BATCH_SIZE, n_tasks)
    b_grid    <- grid[i1:i2, , drop = FALSE]
    ckpt_file <- file.path(CKPT_DIR, sprintf("batch_%04d.rds", b))
    if (file.exists(ckpt_file)) {
      obj <- readRDS(ckpt_file)
      if (is.list(obj) && identical(obj$config_fp, CONFIG_FINGERPRINT) &&
          setequal(obj$data$truth_seed, b_grid$truth_seed)) {
        cat(sprintf("  [Batch %d/%d] Loaded verified checkpoint.\n", b, n_batches))
        all_batches[[b]] <- obj$data
        next
      } else {
        stop("Stale or mismatched checkpoint detected at ", ckpt_file)
      }
    }
    sub_tasks <- split(b_grid, seq_len(nrow(b_grid)))
    tb0       <- Sys.time()
    res_b     <- if (!is.null(cl)) parallel::parLapplyLB(cl, sub_tasks, run_classroom_bundle) else lapply(sub_tasks, run_classroom_bundle)
    df_b      <- do.call(rbind, res_b)
    save_rds_atomic(list(config_fp = CONFIG_FINGERPRINT, batch = b, data = df_b), ckpt_file)
    all_batches[[b]] <- df_b
    cat(sprintf("  [Batch %d/%d] Saved %d sessions in %.1f s (Elapsed: %.2f min)\n",
                b, n_batches, nrow(df_b), as.numeric(difftime(Sys.time(), tb0, units = "secs")),
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  
  raw_df <- do.call(rbind, all_batches)
  verify_complete_dataset(raw_df, grid)
  raw_df <- raw_df[order(raw_df$truth_seed, match(raw_df$pairing, ARMS_GRID)), ]
  rownames(raw_df) <- NULL
  
  cat(sprintf("\nCompleted and verified %d total sessions in %.2f minutes.\n",
              nrow(raw_df), as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  save_rds_atomic(raw_df, file.path(OUT_DIR, "raw_results.rds"))
  write.csv(raw_df, file.path(OUT_DIR, "raw_results.csv"), row.names = FALSE)
  raw_df
}

# Merge completed shards with strict key, version, fingerprint, and numerical checks
merge_shards <- function(expected_n_shards = NULL) {
  files <- sort(list.files(SHARD_DIR, pattern = "^shard_.*\\.rds$", full.names = TRUE, recursive = TRUE))
  if (length(files) == 0L) stop("No shard .rds files found in: ", SHARD_DIR)
  if (!is.null(expected_n_shards) && length(files) != expected_n_shards) {
    stop(sprintf("Expected %d shard files, found %d.", expected_n_shards, length(files)))
  }
  cat(sprintf("Loading and verifying %d shard files from %s...\n", length(files), SHARD_DIR))
  objs      <- lapply(files, readRDS)
  shard_ids <- vapply(objs, function(o) as.integer(o$shard), integer(1))
  if (anyDuplicated(shard_ids) > 0L) stop("Duplicate shard IDs detected during merge.")
  if (!is.null(expected_n_shards) && !setequal(shard_ids, seq_len(expected_n_shards))) {
    missing <- setdiff(seq_len(expected_n_shards), shard_ids)
    stop("Missing shard IDs: ", paste(missing, collapse = ", "))
  }
  
  # Verify identical config fingerprint, R version, and core solver package versions across all shards
  ref_r    <- objs[[1]]$r_version
  ref_pkgs <- objs[[1]]$package_versions
  for (i in seq_along(objs)) {
    if (!identical(objs[[i]]$config_fp, CONFIG_FINGERPRINT)) {
      stop("Stale or mismatched shard detected: ", files[i])
    }
    if (nrow(objs[[i]]$data) != objs[[i]]$expected_rows) {
      stop("Row count mismatch inside shard file: ", files[i])
    }
    if (!identical(objs[[i]]$r_version, ref_r)) {
      stop("R version mismatch across shards: ", files[i])
    }
    if (!identical(objs[[i]]$package_versions[c("sirt", "igraph")], ref_pkgs[c("sirt", "igraph")])) {
      stop("Core solver package version mismatch (sirt/igraph) across shards: ", files[i])
    }
  }
  
  raw_df        <- do.call(rbind, lapply(objs, `[[`, "data"))
  expected_grid <- build_classroom_grid()
  verify_complete_dataset(raw_df, expected_grid)
  
  raw_df <- raw_df[order(raw_df$truth_seed, match(raw_df$pairing, ARMS_GRID)), ]
  rownames(raw_df) <- NULL
  
  save_rds_atomic(raw_df, file.path(OUT_DIR, "raw_results.rds"))
  write.csv(raw_df, file.path(OUT_DIR, "raw_results.csv"), row.names = FALSE)
  shard_times <- vapply(objs, function(o) o$elapsed_min, numeric(1))
  save_rds_atomic(list(
    config_fp               = CONFIG_FINGERPRINT,
    script_md5              = SCRIPT_MD5,
    n_shards                = length(files),
    n_sessions              = nrow(raw_df),
    worker_r_version        = ref_r,
    worker_package_versions = ref_pkgs,
    n_final_pooled_fallback = sum(raw_df$final_pooled_fallback == 1, na.rm = TRUE),
    merged_at               = Sys.time(),
    shard_times_min         = shard_times,
    session                 = sessionInfo()
  ), file.path(OUT_DIR, "merge_manifest.rds"))
  
  cat(sprintf("Verified and merged %d sessions cleanly (shard times: min %.1f min, median %.1f min, max %.1f min).\n",
              nrow(raw_df), min(shard_times), median(shard_times), max(shard_times)))
  raw_df
}


##### 10. Exact finite-sample calibration, summaries, and paired contrasts #####

compute_paired_contrasts <- function(eval_df) {
  ev_md <- eval_df %>% filter(true_dim >= 2L)
  
  # Compare all non-OpenACJ arms against OpenACJ, plus Arm 7 vs Arm 6 (w=0) and Arm 7 vs Arm 4
  pairs_spec <- rbind(
    data.frame(arm = setdiff(ARMS_GRID, "openacj_adaptive"), control = "openacj_adaptive", stringsAsFactors = FALSE),
    data.frame(arm = c("disagreement_adaptive", "disagreement_adaptive"),
               control = c("arm6_weight_zero", "per_judge_adaptive"), stringsAsFactors = FALSE)
  )
  
  out_list <- vector("list", nrow(pairs_spec))
  for (r in seq_len(nrow(pairs_spec))) {
    a_arm <- pairs_spec$arm[r]
    b_arm <- pairs_spec$control[r]
    a_df  <- ev_md %>% filter(pairing == a_arm)
    b_df  <- ev_md %>% filter(pairing == b_arm)
    b_df  <- b_df[match(a_df$truth_seed, b_df$truth_seed), ]
    stopifnot(identical(a_df$truth_seed, b_df$truth_seed), !anyDuplicated(a_df$truth_seed))
    
    loss_2c_a <- ifelse(a_df$family == "camps", a_df$loss_all_c2, a_df$loss_all_s2)
    loss_2c_b <- ifelse(b_df$family == "camps", b_df$loss_all_c2, b_df$loss_all_s2)
    loss_ts_a <- ifelse(a_df$family == "camps",
                        ifelse(a_df$true_dim == 3L, a_df$loss_all_c3, a_df$loss_all_c2),
                        ifelse(a_df$true_dim == 3L, a_df$loss_all_s3, a_df$loss_all_s2))
    loss_ts_b <- ifelse(b_df$family == "camps",
                        ifelse(b_df$true_dim == 3L, b_df$loss_all_c3, b_df$loss_all_c2),
                        ifelse(b_df$true_dim == 3L, b_df$loss_all_s3, b_df$loss_all_s2))
    
    # Positive differences always favour `arm` over `control`
    d_long <- data.frame(
      scenario       = a_df$scenario,
      family         = a_df$family,
      true_dim       = a_df$true_dim,
      N              = a_df$N,
      K              = a_df$K,
      multiplier     = a_df$multiplier,
      rho            = a_df$rho,
      arm            = a_arm,
      control        = b_arm,
      subspace       = a_df$min_subspace_cos - b_df$min_subspace_cos,
      s2_loss        = b_df$loss_all_s2 - a_df$loss_all_s2,
      two_comp_loss  = loss_2c_b - loss_2c_a,
      true_size_loss = loss_ts_b - loss_ts_a,
      rank_rho       = a_df$rank_rho - b_df$rank_rho,
      rank_mae       = b_df$rank_mae - a_df$rank_mae,
      joint70        = as.numeric(a_df$usable_70_prim) - as.numeric(b_df$usable_70_prim),
      stringsAsFactors = FALSE
    )
    
    metrics <- c("subspace", "s2_loss", "two_comp_loss", "true_size_loss", "rank_rho", "rank_mae", "joint70")
    out_list[[r]] <- do.call(rbind, lapply(metrics, function(m) {
      d_long %>%
        group_by(scenario, family, true_dim, N, K, multiplier, rho, arm, control) %>%
        summarise(
          metric    = m,
          n         = sum(is.finite(.data[[m]])),
          wins      = sum(.data[[m]] > 0, na.rm = TRUE),
          ties      = sum(.data[[m]] == 0, na.rm = TRUE),
          advantage = safe_mean(.data[[m]]),
          mcse      = if (sum(is.finite(.data[[m]])) > 1L) sd(.data[[m]], na.rm = TRUE) / sqrt(sum(is.finite(.data[[m]]))) else NA_real_,
          lo        = if (m == "joint70" || sum(is.finite(.data[[m]])) <= 1L) NA_real_ else
                        safe_mean(.data[[m]]) - qt(0.975, sum(is.finite(.data[[m]])) - 1L) * (sd(.data[[m]], na.rm = TRUE) / sqrt(sum(is.finite(.data[[m]])))),
          hi        = if (m == "joint70" || sum(is.finite(.data[[m]])) <= 1L) NA_real_ else
                        safe_mean(.data[[m]]) + qt(0.975, sum(is.finite(.data[[m]])) - 1L) * (sd(.data[[m]], na.rm = TRUE) / sqrt(sum(is.finite(.data[[m]])))),
          .groups   = "drop"
        )
    }))
  }
  do.call(rbind, out_list)
}

calibrate_and_summarize <- function(raw_df) {
  cal_df  <- raw_df %>% filter(phase == "calibration")
  eval_df <- raw_df %>% filter(phase == "evaluation")
  if (nrow(cal_df) == 0L || nrow(eval_df) == 0L) stop("Both calibration and evaluation rows are required.")
  
  # Save compact calibration reference statistics for downstream joint bootstrap checks
  calib_ref <- cal_df %>%
    select(N, K, multiplier, pairing, rep, truth_seed, lr_s2_vs_s1, lr_c2_vs_c1,
           prov_warm_tau, prov_final_tau, prov_changed_frac, prov_opposite_frac)
  save_rds_atomic(calib_ref, file.path(OUT_DIR, "calib_stats.rds"))
  
  # Exact finite-sample Monte Carlo p-values: (1 + #{null >= obs}) / (B + 1)
  cal_split <- split(cal_df, interaction(cal_df$N, cal_df$K, cal_df$multiplier, cal_df$pairing, drop = TRUE))
  eval_key  <- as.character(interaction(eval_df$N, eval_df$K, eval_df$multiplier, eval_df$pairing, drop = TRUE))
  
  p_mc_s2 <- rep(NA_real_, nrow(eval_df))
  p_mc_c2 <- rep(NA_real_, nrow(eval_df))
  n_cal_v <- rep(NA_integer_, nrow(eval_df))
  
  for (ky in names(cal_split)) {
    idx <- which(eval_key == ky)
    if (length(idx) == 0L) next
    c_sub <- cal_split[[ky]]
    v_s2  <- c_sub$lr_s2_vs_s1[is.finite(c_sub$lr_s2_vs_s1)]
    v_c2  <- c_sub$lr_c2_vs_c1[is.finite(c_sub$lr_c2_vs_c1)]
    stopifnot(length(v_s2) == N_CALIB_REPS, length(v_c2) == N_CALIB_REPS)
    n_cal_v[idx] <- N_CALIB_REPS
    p_mc_s2[idx] <- vapply(eval_df$lr_s2_vs_s1[idx], function(x) (1 + sum(v_s2 >= x)) / (N_CALIB_REPS + 1), numeric(1))
    p_mc_c2[idx] <- vapply(eval_df$lr_c2_vs_c1[idx], function(x) (1 + sum(v_c2 >= x)) / (N_CALIB_REPS + 1), numeric(1))
  }
  
  null_cutoffs <- cal_df %>%
    group_by(N, K, multiplier, pairing) %>%
    summarise(
      n_calib      = n(),
      min_p_attain = round(1 / (n() + 1), 4),
      cut_lr_s2_05 = sort(lr_s2_vs_s1, decreasing = TRUE)[floor(0.05 * (n() + 1))],
      cut_lr_c2_05 = sort(lr_c2_vs_c1, decreasing = TRUE)[floor(0.05 * (n() + 1))],
      .groups      = "drop"
    )
  write.csv(null_cutoffs, file.path(OUT_DIR, "null_cutoffs.csv"), row.names = FALSE)
  
  # Add detection, predictive, reliability, and collapse flags (preserving NAs explicitly)
  eval_df <- eval_df %>%
    mutate(
      n_calib         = n_cal_v,
      p_mc_s2         = p_mc_s2,
      p_mc_c2         = p_mc_c2,
      det_primary     = as.integer(!is.na(p_mc_s2) & p_mc_s2 <= 0.05),
      det_camps       = as.integer(!is.na(p_mc_c2) & p_mc_c2 <= 0.05),
      det_matched     = ifelse(family == "camps", det_camps, det_primary),
      det_bonf        = as.integer(pmin(p_mc_s2, p_mc_c2) <= 0.025),
      
      all_c2_beats_c1 = as.integer(is.finite(all_gain_c2_vs_c1) & all_gain_c2_vs_c1 > 0),
      all_s2_beats_s1 = as.integer(is.finite(all_gain_s2_vs_s1) & all_gain_s2_vs_s1 > 0),
      all_s2_beats_c1 = as.integer(is.finite(all_gain_s2_vs_c1) & all_gain_s2_vs_c1 > 0),
      all_3v2_win     = ifelse(true_dim == 3L,
                               as.integer(ifelse(family == "camps", all_gain_c3_vs_c2, all_gain_s3_vs_s2) > 0),
                               NA_integer_),
      cv_2v1_matched  = ifelse(is.na(cv_gain_c2_vs_c1), NA_integer_,
                               as.integer(ifelse(family == "camps", cv_gain_c2_vs_c1, cv_gain_s2_vs_s1) > 0)),
      ssr_ge_90       = ifelse(is.finite(pooled_ssr), as.integer(pooled_ssr >= 0.90), NA_integer_),
      ssr_ge_80       = ifelse(is.finite(pooled_ssr), as.integer(pooled_ssr >= 0.80), NA_integer_),
      severe_fail_30  = ifelse(true_dim == 1L | !is.finite(min_subspace_cos), NA_integer_,
                               as.integer(min_subspace_cos < 0.30)),
      severe_fail_50  = ifelse(true_dim == 1L | !is.finite(min_subspace_cos), NA_integer_,
                               as.integer(min_subspace_cos < 0.50))
    )
  
  # Evaluate recovery sensitivity across all configured thresholds (0.60, 0.70, 0.80)
  for (thr in USABLE_LEVELS) {
    tag <- sprintf("%02d", round(100 * thr))
    rec_flag <- ifelse(
      eval_df$true_dim == 1L, NA,
      ifelse(
        eval_df$family == "camps",
        (is.finite(eval_df$camp_ari) & eval_df$camp_ari >= thr) &
          (is.finite(eval_df$contrast_r) & eval_df$contrast_r >= thr),
        (is.finite(eval_df$min_subspace_cos) & eval_df$min_subspace_cos >= thr) &
          (is.finite(eval_df$judge_angle_mae) & is.finite(eval_df$const_angle_mae) &
             eval_df$judge_angle_mae < eval_df$const_angle_mae)
      )
    )
    eval_df[[paste0("rec_", tag)]]             <- as.integer(rec_flag)
    eval_df[[paste0("usable_", tag, "_prim")]] <- ifelse(eval_df$true_dim == 1L, NA_integer_,
                                                         as.integer((eval_df$det_primary == 1L) & isTRUE_vec(rec_flag)))
    eval_df[[paste0("usable_", tag, "_mat")]]  <- ifelse(eval_df$true_dim == 1L, NA_integer_,
                                                         as.integer((eval_df$det_matched == 1L) & isTRUE_vec(rec_flag)))
  }
  
  save_rds_atomic(eval_df, file.path(OUT_DIR, "eval_results.rds"))
  
  # Master cell-level summary table (retaining explicit valid denominators)
  summary_df <- eval_df %>%
    group_by(scenario, family, true_dim, N, K, multiplier, clicks_per_j, mean_port_appear, rho, pairing) %>%
    summarise(
      reps               = n(),
      cv_reps            = sum(did_cv == 1L, na.rm = TRUE),
      n_ssr_valid        = sum(is.finite(pooled_ssr)),
      n_rank_valid       = sum(is.finite(rank_rho)),
      n_subspace_valid   = sum(is.finite(min_subspace_cos)),
      n_final_fallback   = sum(final_pooled_fallback == 1, na.rm = TRUE),
      n_align_fail       = sum(alignment_failed == 1L, na.rm = TRUE),
      n_rank_def         = sum(rank_deficient == 1L, na.rm = TRUE),
      n_connected        = sum(is_connected, na.rm = TRUE),
      openacj_cycled_pct = round(100 * safe_mean(openacj_cycled), 1),
      
      # Panel disagreement signal and post-warm-up selection mechanism
      oracle_acc_gain_pp = round(100 * safe_mean(oracle_acc_gain), 2),
      reversed_pairs_pct = round(100 * safe_mean(reversed_pair_frac), 1),
      post_reversal_pct  = round(100 * safe_mean(post_reversal_rate), 1),
      post_value_pp      = round(safe_mean(post_value_pp), 2),
      
      # Collective ordering accuracy and pooled SSR
      pooled_ssr         = round(safe_mean(pooled_ssr), 3),
      ssr_ge_80_pct      = round(100 * safe_mean(ssr_ge_80), 1),
      ssr_ge_90_pct      = round(100 * safe_mean(ssr_ge_90), 1),
      rank_rho_mean      = round(safe_mean(rank_rho), 3),
      rank_rho_p10       = round(safe_quant(rank_rho, 0.10), 3),
      rank_mae_mean      = round(safe_mean(rank_mae), 2),
      rank_acc_pct       = round(100 * safe_mean(rank_accuracy), 2),
      rank_regret_pp     = round(safe_mean(rank_regret_pp), 2),
      
      # Calibrated detection power (truth-independent S2 vs S1 primary)
      k_det_primary      = sum(det_primary, na.rm = TRUE),
      power_det_prim_pct = round(100 * k_det_primary / reps, 1),
      power_det_prim_lo  = round(wilson_ci_pct(k_det_primary, reps)[["lo"]], 1),
      power_det_prim_hi  = round(wilson_ci_pct(k_det_primary, reps)[["hi"]], 1),
      power_det_c2_pct   = round(100 * safe_mean(det_camps), 1),
      power_det_mat_pct  = round(100 * safe_mean(det_matched), 1),
      power_det_bonf_pct = round(100 * safe_mean(det_bonf), 1),
      
      # Recovery alone and joint usable recovery across 0.60 / 0.70 / 0.80
      rec_only70_pct     = if (any(!is.na(rec_70)))         round(100 * safe_mean(rec_70), 1)         else NA_real_,
      power_use60_pct    = if (any(!is.na(usable_60_prim))) round(100 * safe_mean(usable_60_prim), 1) else NA_real_,
      power_use70_pct    = if (any(!is.na(usable_70_prim))) round(100 * safe_mean(usable_70_prim), 1) else NA_real_,
      power_use80_pct    = if (any(!is.na(usable_80_prim))) round(100 * safe_mean(usable_80_prim), 1) else NA_real_,
      power_use70_mat    = if (any(!is.na(usable_70_mat)))  round(100 * safe_mean(usable_70_mat), 1)  else NA_real_,
      
      # Common-target and retrospective CV predictive outcomes
      loss_all_c1        = round(safe_mean(loss_all_c1), 4),
      loss_all_s1        = round(safe_mean(loss_all_s1), 4),
      loss_all_c2        = round(safe_mean(loss_all_c2), 4),
      loss_all_s2        = round(safe_mean(loss_all_s2), 4),
      loss_all_c3        = round(safe_mean(loss_all_c3), 4),
      loss_all_s3        = round(safe_mean(loss_all_s3), 4),
      all_c2_wins_pct    = round(100 * safe_mean(all_c2_beats_c1), 1),
      all_s2_v_s1_pct    = round(100 * safe_mean(all_s2_beats_s1), 1),
      all_s2_v_c1_pct    = round(100 * safe_mean(all_s2_beats_c1), 1),
      all_3v2_wins_pct   = if (any(!is.na(all_3v2_win))) round(100 * safe_mean(all_3v2_win), 1) else NA_real_,
      cv_2v1_wins_pct    = if (cv_reps > 0L) round(100 * safe_mean(cv_2v1_matched), 1) else NA_real_,
      
      # Structural recovery and lower-tail collapse rates
      pooled_weaker_r    = round(safe_mean(pooled_weaker_r), 3),
      contrast_r         = round(safe_mean(contrast_r), 3),
      subspace_median    = round(safe_quant(min_subspace_cos, 0.50), 3),
      subspace_p10       = round(safe_quant(min_subspace_cos, 0.10), 3),
      min_subspace_cos   = round(safe_mean(min_subspace_cos), 3),
      severe_fail_30_pct = if (any(!is.na(severe_fail_30))) round(100 * safe_mean(severe_fail_30), 1) else NA_real_,
      severe_fail_50_pct = if (any(!is.na(severe_fail_50))) round(100 * safe_mean(severe_fail_50), 1) else NA_real_,
      
      # Judge profile recovery
      camp_ari           = round(safe_mean(camp_ari), 3),
      judge_angle_mae    = round(safe_mean(judge_angle_mae), 2),
      const_angle_mae    = round(safe_mean(const_angle_mae), 2),
      judge_angle_r      = round(safe_mean(judge_angle_r), 3),
      
      # Provisional 2-camp and optimiser diagnostics
      prov_warm_tau      = round(safe_mean(prov_warm_tau), 3),
      prov_final_tau     = round(safe_mean(prov_final_tau), 3),
      prov_changed_pct   = round(100 * safe_mean(prov_changed_frac), 1),
      prov_opposite_pct  = round(100 * safe_mean(prov_opposite_frac), 1),
      prov_conv_pct      = round(100 * safe_mean(prov_conv_rate), 1),
      conv_c1_pct        = round(100 * safe_mean(conv_c1), 1),
      conv_c2_pct        = round(100 * safe_mean(conv_c2), 1),
      conv_s1_pct        = round(100 * safe_mean(conv_s1), 1),
      conv_s2_pct        = round(100 * safe_mean(conv_s2), 1),
      conv_c3_pct        = round(100 * safe_mean(conv_c3), 1),
      conv_s3_pct        = round(100 * safe_mean(conv_s3), 1),
      .groups = "drop"
    )
  
  # Earlier version of code had dplyr issue, this is just to catch issue if occurs again.
  md_rows <- summary_df$true_dim > 1L
  stopifnot(
    "Bug: subspace_p10 collapsed to mean"    = !all(summary_df$subspace_p10[md_rows] == summary_df$min_subspace_cos[md_rows]),
    "Bug: subspace_median collapsed to mean" = !all(summary_df$subspace_median[md_rows] == summary_df$min_subspace_cos[md_rows])
  )
                           
  write.csv(summary_df, file.path(OUT_DIR, "summary.csv"), row.names = FALSE)
  
  paired_df <- compute_paired_contrasts(eval_df)
  write.csv(paired_df, file.path(OUT_DIR, "paired_comparisons.csv"), row.names = FALSE)
  
  cat("\nSaved verified raw/evaluation RDS files, calibration stats, summary, and paired contrasts to:", OUT_DIR, "\n")
  invisible(list(eval = eval_df, summary = summary_df, paired = paired_df))
}


##### 11. Entrypoint #####

if (isTRUE(CLI$summarize_only)) {
  raw_results <- readRDS(file.path(OUT_DIR, "raw_results.rds"))
  calibrate_and_summarize(raw_results)
} else if (isTRUE(CLI$merge_only)) {
  raw_results <- merge_shards(expected_n_shards = CLI$n_shards)
  calibrate_and_summarize(raw_results)
} else if (!is.null(CLI$shard) && !is.null(CLI$n_shards)) {
  run_simulation(shard = CLI$shard, n_shards = CLI$n_shards)
} else {
  raw_results <- run_simulation()
  calibrate_and_summarize(raw_results)
}
