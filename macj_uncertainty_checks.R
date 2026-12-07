##### Joint Calibration and Evaluation Uncertainty Checks #####
#
# Operates directly on the completed simulation outputs in macj_sim_results/
# using base R only (no refitting required).
#
# Resamples whole calibration panels and whole evaluation panels separately
# (keeping all seven policies paired on each panel and reusing calibration
# draws across conditions that share a design).
#
# Usage:
#   source("macj_uncertainty_checks.R")
#   run_uncertainty_checks()
# Or from the command line:
#   Rscript macj_uncertainty_checks.R

run_uncertainty_checks <- function(root = "macj_sim_results",
                                   draws = 2000L,
                                   seed = 71653L,
                                   rank_cut = 0.90,
                                   ssr_cut = 0.90,
                                   space_cut = 0.70) {
  stopifnot(
    length(draws) == 1L, is.finite(draws), draws >= 2L, draws == as.integer(draws),
    is.finite(rank_cut), abs(rank_cut) <= 1,
    is.finite(ssr_cut),
    is.finite(space_cut), space_cut >= 0, space_cut <= 1
  )
  
  eval_path  <- file.path(root, "eval_results.rds")
  calib_path <- file.path(root, "calib_stats.rds")
  e  <- readRDS(eval_path)
  c0 <- readRDS(calib_path)
  
  arms <- c(
    "random", "openacj_adaptive", "bayesian_active", "per_judge_adaptive",
    "shared_adaptive", "arm6_weight_zero", "disagreement_adaptive"
  )
  # Primary policy contrasts: 7 vs 6, 7 vs 4, 7 vs 2 (OpenACJ), and 4 vs 2 (OpenACJ)
  contrasts <- rbind(c(7, 6), c(7, 4), c(7, 2), c(4, 2))
  keys      <- c("N", "K", "multiplier")
  tags      <- c(keys, "scenario", "rho", "true_dim")
  
  splitid <- function(d, k) do.call(paste, c(as.list(d[k]), sep = "/"))
  check   <- function(x, msg) if (!isTRUE(x)) stop(msg, call. = FALSE)
  
  #### Verify input schemas and numerical integrity ####
  for (d in list(e, c0)) {
    check(all(c(keys, "pairing", "truth_seed", "lr_s2_vs_s1") %in% names(d)), "Missing design or LR columns.")
    check(!anyNA(d[c(keys, "truth_seed", "pairing")]) && all(is.finite(d$lr_s2_vs_s1)) &&
            !anyDuplicated(d[c("truth_seed", "pairing")]), "Invalid panel keys or LR values.")
  }
  req_cols <- c(tags, "det_primary", "p_mc_s2", "n_calib", "rec_70", "usable_70_prim",
                "pooled_ssr", "rank_rho", "min_subspace_cos", "rank_mae", "rank_accuracy",
                "post_reversal_rate", "post_value_pp", "final_pooled_fallback")
  check(all(req_cols %in% names(e)), "Missing required evaluation columns.")
  check(!anyNA(e[tags]) && !any(e$truth_seed %in% c0$truth_seed), "Invalid strata or overlapping calibration/evaluation seeds.")
  check(all(is.finite(e$post_reversal_rate) & e$post_reversal_rate >= 0 & e$post_reversal_rate <= 1 &
              is.finite(e$post_value_pp)), "Missing or out-of-range reversal diagnostics.")
  
  md <- e$true_dim > 1L
  check(all(is.finite(e$min_subspace_cos[md]) & e$min_subspace_cos[md] >= 0 &
              e$min_subspace_cos[md] <= 1 & e$rec_70[md] %in% 0:1),
        "Missing or invalid recovery scores in multidimensional rows.")
  if (any(!is.finite(e$pooled_ssr) | !is.finite(e$rank_rho))) {
    warning("Some pooled SSR or collective ranking rows are missing; inspect valid denominators in output CSVs.")
  }
  
  ec <- split(e,  splitid(e,  keys))
  cc <- split(c0, splitid(c0, keys))
  check(setequal(names(ec), names(cc)), "Calibration designs do not match evaluation designs.")
  
  order_panel <- function(d) {
    d <- d[order(d$truth_seed, match(d$pairing, arms)), , drop = FALSE]
    check(identical(as.character(d$pairing), rep(arms, length(unique(d$truth_seed)))),
          "Every panel must contain all seven policies exactly once.")
    d
  }
  wilson <- function(x) {
    n <- length(x)
    if (!n) return(c(NA_real_, NA_real_))
    z <- qnorm(0.975); p <- mean(x)
    b <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    100 * c(max(0, b - h), min(1, b + h))
  }
  ss     <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  limits <- function(x) unname(quantile(x, c(0.025, 0.975), type = 1))
  
  # Preserve caller RNG state
  old_seed <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(
    if (is.null(old_seed)) rm(list = ".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed, .GlobalEnv),
    add = TRUE
  )
  set.seed(seed)
  
  #### Resample calibration and evaluation panels by design ####
  rates <- paired <- gap <- list()
  for (key in names(ec)) {
    cal <- order_panel(cc[[key]])
    B   <- nrow(cal) / 7L
    k   <- floor((B + 1) / 20)
    check(k >= 1L && all(ec[[key]]$n_calib == B), "Insufficient or mismatched calibration sample size.")
    
    # Reuse whole resampled calibration panels across all scenarios/overlaps sharing this design
    ci   <- matrix(sample.int(B, B * draws, replace = TRUE), B, draws)
    vals <- matrix(cal$lr_s2_vs_s1, ncol = 7L, byrow = TRUE)
    cuts <- vapply(seq_len(7L), function(j) {
      x <- matrix(vals[, j][ci], B, draws)
      apply(x, 2L, function(y) -sort.int(-y, partial = k)[k])
    }, numeric(draws))
    
    for (block in split(ec[[key]], splitid(ec[[key]], tags))) {
      d     <- order_panel(block)
      label <- d[1L, tags, drop = FALSE]
      is_md <- label$true_dim > 1L
      n     <- nrow(d) / 7L
      ii    <- matrix(sample.int(n, n * draws, replace = TRUE), n, draws)
      
      det <- joint <- matrix(NA_integer_, n, 7L)
      bd  <- bj    <- matrix(NA_real_, draws, 7L)
      
      for (j in seq_along(arms)) {
        x   <- d[d$pairing == arms[j], , drop = FALSE]
        obs <- x$lr_s2_vs_s1
        p   <- (1 + B - findInterval(obs, sort(vals[, j]), left.open = TRUE)) / (B + 1)
        check(all(abs(p - x$p_mc_s2) < 1e-12 & (p <= 0.05) == x$det_primary),
              "Saved primary p-values or decisions do not match calibration reference.")
        
        det[, j] <- as.integer(p <= 0.05)
        pass     <- matrix(obs[ii] > rep(cuts[, j], each = n), n, draws)
        bd[, j]  <- 100 * colMeans(pass)
        
        if (is_md) {
          joint[, j] <- det[, j] * x$rec_70
          check(all(joint[, j] == x$usable_70_prim), "Joint recovery indicator mismatch.")
          bj[, j] <- 100 * colMeans(pass & matrix(x$rec_70[ii] == 1L, n, draws))
          
          valid <- is.finite(x$pooled_ssr) & is.finite(x$rank_rho)
          high  <- valid & x$pooled_ssr >= ssr_cut & x$rank_rho >= rank_cut
          poor  <- x$min_subspace_cos < space_cut
          w     <- wilson(poor[high])
          
          gap[[length(gap) + 1L]] <- data.frame(
            label, pairing = arms[j], n = n,
            n_valid = sum(valid), n_fallback = sum(x$final_pooled_fallback == 1, na.rm = TRUE),
            ssr_at_least = ssr_cut, rank_at_least = rank_cut, cosine_below = space_cut,
            n_high = sum(high), n_high_and_poor = sum(high & poor),
            high_and_poor_pct_of_valid     = 100 * ss((high & poor)[valid]),
            poor_pct_among_high            = 100 * ss(poor[high]),
            conditional_lo = w[1], conditional_hi = w[2],
            mean_rank_rho                  = ss(x$rank_rho),
            mean_rank_error_places         = ss(x$rank_mae),
            expected_choice_accuracy_pct   = 100 * ss(x$rank_accuracy),
            recovery_alone_pct             = 100 * mean(x$rec_70),
            detected_without_recovery_pct  = 100 * mean(det[, j] > joint[, j]),
            recovery_without_detection_pct = 100 * mean(x$rec_70 > joint[, j]),
            selected_reversal_pct          = 100 * ss(x$post_reversal_rate),
            selected_value_pp              = ss(x$post_value_pp)
          )
        }
        
        for (metric in if (is_md) c("detection", "joint70") else "detection") {
          y   <- if (metric == "detection") det[, j] else joint[, j]
          sim <- if (metric == "detection") bd[, j]  else bj[, j]
          w   <- wilson(y)
          q   <- limits(sim)
          rates[[length(rates) + 1L]] <- data.frame(
            label, pairing = arms[j], metric = metric,
            n_cal = B, n = n, successes = sum(y), pct = 100 * mean(y),
            fixed_cut_lo = w[1], fixed_cut_hi = w[2],
            resampled_p025 = q[1], resampled_p975 = q[2], resampled_sd_pp = sd(sim)
          )
        }
      }
      
      if (is_md) {
        for (i in seq_len(nrow(contrasts))) {
          a <- contrasts[i, 1]; b <- contrasts[i, 2]
          for (metric in c("detection", "joint70")) {
            y    <- if (metric == "detection") det else joint
            sim  <- if (metric == "detection") bd  else bj
            diff <- y[, a] - y[, b]
            q    <- limits(sim[, a] - sim[, b])
            paired[[length(paired) + 1L]] <- data.frame(
              label, arm = arms[a], control = arms[b], metric = metric, n = n,
              arm_only = sum(diff > 0), control_only = sum(diff < 0),
              both = sum(y[, a] * y[, b]), neither = sum(y[, a] + y[, b] == 0),
              advantage_pp = 100 * mean(diff), resampled_p025 = q[1], resampled_p975 = q[2]
            )
          }
        }
      }
    }
  }
  
  bind   <- function(x) { z <- do.call(rbind, x); rownames(z) <- NULL; z }
  rates  <- bind(rates)
  paired <- bind(paired)
  gap    <- bind(gap)
  
  # Summarise first tested budget reaching >= 80% and flag any later dip below 80%
  v      <- rates[rates$true_dim > 1L, ]
  groups <- setdiff(c(tags, "pairing", "metric"), "multiplier")
  budgets <- bind(lapply(split(v, splitid(v, groups)), function(a) {
    a     <- a[order(a$multiplier), ]
    hit   <- a$pct >= 80
    first <- if (any(hit)) min(a$multiplier[hit]) else NA_real_
    row_f <- if (any(hit)) a[a$multiplier == first, ][1L, ] else NULL
    data.frame(
      a[1L, groups, drop = FALSE],
      tested_multipliers         = paste(a$multiplier, collapse = ","),
      first_observed_at_least_80 = first,
      pct_at_first_80            = if (!is.null(row_f)) row_f$pct else NA_real_,
      resampled_p025_at_80       = if (!is.null(row_f)) row_f$resampled_p025 else NA_real_,
      resampled_p975_at_80       = if (!is.null(row_f)) row_f$resampled_p975 else NA_real_,
      never_observed             = !any(hit),
      below_80_at_later_budget   = any(hit) && any(!hit[a$multiplier > first])
    )
  }))
  
  out_dir <- file.path(root, "uncertainty_checks")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  result <- list(rates = rates, paired = paired, ranking_and_recovery = gap, observed_budgets = budgets)
  for (nm in names(result)) {
    write.csv(result[[nm]], file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE)
  }
  writeLines(c(
    paste("Draws:", draws, "| Seed:", seed, "|", R.version.string),
    paste("Input MD5:", names(tools::md5sum(c(eval_path, calib_path))),
          tools::md5sum(c(eval_path, calib_path))),
    "Rates are percentages; paired differences are percentage points (first policy minus control).",
    "Fixed-cut limits are conditional Wilson intervals; resampled columns reflect pointwise empirical sensitivity from jointly resampling calibration and evaluation panels.",
    "Resampling percentiles can degenerate near 0% or 100% boundaries.",
    "Observed budgets summarise sampled grid points only; NA indicates 80% was not reached on the tested grid."
  ), file.path(out_dir, "notes.txt"))
  
  message("Saved joint calibration/evaluation uncertainty checks to: ", out_dir)
  invisible(result)
}

if (sys.nframe() == 0L && !interactive()) {
  run_uncertainty_checks()
}
