##### Visualisations and APA Tables for mACJ Production Simulation #####
#
# Reads verified simulation outputs from macj_sim_results/ (plus optional
# joint bootstrap tables from macj_sim_results/uncertainty_checks/) and exports:
#   - figures_accessible/ : Plain-English figures (A1-A4) for non-specialist audiences
#   - figures_manuscript/ : Technical journal figures (Fig 1-Fig 9, PDF + PNG)
#   - figures_slides/     : 16:9 widescreen high-contrast PNGs for talks
#   - figures_erc/        : Compact ERC B1/B2 grant-sized hero figures (PDF + PNG)
#   - tables/             : APA-styled CSV, HTML, and Word (.docx) tables
#
# Run locally in RStudio (~10 sec) or via Rscript make_macj_figures.R.

##### 1. Load libraries and data #####

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

HAS_GT  <- requireNamespace("gt", quietly = TRUE)
OUT_DIR <- "macj_sim_results"

eval_df    <- readRDS(file.path(OUT_DIR, "eval_results.rds"))
summary_df <- read.csv(file.path(OUT_DIR, "summary.csv"), stringsAsFactors = FALSE)
paired_df  <- read.csv(file.path(OUT_DIR, "paired_comparisons.csv"), stringsAsFactors = FALSE)
cutoffs_df <- read.csv(file.path(OUT_DIR, "null_cutoffs.csv"), stringsAsFactors = FALSE)

# Load joint calibration/evaluation bootstrap tables if macj_uncertainty_checks.R has run
UNC_DIR      <- file.path(OUT_DIR, "uncertainty_checks")
HAS_UNC      <- file.exists(file.path(UNC_DIR, "rates.csv"))
unc_rates    <- if (HAS_UNC) read.csv(file.path(UNC_DIR, "rates.csv"), stringsAsFactors = FALSE) else NULL
unc_budgets  <- if (HAS_UNC) read.csv(file.path(UNC_DIR, "observed_budgets.csv"), stringsAsFactors = FALSE) else NULL

DIR_ACC   <- file.path(OUT_DIR, "figures_accessible")
DIR_MS    <- file.path(OUT_DIR, "figures_manuscript")
DIR_SLIDE <- file.path(OUT_DIR, "figures_slides")
DIR_ERC   <- file.path(OUT_DIR, "figures_erc")
DIR_TAB   <- file.path(OUT_DIR, "tables")
for (d in c(DIR_ACC, DIR_MS, DIR_SLIDE, DIR_ERC, DIR_TAB)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}


##### 2. Visual style, labels, and export helper #####

ARMS_ORDER <- c(
  "random",
  "openacj_adaptive",
  "bayesian_active",
  "per_judge_adaptive",
  "shared_adaptive",
  "arm6_weight_zero",
  "disagreement_adaptive"
)

ARM_LABELS <- c(
  "1. Pure Random",
  "2. Current OpenACJ (with recycling)",
  "3. Bayesian Active (1D)",
  "4. Per-Judge Only (1D)",
  "5. Shared 20% + Per-Judge",
  "6. Provisional 2-Camp (w = 0)",
  "7. Disagreement-Seeking (2D)"
)

ARM_PLAIN_LABELS <- c(
  "random"                = "Random Pairing",
  "openacj_adaptive"      = "Current OpenACJ (with recycling)",
  "bayesian_active"       = "Bayesian 1D",
  "per_judge_adaptive"    = "Simple Per-Judge",
  "shared_adaptive"       = "Shared + Per-Judge",
  "arm6_weight_zero"      = "2-Camp Control (w = 0)",
  "disagreement_adaptive" = "Disagreement-Seeking"
)

ARM_COLORS <- c(
  "1. Pure Random"                      = "grey45",
  "2. Current OpenACJ (with recycling)" = "darkslategrey",
  "3. Bayesian Active (1D)"             = "cornflowerblue",
  "4. Per-Judge Only (1D)"              = "seagreen",
  "5. Shared 20% + Per-Judge"           = "goldenrod",
  "6. Provisional 2-Camp (w = 0)"       = "mediumorchid3",
  "7. Disagreement-Seeking (2D)"        = "peru"
)

ARM_LINETYPES <- c(
  "1. Pure Random"                      = "dotted",
  "2. Current OpenACJ (with recycling)" = "solid",
  "3. Bayesian Active (1D)"             = "solid",
  "4. Per-Judge Only (1D)"              = "solid",
  "5. Shared 20% + Per-Judge"           = "solid",
  "6. Provisional 2-Camp (w = 0)"       = "dashed",
  "7. Disagreement-Seeking (2D)"        = "solid"
)

make_pub_theme <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title            = element_text(size = base_size * 1.16, face = "bold", margin = margin(b = 4)),
      plot.subtitle         = element_text(size = base_size * 0.88, colour = "grey25", margin = margin(b = 8)),
      plot.caption          = element_text(size = base_size * 0.78, colour = "grey35", hjust = 0, margin = margin(t = 8)),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      plot.margin           = margin(12, 14, 10, 12),
      strip.text            = element_text(face = "bold", size = base_size * 0.86),
      strip.background      = element_rect(fill = "grey95", colour = "grey30"),
      legend.position       = "bottom",
      legend.title          = element_text(face = "bold"),
      legend.key.width      = unit(1.3, "cm"),
      panel.grid.minor      = element_blank()
    )
}

pub_theme <- make_pub_theme(11)

save_plot_set <- function(plot_obj, stem, dir_primary = DIR_MS,
                          width = 10.5, height = 7.2,
                          also_slide = FALSE, also_erc = FALSE) {
  ggsave(file.path(dir_primary, paste0(stem, ".pdf")), plot_obj, width = width, height = height, units = "in", dpi = 300)
  ggsave(file.path(dir_primary, paste0(stem, ".png")), plot_obj, width = width, height = height, units = "in", dpi = 300)
  
  apply_th <- function(p, th) if (inherits(p, "patchwork")) p & th else p + th
  
  if (also_slide) {
    p_sl <- apply_th(plot_obj, theme(
      text          = element_text(size = 13.5),
      plot.title    = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 11.5),
      strip.text    = element_text(size = 11.5, face = "bold"),
      plot.margin   = margin(14, 16, 12, 14)
    ))
    ggsave(file.path(DIR_SLIDE, paste0(stem, "_16x9.png")), p_sl, width = 12, height = 6.75, units = "in", dpi = 300)
  }
  
  if (also_erc) {
    p_er <- apply_th(plot_obj, theme(
      text             = element_text(size = 9.5),
      plot.title       = element_text(size = 11, face = "bold"),
      plot.subtitle    = element_text(size = 8.5),
      strip.text       = element_text(size = 8.5, face = "bold"),
      legend.key.width = unit(0.9, "cm"),
      plot.margin      = margin(8, 10, 6, 8)
    ))
    ggsave(file.path(DIR_ERC, paste0(stem, "_ERC.pdf")), p_er, width = 7.5, height = 4.5, units = "in", dpi = 300)
    ggsave(file.path(DIR_ERC, paste0(stem, "_ERC.png")), p_er, width = 7.5, height = 4.5, units = "in", dpi = 300)
  }
}

#### Prepare labelled plotting frames ####

n_calib_obs <- unique(cutoffs_df$n_calib)[1L]
n_reps_obs  <- max(summary_df$reps, na.rm = TRUE)
cal_note    <- sprintf("Exact finite-sample p <= .05 (B = %d null_slopes calibration panels; n = %d eval panels/cell)",
                       n_calib_obs, n_reps_obs)

sum_md <- summary_df %>%
  filter(true_dim >= 2L) %>%
  mutate(
    pairing_label = factor(pairing, levels = ARMS_ORDER, labels = ARM_LABELS),
    scen_label    = factor(
      scenario,
      levels = c("camps_2d", "spectrum_2d", "camps_3d", "spectrum_3d"),
      labels = c("Judging Camps\n(2D Mixture)", "Trade-Off Spectrum\n(2D Continuous)",
                 "Judging Camps\n(3D Proof of Concept)", "Trade-Off Spectrum\n(3D Proof of Concept)")
    ),
    scen_plain = factor(
      scenario,
      levels = c("camps_2d", "spectrum_2d", "camps_3d", "spectrum_3d"),
      labels = c("Two Distinct Judge Camps", "Gradual Individual Trade-Offs (2D)",
                 "Three Distinct Judge Camps", "Gradual Individual Trade-Offs (3D)")
    ),
    rho_label = paste0("Overlap r = ", rho),
    nk_id     = paste0("N", N, "_K", K),
    nk_label  = paste0("N = ", N, ", K = ", K)
  )

eval_md <- eval_df %>%
  filter(true_dim >= 2L) %>%
  mutate(
    pairing_label = factor(pairing, levels = ARMS_ORDER, labels = ARM_LABELS),
    scen_label    = factor(
      scenario,
      levels = c("camps_2d", "spectrum_2d", "camps_3d", "spectrum_3d"),
      labels = c("Judging Camps (2D)", "Trade-Off Spectrum (2D)",
                 "Judging Camps (3D)", "Trade-Off Spectrum (3D)")
    ),
    rho_label  = paste0("Overlap r = ", rho),
    nk_id      = paste0("N", N, "_K", K),
    nk_label   = paste0("N = ", N, ", K = ", K),
    budget_lab = factor(paste0(multiplier, "N"), levels = paste0(sort(unique(multiplier)), "N")),
    ssr_band   = factor(ifelse(pooled_ssr >= 0.90, "Pooled SSR >= 0.90", "Pooled SSR < 0.90"),
                        levels = c("Pooled SSR >= 0.90", "Pooled SSR < 0.90"))
  )

designs      <- unique(sum_md[, c("N", "K", "nk_id", "nk_label")])
x_breaks_all <- sort(unique(sum_md$multiplier))
mid_rho      <- 0.4
ref_nk_id    <- "N40_K20"


##### 3. Plain-English figures for non-specialist audiences (A1 - A4) #####

#### A1: Collective reliability and choice accuracy vs uncovering judge differences ####
a1_data <- sum_md %>%
  filter(nk_id == ref_nk_id, rho == mid_rho, true_dim == 2L,
         multiplier %in% c(10, 20, 40),
         pairing == "openacj_adaptive") %>%
  transmute(
    scen_plain,
    budget_lbl = factor(paste0(multiplier, "N\n(", round(clicks_per_j), " decisions/judge)"),
                        levels = paste0(c(10, 20, 40), "N\n(",
                                        round(c(10, 20, 40) * N[1] / K[1]), " decisions/judge)")),
    `High Pooled Reliability\n(% Sessions With SSR >= 0.90)`             = ssr_ge_90_pct,
    `Collective Pairwise Choice Accuracy\n(% Pairs Ordered Right by Group)` = rank_acc_pct,
    `Uncovers Judge Differences\n(% Passing Detection + 0.70 Criterion)`  = power_use70_pct
  ) %>%
  pivot_longer(cols = -c(scen_plain, budget_lbl), names_to = "Outcome", values_to = "Pct") %>%
  mutate(
    Outcome = factor(Outcome, levels = c(
      "High Pooled Reliability\n(% Sessions With SSR >= 0.90)",
      "Collective Pairwise Choice Accuracy\n(% Pairs Ordered Right by Group)",
      "Uncovers Judge Differences\n(% Passing Detection + 0.70 Criterion)"
    ))
  )

p_a1 <- ggplot(a1_data, aes(x = budget_lbl, y = Pct, fill = Outcome)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", Pct)),
            position = position_dodge(width = 0.78), vjust = -0.4, size = 3.3, fontface = "bold") +
  scale_fill_manual(values = c(
    "High Pooled Reliability\n(% Sessions With SSR >= 0.90)"                = "darkslategrey",
    "Collective Pairwise Choice Accuracy\n(% Pairs Ordered Right by Group)" = "cornflowerblue",
    "Uncovers Judge Differences\n(% Passing Detection + 0.70 Criterion)"    = "peru"
  )) +
  facet_wrap(~scen_plain, nrow = 1) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(
    title    = "High Reliability and Accurate Group Rankings Can Still Miss How Judges Differ",
    subtitle = "Simulated OpenACJ with recycling (40 portfolios, 20 judges, overlap r = 0.4): group rankings perform well long before individual judge trade-offs are recovered",
    x = "Assessment Effort (Total Comparisons & Decisions per Judge)",
    y = "Percentage (%)", fill = NULL,
    caption  = "Conventional ACJ often stops at 10N (20 decisions/judge). Recovery uses the study's 0.70 criterion when the model family and dimension are correctly specified."
  ) + pub_theme
save_plot_set(p_a1, "A1_plain_reliability_vs_recovery", dir_primary = DIR_ACC, width = 10.8, height = 5.7, also_slide = TRUE, also_erc = TRUE)

#### A2: Decisions-per-judge traffic-light planning guide ####
a2_data <- sum_md %>%
  filter(rho == mid_rho, true_dim == 2L,
         pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
  mutate(
    policy_plain = factor(pairing,
                          levels = c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive"),
                          labels = c("Current OpenACJ\n(with recycling)", "Simple Per-Judge", "Disagreement-Seeking")),
    tier = factor(
      case_when(
        power_use70_pct >= 80 ~ "Estimated success >= 80%",
        power_use70_pct >= 50 ~ "Borderline (50% - 79%)",
        TRUE                  ~ "Below 50%"
      ),
      levels = c("Below 50%", "Borderline (50% - 79%)", "Estimated success >= 80%")
    ),
    cell_label = sprintf("%.0f%%\n(%d/judge)", power_use70_pct, round(clicks_per_j)),
    mult_fac   = factor(paste0(multiplier, "N"), levels = paste0(x_breaks_all, "N"))
  )

p_a2 <- ggplot(a2_data, aes(x = mult_fac, y = policy_plain, fill = tier)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = cell_label), size = 3.2, fontface = "bold", colour = "grey10") +
  scale_fill_manual(values = c(
    "Below 50%"                = "#E3A896",
    "Borderline (50% - 79%)"   = "#F2D794",
    "Estimated success >= 80%" = "#9AC7B8"
  ), drop = FALSE) +
  facet_grid(nk_label ~ scen_plain) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title    = "Planning Guide: Observed Multidimensional Recovery Across Tested Budgets",
    subtitle = "Each cell shows the estimated % passing detection and the 0.70 recovery criterion (with decisions per judge in parentheses)",
    x = "Total Comparisons Budget (Multiple of Portfolios N)",
    y = NULL, fill = "Observed Performance",
    caption  = "Shown at moderate trait overlap (r = 0.4). Green cells mark tested grid points with estimated success >= 80% (see Table 1 for uncertainty intervals and any later dips)."
  ) + pub_theme + theme(panel.grid = element_blank())
save_plot_set(p_a2, "A2_plain_decisions_planner", dir_primary = DIR_ACC, width = 10.8, height = 7.4, also_slide = TRUE, also_erc = TRUE)

#### A3: Dumbbell gap chart — noticing disagreement vs mapping it ####
a3_data <- sum_md %>%
  filter(nk_id == ref_nk_id, rho == mid_rho,
         pairing %in% c("openacj_adaptive", "disagreement_adaptive"),
         multiplier %in% c(10, 20, 40)) %>%
  mutate(
    policy_plain = factor(pairing,
                          levels = c("openacj_adaptive", "disagreement_adaptive"),
                          labels = c("Current OpenACJ (with recycling)", "Disagreement-Seeking")),
    budget_lbl   = factor(paste0(multiplier, "N (", round(clicks_per_j), "/judge)"),
                          levels = rev(paste0(c(10, 20, 40), "N (", round(c(10, 20, 40) * N[1] / K[1]), "/judge)")))
  )

p_a3 <- ggplot(a3_data, aes(y = budget_lbl)) +
  geom_vline(xintercept = 80, linetype = "dashed", color = "grey35", linewidth = 0.6) +
  geom_segment(aes(x = power_use70_pct, xend = power_det_prim_pct, yend = budget_lbl),
               color = "grey55", linewidth = 1.6, alpha = 0.7) +
  geom_point(aes(x = power_det_prim_pct, color = "Flagging non-unidimensionality (S2 vs S1 detection)"), size = 3.8) +
  geom_point(aes(x = power_use70_pct,    color = "Mapping judge differences (detection + 0.70 recovery criterion)"), size = 3.8) +
  scale_color_manual(values = c(
    "Flagging non-unidimensionality (S2 vs S1 detection)"            = "darkslategrey",
    "Mapping judge differences (detection + 0.70 recovery criterion)" = "peru"
  )) +
  facet_grid(scen_plain ~ policy_plain, scales = "free_y") +
  coord_cartesian(xlim = c(0, 102)) +
  labs(
    title    = "The Gap Between Detecting Disagreement and Mapping It",
    subtitle = "Studies often detect departures from one shared ordering well before they have enough decisions to recover individual trade-offs accurately",
    x = "Estimated Percentage of Studies Succeeding (%)",
    y = "Tested Comparisons Budget", color = NULL,
    caption  = "Dashed line marks 80% estimated success on the tested grid (N = 40, K = 20, overlap r = 0.4). Joint recovery assumes the fitted model family and dimension are correctly specified."
  ) + pub_theme
save_plot_set(p_a3, "A3_plain_spotting_vs_mapping", dir_primary = DIR_ACC, width = 10.8, height = 7.4, also_slide = TRUE)

#### A4: Plain-English pairing scorecard (2D continuous spectrum) ####
a4_raw <- sum_md %>%
  filter(nk_id == ref_nk_id, rho == mid_rho, scenario == "spectrum_2d",
         multiplier %in% c(20, 40),
         pairing %in% c("random", "openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
  mutate(
    policy_plain = factor(pairing,
                          levels = c("random", "openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive"),
                          labels = c("Random\nPairing", "Current\nOpenACJ", "Simple\nPer-Judge", "Disagreement-\nSeeking")),
    budget_fac   = factor(paste0(multiplier, "N (", round(clicks_per_j), " decisions/judge)"),
                          levels = paste0(c(20, 40), "N (", round(c(20, 40) * N[1] / K[1]), " decisions/judge)")),
    avoid_collapse_pct = 100 - severe_fail_30_pct
  )

p_a4_1 <- ggplot(a4_raw, aes(x = policy_plain, y = power_use70_pct, fill = budget_fac)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", power_use70_pct)), position = position_dodge(0.72), vjust = -0.35, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("cornflowerblue", "darkslategrey")) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "A. Uncovering Judge Trade-Offs", subtitle = "Detection + 0.70 study criterion (higher better)", x = NULL, y = "Estimated Success (%)", fill = "Budget") + pub_theme

p_a4_2 <- ggplot(a4_raw, aes(x = policy_plain, y = avoid_collapse_pct, fill = budget_fac)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", avoid_collapse_pct)), position = position_dodge(0.72), vjust = -0.35, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("cornflowerblue", "darkslategrey")) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "B. Avoiding Severe Breakdown", subtitle = "% with subspace cosine >= 0.30 (higher better)", x = NULL, y = "Robustness (%)", fill = "Budget") + pub_theme

p_a4_3 <- ggplot(a4_raw, aes(x = policy_plain, y = rank_mae_mean, fill = budget_fac)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f", rank_mae_mean)), position = position_dodge(0.72), vjust = -0.35, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("cornflowerblue", "darkslategrey")) +
  coord_cartesian(ylim = c(0, max(5, max(a4_raw$rank_mae_mean, na.rm = TRUE) * 1.25))) +
  labs(title = "C. Group Ranking Error", subtitle = "Mean places off out of 40 (lower better)", x = NULL, y = "Mean Rank Error (Places)", fill = "Budget") + pub_theme

p_a4 <- (p_a4_1 | p_a4_2 | p_a4_3) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title    = "Practical Pairing Scorecard: Gradual Individual Trade-Offs (2D, N = 40, K = 20)",
    subtitle = "Comparing standard OpenACJ (with recycling) against simple per-judge and disagreement-seeking pairing",
    theme    = make_pub_theme(11)
  ) & theme(legend.position = "bottom")
save_plot_set(p_a4, "A4_plain_pairing_scorecard", dir_primary = DIR_ACC, width = 11.5, height = 5.5, also_slide = TRUE)


##### 4. Technical manuscript figures (Fig 1 - Fig 9) #####

#### Fig 1: Collective ordering accuracy vs multidimensional subspace recovery ####
for (d_i in seq_len(nrow(designs))) {
  nk_cur <- designs$nk_id[d_i]; nk_lab <- designs$nk_label[d_i]
  f1_df  <- eval_md %>% filter(nk_id == nk_cur, rho == mid_rho, scenario == "spectrum_2d")
  if (nrow(f1_df) == 0L) next
  
  # Compute exact conditional frequencies per budget facet (SSR >= 0.90 & rank_rho >= 0.90)
  cond_lbls <- f1_df %>%
    group_by(budget_lab) %>%
    summarise(
      n_qual = sum(is.finite(pooled_ssr) & is.finite(rank_rho) & pooled_ssr >= 0.90 & rank_rho >= 0.90),
      n_poor = sum(is.finite(pooled_ssr) & is.finite(rank_rho) & pooled_ssr >= 0.90 & rank_rho >= 0.90 & min_subspace_cos < 0.70),
      lbl    = ifelse(n_qual > 0L, sprintf("SSR & r >= .90:\n%d/%d cos < .70", n_poor, n_qual), "0 runs SSR & r >= .90"),
      .groups = "drop"
    )
  
  x_min_obs <- min(f1_df$rank_rho, na.rm = TRUE)
  hi_max    <- f1_df %>% filter(is.finite(pooled_ssr) & pooled_ssr >= 0.90, multiplier == max(multiplier))
  worst_pt  <- if (nrow(hi_max) > 0L) hi_max %>% slice_min(min_subspace_cos, n = 1, with_ties = FALSE) else NULL
  
  p_f1 <- ggplot(f1_df, aes(x = rank_rho, y = min_subspace_cos, color = ssr_band, shape = ssr_band)) +
    geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey30", linewidth = 0.6) +
    geom_point(alpha = 0.55, size = 1.8) +
    geom_label(data = cond_lbls, aes(x = x_min_obs, y = 0.98, label = lbl),
               inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.6,
               fill = "white", alpha = 0.85, label.size = 0.25, colour = "grey15") +
    scale_color_manual(values = c("Pooled SSR >= 0.90" = "darkslategrey", "Pooled SSR < 0.90" = "peru")) +
    scale_shape_manual(values = c("Pooled SSR >= 0.90" = 16, "Pooled SSR < 0.90" = 17)) +
    facet_wrap(~budget_lab, nrow = 1) +
    coord_cartesian(xlim = c(x_min_obs - 0.02, 1.0), ylim = c(0, 1.02)) +
    labs(
      title    = paste0("Accurate Collective Orderings Can Coexist With Poor Individual Recovery (", nk_lab, ")"),
      subtitle = sprintf("Continuous 2D (overlap r = %.1f): full observed range shown. Each point is one policy run; facet boxes report frequency of cosine < .70 among SSR >= .90 and r >= .90 runs.", mid_rho),
      x = "Spearman Correlation With True Equal-Weighted Collective Ordering",
      y = "Minimum Principal-Angle Subspace Cosine",
      color = NULL, shape = NULL
    ) + pub_theme
  
  if (!is.null(worst_pt) && worst_pt$min_subspace_cos < 0.65) {
    ann_txt <- sprintf("Selected min (high SSR):\n%s (r=%.3f, cos=%.3f)",
                       ARM_PLAIN_LABELS[worst_pt$pairing], worst_pt$rank_rho, worst_pt$min_subspace_cos)
    p_f1 <- p_f1 +
      geom_text(data = worst_pt, aes(label = ann_txt),
                hjust = 1.04, vjust = -0.15, size = 2.5, colour = "grey10", show.legend = FALSE)
  }
  save_plot_set(p_f1, paste0("Fig1_measurement_disconnect_", nk_cur),
                dir_primary = DIR_MS, width = 11.5, height = 5.0,
                also_slide = (nk_cur == ref_nk_id), also_erc = (nk_cur == ref_nk_id))
}

#### Fig 2: Power curves side-by-side (detection vs joint usable recovery) ####
for (d_i in seq_len(nrow(designs))) {
  nk_cur <- designs$nk_id[d_i]; nk_lab <- designs$nk_label[d_i]
  sub_d  <- sum_md %>% filter(nk_id == nk_cur)
  xb     <- sort(unique(sub_d$multiplier))
  
  p2_det <- ggplot(sub_d, aes(x = multiplier, y = power_det_prim_pct,
                              color = pairing_label, linetype = pairing_label, group = pairing_label)) +
    annotate("rect", xmin = 9.2, xmax = 10.8, ymin = 0, ymax = 100, fill = "grey88", alpha = 0.7) +
    geom_hline(yintercept = 80, linetype = "dashed", color = "grey30", linewidth = 0.55) +
    geom_hline(yintercept = 5,  linetype = "dotted", color = "grey45", linewidth = 0.45) +
    geom_line(linewidth = 0.95) + geom_point(size = 1.9) +
    scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
    facet_grid(scen_label ~ rho_label) +
    scale_x_continuous(breaks = xb, labels = paste0(xb, "N")) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(title = "A. Non-Unidimensionality Detection (S2 vs. S1)", x = "Comparisons Budget", y = "Detection Power (%)",
         color = "Pairing Policy", linetype = "Pairing Policy") + pub_theme
  
  p2_use <- ggplot(sub_d, aes(x = multiplier, y = power_use70_pct,
                              color = pairing_label, linetype = pairing_label, group = pairing_label)) +
    annotate("rect", xmin = 9.2, xmax = 10.8, ymin = 0, ymax = 100, fill = "grey88", alpha = 0.7) +
    geom_hline(yintercept = 80, linetype = "dashed", color = "grey30", linewidth = 0.55) +
    geom_line(linewidth = 0.95) + geom_point(size = 1.9) +
    scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
    facet_grid(scen_label ~ rho_label) +
    scale_x_continuous(breaks = xb, labels = paste0(xb, "N")) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(title = "B. Joint Detection + 0.70 Recovery (Known Family & Dimension)", x = "Comparisons Budget", y = "Joint Success (%)",
         color = "Pairing Policy", linetype = "Pairing Policy") + pub_theme
  
  p_f2 <- (p2_det | p2_use) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title    = paste0("Power Curves: Detecting vs. Recovering Multidimensionality (", nk_lab, ")"),
      subtitle = paste0(cal_note, " | Shaded band = standard 10N ACJ"),
      theme    = make_pub_theme(11)
    ) & theme(legend.position = "bottom") &
    guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
  
  save_plot_set(p_f2, paste0("Fig2_power_detection_vs_usable_", nk_cur),
                dir_primary = DIR_MS, width = 12.6, height = 8.0,
                also_slide = (nk_cur == ref_nk_id), also_erc = (nk_cur == ref_nk_id))
}

#### Fig 3: Sample-size design map across (N, K) and overlap r ####
f3_df <- sum_md %>%
  filter(true_dim == 2L,
         pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
  mutate(policy_plain = factor(pairing,
                               levels = c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive"),
                               labels = c("Current OpenACJ (with recycling)", "Per-Judge Adaptive", "Disagreement-Seeking")))

p_f3 <- ggplot(f3_df, aes(x = multiplier, y = power_use70_pct,
                          color = nk_label, linetype = policy_plain,
                          group = interaction(nk_label, policy_plain))) +
  annotate("rect", xmin = 9.2, xmax = 10.8, ymin = 0, ymax = 100, fill = "grey88", alpha = 0.7) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "grey30", linewidth = 0.6) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.0) +
  scale_color_manual(values = c("darkslategrey", "peru", "mediumorchid3")[seq_len(nrow(designs))]) +
  facet_grid(scen_label ~ rho_label) +
  scale_x_continuous(breaks = x_breaks_all, labels = paste0(x_breaks_all, "N")) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title    = "Sample-Size Design Map: 2D Joint Recovery Across (N, K) and Trait Overlap r",
    subtitle = cal_note,
    x = "Total Comparisons Budget (Multiple of N Portfolios)",
    y = "Joint Detection + 0.70 Recovery (%)", color = "Study Design", linetype = "Pairing Policy"
  ) + pub_theme
save_plot_set(p_f3, "Fig3_sample_size_design_map", dir_primary = DIR_MS, width = 11.4, height = 6.9, also_slide = TRUE, also_erc = TRUE)

#### Fig 4: Paired policy gains (Arm 7 vs Arm 4, Arm 7 vs Arm 6, Arm 7 & Arm 4 vs OpenACJ) ####
for (d_i in seq_len(nrow(designs))) {
  nk_cur <- designs$nk_id[d_i]; nk_lab <- designs$nk_label[d_i]
  f4_df <- paired_df %>%
    filter(N == designs$N[d_i], K == designs$K[d_i], rho == mid_rho, true_dim == 2L,
           metric %in% c("subspace", "s2_loss"),
           (arm == "disagreement_adaptive" & control %in% c("openacj_adaptive", "arm6_weight_zero", "per_judge_adaptive")) |
             (arm == "per_judge_adaptive" & control == "openacj_adaptive")) %>%
    mutate(
      contrast_lbl = factor(
        paste0(arm, "_vs_", control),
        levels = c("disagreement_adaptive_vs_per_judge_adaptive",
                   "disagreement_adaptive_vs_arm6_weight_zero",
                   "disagreement_adaptive_vs_openacj_adaptive",
                   "per_judge_adaptive_vs_openacj_adaptive"),
        labels = c("Arm 7 vs. Simple Per-Judge (Arm 4)",
                   "Arm 7 vs. Weight-Zero Control (Arm 6)",
                   "Arm 7 vs. OpenACJ (with recycling)",
                   "Simple Per-Judge (Arm 4) vs. OpenACJ")
      ),
      metric_lbl = factor(metric, levels = c("subspace", "s2_loss"),
                          labels = c("Gain in Minimum Subspace Cosine",
                                     "Reduction in Common-Target S2 Log-Loss")),
      scen_lbl   = factor(scenario, levels = c("camps_2d", "spectrum_2d"),
                          labels = c("Judging Camps (2D)", "Trade-Off Spectrum (2D)"))
    )
  if (nrow(f4_df) == 0L) next
  xb <- sort(unique(f4_df$multiplier))
  
  p_f4 <- ggplot(f4_df, aes(x = multiplier, y = advantage, color = contrast_lbl, shape = contrast_lbl)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 1.1, linewidth = 0.72,
                  position = position_dodge(width = 2.4)) +
    geom_point(size = 2.6, position = position_dodge(width = 2.4)) +
    scale_color_manual(values = c(
      "Arm 7 vs. Simple Per-Judge (Arm 4)"    = "mediumorchid3",
      "Arm 7 vs. Weight-Zero Control (Arm 6)" = "peru",
      "Arm 7 vs. OpenACJ (with recycling)"    = "darkslategrey",
      "Simple Per-Judge (Arm 4) vs. OpenACJ"  = "seagreen"
    )) +
    facet_grid(scen_lbl ~ metric_lbl, scales = "free_y") +
    scale_x_continuous(breaks = xb, labels = paste0(xb, "N")) +
    labs(
      title    = paste0("Paired Policy Contrasts: Subspace Recovery and Common-Target Prediction (", nk_lab, ")"),
      subtitle = sprintf("Values > 0 favour the first-named policy on identical panels (overlap r = %.1f); bars show pointwise paired 95%% t-intervals", mid_rho),
      x = "Total Comparisons Budget (Multiple of N Portfolios)",
      y = "Paired Advantage", color = NULL, shape = NULL
    ) + pub_theme + guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  
  save_plot_set(p_f4, paste0("Fig4_paired_policy_gains_", nk_cur),
                dir_primary = DIR_MS, width = 11.0, height = 6.9,
                also_slide = (nk_cur == ref_nk_id), also_erc = (nk_cur == ref_nk_id))
}

#### Fig 5: Pairing mechanism (true reversals selected) and consensus-individual trade-off ####
f5_base <- sum_md %>% filter(nk_id == ref_nk_id, rho == mid_rho, true_dim == 2L)
xb5     <- sort(unique(f5_base$multiplier))

p5_a <- ggplot(f5_base, aes(x = multiplier, y = post_reversal_pct,
                            color = pairing_label, linetype = pairing_label, group = pairing_label)) +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
  facet_wrap(~scen_label, nrow = 1) +
  scale_x_continuous(breaks = xb5, labels = paste0(xb5, "N")) +
  labs(title = "A. Genuine Preference Reversals Selected Post-Warm-Up",
       x = "Comparisons Budget", y = "% True Reversal Pairs Selected",
       color = "Pairing Policy", linetype = "Pairing Policy") + pub_theme

f5_trade <- f5_base %>% filter(multiplier %in% c(20, 40)) %>%
  mutate(budget_fac = factor(paste0(multiplier, "N"), levels = paste0(c(20, 40), "N")))

p5_b <- ggplot(f5_trade, aes(x = rank_rho_mean, y = min_subspace_cos,
                             color = pairing_label, shape = budget_fac)) +
  geom_point(size = 3.2, alpha = 0.9) +
  scale_color_manual(values = ARM_COLORS) +
  facet_wrap(~scen_label, nrow = 1, scales = "free_x") +
  labs(title = "B. Collective Ordering vs. Individual Subspace Trade-Off (20N & 40N)",
       x = "Mean Collective Rank Correlation (rank_rho)",
       y = "Mean Minimum Subspace Cosine",
       color = "Pairing Policy", shape = "Budget") + pub_theme

p_f5 <- (p5_a / p5_b) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title    = "Pairing Mechanism and Collective-Individual Trade-Off (N = 40, K = 20)",
    subtitle = "Overlap r = 0.4: tracking true preference reversals selected after warm-up and any trade-off against collective rank correlation",
    theme    = make_pub_theme(11)
  ) & theme(legend.position = "bottom") & guides(color = guide_legend(nrow = 2))
save_plot_set(p_f5, "Fig5_mechanism_and_tradeoff", dir_primary = DIR_MS, width = 11.0, height = 8.4, also_slide = TRUE)

#### Fig 6: Dedicated 3D proof of concept (2v1 detection vs 3v2 prediction vs 3D recovery) ####
f6_df <- sum_md %>% filter(nk_id == ref_nk_id, rho == mid_rho, true_dim == 3L)
xb6   <- sort(unique(f6_df$multiplier))
f6_long <- f6_df %>%
  select(scen_label, multiplier, pairing_label,
         `1. Non-1D Detection\n(S2 vs. S1, p <= .05)`       = power_det_prim_pct,
         `2. 3D Predictive Win Over 2D\n(Simulated 3D Panels)` = all_3v2_wins_pct,
         `3. 3D Joint Recovery\n(Detection + 0.70 Bar)`     = power_use70_pct) %>%
  pivot_longer(cols = -c(scen_label, multiplier, pairing_label), names_to = "Stage", values_to = "Pct")

p_f6 <- ggplot(f6_long, aes(x = multiplier, y = Pct,
                            color = pairing_label, linetype = pairing_label, group = pairing_label)) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "grey30", linewidth = 0.6) +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
  facet_grid(scen_label ~ Stage) +
  scale_x_continuous(breaks = xb6, labels = paste0(xb6, "N")) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title    = "3D Proof of Concept: Non-1D Detection, 3D-vs-2D Prediction, and 3D Recovery (N = 40, K = 20)",
    subtitle = "Overlap r = 0.4 | Middle panel shows common-target predictive wins on simulated 3D panels only (no 3D false-selection rate is estimated here)",
    x = "Total Comparisons Budget (Multiple of N Portfolios)",
    y = "Percentage of Simulated Panels (%)", color = "Pairing Policy", linetype = "Pairing Policy"
  ) + pub_theme + guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_plot_set(p_f6, "Fig6_3d_proof_of_concept", dir_primary = DIR_MS, width = 11.4, height = 6.4, also_slide = TRUE)

#### Fig 7: Judge profile recovery (Camps ARI and Spectrum angular error vs oracle baseline) ####
f7_c <- sum_md %>% filter(nk_id == ref_nk_id, rho == mid_rho, family == "camps")
f7_s <- sum_md %>% filter(nk_id == ref_nk_id, rho == mid_rho, family == "spectrum")
xb7  <- sort(unique(c(f7_c$multiplier, f7_s$multiplier)))

p7_a <- ggplot(f7_c, aes(x = multiplier, y = camp_ari,
                         color = pairing_label, linetype = pairing_label, group = pairing_label)) +
  geom_hline(yintercept = 0,    linetype = "dotted", color = "grey45") +
  geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey30") +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
  facet_wrap(~scen_label, ncol = 1) +
  scale_x_continuous(breaks = xb7, labels = paste0(xb7, "N")) +
  coord_cartesian(ylim = c(-0.1, 1.0)) +
  labs(title = "A. Judging Camps: Judge Classification ARI", x = "Comparisons Budget", y = "Adjusted Rand Index (ARI)",
       color = "Pairing Policy", linetype = "Pairing Policy") + pub_theme

ref_s <- f7_s %>% group_by(scen_label, multiplier) %>%
  summarise(ref_mae = mean(const_angle_mae, na.rm = TRUE), .groups = "drop")
p7_b <- ggplot(f7_s, aes(x = multiplier, y = judge_angle_mae,
                         color = pairing_label, linetype = pairing_label, group = pairing_label)) +
  geom_line(data = ref_s, aes(x = multiplier, y = ref_mae, group = 1),
            inherit.aes = FALSE, linetype = "dashed", color = "firebrick", linewidth = 0.85) +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
  facet_wrap(~scen_label, ncol = 1) +
  scale_x_continuous(breaks = xb7, labels = paste0(xb7, "N")) +
  coord_cartesian(ylim = c(0, max(50, ceiling(max(f7_s$judge_angle_mae, na.rm = TRUE) / 10) * 10))) +
  labs(title = "B. Spectrum: Truth-Aligned Angle Error vs. Panel Oracle Baseline",
       x = "Comparisons Budget", y = "Mean Angle Error (Degrees)",
       color = "Pairing Policy", linetype = "Pairing Policy") + pub_theme

p_f7 <- (p7_a | p7_b) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title    = "Individual Judge Profile Recovery (N = 40, K = 20, Overlap r = 0.4)",
    subtitle = "Red dashed line in Panel B is a panel-specific oracle constant-judge benchmark using true judge directions (unavailable in live practice; lower is better)",
    theme    = make_pub_theme(11)
  ) & theme(legend.position = "bottom") & guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_plot_set(p_f7, "Fig7_judge_profile_recovery", dir_primary = DIR_MS, width = 11.4, height = 6.9)

#### Fig 8: Reviewer-proofing diagnostics (threshold sensitivity and lower-tail collapse) ####
f8_base <- sum_md %>% filter(nk_id == ref_nk_id, rho == mid_rho, true_dim == 2L)
xb8     <- sort(unique(f8_base$multiplier))

f8_sens <- f8_base %>%
  filter(pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
  select(scen_label, multiplier, pairing_label,
         `0.60 Criterion` = power_use60_pct, `0.70 Criterion (Primary)` = power_use70_pct, `0.80 Criterion` = power_use80_pct) %>%
  pivot_longer(cols = -c(scen_label, multiplier, pairing_label), names_to = "Threshold", values_to = "Pct")

p8_a <- ggplot(f8_sens, aes(x = multiplier, y = Pct, color = pairing_label, linetype = Threshold,
                            group = interaction(pairing_label, Threshold))) +
  geom_hline(yintercept = 80, linetype = "dotted", color = "grey40") +
  geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
  scale_color_manual(values = ARM_COLORS) +
  scale_linetype_manual(values = c("0.60 Criterion" = "dotted", "0.70 Criterion (Primary)" = "solid", "0.80 Criterion" = "dashed")) +
  facet_wrap(~scen_label, ncol = 1) +
  scale_x_continuous(breaks = xb8, labels = paste0(xb8, "N")) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(title = "A. Recovery Threshold Sensitivity (0.60 / 0.70 / 0.80)",
       x = "Comparisons Budget", y = "Joint Success (%)", color = "Policy", linetype = "Study Criterion") + pub_theme

p8_b <- ggplot(f8_base, aes(x = multiplier, y = subspace_p10,
                            color = pairing_label, linetype = pairing_label, group = pairing_label)) +
  geom_hline(yintercept = 0.30, linetype = "dashed", color = "firebrick", linewidth = 0.65) +
  geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey35",    linewidth = 0.55) +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  scale_color_manual(values = ARM_COLORS) + scale_linetype_manual(values = ARM_LINETYPES) +
  facet_wrap(~scen_label, ncol = 1) +
  scale_x_continuous(breaks = xb8, labels = paste0(xb8, "N")) +
  coord_cartesian(ylim = c(0, 1.0)) +
  labs(title = "B. Lower-Tail Robustness (10th-Percentile Subspace Cosine)",
       x = "Comparisons Budget", y = "10th-Percentile Subspace Cosine",
       color = "Policy", linetype = "Policy") + pub_theme

p_f8 <- (p8_a | p8_b) +
  plot_annotation(
    title    = "Sensitivity and Lower-Tail Robustness Diagnostics (N = 40, K = 20, Overlap r = 0.4)",
    subtitle = "Red dashed line in Panel B marks severe recovery collapse (minimum principal-angle cosine < 0.30)",
    theme    = make_pub_theme(11)
  )
save_plot_set(p_f8, "Fig8_reviewer_diagnostics", dir_primary = DIR_MS, width = 12.0, height = 7.5)

#### Fig 9: Null calibration verification (per-policy/design, no invalid pooled binomial CI) and signal association ####
if (HAS_UNC) {
  f9_null <- unc_rates %>%
    filter(true_dim == 1L, metric == "detection", N == 40L, K == 20L,
           pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
    mutate(
      pairing_label = factor(pairing, levels = ARMS_ORDER, labels = ARM_LABELS),
      null_lbl      = ifelse(scenario == "null_pooled", "Homogeneous 1D Null\n(null_pooled)",
                             "Varying-Consistency 1D Null\n(null_slopes)")
    )
  p9_a <- ggplot(f9_null, aes(x = factor(paste0(multiplier, "N"), levels = paste0(x_breaks_all, "N")),
                              y = pct, color = pairing_label, group = pairing_label)) +
    geom_hline(yintercept = 5, linetype = "dashed", color = "firebrick", linewidth = 0.7) +
    geom_errorbar(aes(ymin = resampled_p025, ymax = resampled_p975),
                  width = 0.16, position = position_dodge(0.35), linewidth = 0.65) +
    geom_point(size = 2.6, position = position_dodge(0.35)) +
    scale_color_manual(values = ARM_COLORS) +
    facet_wrap(~null_lbl, ncol = 1) +
    coord_cartesian(ylim = c(0, max(20, max(f9_null$resampled_p975, na.rm = TRUE) + 2))) +
    labs(title = "A. Out-of-Sample 1D Null Rejection Rates (N = 40, K = 20)",
         subtitle = "Per policy with joint calibration/evaluation resampled 95% sensitivity bars (red = 5% target)",
         x = "Comparisons Budget", y = "False-Positive Rate (%)", color = NULL) + pub_theme
} else {
  f9_null <- summary_df %>%
    filter(true_dim == 1L, N == 40L, K == 20L,
           pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
    mutate(
      pairing_label = factor(pairing, levels = ARMS_ORDER, labels = ARM_LABELS),
      null_lbl      = ifelse(scenario == "null_pooled", "Homogeneous 1D Null\n(null_pooled)",
                             "Varying-Consistency 1D Null\n(null_slopes)")
    )
  p9_a <- ggplot(f9_null, aes(x = factor(paste0(multiplier, "N"), levels = paste0(x_breaks_all, "N")),
                              y = power_det_prim_pct, color = pairing_label, group = pairing_label)) +
    geom_hline(yintercept = 5, linetype = "dashed", color = "firebrick", linewidth = 0.7) +
    geom_point(size = 2.8, position = position_dodge(0.35)) +
    scale_color_manual(values = ARM_COLORS) +
    facet_wrap(~null_lbl, ncol = 1) +
    coord_cartesian(ylim = c(0, max(20, max(f9_null$power_det_prim_pct, na.rm = TRUE) + 3))) +
    labs(title = "A. Out-of-Sample 1D Null Rejection Rates (N = 40, K = 20)",
         subtitle = "Observed per-policy rates (red dashed line = 5% nominal target)",
         x = "Comparisons Budget", y = "False-Positive Rate (%)", color = NULL) + pub_theme
}

f9_sig <- eval_md %>%
  filter(nk_id == ref_nk_id, true_dim == 2L, multiplier %in% c(10, 20, 40),
         pairing == "openacj_adaptive")
p9_b <- ggplot(f9_sig, aes(x = 100 * oracle_acc_gain, y = min_subspace_cos, color = scen_label)) +
  geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey35") +
  geom_point(alpha = 0.45, size = 1.7) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.95, formula = y ~ x) +
  scale_color_manual(values = c("Judging Camps (2D)" = "darkslategrey", "Trade-Off Spectrum (2D)" = "peru")) +
  facet_wrap(~budget_lab, nrow = 1) +
  coord_cartesian(ylim = c(0, 1.0)) +
  labs(title = "B. Association Between Panel Disagreement Strength and Recovery (OpenACJ)",
       subtitle = "Higher oracle judge-identity value (pp) is associated with stronger subspace recovery within budgets",
       x = "Panel Disagreement Strength (Oracle Judge-Identity Value, pp)",
       y = "Minimum Subspace Cosine", color = NULL) + pub_theme

p_f9 <- (p9_a | p9_b) + plot_layout(widths = c(0.45, 0.55)) +
  plot_annotation(
    title = "Methodological Verification: 1D Null Calibration and Signal-Strength Association",
    theme = make_pub_theme(11)
  )
save_plot_set(p_f9, "Fig9_calibration_and_signal", dir_primary = DIR_MS, width = 12.6, height = 6.2)


##### 5. APA publication tables (Table 1 and Table 2 -> CSV, HTML, and DOCX) #####

#### Table 1: First tested budget reaching >= 80% estimated success (with uncertainty and dip flag) ####
format_crossing <- function(mults, pcts, N_val, K_val, unc_sub = NULL) {
  ord   <- order(mults)
  mults <- mults[ord]; pcts <- pcts[ord]
  hit   <- !is.na(pcts) & pcts >= 80
  if (!any(hit)) return("Not reached on tested grid")
  first_m <- min(mults[hit])
  pct_f   <- pcts[mults == first_m][1L]
  dipped  <- any(!hit[mults > first_m])
  ci_txt  <- ""
  if (!is.null(unc_sub) && nrow(unc_sub) > 0L) {
    r <- unc_sub[unc_sub$multiplier == first_m, ][1L, ]
    if (!is.na(r$resampled_p025) && !is.na(r$resampled_p975)) {
      ci_txt <- sprintf(" [%.0f-%.0f%%]", r$resampled_p025, r$resampled_p975)
    }
  }
  paste0(first_m, "N (", round(first_m * N_val / K_val), "/j; ",
         sprintf("%.0f%%", pct_f), ci_txt, ")", ifelse(dipped, " *", ""))
}

t1_rows <- sum_md %>%
  filter(true_dim == 2L,
         pairing %in% c("openacj_adaptive", "per_judge_adaptive", "disagreement_adaptive")) %>%
  group_by(scenario, N, K, rho, pairing) %>%
  group_split()

t1_data <- do.call(rbind, lapply(t1_rows, function(g) {
  u_det <- if (HAS_UNC) unc_rates %>% filter(scenario == g$scenario[1], N == g$N[1], K == g$K[1],
                                             rho == g$rho[1], pairing == g$pairing[1], metric == "detection") else NULL
  u_use <- if (HAS_UNC) unc_rates %>% filter(scenario == g$scenario[1], N == g$N[1], K == g$K[1],
                                             rho == g$rho[1], pairing == g$pairing[1], metric == "joint70") else NULL
  v10 <- g$power_use70_pct[g$multiplier == 10]
  v40 <- g$power_use70_pct[g$multiplier == 40]
  data.frame(
    Scenario = ifelse(g$scenario[1] == "camps_2d", "Judging Camps (2D)", "Trade-Off Spectrum (2D)"),
    Design   = paste0("N=", g$N[1], ", K=", g$K[1]),
    Overlap  = g$rho[1],
    Policy   = ARM_PLAIN_LABELS[g$pairing[1]],
    `Joint 0.70 at 10N`                      = if (length(v10)) sprintf("%.1f%%", v10[1]) else "—",
    `Joint 0.70 at 40N`                      = if (length(v40)) sprintf("%.1f%%", v40[1]) else "—",
    `First Tested Budget >= 80% (Detection)` = format_crossing(g$multiplier, g$power_det_prim_pct, g$N[1], g$K[1], u_det),
    `First Tested Budget >= 80% (Joint 0.70)` = format_crossing(g$multiplier, g$power_use70_pct,    g$N[1], g$K[1], u_use),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}))
write.csv(t1_data, file.path(DIR_TAB, "Table1_Observed_80Pct_Budgets.csv"), row.names = FALSE)

#### Table 2: Seven-arm policy leaderboard at 40N (reference design N=40, K=20, r=0.4) ####
t2_data <- sum_md %>%
  filter(nk_id == ref_nk_id, rho == mid_rho, true_dim == 2L, multiplier == 40) %>%
  left_join(
    paired_df %>%
      filter(N == 40L, K == 20L, rho == mid_rho, multiplier == 40,
             control == "openacj_adaptive", metric == "subspace") %>%
      transmute(scenario, pairing = arm,
                sub_vs_oa = sprintf("%+.3f [%+.3f, %+.3f]", advantage, lo, hi)),
    by = c("scenario", "pairing")
  ) %>%
  mutate(
    Scenario  = ifelse(scenario == "camps_2d", "Judging Camps (2D)", "Trade-Off Spectrum (2D)"),
    Policy    = as.character(pairing_label),
    sub_vs_oa = ifelse(pairing == "openacj_adaptive", "Reference", sub_vs_oa)
  ) %>%
  arrange(Scenario, pairing_label) %>%
  select(
    Scenario, Policy,
    `Pooled SSR`                    = pooled_ssr,
    `Collective r`                  = rank_rho_mean,
    `Rank MAE`                      = rank_mae_mean,
    `Joint 0.70 (%)`                = power_use70_pct,
    `Mean Subspace`                 = min_subspace_cos,
    `10th Pct Subspace`             = subspace_p10,
    `Severe Fail <0.30 (%)`         = severe_fail_30_pct,
    `True Reversals (%)`            = post_reversal_pct,
    `Pair Recycled (%)`             = openacj_cycled_pct,
    `S2 Log-Loss`                   = loss_all_s2,
    `Subspace vs. OpenACJ (95% CI)` = sub_vs_oa
  )
write.csv(t2_data, file.path(DIR_TAB, "Table2_Policy_Leaderboard_40N.csv"), row.names = FALSE)

# Export formatted HTML and Word (.docx) tables if gt is installed, verifying each file on disk
if (HAS_GT) {
  make_apa_gt <- function(df, title_txt, sub_txt, note_txt, stem) {
    g <- df %>%
      gt::gt() %>%
      gt::tab_header(title = gt::md(title_txt), subtitle = sub_txt) %>%
      gt::tab_source_note(source_note = gt::md(note_txt)) %>%
      gt::tab_options(
        table.border.top.color            = "black",
        table.border.bottom.color         = "black",
        heading.border.bottom.color       = "black",
        column_labels.border.top.color    = "black",
        column_labels.border.bottom.color = "black",
        table.width                       = gt::pct(100)
      )
    html_p <- file.path(DIR_TAB, paste0(stem, ".html"))
    docx_p <- file.path(DIR_TAB, paste0(stem, ".docx"))
    tryCatch(gt::gtsave(g, html_p), error = function(e) message("HTML export failed for ", stem, ": ", e$message))
    tryCatch(gt::gtsave(g, docx_p), error = function(e) message("DOCX export failed for ", stem, ": ", e$message))
    if (file.exists(html_p)) cat("  Wrote:", html_p, "\n")
    if (file.exists(docx_p)) cat("  Wrote:", docx_p, "\n")
  }
  
  make_apa_gt(
    t1_data,
    "**Table 1. First Tested Comparison Budget Reaching >= 80% Estimated Detection and Joint Recovery**",
    sprintf("Truth-independent S2 vs. S1 detection (exact p <= .05, B = %d) and 0.70 study recovery criterion across designs.", n_calib_obs),
    "**Note:** Cells report the first tested grid budget with estimated success >= 80%, decisions per judge, observed rate, and joint calibration/evaluation resampled 95% sensitivity range where available. An asterisk (*) flags a dip below 80% at a later tested budget.",
    "Table1_Observed_80Pct_Budgets"
  )
  make_apa_gt(
    t2_data,
    "**Table 2. Seven-Arm Policy Leaderboard, Tail Collapse Risk, and Paired Subspace Contrasts (40N, N = 40, K = 20, r = 0.4)**",
    "Collective ordering accuracy, minimum principal-angle subspace cosine, severe failure rate (< 0.30), true preference reversals selected, and common-target S2 log-loss.",
    "**Note:** Positive paired subspace differences favour the listed policy over Current OpenACJ (with recycling) on identical simulated panels.",
    "Table2_Policy_Leaderboard_40N"
  )
}

cat("\nCompleted figure and table generation in:", OUT_DIR, "\n")
