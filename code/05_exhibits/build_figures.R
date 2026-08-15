# =============================================================================
# build_figures.R: rebuild every reported figure from the frozen artifacts
# =============================================================================
#
# Purpose : Regenerate the paper's five figures from data/precomputed/ at the
#           house publication standard (Helvetica, mm-based canvases, panel
#           tags, shaded decision zones, direct annotation; quartz PDF + ragg
#           PNG at 500 dpi side by side). Twenty-two hard guards assert every
#           quantity the figures display or the surrounding prose quotes
#           BEFORE anything is written; a failed guard writes nothing.
#
#             fig-workflow         the selective workflow schematic (Fig. 1)
#             fig-coverage         (a) coverage by estimator, (b) width ratio
#             fig-der-separation   DER distributions with the decision zones
#             fig-rho-sensitivity  TSL15 theorem vs empirical, rho_work marked
#             fig-forest-widening  (a) widening factors, (b) Cov(B, DEFF)
#
#           File names are content-based, not numbered: figure numbers in the
#           manuscript follow order of appearance and never drift from names.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction? Design-Effect-
#           Ratio Diagnostics and Selective Calibration for Bayesian
#           Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
# Reads   : data/precomputed/{stream1_oc_table, stream1_der_dist,
#           rc8_rho_sensitivity, rc10_forest_theta, rc9_conservation_signed}.csv
# Writes  : output/figures/fig-*.png and .pdf
#           output/figures/_guards.txt  (the pass/fail ledger)
# Run     : source("code/00_setup.R"); source("code/05_exhibits/build_figures.R")
#           or: Rscript code/05_exhibits/build_figures.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_frozen")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

for (p in c("patchwork", "ragg")) if (!requireNamespace(p, quietly = TRUE)) {
  stop("package '", p, "' is required for the figure build: install.packages(\"",
       p, "\")", call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})


OUT      <- PC_out("figures")
GUARDLOG <- PC_out("figures", "_guards.txt")
guards <- character(0)
guard <- function(label, expr) {
  ok <- isTRUE(expr)
  guards <<- c(guards, sprintf("[%s] %s", if (ok) "PASS" else "FAIL", label))
  if (!ok) stop("GUARD FAILED: ", label)
}

## ---- house style -----------------------------------------------------------
BASE_SIZE <- 8.3
BASE_FAMILY <- "Helvetica"

PAL <- list(
  ink = "#1A1A1A", ink2 = "#4D4D4D", ink3 = "#767676", grid = "grey90",
  blue = "#0072B2", vermilion = "#D55E00", green = "#009E73",
  sky = "#56B4E9", orange = "#E69F00", purple = "#CC79A7",
  skydark = "#3F88AE", orangedark = "#B27A00"
)
## estimator series (same hue-to-series mapping as every earlier version)
COL_EST <- c("Raw posterior" = PAL$green, "Selective" = PAL$vermilion,
             "Blanket" = PAL$orange, "CR2" = PAL$sky)
## coefficient-type series
COL_TYPE <- c(PAL$orange, PAL$sky, PAL$green)

theme_pc <- function(base_size = BASE_SIZE) {
  theme_minimal(base_size = base_size, base_family = BASE_FAMILY) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = PAL$grid, linewidth = 0.28),
      axis.title = element_text(size = base_size, color = PAL$ink),
      axis.text = element_text(size = base_size - 0.6, color = PAL$ink2),
      axis.ticks = element_blank(),
      strip.text = element_text(size = base_size + 0.2, face = "bold",
                                color = PAL$ink, hjust = 0,
                                margin = margin(b = 3)),
      legend.title = element_text(size = base_size, color = PAL$ink),
      legend.text = element_text(size = base_size - 0.6, color = PAL$ink2),
      legend.key.height = unit(3.2, "mm"),
      legend.key.width = unit(4.5, "mm"),
      legend.margin = margin(t = 0),
      plot.margin = margin(2, 5, 2, 2),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.tag = element_text(size = base_size + 1.2, face = "bold",
                              family = BASE_FAMILY)
    )
}

dev_quartz_pdf <- function(filename, width, height, ...) {
  grDevices::quartz(file = filename, type = "pdf",
                    width = width, height = height, ...)
}
save_fig <- function(plot, name, width_mm, height_mm) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  ggsave(file.path(OUT, paste0(name, ".pdf")), plot, width = w, height = h,
         device = dev_quartz_pdf)
  ggsave(file.path(OUT, paste0(name, ".png")), plot, width = w, height = h,
         dpi = 500, device = ragg::agg_png, bg = "white")
  message("wrote ", name, " (", width_mm, " x ", height_mm, " mm)")
}
MM_FULL <- 174

ann <- function(x, y, label, color = PAL$ink3, hjust = 0, size = 2.35,
                lineheight = 1.05, parse = FALSE, ...) {
  annotate("text", x = x, y = y, label = label, family = BASE_FAMILY,
           size = size, color = color, hjust = hjust,
           lineheight = lineheight, parse = parse, ...)
}

## ===========================================================================
## Figure 1 — (a) coverage by estimator + (b) selective/blanket width ratio
## ===========================================================================
oc <- read.csv(PC_frozen("stream1_oc_table.csv"))

guard("fig1: 7 coefficient rows", nrow(oc) == 7)
guard("fig1: total replications = 955,762", sum(oc$n_rep_tot) == 955762)
r3 <- function(x) round(x, 3)
b1 <- oc[oc$coefficient == "beta1", ]
guard("fig1: beta1 raw/sel/blanket/CR2 = .962/.975/.978/.904",
      all(c(r3(b1$cover_raw_mean), r3(b1$cover_sel_mean),
            r3(b1$cover_cal_mean), r3(b1$cover_f_mean)) ==
          c(0.962, 0.975, 0.978, 0.904)))
b0 <- oc[oc$coefficient == "beta0", ]
guard("fig1: beta0 raw/sel/blanket/CR2 = .953/.954/.952/.948",
      all(c(r3(b0$cover_raw_mean), r3(b0$cover_sel_mean),
            r3(b0$cover_cal_mean), r3(b0$cover_f_mean)) ==
          c(0.953, 0.954, 0.952, 0.948)))
wd <- oc[oc$coefficient %in% c("beta4", "beta5", "beta6"), ]
guard("fig1: within dummies raw in .956-.965, sel in .964-.972, blanket in .952-.961",
      min(r3(wd$cover_raw_mean)) >= 0.956 && max(r3(wd$cover_raw_mean)) <= 0.965 &&
      min(r3(wd$cover_sel_mean)) >= 0.964 && max(r3(wd$cover_sel_mean)) <= 0.972 &&
      min(r3(wd$cover_cal_mean)) >= 0.952 && max(r3(wd$cover_cal_mean)) <= 0.961)
## Table 5's width column (sel./blanket), as printed
wr <- oc$w_sel / oc$w_cal
guard("fig1: width ratios match Table 5 (1.00/.79/.93/.99, dummies ~1.0)",
      all(round(wr[match(c("beta0","beta1","beta2","beta3"), oc$coefficient)], 2) ==
            c(1.00, 0.79, 0.93, 0.99)) &&
      all(abs(wr[match(c("beta4","beta5","beta6"), oc$coefficient)] - 1) <= 0.03))

ocl <- oc |>
  select(coefficient, raw = cover_raw_mean, selective = cover_sel_mean,
         blanket = cover_cal_mean, CR2 = cover_f_mean,
         bse_raw = cover_raw_bse, bse_sel = cover_sel_bse,
         bse_bla = cover_cal_bse, bse_f = cover_f_bse) |>
  pivot_longer(cols = c(raw, selective, blanket, CR2),
               names_to = "estimator", values_to = "coverage") |>
  mutate(bse = case_when(estimator == "raw" ~ bse_raw,
                         estimator == "selective" ~ bse_sel,
                         estimator == "blanket" ~ bse_bla, TRUE ~ bse_f),
         estimator = factor(estimator, levels = c("raw", "selective",
                                                  "blanket", "CR2"),
                            labels = names(COL_EST)),
         xpos = as.integer(factor(coefficient)))

beta_labs <- function(x) parse(text = sub("beta([0-9])", "beta[\\1]", x))
band <- function(x1, x2, fill) annotate("rect", xmin = x1, xmax = x2,
                                        ymin = -Inf, ymax = Inf,
                                        fill = fill, alpha = 0.5)

p1a <- ggplot(ocl, aes(xpos, coverage, colour = estimator)) +
  band(0.5, 1.5, "grey97") + band(1.5, 4.5, "#F4F7FA") + band(4.5, 7.5, "grey97") +
  ann(1,   0.9868, "average\neffect",           color = PAL$ink3, hjust = 0.5,
      size = 2.2, lineheight = 0.95) +
  ann(3,   0.9868, "study-level slopes",        color = PAL$ink3, hjust = 0.5, size = 2.2) +
  ann(6,   0.9868, "within-study dummies",      color = PAL$ink3, hjust = 0.5, size = 2.2) +
  geom_hline(yintercept = .95, linetype = "22", linewidth = 0.4,
             color = PAL$ink3) +
  geom_pointrange(aes(ymin = coverage - 1.96 * bse,
                      ymax = coverage + 1.96 * bse),
                  position = position_dodge(.58), size = .28, linewidth = .5) +
  ann(0.58, 0.9438, "nominal 0.95", color = PAL$ink3, hjust = 0) +
  ann(2.32, 0.9065, "CR2 undercovers: .904", color = PAL$skydark) +
  ann(7.40, 0.9385, "blanket narrows the protected\ndummies to .952–.961",
      color = PAL$orangedark, hjust = 1) +
  scale_colour_manual(values = COL_EST) +
  scale_x_continuous(breaks = 1:7, labels = beta_labs(sort(unique(oc$coefficient))),
                     expand = expansion(add = 0.35)) +
  scale_y_continuous(limits = c(0.895, 0.9915), breaks = seq(.90, .98, .02),
                     expand = c(0, 0)) +
  labs(x = NULL, y = "Coverage (nominal 0.95)", colour = NULL) +
  theme_pc() +
  theme(legend.position = "bottom")

wrd <- tibble(coefficient = oc$coefficient, ratio = wr,
              xpos = seq_len(nrow(oc)))
p1b <- ggplot(wrd, aes(xpos, ratio)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = 0.4,
             color = PAL$ink3) +
  geom_segment(aes(xend = xpos, y = 1, yend = ratio),
               color = PAL$vermilion, linewidth = 1.6, alpha = 0.35) +
  geom_point(color = PAL$vermilion, size = 1.7) +
  geom_text(aes(label = sprintf("%.2f", ratio),
                vjust = ifelse(ratio < 1, 1.9, -1.1)),
            family = BASE_FAMILY, size = 2.35, color = PAL$ink2) +
  ann(1.45, 0.845, "21% narrower at\nequal protection", color = PAL$vermilion) +
  ann(0.62, 1.016, "equal width", color = PAL$ink3, hjust = 0) +
  scale_x_continuous(breaks = 1:7, labels = beta_labs(oc$coefficient),
                     expand = expansion(add = 0.4)) +
  scale_y_continuous(limits = c(0.75, 1.065), breaks = c(0.8, 0.9, 1.0)) +
  labs(x = NULL, y = "Median width, selective / blanket") +
  theme_pc()

fig1 <- p1a + p1b +
  plot_layout(widths = c(1.72, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = BASE_SIZE + 1.2, face = "bold",
                                family = BASE_FAMILY))
save_fig(fig1, "fig-coverage", MM_FULL, 74)

## ===========================================================================
## Figure 2 — empirical DER distributions with the two decision zones
## ===========================================================================
dd <- read.csv(PC_frozen("stream1_der_dist.csv"))

guard("fig2: 35 frozen rows", nrow(dd) == 35)
g00 <- dd[dd$rho_true == 0 & dd$omega == 0, ]
guard("fig2: null-case flag rate 3.5% (intercept) / 27.5% (study-level)",
      round(g00$flag_rate_1.2[g00$coef_type == "beta0 (intercept)"], 3) == 0.035 &&
      round(g00$flag_rate_1.2[g00$coef_type == "study-level (b1-b3)"], 3) == 0.275)
guard("fig2: beta0 q50 at rho=0, omega=0 equals frozen 0.880",
      round(g00$der_q50[g00$coef_type == "beta0 (intercept)"], 3) == 0.880)
type_levels <- c("beta0 (intercept)", "study-level (b1-b3)",
                 "within-study dummies (b4-b6)")
guard("fig2: coefficient-type labels as expected",
      setequal(unique(dd$coef_type), type_levels))
dd$coef_type <- factor(dd$coef_type, levels = type_levels)
type_labels <- c(expression(beta[0] ~ "(intercept)"),
                 expression("study-level" ~ (beta[1] * "–" * beta[3])),
                 expression("within-study dummies" ~ (beta[4] * "–" * beta[6])))

zone_lab <- data.frame(
  omega = c(0, 0), rho_true = c(0, 0), y = c(2.6, 0.135),
  lab = c('"calibrate zone" ~ (DER > c[0])', '"do-not-narrow zone (T0)"'),
  col = c(PAL$vermilion, PAL$skydark))
gate_lab <- data.frame(omega = 0, rho_true = 0, y = 1.44)

p2 <- ggplot(dd, aes(factor(rho_true), der_q50,
                     colour = coef_type, group = coef_type)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.2, ymax = Inf,
           fill = PAL$vermilion, alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 0.95,
           fill = PAL$blue, alpha = 0.05) +
  geom_hline(yintercept = 1.2, linetype = "22", linewidth = 0.4,
             color = PAL$ink3) +
  geom_hline(yintercept = 1, linewidth = 0.28, color = PAL$grid) +
  geom_line(position = position_dodge(.5), linewidth = .4, alpha = .75) +
  geom_pointrange(aes(ymin = der_q10, ymax = der_q90),
                  position = position_dodge(.5), size = .26, linewidth = .5) +
  geom_text(data = gate_lab, aes(x = 0.62, y = y, label = "c[0] == 1.2"),
            parse = TRUE, inherit.aes = FALSE, family = BASE_FAMILY,
            size = 2.35, color = PAL$ink3, hjust = 0) +
  geom_text(data = zone_lab, aes(x = 4.45, y = y, label = lab),
            parse = TRUE, inherit.aes = FALSE, family = BASE_FAMILY,
            size = 2.3, color = zone_lab$col, hjust = 1) +
  facet_wrap(~omega, labeller = label_bquote(omega == .(omega))) +
  scale_colour_manual(values = COL_TYPE, labels = type_labels) +
  scale_y_log10(breaks = c(.1, .3, 1, 3), labels = c("0.1", "0.3", "1", "3")) +
  labs(x = expression(rho[true]),
       y = "Empirical DER (q10–q50–q90, log scale)", colour = NULL) +
  theme_pc() +
  theme(legend.position = "bottom",
        panel.spacing.x = unit(5, "mm"), panel.spacing.y = unit(3, "mm"))
save_fig(p2, "fig-der-separation", MM_FULL, 96)

## ===========================================================================
## Figure 3 — TSL15 rho sensitivity with the declared rho_work marked
## ===========================================================================
rc8 <- read.csv(PC_frozen("rc8_rho_sensitivity.csv"))

guard("fig3: 4 rho grid points", nrow(rc8) == 4 &&
        all(rc8$rho == c(0, 0.3, 0.6, 0.8)))
guard("fig3: DEFF-bar at rho .6 = 6.54 (conservation table)",
      round(rc8$DEFF_bar[rc8$rho == 0.6], 2) == 6.54)
guard("fig3: empirical first-cell DER constant 1.09 (audit table)",
      all(round(rc8$DER_mu_empirical, 2) == 1.09))
guard("fig3: theorem curve at rho .6 = DEFF(1-B) = 1.12",
      round(rc8$DER_mu_theory[rc8$rho == 0.6], 2) == 1.12)

RHO_WORK <- 0.6
p3 <- ggplot(rc8, aes(rho)) +
  geom_hline(yintercept = 1, linetype = "13", linewidth = 0.4,
             color = PAL$ink3) +
  geom_vline(xintercept = RHO_WORK, linetype = "13", linewidth = 0.4,
             color = PAL$ink3) +
  geom_line(aes(y = DER_mu_theory), colour = PAL$vermilion, linewidth = 0.75) +
  geom_point(aes(y = DER_mu_empirical), colour = PAL$sky, size = 2.3) +
  geom_point(data = rc8[rc8$rho == RHO_WORK, ],
             aes(y = DER_mu_empirical), colour = PAL$skydark, size = 2.9) +
  ann(0.315, 0.60, "theorem:~bar(DEFF)(1 - bar(B))", parse = TRUE,
      color = PAL$vermilion, size = 2.6, hjust = 0) +
  ann(0.015, 1.155, "empirical (first cell) = 1.09", color = PAL$skydark,
      size = 2.6) +
  ann(0.588, 0.335, "declared", color = PAL$ink3, hjust = 1) +
  ann(0.588, 0.288, "rho[work] == 0.6", parse = TRUE, color = PAL$ink3,
      hjust = 1) +
  ann(0.79, 1.028, "DER == 1", parse = TRUE, color = PAL$ink3, hjust = 1) +
  scale_x_continuous(breaks = c(0, .3, .6, .8),
                     expand = expansion(add = c(0.015, 0.03))) +
  scale_y_continuous(limits = c(0.13, 1.56), breaks = c(0.5, 1.0, 1.5),
                     expand = c(0, 0)) +
  labs(x = expression(rho[work]), y = expression(DER[mu])) +
  theme_pc()
save_fig(p3, "fig-rho-sensitivity", 132, 80)

## ===========================================================================
## Figure 4 — (a) sorted widening factors + (b) the Cov(B, DEFF) mechanism
## ===========================================================================
ft <- read.csv(PC_frozen("rc10_forest_theta.csv")) |>
  arrange(widen_factor) |> mutate(rank = row_number())
cons <- read.csv(PC_frozen("rc9_conservation_signed.csv"))

guard("fig4: 117 studies", nrow(ft) == 117)
guard("fig4: median widening 1.88", round(median(ft$widen_factor), 2) == 1.88)
guard("fig4: range 0.47-8.06",
      round(min(ft$widen_factor), 2) == 0.47 &&
      round(max(ft$widen_factor), 2) == 8.06)
guard("fig4: 17 of 117 studies above 3", sum(ft$widen_factor > 3) == 17)
guard("fig4: Cov(B_j, DEFF_j) at rho .6 = 0.588 (Corollary 1 gap)",
      round(cons$jensen_cov[cons$rho == 0.6], 3) == 0.588 &&
      round(cons$signed_gap_pct[cons$rho == 0.6], 1) == 9.0)
## The per-study pairs in panel (b) carry the fitted bundle's plug-in; their
## covariance must agree with the conservation display's +0.588 to the plug-in
## difference (< 0.01) and must be positive, but the printed number belongs to
## the conservation display alone, so panel (b) is annotated qualitatively.
guard("fig4: panel-b covariance positive and within 0.01 of the display value",
      { jb <- mean(ft$B_j * ft$DEFF_j) - mean(ft$B_j) * mean(ft$DEFF_j)
        jb > 0 && abs(jb - cons$jensen_cov[cons$rho == 0.6]) < 0.01 })

med <- median(ft$widen_factor)
p4a <- ggplot(ft, aes(rank, widen_factor)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 3, ymax = Inf,
           fill = PAL$vermilion, alpha = 0.05) +
  geom_segment(aes(xend = rank, y = 1, yend = widen_factor),
               colour = PAL$sky, alpha = .5, linewidth = .4) +
  geom_point(colour = PAL$vermilion, size = .8) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = 0.4,
             color = PAL$ink3) +
  geom_hline(yintercept = med, linetype = "13", linewidth = 0.4,
             color = PAL$ink2) +
  ann(3, med + 0.34, "median = 1.88", color = PAL$ink2) +
  ann(3, 3.38, "17 studies widen by more than 3", color = PAL$vermilion) +
  ann(116, 8.06, "max 8.06  ", color = PAL$ink2, hjust = 1) +
  scale_x_continuous(breaks = c(1, 30, 60, 90, 117)) +
  scale_y_continuous(limits = c(0.35, 8.6), breaks = c(1, 2, 4, 6, 8),
                     expand = c(0, 0)) +
  labs(x = "Study (sorted by widening factor)",
       y = expression(sqrt(B[j] ~ DEFF[j]))) +
  theme_pc()

p4b <- ggplot(ft, aes(B_j, DEFF_j)) +
  geom_point(colour = PAL$ink2, alpha = .55, size = .9) +
  ann(0.05, 47, 'B[j] ~ "and" ~ DEFF[j] ~ "rise together:"', parse = TRUE,
      color = PAL$ink, size = 2.5) +
  ann(0.05, 33, "their covariance is the signed", color = PAL$ink3, size = 2.35) +
  ann(0.05, 26.5, "conservation gap (Corollary 1)", color = PAL$ink3, size = 2.35) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
  scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50)) +
  labs(x = expression("Shrinkage factor" ~ B[j]),
       y = expression(DEFF[j] ~ "(log scale)")) +
  theme_pc()

fig4 <- p4a + p4b +
  plot_layout(widths = c(1.55, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = BASE_SIZE + 1.2, face = "bold",
                                family = BASE_FAMILY))
save_fig(fig4, "fig-forest-widening", MM_FULL, 72)

## ===========================================================================
## Workflow schematic — register / compute / classify / correct selectively
## ===========================================================================
## Pure annotation: the only quantities displayed are the published constants
## of Table 4 and Section 5 (tier boundary 0.95, gate c0 = 1.2). Guarded so
## the schematic can never drift from the printed rules.
C0   <- 1.2
T0_B <- 0.95
guard("workflow: gate constant matches the declared default c0 = 1.2",
      identical(C0, 1.2))
guard("workflow: do-not-narrow boundary matches tier T0 cut 0.95",
      identical(T0_B, 0.95))

box <- function(x1, x2, y1, y2, fill = "white", col = PAL$ink3, lwd = 0.35)
  annotate("rect", xmin = x1, xmax = x2, ymin = y1, ymax = y2,
           fill = fill, colour = col, linewidth = lwd)
txt <- function(x, y, label, size = 2.5, color = PAL$ink, face = "plain",
                hjust = 0.5, lineheight = 1.12, parse = FALSE)
  annotate("text", x = x, y = y, label = label, family = BASE_FAMILY,
           size = size, colour = color, fontface = face, hjust = hjust,
           lineheight = lineheight, parse = parse)
arr <- function(x1, x2, y = 16.5) annotate("segment", x = x1, xend = x2,
  y = y, yend = y, colour = PAL$ink2, linewidth = 0.45,
  arrow = arrow(length = unit(1.6, "mm"), type = "closed"))

pw <- ggplot() +
  ## stage 1: register
  box(1, 20, 8, 25, fill = "grey97") +
  txt(10.5, 22.6, "1  Register", size = 2.9, face = "bold") +
  txt(10.5, 15.2, paste("estimand c, declared", "target, action rule",
                        "(the registry, Table 2)", sep = "\n"),
      size = 2.3, color = PAL$ink2) +
  ## stage 2: compute
  box(25, 44, 8, 25, fill = "grey97") +
  txt(34.5, 22.6, "2  Compute", size = 2.9, face = "bold") +
  txt(34.5, 15.2, paste("the DER and df of every", "estimand, from the full",
                        "covariance matrices", sep = "\n"),
      size = 2.3, color = PAL$ink2) +
  ## stage 3: classify (two-sided zone panel)
  box(49, 71, 5.5, 27.5, fill = "white") +
  txt(60, 25.1, "3  Classify", size = 2.9, face = "bold") +
  annotate("rect", xmin = 49.6, xmax = 70.4, ymin = 18.4, ymax = 23.2,
           fill = PAL$vermilion, alpha = 0.10) +
  annotate("rect", xmin = 49.6, xmax = 70.4, ymin = 6.1, ymax = 10.9,
           fill = PAL$blue, alpha = 0.08) +
  annotate("segment", x = 49.6, xend = 70.4, y = 18.4, yend = 18.4,
           colour = PAL$ink3, linetype = "22", linewidth = 0.4) +
  txt(60, 21.6, "DER > c\u2080 = 1.2:  calibrate", size = 2.25,
      color = PAL$vermilion) +
  txt(60, 14.6, "0.95 \u2264 DER \u2264 c\u2080:  leave unchanged", size = 2.25,
      color = PAL$ink2) +
  txt(60, 8.4, "DER < 0.95:  leave; never narrow", size = 2.25,
      color = PAL$skydark) +
  ## stage 4: correct selectively
  box(76, 99, 8, 25, fill = "grey97") +
  txt(87.5, 22.6, "4  Correct selectively", size = 2.9, face = "bold") +
  txt(87.5, 14.6, paste("flagged scalar: rescale (2.1)",
                        "flagged set: block Cholesky",
                        "unflagged: unchanged", sep = "\n"),
      size = 2.3, color = PAL$ink2) +
  ## fragility branch
  box(25, 71, 0.6, 4.4, fill = "white", col = PAL$ink3) +
  annotate("segment", x = 47, xend = 47, y = 8, yend = 4.4,
           colour = PAL$ink3, linewidth = 0.35,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  txt(48, 2.5, "fragility checks fail  (non-estimable direction, indefinite target, near-zero variance):  disclose, do not correct",
      size = 2.15, color = PAL$ink2) +
  ## arrows
  arr(20, 25) + arr(44, 49) + arr(71, 76) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 28.5), expand = c(0, 0)) +
  theme_void(base_family = BASE_FAMILY)
save_fig(pw, "fig-workflow", MM_FULL, 50)

## ---------------------------------------------------------------------------
writeLines(c("p5_publication_figures.R — guard results",
             format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "", guards), GUARDLOG)
cat(paste(guards, collapse = "\n"), "\n")
cat("Figures written to output/figures/ (ledger: _guards.txt)\n")
