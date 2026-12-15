## =====================================================================
## make_figures.R
## Draws the simulation figures of the manuscript from the replicates that the
## scripts in simulation/ leave in memory (replicates_A, replicates_B,
## replicates_C, replicates_D). The replicates are not written to disk, so the
## scenarios and this script run in one R session.
##
##   Main text        figure1_scenarioA.png   continuous outcome: bias and coverage
##                    figure2_scenarioB.png   patient overlap unrelated to the patient
##                    figure3_scenarioC.png   informative overlap: bias by odds ratio
##                    figure4_scenarioD.png   binary outcome: bias and coverage
##   Supplement       figureS1_scenarioA.png  standard errors that leave out a part of the variance
##                    figureS2_scenarioB.png  overlap unrelated to the patient: mean SE over empirical SD
##                    figureS3_scenarioC.png  informative overlap: coverage by odds ratio
##
## Box plots show the quartiles, whiskers (most extreme values within 1.5
## interquartile ranges of the box) and the values beyond the whiskers of the
## estimates that converged; the white circle is the median.
##
## Run from the repository root:  Rscript run_all.R
##   (or, in an R session, after the four scenario scripts:  source("figures/make_figures.R"))
## =====================================================================
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
if (!file.exists(file.path("R", "load_all.R"))) stop("Run from the repository root.")
source(file.path("R", "load_all.R"))
OUT <- "figures"
dir.create(OUT, showWarnings = FALSE)
local({
  need <- paste0("replicates_", c("A", "B", "C", "D"))
  gone <- need[!vapply(need, exists, logical(1), envir = globalenv())]
  if (length(gone)) stop("not in memory: ", paste(gone, collapse = ", "), ". The figures are drawn ",
                         "from the replicates of the four scenarios, which are not written to disk: ",
                         "run the scenarios and the figures in one R session (Rscript run_all.R).")
})
## Performance table and box plot summaries of one scenario, from its replicates
tables_of <- function(raw, group_vars) {
  b <- summarise_boxplot(raw, group_vars)
  if (is.null(b$outliers)) b$outliers <- cbind(b$box[0, group_vars, drop = FALSE], deviation = numeric(0))
  list(summary = summarise_performance(raw, group_vars), box = b$box, outliers = b$outliers)
}

## ---- colours: one per analysis, the same in every figure ----------------------
COL_FED      <- "#2FA84F"   # federated (proposed estimator)
COL_FED_RAND <- "#5CD1B3"   # federated, random site order
COL_POOLED   <- "#FF8C1A"   # pooled
COL_WEIGHTED <- "#FFD23F"   # pooled, linked, patient-level weighted
COL_ONE_PAIR <- "#8CCB5E"   # Figure 1: one pair per patient
COL_REPEATED <- "#1B7837"   # Figure 1: one to five pairs per patient
COL_NO_PROP  <- "#5DA9E9"   # Figure S1: no propagation of outcome-model uncertainty
COL_NO_CLUST <- "#B28DFF"   # Figure S1: no clustering on patient

## ---- look of the figures --------------------------------------------------------
## Figure 1 uses a slightly different look (lighter fill, darker outline, grey strips).
LOOK_DEFAULT <- list(fill_alpha = 0.88, bar_alpha = 0.95, outline = 0.82,  strip = "#F8F8F8")
LOOK_FIGURE1 <- list(fill_alpha = 0.65, bar_alpha = 0.75, outline = 0.715, strip = "#F0F0F0")
LOOK <- LOOK_DEFAULT

theme_fig <- function(legend_size = 11) {
  theme_bw(base_size = 9) +
    theme(strip.background = element_rect(fill = LOOK$strip, colour = "grey65", linewidth = 0.4),
          axis.ticks = element_line(colour = "grey60", linewidth = 0.35),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey60", linewidth = 0.4),
          panel.spacing = unit(0.6, "lines"), legend.position = "top",
          axis.title = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 10, colour = "black"),
          strip.text = element_text(size = 10.5, face = "bold", colour = "black"),
          legend.text = element_text(size = legend_size), legend.title = element_blank(),
          legend.key.size = unit(0.5, "cm"), plot.margin = margin(5, 7, 5, 7))
}
no_legend <- theme(legend.position = "none")
EFFECT     <- c(TE = "Total effect", NDE = "Natural direct effect", NIE = "Natural indirect effect")
effect_label <- function(x) factor(EFFECT[as.character(x)], levels = EFFECT)
darker <- function(cols) setNames(grDevices::rgb(t(grDevices::col2rgb(cols)) * LOOK$outline,
                                                 maxColorValue = 255), names(cols))

## Box plots of estimate minus true value from the box plot summaries.
##   box       one row per box (whisker_low, q25, median, q75, whisker_high)
##   outliers  one row per value beyond a whisker (deviation)
##   x, g      names of the columns on the x axis and of the groups (colours)
box_layers <- function(box, outliers, x, g, cols, dodge = 0.8, line = 0.3) {
  dg <- position_dodge(width = dodge)
  ## one empty row per box, so that the points are dodged like the boxes
  keep  <- setdiff(names(box), c("n", "whisker_low", "q25", "median", "q75", "whisker_high", "n_outliers"))
  empty <- cbind(box[, keep, drop = FALSE], deviation = NA_real_)
  pts   <- rbind(empty, outliers[, names(empty), drop = FALSE])
  list(geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey30"),
       geom_point(data = pts, aes(.data[[x]], deviation, colour = .data[[g]], group = .data[[g]]),
                  position = dg, shape = 19, size = 0.25, stroke = 0.5, alpha = 0.4, na.rm = TRUE,
                  show.legend = FALSE,
                  inherit.aes = FALSE),
       geom_boxplot(data = box, aes(.data[[x]], ymin = whisker_low, lower = q25, middle = median,
                                    upper = q75, ymax = whisker_high, fill = .data[[g]],
                                    colour = .data[[g]]),
                    stat = "identity", position = dg, width = 0.85 * dodge, alpha = LOOK$fill_alpha,
                    linewidth = line, inherit.aes = FALSE),
       geom_point(data = box, aes(.data[[x]], median, group = .data[[g]], fill = .data[[g]]),
                  position = dg, shape = 21, size = 0.9, stroke = 0.3, fill = "white",
                  colour = "black", inherit.aes = FALSE),
       scale_fill_manual(values = cols), scale_colour_manual(values = darker(cols), guide = "none"))
}
box_plot <- function(box, outliers, x, g, cols, ylab, ...) {
  ggplot() + box_layers(box, outliers, x, g, cols, ...) + labs(x = NULL, y = ylab)
}

## Bars from zero with a dashed reference line; error bars are the Wilson 95%
## interval of the coverage (columns coverage_lo, coverage_hi)
bar_plot <- function(d, y, x, g, cols, xlab, ylab, ref, ymax, breaks, dodge = 0.8, interval = TRUE) {
  dg <- position_dodge(width = dodge)
  p <- ggplot(d, aes(.data[[x]], .data[[y]], fill = .data[[g]])) +
    geom_col(aes(colour = .data[[g]]), position = dg, width = 0.9 * dodge, alpha = LOOK$bar_alpha,
             linewidth = 0.3)
  if (interval) {
    p <- p + geom_errorbar(aes(ymin = coverage_lo, ymax = coverage_hi, group = .data[[g]]),
                           position = dg, width = 0.18, linewidth = 0.4, colour = "black")
  }
  p + geom_hline(yintercept = ref, linetype = "dashed", linewidth = 0.45, colour = "grey15") +
    scale_fill_manual(values = cols) + scale_colour_manual(values = darker(cols), guide = "none") +
    scale_y_continuous(limits = c(0, ymax), breaks = breaks, expand = expansion(mult = c(0, 0.01))) +
    labs(x = xlab, y = ylab)
}
coverage_bars <- function(d, x, g, cols, xlab, dodge = 0.8, interval = TRUE) {
  bar_plot(d, "coverage", x, g, cols, xlab, "Coverage of 95% CI", 0.95, 1.03,
           c(0, 0.25, 0.5, 0.75, 0.95), dodge, interval)
}

## Save one plot, or two plots stacked as panels a and b with aligned axes
panel_tag <- function(p, letter) {
  p + labs(tag = letter) + theme(plot.tag = element_text(face = "bold", size = 13),
                                 plot.tag.position = c(0.006, 0.985))
}
save_figure <- function(name, height, top, bottom = NULL, heights = c(1, 1)) {
  path <- file.path(OUT, name)
  if (!is.null(bottom)) {
    ## the two panels are laid out on a PDF device that writes no file, then drawn
    ## on the PNG device (the published figures were made this way)
    pdf(NULL)
    grobs <- lapply(list(panel_tag(top, "a"), panel_tag(bottom, "b")), ggplotGrob)
    w <- do.call(unit.pmax, lapply(grobs, function(x) x$widths))
    for (i in 1:2) grobs[[i]]$widths <- w
    dev.off()
  }
  png(path, width = 7.2, height = height, units = "in", res = 400)
  if (is.null(bottom)) {
    print(top)
  } else {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(heights, "null"))))
    for (i in 1:2) { pushViewport(viewport(layout.pos.row = i)); grid.draw(grobs[[i]]); popViewport() }
  }
  dev.off()
  cat("wrote", path, "\n")
}
Y_EFFECT <- "Estimate − true effect"

## ================= Scenario A: continuous outcome ================================
tabA <- tables_of(replicates_A, c("pairs", "K", "method", "effect"))
sumA <- tabA$summary; boxA <- tabA$box; outA <- tabA$outliers
PAIRS <- c(single = "One pair per patient", repeated = "1 to 5 pairs per patient")
prepA <- function(d) {
  d <- d[d$method == "Federated", ]
  d$effect <- effect_label(d$effect); d$K <- factor(d$K); d$pairs_label <- factor(PAIRS[d$pairs], PAIRS)
  d
}

## Figure 1: federated estimator, by number of pairs per patient
LOOK <- LOOK_FIGURE1
colP <- setNames(c(COL_ONE_PAIR, COL_REPEATED), PAIRS)
p_bias <- box_plot(prepA(boxA), prepA(outA), "K", "pairs_label", colP, Y_EFFECT, line = 0.35) +
  facet_wrap(~ effect) + theme_fig()
p_cov  <- coverage_bars(prepA(sumA), "K", "pairs_label", colP, "Number of sites (K)", interval = FALSE) +
  facet_wrap(~ effect) + theme_fig() + no_legend
save_figure("figure1_scenarioA.png", 5.5, p_bias, p_cov, c(1.2, 1))
LOOK <- LOOK_DEFAULT

## Figure S1: one federated estimate with three standard errors (the variant that
## leaves out both parts is in the summary table but not drawn)
VARIANTS <- c("Federated" = "Stacked, clustered on patient (proposed)",
              "Federated, SE without propagation" = "No propagation of outcome-model uncertainty",
              "Federated, SE without patient clustering" = "No clustering on patient")
colV   <- setNames(c(COL_FED, COL_NO_PROP, COL_NO_CLUST), VARIANTS)
PAIRS2 <- c(single = "One pair\nper patient", repeated = "1 to 5 pairs\nper patient")
s <- sumA[sumA$method %in% names(VARIANTS), ]
s$variance <- factor(VARIANTS[s$method], VARIANTS); s$effect <- effect_label(s$effect)
s$pairs_label <- factor(PAIRS2[s$pairs], PAIRS2); s$K <- factor(s$K)
p_se  <- bar_plot(s, "se_over_sd", "K", "variance", colV, NULL, "Mean SE / Empirical SD", 1, 1.2,
                  c(0, 0.25, 0.5, 0.75, 1), 0.84, interval = FALSE) +
  facet_grid(pairs_label ~ effect) + theme_fig() + guides(fill = guide_legend(nrow = 2))
p_cov <- coverage_bars(s, "K", "variance", colV, "Number of sites (K)", 0.84) +
  facet_grid(pairs_label ~ effect) + theme_fig() + no_legend
save_figure("figureS1_scenarioA.png", 7.6, p_se, p_cov, c(1.16, 1))

## ================= Scenarios B and C: cross-site patient overlap =================
OVERLAP <- c("Federated, unlinked" = "Federated, unlinked", "Pooled, linked" = "Pooled, linked",
             "Pooled, linked, patient-weighted" = "Pooled, linked (patient-level weighted)")
colO  <- setNames(c(COL_FED, COL_POOLED, COL_WEIGHTED), OVERLAP)
X_OVERLAP <- "Patients attending more than one site (%)"
prepO <- function(d, methods = names(OVERLAP)) {
  d <- d[d$method %in% methods, ]
  d$effect <- effect_label(d$effect)
  d$method <- factor(OVERLAP[d$method], OVERLAP[methods])
  d
}
tabB <- tables_of(replicates_B, c("setting", "overlap", "method", "effect"))
sumB <- tabB$summary; boxB <- tabB$box; outB <- tabB$outliers
percent <- function(d) { d$percent <- 100 * d$overlap; d$overlap_label <- factor(d$percent); d }

## Figure 2: overlap unrelated to the patient
two <- names(OVERLAP)[1:2]
rnd <- function(d) percent(prepO(d[d$setting == "random", ], two))
p_bias <- box_plot(rnd(boxB), rnd(outB), "overlap_label", "method", colO[1:2], Y_EFFECT) +
  facet_wrap(~ effect) + theme_fig()
p_cov  <- coverage_bars(rnd(sumB), "overlap_label", "method", colO[1:2], X_OVERLAP, 0.78) +
  facet_wrap(~ effect) + theme_fig() + no_legend
save_figure("figure2_scenarioB.png", 5.8, p_bias, p_cov, c(1.15, 1))

## Figure S2: mean standard error relative to the empirical SD, overlap unrelated to the patient
s <- rnd(sumB)
p <- ggplot(s, aes(percent, se_over_sd, colour = method, shape = method)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4, colour = "grey30") +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
  scale_colour_manual(values = colO[1:2]) +
  scale_shape_manual(values = setNames(c(17, 15), OVERLAP[1:2])) +
  facet_wrap(~ effect) + scale_x_continuous(breaks = c(10, 20, 30, 40)) +
  scale_y_continuous(limits = c(0.6, 1.15), breaks = seq(0.6, 1.1, 0.1)) +
  labs(x = X_OVERLAP, y = "Mean SE / Empirical SD") + theme_fig()
save_figure("figureS2_scenarioB.png", 3.1, p)

## Figure 3: bias by strength of the dependence at 20% overlap (odds ratios 1 and 3
## come from scenario B; see simulation/scenarioC_informative_overlap.R). The
## figures show the odds ratios 1, 2 and 3; the odds ratio 1.5 is an additional
## setting that is reported in results/scenarioC_summary.csv only.
ODDS_SHOWN <- c(1, 2, 3)
if (!all(ODDS_SHOWN %in% replicates_C$odds_ratio)) {
  stop("replicates_C does not hold the odds ratios 1, 2 and 3: ",
       "run scenario B and then scenario C in the same R session.")
}
tabC <- tables_of(replicates_C[replicates_C$odds_ratio %in% ODDS_SHOWN, ],
                  c("setting", "odds_ratio", "overlap", "method", "effect"))
sumC <- tabC$summary; boxC <- tabC$box; outC <- tabC$outliers
ODDS <- c("1" = "1\n(random)", "2" = "2", "3" = "3")
SELECTION <- c(mediator = "Selection on\nmediator", outcome = "Selection on\noutcome")
prepC <- function(d) {
  d <- prepO(d)
  d$odds_label <- factor(ODDS[as.character(d$odds_ratio)], ODDS)
  d$selection  <- factor(SELECTION[d$setting], SELECTION)
  d
}
p <- box_plot(prepC(boxC), prepC(outC), "odds_label", "method", colO, Y_EFFECT, dodge = 0.82, line = 0.28) +
  facet_grid(selection ~ effect) +
  labs(x = "Odds ratio of multi-site attendance (per SD)") + theme_fig(10.5)
save_figure("figure3_scenarioC.png", 5.2, p)

## Figure S3: coverage by strength of the dependence (the settings and analyses of Figure 3)
p <- coverage_bars(prepC(sumC), "odds_label", "method", colO,
                   "Odds ratio of multi-site attendance (per SD)", 0.84) +
  facet_grid(selection ~ effect) + theme_fig(10.5)
save_figure("figureS3_scenarioC.png", 4.8, p)

## ================= Scenario D: binary outcome ====================================
BINARY <- c("Pooled", "Federated, largest to smallest site", "Federated, random site order")
colD   <- setNames(c(COL_POOLED, COL_FED, COL_FED_RAND), BINARY)
prepD  <- function(d) {
  d <- d[d$method %in% BINARY, ]
  d$effect <- effect_label(d$effect); d$K <- factor(d$K); d$method <- factor(d$method, BINARY)
  d
}
tabD <- tables_of(replicates_D, c("event_rate", "K", "method", "effect"))
sumD <- tabD$summary; boxD <- tabD$box; outD <- tabD$outliers

## Figure 4: the random site order is summarized over the fits that converged
p_bias <- box_plot(prepD(boxD), prepD(outD), "K", "method", colD,
                   "Estimate − true log odds ratio", line = 0.35) +
  facet_wrap(~ effect, scales = "free_y") + theme_fig(10.5)
p_cov  <- coverage_bars(prepD(sumD), "K", "method", colD, "Number of sites (K)", 0.85) +
  facet_wrap(~ effect) + theme_fig(10.5) + no_legend
save_figure("figure4_scenarioD.png", 5.8, p_bias, p_cov, c(1.25, 1))
