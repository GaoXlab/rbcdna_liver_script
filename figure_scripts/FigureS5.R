args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
  library(dplyr)
})

source("./figure_scripts/function.r")
source("./figure_scripts/plot_function.r")
load("./Figures/clinical_predictions.RData")

d <- sampleinfo
d$Group <- factor(d$Label, levels = c("Non-HCC", "HCC"), labels = c("Non-HCC", "HCC"))
d$source_key <- factor(d$Cohort, levels = c("Discovery", "Test", "Independent external test"),
  labels = c("Discovery", "Test", "Independent\nexternal test"))
color_mapping <- setNames(unname(label_colors), c("Non-HCC", "HCC"))
marker_settings <- data.frame(variable = c("AFP", "ALB", "TBIL"), cutoff = c(20, 35, 34),
  unit = c("ng/mL", "g/L", "µmol/L"))

theme_sig2 <- theme_classic() + theme(
  legend.position = "none",
  axis.text = element_text(color = "black", size = 6),
  axis.title = element_text(color = "black", size = 8),
  strip.text = element_text(color = "black", size = 5.5), strip.clip = "off",
  axis.line = element_line(color = "black", linewidth = 0.3),
  axis.ticks = element_line(color = "black", linewidth = 0.3),
  strip.background = element_blank(),
  plot.margin = margin(5, 5, 5, 5))

threshold <- outer_thresholds[match(primary_specificity, outer_thresholds$target_specificity), , drop = FALSE]
stopifnot(nrow(threshold) == 1L, is.finite(threshold$Cutoff))
d$rbcDNA_positive <- d$final_prob >= threshold$Cutoff
performance_scale <- scale_y_continuous(labels = scales::label_number(scale = 100, accuracy = 1),
  breaks = seq(0, 1, 0.25))
performance_theme <- theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6),
  strip.text = element_text(size = 5.5), strip.clip = "off", panel.spacing.x = grid::unit(0.5, "mm"))
marker_plots <- performance_plots <- performance_summaries <- score_plots <- list()
for (i in seq_len(nrow(marker_settings))) {
  v <- marker_settings$variable[i]
  cutoff <- marker_settings$cutoff[i]
  unit <- marker_settings$unit[i]
  df <- d
  df$Value <- df[[v]]
  positive <- if (v == "AFP") afp_positive(df, cutoff) else df$Value >= cutoff
  if (v == "AFP") df$Value[df$AFP_censor != "exact"] <- NA_real_
  df <- df[is.finite(df$Value) & df$Value > 0, ]
  df$LogVal <- log(df$Value)

  p_marker <- ggplot(df, aes(x = Group, y = LogVal)) +
    geom_hline(yintercept = log(cutoff), color = "red4", linetype = "dashed", linewidth = 0.2) +
    geom_boxplot(aes(fill = Group), outlier.colour = NA, position = position_dodge(width = 0.75)) +
    geom_jitter(shape = 16, position = position_jitter(0.2, height = 0, seed = 1234), size = 0.3, color = "black") +
    scale_fill_manual(values = color_mapping) + facet_grid(. ~ source_key) +
    theme_sig2 + labs(x = "", y = paste0("Log-transformed ", v, " (", unit, ")")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.spacing = grid::unit(0.1, "lines")) +
    stat_compare_means(aes(label = paste0(after_stat(method), ",\n", after_stat(p.signif))),
      method = "wilcox.test", label.x.npc = "center", label.y = Inf, size = 6 / .pt, hjust = 0.5, vjust = 1.1)

  marker_plots[[v]] <- p_marker
  if (v == "AFP") {
    d$MarkerGroup <- factor(positive, levels = c(FALSE, TRUE), labels = paste0(c("<", "≥"), cutoff))
    ss <- rbind(
      summarise_detection(d, d$rbcDNA_positive, strata = "MarkerGroup", target_class = 0),
      summarise_detection(d, d$rbcDNA_positive, strata = "MarkerGroup", target_class = 1))
    shown <- ss[ss$Stratum != "Total" & ss$N > 0 & is.finite(ss$Rate), ]
    shown$Population <- factor(ifelse(shown$metric == "Specificity", "Non-HCC", "HCC"),
      levels = c("Non-HCC", "HCC"))
    shown$LabelY <- 0.08
    p_performance <- plot_detection(shown, ylab = "Performance (%)", xlab = paste0(v, " (", unit, ")")) +
      facet_grid(cols = vars(Population), labeller = labeller(Population = c(
        `Non-HCC` = "Non-HCC, specificity", HCC = "HCC, sensitivity"))) +
      scale_x_discrete(expand = expansion(add = 0.5)) + performance_scale + performance_theme
    p_performance$layers[[3]]$position <- position_dodge(1)
    p_performance$layers[[3]]$aes_params$size <- 1.5
    performance_plots[[v]] <- p_performance
    performance_summaries[[v]] <- shown
  } else {
    score_idx <- !is.na(positive) & is.finite(d$final_prob)
    score_df <- d[score_idx, ]
    score_df$MarkerGroup <- factor(positive[score_idx], levels = c(FALSE, TRUE),
      labels = paste(c("<", "≥"), cutoff, unit))
    score_stats <- score_df %>% group_by(source_key, Group) %>%
      filter(n_distinct(MarkerGroup) == 2) %>% ungroup()
    p_score <- ggplot(score_df, aes(x = MarkerGroup, y = final_prob)) +
      geom_boxplot(aes(fill = Group), outlier.colour = NA, width = 0.5) +
      geom_jitter(shape = 16, position = position_jitter(0.2, height = 0, seed = 1234), size = 0.3, color = "darkgrey") +
      stat_compare_means(data = score_stats,
        aes(label = paste0(after_stat(method), ", ", after_stat(p.signif))),
        method = "wilcox.test", label.x.npc = "center", label.y = 1.08,
        size = 6 / .pt, hjust = 0.5, vjust = 0) +
      facet_grid(source_key ~ Group) + theme_sig2 +
      scale_fill_manual(values = color_mapping) +
      labs(x = paste0(v, " (", unit, ")"), y = "rbcDNA predictive scores") +
      scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.spacing = grid::unit(0.1, "lines"))
    score_plots[[v]] <- p_score
  }
}

afp_positive_20 <- afp_positive(d, 20)
pivka <- parse_measurement(d[["PIVKA-II"]])
pivka_positive_40 <- measurement_positive(pivka$bound, pivka$censor, 40)
paired_idx <- d$Target == 1 & !is.na(afp_positive_20) & !is.na(pivka_positive_40) & is.finite(d$final_prob)
paired <- d[paired_idx, ]
paired$MarkerStatus <- factor(afp_positive_20[paired_idx] | pivka_positive_40[paired_idx],
  levels = c(FALSE, TRUE), labels = c("Both markers\nnegative", "At least one\nmarker positive"))
double_summary <- summarise_detection(paired, paired$rbcDNA_positive, strata = "MarkerStatus", target_class = 1)
double_shown <- double_summary[double_summary$Stratum != "Total" & double_summary$N > 0, ]
double_shown$LabelY <- 0.02
p_double <- plot_detection(double_shown, ylab = "Sensitivity (%)", xlab = "") +
  performance_scale + performance_theme +
  labs(title = "Double-negative HCC (AFP/PIVKA-II both measured)") +
  theme(plot.title = element_text(size = 6, hjust = 0.5), plot.caption = element_text(size = 6, hjust = 0))
ab_plots <- align_plots(marker_plots$AFP, performance_plots$AFP, p_double, align = "h", axis = "tb")
panel_ab <- plot_grid(plotlist = ab_plots, ncol = 3, rel_widths = c(0.6, 0.8, 0.8),
  labels = c("A", "", "B"), label_size = 12)
cd_plots <- align_plots(marker_plots$ALB, score_plots$ALB,
  marker_plots$TBIL, score_plots$TBIL, align = "h", axis = "tb")
panel_cd <- plot_grid(plotlist = cd_plots, ncol = 4, rel_widths = c(0.6, 0.8, 0.6, 0.8),
  labels = c("C", "", "D", ""), label_size = 12)
cohort_legend <- cowplot::get_plot_component(performance_plots$AFP +
  theme(legend.position = "bottom", legend.text = element_text(size = 6)), "guide-box-bottom")

g <- plot_grid(panel_ab, panel_cd, cohort_legend, ncol = 1, rel_heights = c(1, 1.2, 0.12))
ggsave(file.path(pdf_dir, "FigureS5.pdf"), plot = g, width = 8, height = 5.5)
