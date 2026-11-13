args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])


suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})
source("./figure_scripts/function.r")
source("./figure_scripts/plot_function.r")
load("./Figures/clinical_predictions.RData")

d <- sampleinfo
d$Label <- factor(d$Label, levels = c("Non-HCC", "HCC"))
d$Gender <- factor(ifelse(is.na(d$Gender), "Unknown", d$Gender), levels = c("Female", "Male", "Unknown"))
d$Alcohol <- factor(d$Alcohol, levels = c("Current/Former", "Never", "Unknown"))

## Clinical subgroups
d$HBV <- factor(d$HBV, levels = c("Positive", "Negative", "Unknown"))
d$DiameterGroup <- factor(ifelse(d$tumorsize_group %in% c("<3cm", "3-5cm", ">=5cm"),
  d$tumorsize_group, "Unknown"), levels = c("<3cm", "3-5cm", ">=5cm", "Unknown"))
# All clinical panels use the Discovery outer1000d evaluation cutoff.
threshold <- outer_thresholds[match(primary_specificity, outer_thresholds$target_specificity), , drop = FALSE]
cutoff <- threshold$Cutoff
stopifnot(length(cutoff) == 1L, is.finite(cutoff))
d$rbcDNA_positive <- d$final_prob >= cutoff
clinical_plots <- list()

for (v in c("HBV", "DiameterGroup")) {
  ss <- summarise_detection(d, positive = d$rbcDNA_positive, strata = v, target_class = 1)
  if (v == "HBV") {
    ss <- rbind(summarise_detection(d, positive = d$rbcDNA_positive, strata = v, target_class = 0), ss)
    ss <- ss[as.character(ss$Group) != "Total", , drop = FALSE]
    ss$Population <- factor(ifelse(ss$metric == "Specificity", "Non-HCC", "HCC"), levels = c("Non-HCC", "HCC"))
    ss$Group <- factor(as.character(ss$Group), levels = levels(d[[v]]))
  }
  shown <- ss[!is.na(ss$Stratum) & !ss$Stratum %in%
    if (v == "HBV") "Total" else c("Unknown", "Total"), , drop = FALSE]
  if (v == "HBV") {
    shown <- shown[shown$N > 0 & is.finite(shown$Rate), , drop = FALSE]
  }
  shown$Label <- sprintf("%d%%", round(100 * shown$rate))
  shown$LabelY <- 1.07
  clinical_plots[[v]] <- plot_detection(shown,
    ylab = if (v == "HBV") "Performance (%)" else "Sensitivity (%)",
    xlab = c(HBV = "HBV infection", DiameterGroup = "Average lesion size")[[v]])
  clinical_plots[[v]] <- clinical_plots[[v]] +
    geom_text(aes(y = -0.06, label = paste0(detected, "/", n)),
      position = position_dodge(1), size = 1.5) +
    coord_cartesian(ylim = c(-0.12, 1.12), clip = "off")
  clinical_plots[[v]]$layers[[3]]$aes_params$size <- 1.5
  if (v == "HBV") {
    clinical_plots[[v]] <- clinical_plots[[v]] +
      facet_grid(cols = vars(Population), labeller = labeller(Population = c(
        `Non-HCC` = "Non-HCC, specificity", HCC = "HCC, sensitivity"))) +
      theme(panel.spacing.x = grid::unit(0.5, "mm"), axis.title.y = element_text(size = 7),
        strip.text = element_text(size = 6), axis.text.x = element_text(size = 6, angle = 35, hjust = 1))
  }
}
p_hbv <- clinical_plots$HBV
p_gender <- plot_score_box(d, x = "Gender", color = "Cohort", facet = "Label", xlab = "Sex") +
  facet_grid(cols = vars(Label), labeller = labeller(Label = label_labels)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + coord_cartesian(ylim = c(0, 1.12)) +
  theme(legend.position = "none", panel.spacing.x = grid::unit(0.5, "mm"),
        axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5))
p_alcohol <- plot_score_box(d, x = "Alcohol", color = "Cohort", facet = "Label", xlab = "History of alcohol consumption") +
  scale_x_discrete(labels = c("Current/Former" = "Current/Former", "Never" = "Never", "Unknown" = "Unknown")) +
  facet_grid(cols = vars(Label), labeller = labeller(Label = label_labels)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + coord_cartesian(ylim = c(0, 1.12)) +
  theme(legend.position = "none", panel.spacing.x = grid::unit(0.5, "mm"),
        axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5))

p_age <- plot_correlation(d, x = "Age", facet = "Label", xlab = "Age (years)") +
  facet_grid(rows = vars(Cohort), cols = vars(Label), labeller = labeller(Label = label_labels, Cohort = c(
    Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent\nexternal test"))) +
  scale_x_continuous(breaks = c(20, 50, 80)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  theme(plot.margin = margin(5, 16, 5, 5), panel.spacing = grid::unit(1, "mm"), strip.text = element_text(size = 6),
    axis.text = element_text(size = 6), axis.title = element_text(size = 7))
age_annotations <- p_age$layers[[2]]$data
age_annotations$Cohort <- factor(age_annotations$Cohort, levels = names(cohort_colors))
age_annotations$label <- sub(", ", "\n", age_annotations$label, fixed = TRUE)
age_annotations$ypos <- ifelse(age_annotations$Label == "Non-HCC", 1, 0)
p_age$layers[[2]] <- geom_text(data = age_annotations,
  aes(x = xpos, y = ypos, label = label, color = Cohort, vjust = ifelse(Label == "Non-HCC", 1, 0)),
  hjust = -0.03, size = 6 / .pt, lineheight = 0.95, inherit.aes = FALSE)

cohort_levels <- names(cohort_colors)
inflammation_counts <- as.data.frame(lapply(d[c("NEU", "LYM", "MON", "PLT")], function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[!is.finite(x) | x < 0] <- NA_real_
  x
}))
d[c("NEU", "MON", "LYM")] <- inflammation_counts[c("NEU", "MON", "LYM")]
d$NLR <- with(inflammation_counts, ifelse(LYM > 0, NEU / LYM, NA_real_))
d$PLR <- with(inflammation_counts, ifelse(LYM > 0, PLT / LYM, NA_real_))
d$LMR <- with(inflammation_counts, ifelse(MON > 0, LYM / MON, NA_real_))
d$SII <- with(inflammation_counts, ifelse(LYM > 0, PLT * NEU / LYM, NA_real_))
liver_variables <- c("ALB", "TBIL", "PT", "PIVKA-II")
liver_fields <- c(PT = "Prothrombin time(PT)", `PIVKA-II` = "PIVKA-II")
for (v in names(liver_fields)) d[[v]] <- parse_measurement(d[[liver_fields[[v]]]])$value
pt_pending_cohorts <- character()
for (cohort in cohort_levels) {
  rows <- d$Label == "HCC" & d$Cohort == cohort
  pt <- d$PT[rows]
  che <- parse_measurement(d[["Cholinesterase(CHE)"]][rows])$value
  if (sum(is.finite(pt)) >= 3 && identical(pt, che))
    pt_pending_cohorts <- c(pt_pending_cohorts, cohort)
}
tumor_fields <- c(AFP = "AFP_raw", CEA = "CEA", CA199 = "CA199")
for (v in names(tumor_fields)) d[[v]] <- parse_measurement(d[[tumor_fields[[v]]]])$value
d$RDW <- parse_measurement(d$RDW)$value
correlation_variables <- c("RBC", "RDW", "WBC", "PLT", "HGB", "NEU", "MON", "LYM", "NLR", "PLR", "LMR", "SII", "CRP", names(tumor_fields))
correlation_labels <- expression(RBC = plain(RBC)~("×"*10^12/plain(L)),
  WBC = plain(WBC)~("×"*10^9/plain(L)), PLT = plain(PLT)~("×"*10^9/plain(L)),
  HGB = plain(HGB)~(plain(g)/plain(L)), RDW = plain(RDW), NEU = plain(NEU)~("×"*10^9/plain(L)),
  MON = plain(MON)~("×"*10^9/plain(L)), LYM = plain(LYM)~("×"*10^9/plain(L)), NLR = plain(NLR), PLR = plain(PLR), LMR = plain(LMR),
  SII = plain(SII), CRP = plain(CRP), AFP = plain(AFP), CEA = plain(CEA), CA199 = "CA19-9",
  `PIVKA-II` = "PIVKA-II")
group_levels <- c("Non-HCC", "HCC")
correlation_results <- list()
for (group in group_levels) {
  for (cohort in cohort_levels) {
    group_data <- d[as.character(d$Label) == group & as.character(d$Cohort) == cohort, , drop = FALSE]
    for (variable in c(correlation_variables, if (group == "HCC") liver_variables)) {
      selected <- group_data[is.finite(group_data[[variable]]) & is.finite(group_data$final_prob), , drop = FALSE]
      n <- nrow(selected)
      exact_test <- variable %in% c(names(tumor_fields), "PIVKA-II") && n >= 3 && n <= 9 &&
        !anyDuplicated(selected[[variable]]) && !anyDuplicated(selected$final_prob)
      test <- if (n >= 3 && length(unique(selected[[variable]])) > 1 && length(unique(selected$final_prob)) > 1) {
        suppressWarnings(stats::cor.test(selected[[variable]], selected$final_prob,
                                        method = "spearman", exact = exact_test, alternative = "two.sided"))
      } else NULL
      correlation_results[[length(correlation_results) + 1L]] <- data.frame(
        group = group, Cohort = cohort, variable = variable, n = n, missing = nrow(group_data) - n,
        cor = if (is.null(test)) NA_real_ else unname(test$estimate),
        pvalue = if (is.null(test)) NA_real_ else test$p.value,
        p_method = if (is.null(test)) "Not estimable" else if (exact_test) "Exact Spearman" else "Asymptotic Spearman")
    }
  }
}
cor_df <- do.call(rbind, correlation_results)
cor_df$Cohort <- factor(cor_df$Cohort, levels = cohort_levels)
cor_df$group <- factor(cor_df$group, levels = group_levels)
cor_df$variable <- factor(cor_df$variable, levels = c(correlation_variables, liver_variables))
cor_df$sig <- ifelse(is.na(cor_df$pvalue), "", ifelse(cor_df$pvalue < 0.001, "***",
  ifelse(cor_df$pvalue < 0.01, "**", ifelse(cor_df$pvalue < 0.05, "*", ""))))
cor_df$label <- ifelse(is.na(cor_df$cor), "NA", paste0(sprintf("%.2f", cor_df$cor), cor_df$sig))
liver_cor_df <- droplevels(cor_df[cor_df$variable %in% liver_variables, , drop = FALSE])
liver_cor_df$raw_cor <- liver_cor_df$cor
liver_cor_df$raw_pvalue <- liver_cor_df$pvalue
liver_cor_df$status <- ifelse(liver_cor_df$variable == "PT" & liver_cor_df$Cohort %in% pt_pending_cohorts,
  "pending_source_verification",
  ifelse(is.na(liver_cor_df$cor), "insufficient_data", "estimated"))
liver_cor_df$cor[liver_cor_df$status == "pending_source_verification"] <- NA_real_
liver_cor_df$pvalue[liver_cor_df$status == "pending_source_verification"] <- NA_real_
liver_cor_df$sig[liver_cor_df$status == "pending_source_verification"] <- ""
liver_cor_df$label <- ifelse(liver_cor_df$status == "pending_source_verification" & liver_cor_df$n >= 3,
  "Pending", ifelse(is.na(liver_cor_df$cor), "NA", liver_cor_df$label))
cor_df <- droplevels(cor_df[cor_df$variable %in% correlation_variables, , drop = FALSE])
rownames(cor_df) <- NULL
cor_df$Category <- factor(ifelse(cor_df$variable %in% c("RBC", "WBC", "PLT", "HGB", "RDW", "NEU", "MON", "LYM"), "Complete blood counts",
  ifelse(cor_df$variable %in% c("NLR", "PLR", "LMR", "SII", "CRP"), "Systemic inflammatory indices", "Tumor markers")),
  levels = c("Complete blood counts", "Systemic inflammatory indices", "Tumor markers"))
p_cor <- ggplot(cor_df, aes(x = variable, y = group, fill = cor)) +
  geom_tile(color = "white", linewidth = 0.4) +
  annotate("rect", xmin = 0.5, xmax = length(correlation_variables) + 0.5,
           ymin = 0.5, ymax = length(group_levels) + 0.5, fill = NA, color = "grey", linewidth = 0.3) +
  geom_text(aes(label = label), size = 6 / .pt, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), name = "Correlation coefficient") +
  scale_x_discrete(limits = rev(correlation_variables), labels = function(x) correlation_labels[x], expand = c(0, 0)) +
  scale_y_discrete(limits = group_levels, labels = label_labels, expand = c(0, 0)) +
  labs(title = NULL) +
  coord_flip() +
  facet_grid(cols = vars(Cohort), labeller = labeller(Cohort = c(Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent\nexternal test"))) +
  theme_sig +
  theme(strip.text = element_text(size = 6), strip.clip = "off", panel.spacing.x = grid::unit(0.5, "mm"),
        axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        axis.text = element_text(size = 6, color = "black"),
        panel.border = element_blank(), plot.title = element_text(size = 8, hjust = 0.5),
        legend.position = "bottom", legend.title = element_text(size = 6),
        legend.text = element_text(size = 6), legend.key.height = grid::unit(2, "mm"),
        legend.spacing.x = grid::unit(1, "mm"), legend.spacing.y = grid::unit(0, "mm"),
        legend.box.spacing = grid::unit(0, "mm"), plot.margin = margin(5, 10, 5, 5)) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm")))

p_liver_cor <- p_cor %+% liver_cor_df +
  facet_grid(cols = vars(Cohort), labeller = labeller(Cohort = c(
    Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent\nexternal test"))) +
  scale_x_discrete(limits = rev(liver_variables),
    labels = c(ALB = "ALB\n(g/L)", TBIL = "TBIL\n(µmol/L)",
      PT = "PT\n(s)", `PIVKA-II` = "PIVKA-II\n(mAU/mL)"), expand = c(0, 0)) +
  scale_y_discrete(limits = "HCC", expand = c(0, 0)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), na.value = "grey90",
    name = "Correlation coefficient") +
  labs(caption = NULL) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
    barwidth = grid::unit(20, "mm"), barheight = grid::unit(2, "mm"))) +
  theme(axis.text.y = element_text(lineheight = 0.75), plot.margin = margin(5, 5, 7, 5), plot.caption = element_text(size = 5, hjust = 0))
p_liver_cor$layers[[2]] <- annotate("rect", xmin = 0.5, xmax = length(liver_variables) + 0.5,
  ymin = 0.5, ymax = 1.5, fill = NA, color = "grey", linewidth = 0.3)

p_cor_horizontal <- p_cor +
  coord_cartesian(expand = FALSE) +
  scale_x_discrete(labels = c(RBC = "RBC\n(×10¹²/L)", WBC = "WBC\n(×10⁹/L)",
    PLT = "PLT\n(×10⁹/L)", HGB = "HGB\n(g/L)", RDW = "RDW\n(%)", NEU = "NEU\n(×10⁹/L)",
    MON = "MON\n(×10⁹/L)", LYM = "LYM\n(×10⁹/L)", NLR = "NLR", PLR = "PLR", LMR = "LMR",
    SII = "SII", CRP = "CRP\n(mg/L)", AFP = "AFP\n(ng/mL)",
    CEA = "CEA\n(ng/mL)", CA199 = "CA19-9\n(U/mL)"), expand = c(0, 0)) +
  scale_y_discrete(limits = rev(group_levels), labels = label_labels, expand = c(0, 0)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), na.value = "grey90",
    name = "Correlation coefficient") +
  facet_grid(rows = vars(Cohort), cols = vars(Category), scales = "free_x", space = "free_x", switch = "y",
    labeller = labeller(Cohort = c(Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent\nexternal test"))) +
  # labs(caption = NULL) +
  guides(fill = guide_colorbar(direction = "horizontal", title.position = "left", title.hjust = 0.5,
    barwidth = grid::unit(25, "mm"), barheight = grid::unit(2, "mm"))) +
  theme(legend.position = "bottom",
    panel.spacing.x = grid::unit(2, "mm"), panel.spacing.y = grid::unit(1, "mm"),
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 0.3),
    axis.text.x = element_text(size = 6, hjust = 0.5, lineheight = 0.75),
    strip.placement = "outside", strip.text.y.left = element_text(size = 6, angle = 90), strip.text.x = element_text(size = 6), plot.margin = ggplot2::margin(4, 4, -1, 4))
p_cor_horizontal$layers <- p_cor_horizontal$layers[-2]

d$Cirrhosis <- factor(d$Cirrhosis, levels = c("Yes", "No", "Unknown"))
cirrhosis_summary <- rbind(
  summarise_detection(d, positive = d$rbcDNA_positive, strata = "Cirrhosis", target_class = 0),
  summarise_detection(d, positive = d$rbcDNA_positive, strata = "Cirrhosis", target_class = 1))
cirrhosis_summary <- cirrhosis_summary[as.character(cirrhosis_summary$Group) %in% c("Yes", "No"), ]
cirrhosis_summary$Population <- factor(ifelse(cirrhosis_summary$metric == "Specificity", "Non-HCC", "HCC"),
  levels = c("Non-HCC", "HCC"))
cirrhosis_summary$Group <- factor(as.character(cirrhosis_summary$Group), levels = c("Yes", "No"))
cirrhosis_summary$Label <- sprintf("%d%%", round(100 * cirrhosis_summary$rate))
cirrhosis_summary$LabelY <- 1.07
cirrhosis_summary$Cutoff <- cutoff

p_cirrhosis <- plot_detection(cirrhosis_summary, ylab = "Performance (%)", xlab = "Cirrhosis") +
  geom_text(aes(y = -0.06, label = paste0(detected, "/", n)),
    position = position_dodge(1), size = 1.5) +
  facet_grid(cols = vars(Population), labeller = labeller(Population = c(
    `Non-HCC` = "Non-HCC, specificity", HCC = "HCC, sensitivity"))) +
  scale_x_discrete(labels = c(Yes = "Yes", No = "No")) +
  coord_cartesian(ylim = c(-0.12, 1.12), clip = "off") +
  theme(panel.spacing.x = grid::unit(0.5, "mm"), axis.title.y = element_text(size = 7),
    strip.text = element_text(size = 6), axis.text.x = element_text(size = 6, angle = 0))
p_cirrhosis$layers[[3]]$aes_params$size <- 1.5
p_diameter <- clinical_plots$DiameterGroup +
  labs(x = "Average lesion size", y = "Sensitivity (%)") +
  theme(axis.title.y = element_text(size = 7), axis.text.x = element_text(size = 6, angle = 35, hjust = 1))
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
adjusted_clinical <- make_hcc_adjusted_panel(sampleinfo, "clinical", pdf_dir)
panel_bottom <- cowplot::plot_grid(p_cor_horizontal, adjusted_clinical$plot, labels = c("H", "I"), ncol = 2, rel_widths = c(3.3, 1), label_size = 12, align="h",axis="t")

top_plots <- cowplot::align_plots(p_gender, p_alcohol, p_age, align = "h", axis = "tb")
panel_associations <- cowplot::plot_grid(top_plots[[1]], top_plots[[2]], top_plots[[3]],
  labels = c("A", "B", "C"), ncol = 3, rel_widths = c(1.15, 1.45, 1.4), label_size = 12)
legend_data <- data.frame(Cohort = factor(names(cohort_colors), levels = names(cohort_colors)), x = c(0.1,
  1.1, 1.75), y = 0)

legend <- ggplot2::ggplot(legend_data, ggplot2::aes(x = x, y = y)) +
  ggplot2::geom_point(ggplot2::aes(color = Cohort),
    shape = 15, size = 3) +
  ggplot2::geom_text(ggplot2::aes(label = cohort_labels[as.character(Cohort)]), nudge_x = 0.1, hjust = 0,
    size = 2.6) +
  ggplot2::annotate("text", x = -0.1, y = 0, label = "Cohort", hjust = 1, size = 2.6) +
  ggplot2::scale_color_manual(values = cohort_colors) +
  ggplot2::coord_cartesian(xlim = c(-0.7, 3.15),
    ylim = c(-0.4, 0.4), clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(legend.position = "none")

p_hbv <- p_hbv + scale_y_continuous(labels = scales::label_number(scale = 100), breaks = seq(0, 1, 0.25))
p_cirrhosis <- p_cirrhosis + scale_y_continuous(labels = scales::label_number(scale = 100), breaks = seq(0, 1, 0.25))
p_diameter <- p_diameter + scale_y_continuous(labels = scales::label_number(scale = 100), breaks = seq(0, 1, 0.25))

defg_plots <- cowplot::align_plots(p_hbv, p_cirrhosis, p_diameter, p_liver_cor,
  align = "h", axis = "tb")
panel_defg <- cowplot::plot_grid(plotlist = defg_plots, ncol = 4, labels = c("D", "E", "F", "G"), label_size = 12, rel_widths = c(1, 0.85, 0.60, 0.60))
panel_top <- cowplot::plot_grid(panel_defg, legend, ncol = 1, rel_heights = c(1, 0.12))
g <- cowplot::plot_grid(panel_associations, panel_top, panel_bottom, ncol = 1, rel_heights = c(0.95, 1.35, 1))

ggsave(file.path(pdf_dir, "Figure4.pdf"), plot = g, width = 8, height = 6.5)
