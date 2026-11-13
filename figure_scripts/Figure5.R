args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
working_dir <- args[1]
setwd(working_dir)


script_dir <- file.path(working_dir, "figure_scripts")

out_dir <- file.path(working_dir, "Figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

source(file.path(script_dir, "plot_function.r"), chdir = TRUE)

source("./figure_scripts/function.r")
load("./Figures/clinical_predictions.RData")

## AFP performance
data <- sampleinfo
data$StagePanel <- ifelse(data$Stage %in% c("III", "IV"), "III/IV", data$Stage)
data$StagePanel <- factor(data$StagePanel, levels = c("Non-HCC", "I", "II", "III/IV", "Unknown"))
cut90 <- outer_thresholds$Cutoff[outer_thresholds$target_specificity == 0.90]
afp20 <- afp_positive(data, 20)
exact <- data[data$AFP_censor == "exact" & is.finite(data$AFP), ]
afp_curves <- lapply(levels(droplevels(exact$Cohort)), function(cohort) {
  selected <- exact[exact$Cohort == cohort, ]
  roc <- pROC::roc(selected$Target, selected$AFP,
                  levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
  get_roc_curve_info(roc, cohort_labels[[cohort]], cohort_colors[[cohort]], paste0(cohort_colors[[cohort]], "14"))
})
afp_roc <- plot_auc_panel(afp_curves, title = NULL, label_y = c(24, 18, 12, 6)) +
  theme(aspect.ratio = 1) +
  theme(plot.subtitle = element_text(size = 6))
afp_sen <- summarise_detection(data, afp20, strata = "StagePanel", target_class = 1)
afp_sen_plot <- afp_sen[afp_sen$Group %in% c("Total", "I", "II", "III/IV"), ]
afp_sen_plot$Group <- factor(afp_sen_plot$Group, levels = c("Total", "I", "II", "III/IV"))
afp_stage <- plot_detection(afp_sen_plot, ylab = "AFP sensitivity (%)\n(at 20 ng/mL threshold)", show_legend = TRUE)
afp_stage$data$LabelY[afp_stage$data$Cohort == "Discovery" & afp_stage$data$Group %in% c("Total", "I")] <- 0.73

afp_legend <- cowplot::get_plot_component(afp_stage +
  theme(legend.position = "bottom"), "guide-box-bottom")
afp_stage <- afp_stage +
  theme(legend.position = "none")

## Complementary diagnosis in Test and Independent external test
paired <- data[!is.na(afp20), c("Sample", "Label", "Group", "Sub-Group",
  "Cohort", "Target", "Stage", "Stage2", "StagePanel", "final_prob", "AFP", "AFP_bound", "AFP_censor",
  "AFP_raw", "ControlClass")]
paired$AFP_positive_20 <- afp20[!is.na(afp20)]
paired <- paired[paired$Cohort %in% c("Test", "Independent external test"), ]
complement_plot <- ggdraw()

## Combined detection
cut95 <- outer_thresholds$Cutoff[outer_thresholds$target_specificity == 0.95]
spec95 <- outer_thresholds$actual_specificity[outer_thresholds$target_specificity == 0.95]
paired <- paired[paired$Cohort != "Discovery", ]
paired$rbcDNA_positive <- paired$final_prob >= cut95
paired$Method <- "AFP"
rbc_method <- paired
rbc_method$Method <- "rbcDNA"
combination_method <- paired
combination_method$Method <- "AFP + rbcDNA"
method_data <- rbind(paired, rbc_method, combination_method)
method_data$Method <- factor(method_data$Method, levels = c("AFP", "rbcDNA", "AFP + rbcDNA"))
method_positive <- c(paired$AFP_positive_20, paired$rbcDNA_positive, paired$AFP_positive_20 | paired$rbcDNA_positive)
comparison_sen <- summarise_detection(method_data, method_positive, strata = "StagePanel", target_class = 1,
  cohort_col = "Method")
comparison_spe <- summarise_detection(method_data, method_positive, strata = NULL, target_class = 0,
  cohort_col = "Method")
comparison_sen$TargetSpecificity <- 0.95
comparison_spe$TargetSpecificity <- 0.95
comparison_sen$DiscoverySpecificity <- spec95
comparison_spe$DiscoverySpecificity <- spec95
comparison_sen$rbcDNA_cutoff <- cut95
comparison_spe$rbcDNA_cutoff <- cut95
comparison_sen$AFP_cutoff <- 20
comparison_spe$AFP_cutoff <- 20
comparison_sen$PositiveRule <- "rbcDNA score >= cutoff; AFP >= 20; combined = either positive"
comparison_spe$PositiveRule <- "rbcDNA score >= cutoff; AFP >= 20; combined = either positive"
comparison_sen_plot <- comparison_sen[comparison_sen$Group %in% c("Total", "I", "II", "III/IV"), ]
comparison_sen_plot$Group <- factor(comparison_sen_plot$Group, levels = c("Total", "I", "II", "III/IV"))
comparison_spe_plot <- comparison_spe
comparison_spe_plot$Group <- factor(comparison_spe_plot$Group, levels = "Total", labels = "Non-HCC")
method_colors <- c(AFP = "#91D1C2", rbcDNA = "#F39B80", `AFP + rbcDNA` = "#8492B4")
true_positive <- plot_detection(comparison_sen_plot, ylab = "True positive rate (%)", show_legend = TRUE,
  colors = method_colors) +
  scale_y_continuous(labels = scales::label_number(scale = 100, accuracy = 1), breaks = seq(0, 1, 0.25))
true_negative <- plot_detection(comparison_spe_plot, ylab = "True negative rate (%)", colors = method_colors) +
  scale_y_continuous(labels = scales::label_number(scale = 100, accuracy = 1), breaks = seq(0, 1, 0.25))
legend_plot <- suppressMessages(true_positive +
  scale_color_manual(values = method_colors, labels = c("AFP (>=20 ng/mL)",
    paste0("rbcDNA (Discovery Spec. ", sprintf("%.1f", spec95 * 100), "%)"), "AFP + rbcDNA")) +
  theme(legend.position = "bottom",
    legend.text = element_text(size = 6)))

method_legend <- cowplot::get_plot_component(legend_plot, "guide-box-bottom")
true_positive <- true_positive +
  theme(legend.position = "none")

combined_performance <- plot_grid(true_negative, true_positive, nrow = 1, rel_widths = c(0.65, 1.7))

combined_performance <- plot_grid(combined_performance, method_legend, ncol = 1, rel_heights = c(1, 0.13))

## Figure5
afp_panels <- lapply(list(afp_roc, afp_stage), ggplotGrob)
afp_panel_widths <- 8 * c(1, 1.1) / sum(c(1, 1.1, 1.28)) -
  vapply(afp_panels, function(p) grid::convertWidth(sum(p$widths), "in", valueOnly = TRUE), numeric(1))
afp_stage <- afp_stage + theme(aspect.ratio = afp_panel_widths[1] / afp_panel_widths[2])
afp_panels <- cowplot::align_plots(afp_roc, afp_stage, align = "h", axis = "tb")
top <- plot_grid(afp_panels[[1]], afp_panels[[2]], complement_plot, nrow = 1, rel_widths = c(1, 1.1, 1.28), labels = c("A", "B", "C"), label_size = 12)

bottom <- plot_grid(ggdraw(), combined_performance, nrow = 1, rel_widths = c(1, 2), labels = c("D", "E"), label_size = 12)

figure <- plot_grid(top, afp_legend, bottom, ncol = 1, rel_heights = c(1, 0.11, 1.12))

ggsave(file.path(pdf_dir, "Figure5.pdf"), plot = figure, width = 8, height = 5.2)
