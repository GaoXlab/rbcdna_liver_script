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

load("./Figures/prediction.RData")
load("./Figures/feature_data.RData")

random_curve_df <- function(roc_obj) {
  data.frame(Sp_inv = 100 - roc_obj$specificities, Sens = roc_obj$sensitivities)
}

## HCC model performance
data <- rbind(HCC_outer_pred, HCC_test_pred, HCC_ind_pred)
discovery <- data[data$Cohort == "Discovery", ]
cut_main <- outer_thresholds$Cutoff[outer_thresholds$target_specificity == primary_specificity]
spec_main <- outer_thresholds$actual_specificity[outer_thresholds$target_specificity == primary_specificity]
cut_labels <- outer_thresholds[outer_thresholds$target_specificity %in% 0.9, ]
cut_labels$text <- paste0(sprintf("%.1f", 100 * cut_labels$actual_specificity), "% Spec.")

roc_trn <- pROC::roc(discovery$Target, discovery$final_prob, levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
set.seed(1234)
roc_trn_random <- pROC::roc(sample(discovery$Target), discovery$final_prob, levels = c(0, 1), percent = TRUE)
roc_discovery <- plot_auc_panel(
  list(get_roc_curve_info(roc_trn, cohort_labels[["Discovery"]], cohort_colors[["Discovery"]], paste0(cohort_colors[["Discovery"]], "14"))),
  title = NULL, label_y = c(14, 8)) +
  # annotate("text", x = 100, y = 20, label = "Discovery cohort:", color = "black", size = 7 / .pt, hjust = 1) +
  geom_path(data = random_curve_df(roc_trn_random), aes(x = Sp_inv, y = Sens), color = rgb(128, 128, 128, 120, maxColorValue = 255), linewidth = 0.4) +
  annotate("text", x = 100, y = 2, label = "Random Classifiers", color = rgb(128, 128, 128, 180, maxColorValue = 255), size = 6 / .pt, hjust = 1)

test_selected <- data[data$Cohort == "Test" & is.finite(data$final_prob), ]
indp_test_selected <- data[data$Cohort == "Independent external test" & is.finite(data$final_prob), ]
set.seed(1234)
roc_test_random <- pROC::roc(sample(test_selected$Target), test_selected$final_prob,
                           levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
set.seed(1234)
roc_indp_test_random <- pROC::roc(sample(indp_test_selected$Target), indp_test_selected$final_prob,
                                levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)

test_curves <- lapply(c("Test", "Independent external test"), function(cohort) {
  selected <- data[data$Cohort == cohort & is.finite(data$final_prob), ]
  roc <- pROC::roc(selected$Target, selected$final_prob, levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
  get_roc_curve_info(roc, cohort_labels[[cohort]], cohort_colors[[cohort]], paste0(cohort_colors[[cohort]], "14"))
})
roc_test <- plot_auc_panel(test_curves, title = NULL, label_y = c(24, 18, 12)) +
  # annotate("text", x = 100, y = 32, label = "Test cohort:", color = "black", size = 7 / .pt, hjust = 1) +
  geom_path(data = random_curve_df(roc_test_random), aes(x = Sp_inv, y = Sens), color = rgb(128, 128, 128, 120, maxColorValue = 255), linewidth = 0.4) +
  geom_path(data = random_curve_df(roc_indp_test_random), aes(x = Sp_inv, y = Sens), color = rgb(128, 128, 128, 120, maxColorValue = 255), linewidth = 0.4) +
  annotate("text", x = 100, y = 2, label = "Random Classifiers", color = rgb(128, 128, 128, 180, maxColorValue = 255), size = 6 / .pt, hjust = 1)

## rbcDNA predictive scores
score <- plot_score_box(discovery, x = "Label", y = "final_prob",
                        ylab = "rbcDNA predictive score", xlab = "", statistics = FALSE) +
  geom_hline(data = cut_labels, aes(yintercept = Cutoff), linetype = "dashed",
             color = "#A50F15", linewidth = 0.3) +
  annotate("text", x = -Inf, y = cut_labels$Cutoff, label = cut_labels$text,
           hjust = -0.05, vjust = 1.8, size = 2.1) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  theme(plot.margin = margin(5, 6, 5, 1),
        axis.text.x = element_text(angle = 45, hjust = 1))

## Sensitivity and specificity at the Discovery outer1000d cutoff
sen <- summarise_detection(data, data$final_prob >= cut_main, strata = "Stage", target_class = 1)
spe <- summarise_detection(data, data$final_prob >= cut_main, strata = "ControlClass", target_class = 0)
sen$TargetSpecificity <- primary_specificity
sen$DiscoverySpecificity <- spec_main
sen$Cutoff <- cut_main
sen$PositiveRule <- "score >= cutoff"
spe$TargetSpecificity <- primary_specificity
spe$DiscoverySpecificity <- spec_main
spe$Cutoff <- cut_main
spe$PositiveRule <- "score >= cutoff"

sen_plot <- sen[sen$Group %in% c("Total", "I", "II"), ]
sen_plot$Group <- factor(sen_plot$Group, levels = c("Total", "I", "II"),
                         labels = c("HCC\n(Total)", "Stage I", "Stage II"))
spe_plot <- spe[spe$Group %in% c("Total", "No abnormality", "Benign finding",
                                "Hepatic steatosis control", "High-risk control"), ]
spe_plot$Group <- factor(spe_plot$Group,
                         levels = c("Total", "No abnormality", "Benign finding",
                                    "Hepatic steatosis control", "High-risk control"),
                         labels = c("Non-HCC\n(Total)", "No\nabnormality", "Benign\nfinding",
                                    "Hepatic steatosis\ncontrol", "High-risk\nNon-HCC"))
sen_plot$Label <- sprintf("%d%%", round(100 * sen_plot$rate))
spe_plot$Label <- sprintf("%d%%", round(100 * spe_plot$rate))
sen_plot$LabelY <- 0.08
spe_plot$LabelY <- 0.08
sen_axis_n <- apply(xtabs(N ~ Group + Cohort, data = sen_plot)[, names(cohort_colors), drop = FALSE], 1, paste, collapse = "/")
spe_axis_n <- apply(xtabs(N ~ Group + Cohort, data = spe_plot)[, names(cohort_colors), drop = FALSE], 1, paste, collapse = "/")
sen_panel <- plot_detection(sen_plot,
  ylab = paste0("Sensitivity at locked cutoff\n(at 90% specificity)",
                sprintf("%.1f", spec_main * 100), "%)"), show_legend = TRUE)
spe_panel <- plot_detection(spe_plot, ylab = "Specificity at locked cutoff (%)")
sen_panel$layers[[3]]$position <- position_dodge(width = 1)
spe_panel$layers[[3]]$position <- position_dodge(width = 1)
sen_panel <- sen_panel +
  scale_x_discrete(labels = setNames(paste0(names(sen_axis_n), "\n", sen_axis_n), names(sen_axis_n))) +
  scale_y_continuous(labels = scales::label_number(scale = 100, accuracy = 1), breaks = seq(0, 1, 0.25)) +
  theme(axis.title.y = element_text(size = 8), axis.text = element_text(size = 6))
spe_panel <- spe_panel +
  scale_x_discrete(labels = setNames(paste0(names(spe_axis_n), "\n", spe_axis_n), names(spe_axis_n))) +
  scale_y_continuous(labels = scales::label_number(scale = 100, accuracy = 1), breaks = seq(0, 1, 0.25)) +
  theme(axis.title.y = element_text(size = 8), axis.text = element_text(size = 6))

cohort_legend <- cowplot::get_plot_component(
  sen_panel + theme(legend.position = "bottom"), "guide-box-bottom")
sen_panel <- sen_panel + theme(legend.position = "none")

## Figure3
panel_b <- plot_grid(roc_discovery, score, nrow = 1, rel_widths = c(1, 0.55), align = "h", axis = "tb")
top <- plot_grid(ggdraw(), panel_b, nrow = 1, rel_widths = c(1.3, 1), labels = c("A", "B"), label_size = 12)
bottom <- plot_grid(roc_test, sen_panel, spe_panel, nrow = 1, rel_widths = c(1, 1.05, 1.55), labels = c("C", "D", "E"), label_size = 12, align = "h", axis = "tb")
figure <- plot_grid(top, bottom, cohort_legend, ncol = 1, rel_heights = c(1, 1, 0.12))

ggsave(file.path(pdf_dir, "Figure3.pdf"), plot = figure, width = 8, height = 5)
