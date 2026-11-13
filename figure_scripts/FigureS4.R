library(ggplot2)
library(cowplot)
library(ggpubr)
library(ggsci)
library(reportROC)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
source("./figure_scripts/plot_function.r")

predictions <- new.env()
prediction_names <- load("./Figures/prediction.RData", envir = predictions)
stopifnot(all(c("HCC_otherca_pred", "HCC_ind_pred") %in% prediction_names))
test_otherca <- predictions$HCC_otherca_pred
indp_hcc <- predictions$HCC_ind_pred
cancer_names <- c(GC = "GC", CRC = "CRC", LC = "LC", TC = "TC", HEM = "Hematologic cancer")

scores <- c(test_otherca$final_prob, indp_hcc$final_prob)
stopifnot(all(is.finite(scores)), all(scores >= 0 & scores <= 1))
test_otherca$Cancer <- unname(cancer_names[test_otherca$SubGroup])
cancer_order <- unname(cancer_names[names(cancer_names) %in% test_otherca$SubGroup])
cancer_counts <- table(test_otherca$Cancer)
other_ca_labs <- paste0(cancer_order, " (n=", as.integer(cancer_counts[cancer_order]), ")")
other_ca_labs[cancer_order == "Hematologic cancer"] <- sub("Hematologic cancer",
  "Hematologic\ncancer", other_ca_labs[cancer_order == "Hematologic cancer"], fixed = TRUE)
names(other_ca_labs) <- cancer_order
test_otherca$Group <- unname(other_ca_labs[test_otherca$Cancer])

indp_hcc$Group <- ifelse(indp_hcc$Target == 1L, "HCC", "Non-HCC")
plot_data <- rbind(indp_hcc[, c("Sample", "Group", "final_prob")],
  data.frame(Sample = test_otherca$Sample, Group = test_otherca$Group,
             final_prob = test_otherca$final_prob))
plot_data$Group <- factor(plot_data$Group, levels = c("Non-HCC", "HCC", unname(other_ca_labs)))
cutoff_spe90 <- 0.6587805778135978
other_colors <- pal_npg(alpha = 0.6)(10)[c(2, 3, 4, 6, 7, 8, 9)][seq_along(other_ca_labs)]
blood_color <- "#0D47A1"
names(other_colors) <- unname(other_ca_labs)
other_colors[other_ca_labs[cancer_order %in% c("Hematologic cancer", "Lymphoma")]] <- blood_color
group_colors <- c("Non-HCC" = pal_material("blue-grey")(10)[5], "HCC" = "#9F1A1AFF", other_colors)

theme_sig2 <- theme_classic() + theme(
  legend.position = "none", axis.text = element_text(color = "black", size = 6),
  axis.title = element_text(color = "black", size = 8), strip.text = element_text(color = "black", size = 6),
  axis.line = element_line(linewidth = 0.02), axis.ticks = element_line(linewidth = 0.02),
  axis.line.x = element_line(color = "black", linewidth = 0.3), axis.line.y = element_line(color = "black", linewidth = 0.3),
  axis.ticks.x = element_line(color = "black", linewidth = 0.3), axis.ticks.y = element_line(color = "black", linewidth = 0.3),
  strip.background = element_blank(), plot.margin = margin(5, 5, 5, 5))

pD <- ggplot(plot_data, aes(x = Group, y = final_prob, fill = Group)) +
  geom_boxplot(outlier.shape = NA, outlier.color = NA, linewidth = 0.3) +
  geom_jitter(width = 0.2, size = 0.3) +
  geom_hline(yintercept = cutoff_spe90, color = "red4", linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = 2.5, color = "grey40", linetype = "dotted", linewidth = 0.5) +
  scale_fill_manual(values = group_colors) +
  stat_compare_means(comparisons = lapply(unname(other_ca_labs), function(x) c("HCC", x)),
    label = "p.signif", method = "wilcox.test", label.y = seq(1.08, 1.36, length.out = length(other_ca_labs)), label.x.npc = "center", size = 6 / .pt, hjust = 0.5, lineheight = 0.65) +
  coord_cartesian(ylim = c(0, 1.41), clip = "off") +
  annotate("text", x = Inf, y = cutoff_spe90, label = "Cutoff:\n90% specificity\nin discovery cohort",
    hjust = 0, vjust = 0.5, size = 5 / .pt, lineheight = 0.9) +
  labs(x = paste0("Independent external test\n(n = ", nrow(indp_hcc), ")"), y = "rbcDNA predictive scores") +
  theme_sig2 + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    axis.title.x = element_text(size = 6), plot.margin = margin(t = 5, r = 60, b = 5, l = 5, unit = "pt"))

pred <- plot_data
pred$binary_c <- as.integer(pred$final_prob >= cutoff_spe90)
pred$Target <- as.integer(pred$Group != "Non-HCC")
calc_roc <- function(group) {
  patients <- pred[pred$Group %in% c("Non-HCC", group), ]
  as.numeric(reportROC(gold = patients$Target, predictor.binary = patients$binary_c,
    plot = FALSE, important = "se")[c("SEN", "SEN.low", "SEN.up")])
}
all_other <- as.data.frame(t(vapply(unname(other_ca_labs), calc_roc, numeric(3))))
names(all_other) <- c("SEN", "SEN.low", "SEN.up")
all_other$Var1 <- factor(unname(other_ca_labs), levels = unname(other_ca_labs))
all_other$perc <- paste0(round(all_other$SEN * 100), "%")
pE <- ggplot(all_other, aes(x = Var1, y = SEN * 100, fill = Var1)) +
  geom_bar(stat = "identity", color = "black", position = position_dodge(), alpha = 0.8, linewidth = 0.4) +
  geom_errorbar(aes(ymin = SEN.low * 100, ymax = SEN.up * 100), linewidth = 0.4, width = 0.2, position = position_dodge(0.9)) +
  labs(x = NULL, y = "Proportion classified as positive (%)") +
  theme_bar + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")) +
  geom_text(aes(label = perc), vjust = 3, color = "white", position = position_dodge(0.9), size = 6 / .pt) +
  scale_fill_manual(values = other_colors) + ylim(0, 105)

hcc_scores <- indp_hcc$final_prob[indp_hcc$Target == 1L]
solid_patients <- test_otherca[test_otherca$SubGroup != "HEM", ]
blood_patients <- test_otherca[test_otherca$SubGroup == "HEM", ]
stopifnot(length(hcc_scores) > 0, nrow(solid_patients) > 0, nrow(blood_patients) > 0)
roc_solid <- pROC::roc(c(rep(0, length(hcc_scores)), rep(1, nrow(solid_patients))),
  c(hcc_scores, solid_patients$final_prob), levels = c(0, 1), direction = ">", percent = TRUE, quiet = TRUE)
roc_blood <- pROC::roc(c(rep(0, length(hcc_scores)), rep(1, nrow(blood_patients))),
  c(hcc_scores, blood_patients$final_prob), levels = c(0, 1), direction = ">", percent = TRUE, quiet = TRUE)
test_curves <- list(
  get_roc_curve_info(roc_solid, "Solid tumors vs HCC", pal_material("red")(10)[10], pal_material("red", alpha = 0.2)(10)[10]),
  get_roc_curve_info(roc_blood, "Hematologic vs HCC", blood_color, grDevices::adjustcolor(blood_color, alpha.f = 0.2))
)
pF <- plot_auc_panel(test_curves, title = NULL, label_y = c(22, 12, 6), test_text_y = 4, test_text = NULL)
solid_ci <- as.numeric(pROC::ci.auc(roc_solid, method = "delong"))
blood_ci <- as.numeric(pROC::ci.auc(roc_blood, method = "delong"))
auc_summary <- data.frame(Comparison = c("Solid tumors vs independent HCC", "Hematologic tumors vs independent HCC"),
  HCC_n = length(hcc_scores), Other_CA_n = c(nrow(solid_patients), nrow(blood_patients)),
  AUC = c(as.numeric(roc_solid$auc), as.numeric(roc_blood$auc)),
  CI95_lower = c(solid_ci[1], blood_ci[1]), CI95_upper = c(solid_ci[3], blood_ci[3]))

load("./Figures/clinical_predictions.RData")
control_classes <- c("No abnormality", "Benign finding", "Hepatic steatosis control", "High-risk control")
control_titles <- c("No abnormality vs HCC", "Benign finding vs HCC",
  "Hepatic steatosis control vs HCC", "High-risk Non-HCC vs HCC")
control_roc_panels <- list()
control_auc_results <- list()
for (i in seq_along(control_classes)) {
  curves <- list()
  for (cohort in c("Discovery", "Test", "Independent external test")) {
    selected <- sampleinfo[sampleinfo$Cohort == cohort &
      (sampleinfo$Target == 1 | (!is.na(sampleinfo$ControlClass) &
        sampleinfo$ControlClass == control_classes[i])), ]
    stopifnot(all(c(0, 1) %in% selected$Target), all(is.finite(selected$final_prob)))
    roc <- pROC::roc(selected$Target, selected$final_prob, levels = c(0, 1),
      direction = "<", percent = TRUE, quiet = TRUE)
    ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
    curves[[cohort]] <- get_roc_curve_info(roc, ifelse(cohort == "Independent external test", "Independent", cohort_labels[[cohort]]),
      cohort_colors[[cohort]], paste0(cohort_colors[[cohort]], "14"))
    control_auc_results[[length(control_auc_results) + 1]] <- data.frame(
      ControlClass = control_titles[i], Cohort = cohort,
      n_nonHCC = sum(selected$Target == 0), n_HCC = sum(selected$Target == 1),
      AUC = ci[2], Lower = ci[1], Upper = ci[3])
  }
  control_roc_panels[[i]] <- plot_auc_panel(curves, title = control_titles[i],
    label_y = c(31, 24, 17, 10)) +
    theme(plot.title = element_text(size = 7), plot.margin = margin(5, 5, 5, 5))
}
control_auc_results <- do.call(rbind, control_auc_results)

top_row <- plot_grid(pD, pE, pF, ncol = 3, labels = c("A", "B", "C"),
  label_size = 12, align = "h", axis = "tb", rel_widths = c(1.3, 0.7, 1))
bottom_row <- plot_grid(plotlist = control_roc_panels, ncol = 4, labels = c("D", "", "", ""),
  label_size = 12, align = "h", axis = "tb")
figure_otherca <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 0.7))
ggsave("./Figures/FigureS4.pdf", figure_otherca, width = 8, height = 5)
