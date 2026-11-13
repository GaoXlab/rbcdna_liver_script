args <- commandArgs(trailingOnly = TRUE)
working_dir <- if (length(args)) args[1] else getwd()
stopifnot(!is.na(working_dir), dir.exists(working_dir))
setwd(working_dir)
script_dir <- file.path(getwd(), "figure_scripts")
out_dir <- if (length(args) > 1) args[2] else "./Figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(pROC)
  library(ggsci)
})
source(file.path(script_dir, "plot_function.r"), chdir = TRUE)
source("./figure_scripts/function.r")
load("./Figures/prediction.RData")

pred_dir <- "./Human_model/results/4_Classification"
development_fold <- read.csv(file.path(pred_dir, "hcc_prediction_outer.csv"), check.names = FALSE)
colnames(development_fold)[grep('voting', colnames(development_fold))] <- '0'
stopifnot(!anyDuplicated(HCC_outer_pred$Sample), !anyDuplicated(development_fold$Sample),
  setequal(development_fold$Sample, HCC_outer_pred$Sample),
  all(is.finite(development_fold[["0"]])), all(development_fold[["0"]] >= 0 & development_fold[["0"]] <= 1),
  setequal(unique(development_fold$outer_fold), 1:5))
development_fold$final_prob <- development_fold[["0"]]
development_fold$Label <- factor(HCC_outer_pred$Label[match(development_fold$Sample, HCC_outer_pred$Sample)],
                                 levels = c("Non-HCC", "HCC"))
development_fold$Target <- HCC_outer_pred$Target[match(development_fold$Sample, HCC_outer_pred$Sample)]
development_fold$Fold <- factor(development_fold$outer_fold, levels = 1:5, labels = paste("Fold", 1:5))
fold_auc <- list()
for (fold in 1:5) {
  selected <- development_fold[development_fold$outer_fold == fold, ]
  roc_fold <- pROC::roc(selected$Target, selected$final_prob,
    levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
  ci_fold <- as.numeric(pROC::ci.auc(roc_fold, method = "delong", conf.level = 0.95))
  fold_auc[[fold]] <- data.frame(Fold = fold, N = nrow(selected),
    `Non-HCC` = sum(selected$Target == 0), HCC = sum(selected$Target == 1),
    AUC = as.numeric(roc_fold$auc), CI95_lower = ci_fold[1], CI95_upper = ci_fold[3])
}
fold_auc <- do.call(rbind, fold_auc)
fold_auc$Fold <- factor(fold_auc$Fold, levels = 1:5, labels = paste("Fold", 1:5))
pA <- ggplot(fold_auc, aes(x = Fold, y = AUC)) +
  geom_errorbar(aes(ymin = CI95_lower, ymax = CI95_upper),
                width = 0.18, linewidth = 0.4, color = "grey35") +
  geom_point(size = 2, color = cohort_colors[["Discovery"]]) +
  scale_y_continuous(breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0.04, 0.04))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(title = "Internal performance", x = NULL, y = "Outer-fold AUC\nin nested cross-validation (%)") +
  theme_base_custom()

auc <- read.csv("./Human_model/results/4_Classification/hcc_feature_count_scan.csv", check.names = FALSE)
auc <- auc[auc$top_feature <= 1000 & auc$n_pcas <= 60, ]
auc <- auc[order(auc$top_feature, auc$n_pcas), ]
auc$topn <- factor(auc$top_feature, levels = sort(unique(auc$top_feature)))
auc$n_pca <- factor(auc$n_pcas, levels = sort(unique(auc$n_pcas)))
pc_colors <- setNames(c("grey55", rev(ggsci::pal_jama(alpha = 0.8)(7)[1:6])), c(0, 10, 20, 30, 40, 50, 60))
selected_x <- match("400", levels(auc$topn))
pB <- ggplot(auc, aes(x = topn, y = AUC * 100)) +
  annotate("rect", xmin = selected_x - 0.5, xmax = selected_x + 0.5, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, width = 0.65) +
  geom_line(data = auc[auc$n_pcas == 0, ], aes(group = n_pca, linetype = "original features"), color = pc_colors[["0"]], linewidth = 0.5) +
  geom_point(aes(color = n_pca), position = position_jitter(width = 0.15, height = 0, seed = 1234), size = 1) +
  scale_color_manual(name = NULL, values = pc_colors, breaks = c("10", "20", "30", "40", "50", "60"), drop = FALSE) +
  scale_linetype_manual(name = "Number of PCs", values = c("original features" = "solid")) +
  scale_y_continuous(breaks = seq(80, 100, 5), limits = c(80, 95)) +
  labs(title = "Top n features ranked by discriminative score", x = "Number of selected features", y = "Outer cross-validated OOF AUC\nin Discovery (%)") +
  theme_base_custom() +
  guides(linetype = guide_legend(order = 1), color = guide_legend(nrow = 2, byrow = TRUE, order = 2)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 8),
        legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.background = element_blank(),
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = grid::unit(0, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
        legend.key.size = grid::unit(2.5, "mm"), legend.spacing.x = grid::unit(0.5, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(5, 5, 5, 5))

randomized <- read.csv(file.path(pred_dir, "hcc_randomized_outer_prediction.csv"), check.names = FALSE)

roc_rnd_trn <- pROC::roc(randomized$target, randomized$voting,
  levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
set.seed(1234)
roc_rnd_trn_random <- pROC::roc(sample(randomized$target), randomized$voting,
  levels = c(0, 1), direction = "<", percent = TRUE, quiet = TRUE)
gC <- plot_auc_panel(list(get_roc_curve_info(roc_rnd_trn, "Randomized labels", cohort_colors[["Discovery"]],
  paste0(cohort_colors[["Discovery"]], "14"))), title = NULL, label_y = c(24, 14)) +
  geom_path(data = data.frame(Sp_inv = 100 - roc_rnd_trn_random$specificities,
                             Sens = roc_rnd_trn_random$sensitivities),
            aes(x = Sp_inv, y = Sens), color = rgb(128, 128, 128, 120, maxColorValue = 255), linewidth = 0.4) +
  annotate("text", x = 100, y = 2, label = "Random Classifiers", color = rgb(128, 128, 128, 180, maxColorValue = 255), size = 6 / .pt, hjust = 1) +
  labs(title = "Outer cross-validation with randomized labels") +
  theme(plot.title = element_text(size = 8), plot.margin = margin(5, 5, 5, 5))


if (FALSE) {
# Figure S4D & E: Other Cancers
test_otherca = read.table('./Human_model/results/4_Classification/gc_prediction_otherca.csv', sep = ',', head = TRUE)
colnames(test_otherca)[1] = 'Sample'
colnames(test_otherca)[grep('X0', colnames(test_otherca))] = 'final_prob'
test_otherca$Group = ''
bc_lab <- str_c('BC (n=', sum(grepl('^(GLR)?BC', test_otherca$Sample)), ')')
crc_lab <- str_c('CRC (n=', sum(grepl('^(GLR)?CRC', test_otherca$Sample)), ')')
lc_lab <- str_c('LC (n=', sum(grepl('^(GLR)?LC', test_otherca$Sample)), ')')
tc_lab <- str_c('TC (n=', sum(grepl('^(GLR)?TC', test_otherca$Sample)), ')')
other_ca_labs <- c(bc_lab, crc_lab, lc_lab, tc_lab)
test_otherca[which(grepl('^(GLR)?BC', test_otherca$Sample)), 'Group'] = bc_lab
test_otherca[which(grepl('^(GLR)?CRC', test_otherca$Sample)), 'Group'] = crc_lab
test_otherca[which(grepl('^(GLR)?LC', test_otherca$Sample)), 'Group'] = lc_lab
test_otherca[which(grepl('^(GLR)?TC', test_otherca$Sample)), 'Group'] = tc_lab

GC_test1_pred2 = merge(GC_test1_pred, sampleinfo[, c('Sample', 'Group')], by = 'Sample')
test_otherca = as.data.frame(rbind(GC_test1_pred2[, c('Sample', 'final_prob', 'lr', 'cb', 'source_key', 'Group')], test_otherca))
test_otherca$Group = factor(test_otherca$Group, levels = c('Non-GC', 'GC', other_ca_labs))

pD <- ggplot(data = test_otherca, aes(x = Group, y = final_prob, fill = Group)) +
	geom_boxplot(outlier.shape = NA, outlier.color = NA, linewidth = 0.3) +
	geom_jitter(width = 0.2, size = 0.5) +
	geom_hline(yintercept = cutoff_spe90, color = 'red4', linetype = 'dashed', linewidth = 0.5) +
	geom_vline(xintercept = 2.5, color = 'grey40', linetype = 'dotted', linewidth = 0.5) +
	scale_fill_manual(values = c(ggsci::pal_material("blue-grey")(10)[5], "#9F1A1AFF",
	                             pal_npg(alpha = 0.6)(10)[2], pal_npg(alpha = 0.6)(10)[3], pal_npg(alpha = 0.6)(10)[4], pal_npg(alpha = 0.6)(10)[6])) +
	stat_compare_means(comparisons = lapply(other_ca_labs, function(x) c('GC', x)),
									 label = 'p.signif', method = 'wilcox.test', label.x.npc = 'center', size = 6 / .pt, hjust = 0.5, lineheight = 0.65) +
	coord_cartesian(ylim = c(0, 1.41), clip = "off") +
	annotate("text", x = Inf, y = cutoff_spe90, label = "Cutoff:\n90% specificity\nin discovery cohort", hjust = 0, vjust = 0.5, size = 5 / .pt, lineheight = 0.9) +
	labs(x = 'Test cohort\n(n = 109)', y = 'rbcDNA predictive scores') +
	theme_sig2 + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1), axis.title.x = element_text(size = 6), plot.margin = margin(t = 5, r = 60, b = 5, l = 5, unit = "pt"))

pred = test_otherca
pred$binary_c = 0; pred[pred$final_prob >= cutoff_spe90, 'binary_c'] = 1
pred$Target = 1; pred[grep('Non-GC', pred$Group), 'Target'] = 0
calc_roc <- function(g) {
	p <- pred[pred$Group %in% c('Non-GC', g),]
	as.numeric(reportROC(gold = p$Target, predictor.binary = p$binary_c, plot = F, important = "se")[c("SEN", "SEN.low", "SEN.up")])
}
all_other <- as.data.frame(rbind(
	c(calc_roc(bc_lab), bc_lab), c(calc_roc(crc_lab), crc_lab),
	c(calc_roc(lc_lab), lc_lab), c(calc_roc(tc_lab), tc_lab)
))
colnames(all_other) = c('SEN', 'SEN.low', 'SEN.up', 'Var1')
all_other$SEN = as.numeric(all_other$SEN); all_other$SEN.low = as.numeric(all_other$SEN.low); all_other$SEN.up = as.numeric(all_other$SEN.up)
all_other$perc = str_c(round(all_other$SEN * 100), "%")

pE <- ggplot(all_other, aes(x = Var1, y = SEN * 100, fill = Var1)) +
	geom_bar(stat = "identity", color = "black", position = position_dodge(), alpha = 0.8, linewidth = 0.4) +
	geom_errorbar(aes(ymin = SEN.low * 100, ymax = SEN.up * 100), linewidth = 0.4, width = 0.2, position = position_dodge(.9)) +
	labs(x=NULL, y='Proportion classified as positive (%)') +
	theme_bar + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")) +
	geom_text(aes(label = perc), vjust = 3, color = "white", position = position_dodge(.9), size = 6 / .pt) +
	scale_fill_manual(values = c(pal_npg()(10)[2], pal_npg()(10)[3], pal_npg()(10)[4], pal_npg()(10)[6])) + ylim(0, 105)

pred_GC_otherCA = pred[which(pred$Group!='Non-GC'), ]
pred_GC_otherCA[which(pred_GC_otherCA$Group=='GC'), 'Target'] = 0

roc2_GC = pROC::roc(pred_GC_otherCA$Target,pred_GC_otherCA$final_prob, percent = TRUE)

test_curves <- list(
  get_roc_curve_info(roc2_GC, "other CA vs GC", pal_material("red")(10)[10], pal_material("red", alpha=0.2)(10)[10])
)
pF <- plot_auc_panel(test_curves, title = NULL, label_y = c(22, 8, 12), test_text_y = 4, test_text = NULL)

}

load("./Figures/clinical_predictions.RData")
cohort_order <- c("Discovery", "Test", "Independent external test")
facet_cohort_labels <- c(Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent external test")
sampleinfo$Cohort <- factor(sampleinfo$Cohort, levels = cohort_order)
sampleinfo$Label <- factor(sampleinfo$Label, levels = c("Non-HCC", "HCC"))
sampleinfo$sequencing_platform <- sub("^Illumina ", "", sampleinfo$sequencing_platform)
sampleinfo$library_batch <- as.character(sampleinfo$library_batch)
sampleinfo$library_batch[is.na(sampleinfo$library_batch) | trimws(sampleinfo$library_batch) == ""] <- "Unknown"
sampleinfo$library_batch <- factor(sampleinfo$library_batch, levels = sort(unique(sampleinfo$library_batch)))
platform_colors <- c(`NovaSeq 6000` = "#7E6148B2", `NovaSeq X Plus` = "#B09C85B2")

batch_medians <- sampleinfo %>%
  filter(library_batch != "Unknown") %>%
  group_by(Cohort, Label, library_batch) %>%
  summarise(n = n(), median_score = median(final_prob), .groups = "drop")

paired_batches <- batch_medians %>%
  group_by(Cohort, library_batch) %>% filter(n_distinct(Label) == 2) %>% ungroup()
p_batch <- ggplot(batch_medians, aes(x = Label, y = median_score)) +
  geom_boxplot(aes(fill = Label), outlier.shape = NA, width = 0.65, linewidth = 0.3) +
  # geom_line(data = paired_batches, aes(group = library_batch), colour = "grey65", linewidth = 0.35, alpha = 0.7) +
  geom_point(size = 0.5, alpha = 0.6, colour = "grey20") +
  facet_grid(. ~ Cohort, labeller = labeller(Cohort = facet_cohort_labels)) +
  ggpubr::stat_compare_means(method = "wilcox.test", method.args = list(exact = FALSE),
    label.x = 1.5, label.y = 1.06, hjust = 0.5, size = 6 / .pt) +
  scale_fill_manual(values = label_colors) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(ylim = c(0, 1.12)) +
  labs(x = NULL, y = "Median rbcDNA predictive scores\nin each WGS library batch") +
  theme_sig +
  theme(panel.spacing.x = grid::unit(1, "mm"), legend.position = "none", panel.grid = element_blank(),
    strip.background = element_blank(), strip.text = element_text(size = 6),
    axis.text = element_text(size = 6, colour = "black"),
    axis.text.x = element_text(angle = 0), plot.margin = margin(5, 5, 5, 5))


platform_auc_by_cohort <- list()
for (cohort_name in c("Discovery", "Test + independent external test")) {
  for (platform_name in names(platform_colors)) {
    cohort_members <- if (cohort_name == "Discovery") "Discovery" else c("Test", "Independent external test")
    d <- sampleinfo %>% filter(Cohort %in% .env$cohort_members,
      sequencing_platform == .env$platform_name)
    roc <- pROC::roc(d$Target, d$final_prob, levels = c(0, 1), direction = "<", quiet = TRUE)
    ci <- if (min(table(d$Target)) >= 2) as.numeric(pROC::ci.auc(roc, method = "delong")) else
      c(NA_real_, as.numeric(roc$auc), NA_real_)
    platform_auc_by_cohort[[length(platform_auc_by_cohort) + 1]] <- data.frame(
      Cohort = cohort_name, Platform = platform_name, AUC = ci[2], Lower = ci[1], Upper = ci[3],
      n_HCC = sum(d$Target == 1), n_nonHCC = sum(d$Target == 0))
  }
}
platform_auc_by_cohort <- bind_rows(platform_auc_by_cohort)
platform_auc_by_cohort$Cohort <- factor(platform_auc_by_cohort$Cohort,
  levels = c("Discovery", "Test + independent external test"))
platform_auc_by_cohort$Result <- ifelse(is.na(platform_auc_by_cohort$Lower),
  sprintf("%.1f\nCI unavailable*", 100 * platform_auc_by_cohort$AUC),
  sprintf("%.1f\n(%.1f–%.1f)", 100 * platform_auc_by_cohort$AUC,
    100 * platform_auc_by_cohort$Lower, 100 * platform_auc_by_cohort$Upper))
platform_auc_by_cohort$Count <- paste0("HCC/Non-HCC\n", platform_auc_by_cohort$n_HCC,
  "/", platform_auc_by_cohort$n_nonHCC)

p_platform_auc_by_cohort <- ggplot(platform_auc_by_cohort, aes(x = Platform, y = AUC * 100, colour = Platform)) +
  geom_errorbar(data = platform_auc_by_cohort[!is.na(platform_auc_by_cohort$Lower), ],
    aes(ymin = Lower * 100, ymax = Upper * 100), width = 0.15, linewidth = 0.4) +
  geom_point(size = 2) +
  geom_text(aes(y = 105, label = Result), colour = "black", size = 5 / .pt, lineheight = 1.05) +
  geom_text(aes(y = 0, label = Count), colour = "grey25", size = 5 / .pt, lineheight = 1.05) +
  facet_grid(. ~ Cohort, labeller = labeller(Cohort = c(Discovery = "Discovery", `Test + independent external test` = "Test / independent external test"))) +
  scale_colour_manual(values = platform_colors, guide = "none") +
  scale_x_discrete(labels = c(`NovaSeq 6000` = "6000", `NovaSeq X Plus` = "X Plus")) +
  scale_y_continuous(limits = c(-5, 110), breaks = seq(0, 100, 25)) +
  labs(x = "NovaSeq platform", y = "AUC (%, 95% CI)") +
  theme_bar +
  theme(panel.spacing.x = grid::unit(1, "mm"), panel.grid = element_blank(), strip.background = element_blank(),
    strip.text = element_text(size = 6), axis.text = element_text(size = 6, colour = "black"), axis.text.x = element_text(angle = 0),
    plot.caption = element_text(size = 6, hjust = 0), plot.margin = margin(5, 5, 5, 5))


top_row <- plot_grid(pB, pA, gC, nrow = 1, rel_widths = c( 1.25, 0.75,1), labels = c("A", "B", "C"), label_size = 12, align = "h", axis = "tb")
adjusted_platform <- make_hcc_adjusted_panel(sampleinfo, "platform", out_dir)
bottom_row <- plot_grid(p_batch, p_platform_auc_by_cohort, adjusted_platform$plot, ncol = 3,
  rel_widths = c(1.2, 1, 0.7), labels = c("D", "E", "F"), label_size = 12, align = "h", axis = "tb")
figure <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 0.8))
FigS3 <- figure
ggsave(file.path(out_dir, "FigureS3.pdf"), plot = FigS3, width = 8, height = 5)
