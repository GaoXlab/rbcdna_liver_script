args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])
out_dir <- "./Figures"


suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggridges)
})

source("./figure_scripts/plot_function.r")
source("./figure_scripts/function.r")

load("./Figures/sampleinfo.RData")
load("./Figures/feature_data.RData")

theme2 = theme_sig + 
         theme(axis.title = element_text(size = 8, color='black'), 
               axis.text.x = element_text(size = 6, color='black', angle = 45, hjust = 1), 
               axis.text.y = element_text(size = 6, color='black'), 
               plot.title = element_text(size = 8, hjust = 0.5), legend.position = 'none', 
               strip.background = element_blank(), 
               strip.text = element_text(size = 6), strip.clip = "off", panel.spacing.x = grid::unit(1, "mm"))

## Sequencing profiles
ref <- new.env()
load(file.path(out_dir, "summary_sequencing_reads.RData"), ref)
reads <- ref$summary_sequencing_reads
cutoffs <- c("+ 0pg gDNA", "+ 3pg gDNA", "+ 6pg gDNA", "+ 12pg gDNA", "+ 18pg gDNA", "+ 30pg gDNA", "+ 60pg gDNA", "+ 120pg gDNA", "gDNA")
fixed_mt <- reads[reads$SampleType %in% cutoffs, c("Sample", "mt (%)", "SampleType")]
names(fixed_mt) <- c("Sample", "value_mt", "SampleType")
fixed_mt$value_mt <- as.numeric(fixed_mt$value_mt)
fixed_mt$Group <- "Reference"
new_mt <- data.frame(Sample = sampleinfo$Sample, value_mt = sampleinfo$chrM, 
                     SampleType = ifelse(sampleinfo$InputSheet == "Table S1", "Dataset A", "Dataset B"), Group = "HCC datasets")
missing_mt <- new_mt[!is.finite(new_mt$value_mt), ]
new_mt <- new_mt[is.finite(new_mt$value_mt), ]

paired_qc <- data.table::fread(file.path(out_dir, "five_paired_controls_MT_QC.tsv"), data.table = FALSE)
paired <- paired_qc[paired_qc$SampleType %in% c("Control_gDNA", "Control_rbcDNA"), ]
stopifnot(!anyDuplicated(paired$Sample),
          sum(paired$SampleType == "Control_gDNA") == 5L,
          sum(paired$SampleType == "Control_rbcDNA") == 5L)
paired_mt <- data.frame(Sample = paired$Sample,
                        value_mt = round(100 * paired$mt / paired$total_reads, 4),
                        SampleType = paired$SampleType, Group = "Controls")
plot_mt <- rbind(fixed_mt, paired_mt, new_mt)
plot_mt$Group <- factor(plot_mt$Group, levels = c("Reference", "Controls", "HCC datasets"))
plot_mt$SampleType <- factor(plot_mt$SampleType, levels = c(cutoffs, "Control_rbcDNA", "Control_gDNA", "Dataset A", "Dataset B"))
mt_colors <- setNames(c(rev(RColorBrewer::brewer.pal(7, "Reds")[c(1, 5, 6, 7)]), RColorBrewer::brewer.pal(9,
  "Blues")[c(1, 3, 4, 6, 9)], "#E64B35", "#3E60AA", "#CB181D", "#2171B5"), levels(plot_mt$SampleType))

p_mt <- ggplot(plot_mt, aes(SampleType, value_mt, fill = SampleType)) +
  geom_boxplot(outlier.shape = NA,
    linewidth = 0.2) +
  geom_point(position = position_jitter(width = 0.15, seed = 1234), size = 0.15) +
  geom_hline(yintercept = 0.04, linetype = "dashed", color = "grey") +
  scale_fill_manual(values = mt_colors) +
  facet_grid(~Group, scales = "free_x", space = "free_x", labeller = labeller(Group = c(
    Reference = "Reference", Controls = "Non-HCC", `HCC datasets` = "HCC datasets"))) +
  coord_cartesian(ylim = c(0, 0.15)) +
  labs(x = "Added leukocyte DNA (pg)",
    y = "Proportion of rbcDNA or leukocyte DNA\nmapped to MT regions (%)", subtitle = NULL) + theme2


load(file.path(out_dir, "trn_nonHCC_smooth_anno.RData"))
load(file.path(out_dir, "r_g_5controls_smooth.RData"), ref)
load(file.path(out_dir, "hg38_annotation.RData"), ref)
profiles <- list()
for (resolution in c("1000", "100")) {
  new <- get(paste0("df_nonHCC_", resolution, "kanno"))
  new$SampleType <- "Discovery_Control"
  rbc <- genomic_arm_annotation(ref[[paste0("HD5_rbcDNA_", resolution, "kb")]], ref$arms)
  gdna <- genomic_arm_annotation(ref[[paste0("HD5_gDNA_", resolution, "kb")]], ref$arms)
  rbc$SampleType <- "Control_rbcDNA"
  gdna$SampleType <- "Control_gDNA"
  cols <- c("chromosome", "start", "end", "median", "min", "max", "feature", "arm", "SampleType")
  profiles[[resolution]] <- rbind(rbc[, cols], gdna[, cols], new[, cols])
}

discovery_control_n <- 126L
fixed_rbc_n <- sum(paired$SampleType == "Control_rbcDNA")
fixed_gdna_n <- sum(paired$SampleType == "Control_gDNA")

profile_theme <- theme_classic(base_size = 6) +
	theme(
		axis.text.x = element_blank(),
		axis.text.y = element_text(size = 5),
		axis.ticks.x = element_blank(),
		strip.text.y = element_blank(),
		strip.text.x = element_text(size = 5),
		strip.background.x = element_blank(),
		strip.placement = "outside",
		axis.title.x = element_blank(),
		legend.position = "none",
		panel.grid.major = element_blank(),
		panel.grid.minor = element_blank()
	)


exp <- profiles[["1000"]]
exp$SampleType[exp$SampleType == "Discovery_Control"] <- "trn_HD"
exp$SampleType <- factor(exp$SampleType, levels = c("Control_rbcDNA", "Control_gDNA", "trn_HD"))
df_HD_1000kanno <- df_nonHCC_1000kanno
p0_base <- ggplot() +
	geom_hline(yintercept = 1, linewidth = 0.3, linetype = 'dashed', color = 'grey') +
	geom_ribbon(data = exp[exp$SampleType != 'trn_HD',], aes(x = start, ymin = min, ymax = max, fill = SampleType), alpha = 0.6) +
	geom_line(data = exp[exp$SampleType != 'trn_HD',], aes(x = start, y = median, group = 1, color = SampleType), linewidth = 0.3) +
	scale_fill_manual(values = c("#E64B35FF", "#3E60AA")) +
	scale_color_manual(values = c("#E64B35FF", "#3E60AA")) +
	facet_grid(SampleType ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	ylim(0.5, 2) + labs(y=NULL) +
	profile_theme + theme(strip.text.x = element_blank(), panel.background = element_rect(fill = '#F0F0F0'), plot.margin = margin(t = 5, r = 5, b = 5, l = 40, unit = "pt"))

p1_base <- ggplot() +
	geom_hline(yintercept = 1, linewidth = 0.3, linetype = 'dashed', color = 'grey') +
	geom_ribbon(data = exp[exp$SampleType == 'trn_HD',], aes(x = start, ymin = min, ymax = max, fill = SampleType), alpha = 0.6) +
	geom_line(data = exp[exp$SampleType == 'trn_HD',], aes(x = start, y = median, group = 1, color = SampleType), linewidth = 0.3) +
	scale_fill_manual(values = c("#BC3C29CC")) +
	scale_color_manual(values = c("#BC3C29CC")) +
	facet_grid(SampleType ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	ylim(0.5, 2) + labs(y=NULL) +
	profile_theme + theme(strip.text.x = element_blank())

p1_anno <- ggplot(df_HD_1000kanno) +
	geom_tile(aes(x = start, y = broadPeak_y, fill = broadPeak), colour = NA) +
	scale_fill_gradient2(low = "white", high = "red4") +
	facet_grid(. ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	profile_theme + labs(x = 'Chromosomes', y = NULL) +
	theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.x = element_text(color = "black", size = 8))

aligned_panel_A <- cowplot::align_plots(p0_base, p1_base, p1_anno, align = "v", axis = "lr")
right_col_A <- plot_grid(plotlist = aligned_panel_A, ncol = 1, rel_heights = c(1.6, 0.8, 0.5))


p_A <- ggdraw(right_col_A) +
  draw_label("Control samples, rbcDNA (n = 5)", x = 0.1, y = 0.98, hjust = 0, vjust = 1, size = 6) +
  draw_label("Control samples, leukocyte DNA (n = 5)", x = 0.1, y = 0.67, hjust = 0, vjust = 1, size = 6) +
  draw_label("Non-HCC (n = 126)", x = 0.1, y = 0.4, hjust = 0, vjust = 1, size = 6)

region_windows <- data.frame(chr = c(1, 1, 2), 
                             start = c(198000001, 96700001, 180200001),
                             end = c(200100001, 99100001, 182700001))
regional_panels <- list()
for (i in seq_len(nrow(region_windows))) {
  r <- region_windows[i, ]
  exp1_1 <- df_nonHCC_100kanno[df_nonHCC_100kanno$chromosome == r$chr &
    df_nonHCC_100kanno$start > r$start & df_nonHCC_100kanno$end < r$end, ]
  exp1_1$SampleType <- "trn_HD"
  exp1 <- profiles[["100"]]
  exp1 <- exp1[exp1$chromosome == r$chr & exp1$start > r$start & exp1$end < r$end &
    exp1$SampleType != "Discovery_Control", ]
  exp1$SampleType <- factor(exp1$SampleType, levels = c("Control_rbcDNA", "Control_gDNA"))
region_ylim <- range(c(1, exp1$min, exp1$max, exp1_1$min, exp1_1$max), na.rm = TRUE)
p0_gc <- ggplot() +
	geom_hline(yintercept = 1, linewidth = 0.3, linetype = 'dashed', color = 'grey') +
	geom_ribbon(data = exp1, aes(x = start, ymin = min, ymax = max, fill = SampleType), alpha = 0.5) +
	geom_line(data = exp1, aes(x = start, y = median, group = 1, color = SampleType), linewidth = 0.3) +
	scale_fill_manual(values = c("#E64B35FF", "#3E60AA")) +
	scale_color_manual(values = c("#E64B35FF", "#3E60AA")) +
	facet_grid(SampleType ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	scale_y_continuous(breaks = pretty(region_ylim, n = 3)) +
  coord_cartesian(ylim = region_ylim) + labs(y = NULL) +
	profile_theme + theme(strip.text.x = element_blank(), panel.background = element_rect(fill = '#F0F0F0'), plot.margin = margin(t = 5, r = 5, b = 5, l = 20, unit = "pt"))

p0_gc1 <- ggplot() +
	geom_hline(yintercept = 1, linewidth = 0.3, linetype = 'dashed', color = 'grey') +
	geom_ribbon(data = exp1_1, aes(x = start, ymin = min, ymax = max), fill = "#BC3C29CC", alpha = 0.5) +
	geom_line(data = exp1_1, aes(x = start, y = median, group = 1), color = "#BC3C29CC", linewidth = 0.3) +
	facet_grid(SampleType ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	scale_y_continuous(breaks = pretty(region_ylim, n = 3)) +
  coord_cartesian(ylim = region_ylim) + labs(y = NULL) +
	profile_theme + theme(strip.text.x = element_blank())

p1_anno_part1 <- ggplot(exp1_1) +
	geom_tile(aes(x = start, y = broadPeak_y, fill = broadPeak), colour = NA) +
	scale_fill_gradient2(low = "white", high = "red4") +
	facet_grid(. ~ arm, switch = "x", space = "free_x", scales = "free_x") +
	labs(x = NULL, y = NULL) +
	profile_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

aligned_panel <- cowplot::align_plots(p0_gc, p0_gc1, p1_anno_part1, align = "v", axis = "lr")
right_col_B <- plot_grid(plotlist = aligned_panel, ncol = 1, rel_heights = c(2.1, 1.05, 0.65))

  gene_panel <- genomic_gene_track(ref$knownGene.hg38, as.character(r$chr), r$start, r$end,
    paste0("Chromosome ", r$chr))
  regional_panels[[i]] <- plot_grid(p0_gc + labs(title = paste0("Chr", r$chr, ":", r$start, "-", r$end)),
    p0_gc1, p1_anno_part1, gene_panel, ncol = 1, rel_heights = c(2.1, 1.05, 0.65, 0.6), align = "v", axis = "lr")
}
p_B <- plot_grid(plotlist = regional_panels, ncol = 3)

p_C <- p_mt %+% plot_mt[plot_mt$Group == "Reference", ] +
  facet_null() +
  labs(x = NULL, title = "Added leukocyte DNA (pg)") + theme2

p_D <- p_mt %+% plot_mt[plot_mt$Group != "Reference", ] +
  labs(x = NULL, subtitle = NULL) +
  scale_x_discrete(labels = c(Control_rbcDNA = "rbcDNA", Control_gDNA = "Leukocyte DNA", `Dataset A` = "Dataset A", `Dataset B` = "Dataset B")) +
  theme2


plot_density_auc_panel <- function(var_name, x_label, ridge_from = NULL, ridge_to = NULL, ref_line = NULL) {
  group_colors <- c(`Non-HCC` = "#687F87", HCC = "#A50F15")
  facet_cohort_labels <- c(Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent\nexternal test")
  cohort_order <- c("Discovery", "Test", "Independent external test")

  selected <- sampleinfo[is.finite(sampleinfo[[var_name]]), , drop = FALSE]
  direction_data <- selected[selected$Cohort == "Discovery", , drop = FALSE]
  med_control <- median(direction_data[[var_name]][direction_data$Target == 0])
  med_hcc <- median(direction_data[[var_name]][direction_data$Target == 1])
  roc_direction <- if (med_control <= med_hcc) "<" else ">"
  ridge_layer <- if (!is.null(ridge_from) || !is.null(ridge_to)) {
    stat_density_ridges(geom = "density_ridges", scale = 1.5, rel_min_height = 0.01,
      linewidth = 0.4, alpha = 0.35, from = ridge_from, to = ridge_to)
  } else {
    stat_density_ridges(geom = "density_ridges", scale = 1.5, rel_min_height = 0.01,
      linewidth = 0.4, alpha = 0.35)
  }
  density <- ggplot(selected, aes(x = .data[[var_name]], y = Label, fill = Label, colour = Label)) +
    ridge_layer +
    scale_colour_manual(values = group_colors) + scale_fill_manual(values = group_colors) +
    coord_flip(clip = "off") + facet_grid(. ~ Cohort, labeller = labeller(Cohort = c(
      Discovery = "Discovery", Test = "Test",
      `Independent external test` = "Independent\nexternal test"))) +
    labs(x = x_label, y = NULL) +
    geom_vline(xintercept = med_control, linetype = "dashed", linewidth = 0.3) + theme2
  if (!is.null(ref_line)) {
    density <- density + geom_vline(xintercept = ref_line, linetype = "dashed", colour = "grey") +
      scale_x_continuous(breaks = function(x) sort(unique(c(scales::breaks_pretty()(x), ref_line))))
  }
  auc_data <- lapply(cohort_order, function(cohort) {
    d <- selected[selected$Cohort == cohort, , drop = FALSE]
    stopifnot(all(c(0L, 1L) %in% d$Target))
    roc <- pROC::roc(d$Target, d[[var_name]], levels = c(0, 1), direction = roc_direction,
      percent = TRUE, quiet = TRUE)
    ci <- pROC::ci.auc(roc, method = "delong", conf.level = 0.95)
    data.frame(Cohort = cohort, AUC = as.numeric(roc$auc),
      CI95_lower = as.numeric(ci[1]), CI95_upper = as.numeric(ci[3]))
  })
  auc_data <- do.call(rbind, auc_data)
  auc_data$Cohort <- factor(auc_data$Cohort, levels = rev(cohort_order))
  auc <- ggplot(auc_data, aes(x = Cohort, y = AUC)) +
    geom_errorbar(aes(ymin = CI95_lower, ymax = CI95_upper), width = 0.18, linewidth = 0.4, color = "grey35") +
    geom_point(size = 2, color = cohort_colors[["Discovery"]]) +
    scale_x_discrete(labels = facet_cohort_labels) +
    scale_y_continuous(breaks = seq(20, 80, 20), limits = c(0, 100), expand = expansion(mult = c(0.04, 0.04))) +
    coord_flip() + labs(title = x_label, x = NULL, y = "AUC (%, 95% CI)") + theme2 +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4), axis.line = element_blank(),
    axis.text = element_text(size = 6, color='black'),
    axis.text.x = element_text(angle = 0, hjust = 0.5)) 
    
  density <- ggplotGrob(density)
  panel_columns <- sort(unique(density$layout$l[grepl("^panel", density$layout$name)]))
  density <- gtable::gtable_add_rows(density, grid::unit(4, "mm"))
  bottom_row <- length(density$heights)
  density <- gtable::gtable_add_grob(density, grid::textGrob("Dataset A", gp = grid::gpar(fontsize = 6)), t = bottom_row, l = panel_columns[1], r = panel_columns[2])
  density <- gtable::gtable_add_grob(density, grid::textGrob("Dataset B", gp = grid::gpar(fontsize = 6)), t = bottom_row, l = panel_columns[3])
  list(density = density, auc = auc)
}
p_mt_cohort <- plot_density_auc_panel("chrM", "", ridge_from = 0, ridge_to = 0.04, ref_line = 0.04)

ggsave(file.path(pdf_dir, "FigureS1.pdf"), plot = plot_grid(p_A, p_B, 
  plot_grid(p_C, p_D, p_mt_cohort$density, p_mt_cohort$auc, ncol = 4, rel_widths = c(0.6, 0.5, 1.1 / 1.9, 0.8 / 1.9),
    labels = c("C", "D", "", ""), label_size = 12, align = "h", axis = "tb"),
  ncol = 1, rel_heights = c(1, 0.8, 0.95), labels = c("A", "B", ""), label_size = 12), width = 8, height = 8)

