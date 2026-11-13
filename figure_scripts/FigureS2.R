args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])
out_dir <- "./Figures"


suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
})

source("./figure_scripts/plot_function.r")
source("./figure_scripts/function.r")

load("./Figures/sampleinfo.RData")
load("./Figures/feature_data.RData")

ranked_features <- data.table::fread("./Human_model/results/2_FeatureSelection/selected_features.bed",header = FALSE, select = 1:3, nrows = 400, data.table = FALSE)

top_900_feas <- paste0("chr", sub("^chr", "", as.character(ranked_features[[1]])), ":", ranked_features[[2]], "-", ranked_features[[3]])
feature_regions <- paste0("chr", sub("^chr", "", as.character(features$chromosome)), ":", features$start, "-", features$end)

features <- features[match(top_900_feas, feature_regions), , drop = FALSE]
feature_matrix <- feature_matrix[match(top_900_feas, rownames(feature_matrix)), , drop = FALSE]
feature_regions <- feature_regions[match(top_900_feas, feature_regions)]

## Feature annotations

load(file.path(out_dir, "trn_nonHCC_smooth_anno.RData"))
chrom <- data.table::fread('figure_scripts/FeatureAnno/hcc_selected.grouped_output.txt', data.table = FALSE, check.names = FALSE)
chrom <- chrom[match(top_900_feas, chrom$Region), , drop = FALSE]
order_states <- c("quescient", "polycomb.repressed", "HET", "transcription", "enhancers", "weak.enhancers",
  "acetylations", "weak.transcription", "transcribed.and.enhancer", "exon", "promoters", "others",
  "znf", "bivalent.promoters", "TSS", "DNase")
state_names <- intersect(order_states, gsub(" ", ".", names(chrom)[-1], fixed = TRUE))
names(chrom)[-1] <- gsub(" ", ".", names(chrom)[-1], fixed = TRUE)
cm <- t(as.matrix(chrom[, state_names, drop = FALSE]))
cm <- cm[rowSums(cm) > 0, , drop = FALSE]
rownames(cm) <- gsub(".", " ", rownames(cm), fixed = TRUE)
colnames(cm) <- chrom$Region
trn_A <- sampleinfo[match(trn_ids, sampleinfo$Sample), , drop = FALSE]
stopifnot(!anyNA(trn_A$Sample), !anyDuplicated(trn_A$Sample), all(trn_A$Target %in% c(0, 1)))
median_HCC <- matrixStats::rowMedians(feature_matrix[top_900_feas, trn_A$Sample[trn_A$Target == 1], drop = FALSE])
median_Control <- matrixStats::rowMedians(feature_matrix[top_900_feas, trn_A$Sample[trn_A$Target == 0], drop = FALSE])
stopifnot(all(is.finite(median_HCC)), all(is.finite(median_Control)), all(median_HCC != median_Control))
direction_groups <- c("Higher in HCC", "Lower in HCC")
direction_colours <- setNames(c("#BE6842", "#387A9B"), direction_groups)
direction_shapes <- setNames(c(21, 24), direction_groups)
direction_table <- data.frame(region = top_900_feas, median_HCC = median_HCC, median_Control = median_Control,
  direction = ifelse(median_HCC > median_Control, direction_groups[1], direction_groups[2]))
direction_counts <- table(factor(direction_table$direction, levels = direction_groups))
direction_labels <- paste0(c("HCC high", "HCC low"), " (n = ", as.integer(direction_counts), ")")
direction_anno <- data.frame(Direction = factor(direction_table$direction, levels = direction_groups,
  labels = direction_labels), row.names = direction_table$region)
heat_chrom <- pheatmap::pheatmap(cm, cluster_cols = TRUE, cluster_rows = FALSE, scale = "none", show_colnames = FALSE,
  labels_row = c("Quiescent", "Polycomb repressed", "HET", "Transcription", "Enhancers", "Weak enhancers", "Acetylations", "Weak transcription", "Transcribed and enhancer", "Exon", "Promoters", "Others", "ZNF", "Bivalent promoters", "TSS", "DNase"),
  treeheight_col = 25, color = (grDevices::colorRampPalette(c("white", "firebrick3")))(100), breaks = seq(0,
    max(cm), length.out = 101), fontsize = 6, border_color = NA, main = paste0("Top ", nrow(chrom),
      " HCC-associated rbcDNA features"), annotation_col = direction_anno,
  annotation_colors = list(Direction = setNames(unname(direction_colours), direction_labels)),
  annotation_names_col = FALSE, annotation_legend = FALSE, legend = FALSE, silent = TRUE)
for (i in which(heat_chrom$gtable$layout$name %in% c("main", "row_annotation_names", "col_annotation_names"))) {
  heat_chrom$gtable$grobs[[i]]$gp$font <- 1L
}
for (i in which(heat_chrom$gtable$layout$name == "annotation_legend")) {
  for (j in seq_along(heat_chrom$gtable$grobs[[i]]$children)) {
    if (inherits(heat_chrom$gtable$grobs[[i]]$children[[j]], "text")) {
      heat_chrom$gtable$grobs[[i]]$children[[j]]$gp$font <- 1L
    }
  }
}
row_label_index <- which(heat_chrom$gtable$layout$name == "row_names")
row_label_col <- heat_chrom$gtable$layout$l[row_label_index]
row_label_width <- heat_chrom$gtable$widths[row_label_col]
heat_chrom$gtable$widths[row_label_col] <- grid::unit(0, "mm")
left_label_col <- heat_chrom$gtable$layout$l[heat_chrom$gtable$layout$name == "matrix"]
heat_chrom$gtable <- gtable::gtable_add_cols(heat_chrom$gtable, row_label_width, pos = left_label_col - 1L)
heat_chrom$gtable$layout$l[row_label_index] <- left_label_col
heat_chrom$gtable$layout$r[row_label_index] <- left_label_col
heat_chrom$gtable$grobs[[row_label_index]]$x <- grid::unit(1, "npc") - grid::unit(3, "bigpts")
heat_chrom$gtable$grobs[[row_label_index]]$hjust <- 1
coverage_legend_plot <- ggplot(data.frame(x = c(0, 1), y = 1, coverage = c(0, max(cm))),
  aes(x, y, fill = coverage)) + geom_tile() +
  scale_fill_gradientn(colours = grDevices::colorRampPalette(c("white", "firebrick3"))(100),
    limits = c(0, max(cm)), breaks = seq(0, max(cm), by = 20), name = "Enriched in chromatin states (%)",
    guide = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(35, "mm"), barheight = grid::unit(2.5, "mm"))) +
  theme_void(base_family = "Arial", base_size = 6) +
  theme(legend.position = "bottom", legend.title = element_text(size = 6, face = "plain"),
    legend.text = element_text(size = 6), legend.margin = margin(2, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0))
coverage_legend <- cowplot::get_plot_component(coverage_legend_plot, "guide-box-bottom")
p_chrom <- heat_chrom$gtable
coverage_legend_col <- p_chrom$layout$l[p_chrom$layout$name == "matrix"]
p_chrom <- gtable::gtable_add_rows(p_chrom, sum(coverage_legend$heights), pos = -1L)
p_chrom <- gtable::gtable_add_grob(p_chrom, coverage_legend, t = length(p_chrom$heights),
  l = coverage_legend_col, r = coverage_legend_col, clip = "off", name = "coverage_legend_bottom")
direction_table$heatmap_column <- match(direction_table$region, colnames(cm)[heat_chrom$tree_col$order])
data.table::fwrite(direction_table, file.path(pdf_dir, "FigureS2_training_median_direction.tsv"), sep = "\t")
enrichment <- data.table::fread(file.path(out_dir, "FigureS2_chromatin_enrichment.tsv"))
enrichment <- enrichment[scheme == "basic"]

enrichment[, direction := factor(direction, levels = direction_groups)]
enrichment[, center := nrow(cm) + 1L - match(annotation, rownames(cm))]
enrichment[, y := center + ifelse(direction == direction_groups[1], 0.20, -0.20)]
enrichment[, fold_label := sprintf("%.2f\u00d7", fold_enrichment)]
rowlines_A <- data.frame(center = seq_len(nrow(cm)))
enrichment_limits <- range(c(0, enrichment$log2_enrichment), finite = TRUE) + c(-0.15, 0.15)
p_enrichment <- ggplot(enrichment, aes(y = y, colour = direction, shape = direction)) +
  geom_hline(data = rowlines_A, aes(yintercept = center), colour = "#E7ECEF", linewidth = 0.22) +
  geom_vline(xintercept = 0, colour = "#7B8991", linetype = "22", linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = log2_enrichment, yend = y), linewidth = 0.55, alpha = 0.5, show.legend = FALSE) +
  geom_point(aes(x = log2_enrichment, fill = direction), size = 1.65, stroke = 0.45, show.legend = TRUE) +
  # geom_text(aes(x = 2.42, label = fold_label), hjust = 1, size = 1.95, family = "Arial", show.legend = FALSE) +
  # annotate("text", x = 2.42, y = 16.49, label = "Fold", hjust = 1, vjust = 0, size = 1.95, family = "Arial", colour = "#62727C") +
  scale_colour_manual(values = direction_colours, breaks = direction_groups, labels = direction_labels) +
  scale_shape_manual(values = direction_shapes, breaks = direction_groups, labels = direction_labels) +
  scale_fill_manual(values = direction_colours) +
  scale_y_continuous(breaks = nrow(cm):1, labels = c("Quiescent", "Polycomb repressed", "HET", "Transcription", "Enhancers", "Weak enhancers",
    "Acetylations", "Weak transcription", "Transcribed and enhancer", "Exon", "Promoters", "Others", "ZNF", "Bivalent promoters", "TSS", "DNase"), limits = c(0.5, nrow(cm) + 0.5), expand = c(0, 0)) +
  scale_x_continuous(breaks = pretty(enrichment_limits, n = 5), limits = enrichment_limits, expand = c(0, 0)) +
  guides(shape = "none", fill = "none", colour = guide_legend(nrow = 1, byrow = TRUE,
    override.aes = list(shape = unname(direction_shapes), fill = unname(direction_colours), size = 2))) +
  labs(x = expression(log[2]("observed / matched background")), y = "Chromatin states") +
  theme_bw(base_family = "Arial", base_size = 6) + theme(
    axis.title = element_text(size = 8, colour = "black", margin = margin(t = 8)),
    axis.text = element_text(size = 6, colour = "black"),
    axis.ticks = element_blank(), panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#E7ECEF", linewidth = 0.25), panel.grid.minor = element_blank(),
    legend.title = element_blank(), legend.text = element_text(size = 6, colour = "black"),
    legend.key.height = grid::unit(3, "mm"), legend.key.width = grid::unit(5, "mm"),
    legend.margin = margin(0, 0, 3, 0), legend.spacing.x = grid::unit(2, "mm"),
    legend.position = "top", legend.direction = "horizontal", legend.justification = "center",
    legend.location = "plot", axis.title.x = element_text(hjust = 1),
    legend.box = "horizontal", plot.margin = margin(3, 7, 3, 2)) + coord_cartesian(clip = "off")

chrom_alignment <- p_chrom
chrom_alignment$layout$name[chrom_alignment$layout$name == "matrix"] <- "panel"
heat_panel_row <- chrom_alignment$layout$t[chrom_alignment$layout$name == "panel"]
chrom_alignment$heights[heat_panel_row] <- grid::unit(1, "null")
heat_panel_col <- chrom_alignment$layout$l[chrom_alignment$layout$name == "panel"]
chrom_alignment$widths[heat_panel_col] <- grid::unit(1, "null")
chrom_alignment <- gtable::gtable_add_cols(chrom_alignment, grid::unit(3, "mm"), pos = -1L)
enrichment_alignment <- ggplotGrob(p_enrichment)
chrom_enrichment_aligned <- list(chrom_alignment, enrichment_alignment)
panel_rows <- lapply(chrom_enrichment_aligned, function(g) g$layout[g$layout$name == "panel", c("t", "b")])
top_heights <- lapply(seq_along(chrom_enrichment_aligned), function(i) sum(chrom_enrichment_aligned[[i]]$heights[seq_len(panel_rows[[i]]$t - 1L)]))
bottom_heights <- lapply(seq_along(chrom_enrichment_aligned), function(i) sum(chrom_enrichment_aligned[[i]]$heights[seq.int(panel_rows[[i]]$b + 1L, length(chrom_enrichment_aligned[[i]]$heights))]))
common_top <- do.call(grid::unit.pmax, top_heights)
common_bottom <- do.call(grid::unit.pmax, bottom_heights)
for (i in seq_along(chrom_enrichment_aligned)) {
  g <- chrom_enrichment_aligned[[i]]
  padding_position <- panel_rows[[i]]$t - 1L
  g <- gtable::gtable_add_rows(g, common_top - top_heights[[i]], pos = padding_position)
  g <- gtable::gtable_add_rows(g, common_bottom - bottom_heights[[i]], pos = -1L)
  chrom_enrichment_aligned[[i]] <- g
}
p_chrom_combined <- cowplot::plot_grid(plotlist = chrom_enrichment_aligned, nrow = 1, rel_widths = c(1, 0.5))

features <- data.frame(chr = features$chromosome, start = features$start, end = features$end, region = rownames(feature_matrix))
fgr <- genomic_ranges(features, "chr", bed = TRUE)
rgr <- genomic_ranges(updated_rbcDNAenriched_regions, "chr", bed = TRUE)
h <- GenomicRanges::findOverlaps(fgr, rgr, ignore.strand = TRUE)
features$overlaps_rbcDNA_enriched <- seq_len(nrow(features)) %in% unique(S4Vectors::queryHits(h))
overlapped <- sum(features$overlaps_rbcDNA_enriched)
pie_df <- data.frame(name = c("Overlapped", "Not overlapped"), value = c(overlapped, nrow(features) -
  overlapped), denominator = nrow(features))
pie_df$percentage <- 100 * pie_df$value/pie_df$denominator
p_pie <- ggplot(pie_df, aes("", value, fill = name)) +
  geom_col(width = 1, color = "white", linewidth = 0.2) +
  coord_polar(theta = "y") +
  geom_text(aes(label = sprintf("%.1f%% (%d/%d)", percentage, value, denominator)),
    position = position_stack(vjust = 0.5), size = 2.5) +
  scale_fill_manual(values = c(Overlapped = "#1B7837",
    `Not overlapped` = "#D9D9D9")) +
  theme_void(base_size = 7) +
  theme(legend.position = "none", plot.title = element_text(size = 6,
    hjust = 0.5)) +
  labs(fill = NULL, title = paste0("HCC-associated rbcDNA features\noverlapped with ",
    nrow(updated_rbcDNAenriched_regions), "\nrbcDNA-enriched regions"))

atac <- data.table::fread(file.path(out_dir, "converted_merged_filtered_GSE74912.txt"), data.table = FALSE)
names(atac)[1:3] <- c("chr", "start", "end")
atac_df <- rbind(genomic_atac_signal(updated_rbcDNAenriched_regions, atac, "rbcDNA-enriched regions"),
  genomic_atac_signal(features, atac, "HCC features"))
atac_df$label <- factor(atac_df$label, levels = c("rbcDNA-enriched regions", "HCC features"))
stopifnot(any(atac_df$has_overlap))
cutoff <- median(atac_df$nor_atac_sum[atac_df$has_overlap])
atac_df$above_pooled_median <- atac_df$has_overlap & atac_df$nor_atac_sum > cutoff
atac_summary <- do.call(rbind, lapply(levels(atac_df$label), function(label) {
  z <- atac_df[atac_df$label == label, ]
  data.frame(label = label, class = c("Above median", "At/below median"), count = c(sum(z$above_pooled_median),
    sum(!z$above_pooled_median)), denominator = nrow(z), cutoff = cutoff)
}))

atac_summary$label <- factor(atac_summary$label, levels = c("rbcDNA-enriched regions", "HCC features"))
atac_summary$class <- factor(atac_summary$class, levels = c("Above median", "At/below median"))
atac_summary$percentage <- 100 * atac_summary$count/atac_summary$denominator
above <- atac_summary[atac_summary$class == "Above median", ]
p_above <- ggplot(above, aes(label, percentage, fill = label)) +
  geom_col(color = "grey80", linewidth = 0.2, width = 0.75) +
  geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", percentage, count, denominator)), vjust = -0.25, size = 2) +
  scale_fill_manual(values = c("#BC3C29", "#0072B5")) +
  scale_y_continuous(limits = c(0, 105), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Percentage of rbcDNA features with\nhigh chromatin accessibility across\nnormal hematopoietic cell types") +
  theme_classic(base_size = 7) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

p_atac <- ggplot(atac_df, aes(label, nor_atac_sum, color = label)) +
  geom_boxplot(outlier.size = 0.25, linewidth = 0.25) +
  scale_color_manual(values = c("#BC3C29", "#0072B5")) +
  labs(x = NULL, y = "Chromatin accessibility signal intensity\nwithin rbcDNA regions\nacross normal hematopoietic cell types") +
  stat_compare_means(aes(label = paste0(after_stat(method), ",\n", after_stat(p.signif))),
      method = "wilcox.test", label.x.npc = "center", label.y = Inf, size = 6 / .pt, hjust = 0.5, vjust = 1.1)+
  theme_bw(base_size = 7) +
  theme(legend.position = "none",
    panel.grid = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))

p_atac_combined <- plot_grid(p_above, p_atac, ncol = 2, rel_widths = c(0.7, 0.7), align = "h", axis = "tb")

plot = plot_grid(p_chrom_combined, plot_grid(p_pie, p_atac_combined, ncol = 2, rel_widths = c(0.8, 1.6), labels = c("B", "C"), label_size = 12), 
      ncol = 1, rel_heights = c(1, 0.7), labels = c("A", ""), label_size = 12)

ggsave(file.path(pdf_dir, "FigureS2.pdf"), plot, width = 8, height = 6)


