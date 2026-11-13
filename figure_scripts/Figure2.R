args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])


suppressPackageStartupMessages({
  library(ggplot2)
  library(stringr)
  library(cowplot)
  library(data.table)
  library(GenomicRanges)
  library(annotatr)
  library(rGREAT)
  library(ggpubr)
  library(ggsci)
})
source("./figure_scripts/plot_function.r")
source("./figure_scripts/function.r")

mytheme <- theme_classic(base_size=6) + theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(size=6),
    axis.title = element_text(size=8),
    axis.ticks.x = element_blank(),
    strip.text.y = element_blank(),
    strip.text.x = element_text(size=6),
    strip.background.x = element_blank(),
    strip.placement = "outside",
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank())

theme_bar <- theme_bw() +
      theme(legend.position='none',
        axis.text = element_text(color = "black", size = 6),
        axis.title = element_text(color = "black", size = 8),
        axis.title.x = element_blank(),
        strip.text = element_text(color = "black", size = 6),
        strip.background = element_blank(),
        plot.title = element_text(color = "black", size = 6, hjust = 0.5),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.4),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

theme_bar1 <- theme_bw() +
      theme(legend.position='none',
        axis.text = element_text(color = "black", size = 6),
        axis.title = element_text(color = "black", size = 8),
        strip.text = element_text(color = "black", size = 6),
        plot.title = element_text(color = "black", size = 6, hjust = 0.5),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.4),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

theme_sig2 <- theme_classic() + theme(
    legend.position='none',
    axis.text = element_text(color = "black", size = 6),
    axis.title = element_text(color = "black", size = 8),
    strip.text = element_text(color = "black", size = 6),
    axis.line = element_line(linewidth = 0.02),
    axis.ticks = element_line(linewidth = 0.02),
    axis.line.x = element_line(color = "black", linewidth = 0.3),
    axis.line.y = element_line(color = "black", linewidth = 0.3),
    axis.ticks.x = element_line(color = "black", linewidth = 0.3),
    axis.ticks.y = element_line(color = "black", linewidth = 0.3),
    strip.background=element_blank(),
    plot.margin = margin(5, 5, 5, 5))

load("./Figures/sampleinfo.RData")
load("./Figures/feature_data.RData")

ranked_features <- data.table::fread("./Human_model/results/2_FeatureSelection/selected_features.bed", header = FALSE, select = 1:3, nrows = 400, data.table = FALSE)

selected_feature_ids <- paste0("chr", sub("^chr", "", as.character(ranked_features[[1]])), ":", ranked_features[[2]], "-", ranked_features[[3]])

feature_regions <- paste0("chr", sub("^chr", "", as.character(features$chromosome)), ":", features$start, "-", features$end)

features <- features[match(selected_feature_ids, feature_regions), , drop = FALSE]
feature_matrix <- feature_matrix[match(selected_feature_ids, rownames(feature_matrix)), , drop = FALSE]
feature_regions <- feature_regions[match(selected_feature_ids, feature_regions)]

## Discovery features
trn <- sampleinfo[match(trn_ids, sampleinfo$Sample), ]
m <- t(feature_matrix[selected_feature_ids, trn_ids, drop = FALSE])
stage <- ifelse(trn$Target == 0, "Non-HCC", ifelse(trn$Stage %in% c("III", "IV"), "III_IV", trn$Stage))
afp <- ifelse(trn$AFP_censor == "missing", "Unknown", ifelse(trn$AFP_bound < 20, "low", "high"))
anno <- data.frame(
  Gender = ifelse(is.na(trn$Gender), "Unknown", trn$Gender), Age = trn$Age,
  AFP = afp, Stage = ifelse(stage == "Non-HCC", "Non-HCC", stage),
  Label = unname(label_labels[as.character(trn$Label)]), row.names = trn$Sample)
ann_colors <- list(
  Gender = c(Male = "#6F99AD", Female = "#E18727"),
  AFP = c(low = "#8491B4", high = "#DC0000", Unknown = "grey"),
  Stage = c(I = "#FDC173", II = "#FA9B58", III_IV = "#F0643F", `Non-HCC` = "#3C5488"),
  Label = c(`Non-HCC` = "#3C5488", HCC = "red4"))
z <- scale(m)
stopifnot(all(is.finite(z)))
lim <- max(abs(z))
heat <- pheatmap::pheatmap(
  z, cluster_cols = TRUE, cluster_rows = TRUE,
  clustering_distance_rows = "correlation", clustering_distance_cols = "correlation",
  color = c(colorRampPalette(c("#084594", "#08519c", "white"))(50),
            colorRampPalette(c("white", "#cb181d", "firebrick3"))(50)),
  breaks = seq(-lim, lim, length.out = 101), treeheight_col = 0, border_color = NA,
  annotation_row = anno, annotation_colors = ann_colors, 
  show_rownames = FALSE, show_colnames = FALSE, silent = TRUE, fontsize = 6,
  main = paste0("Top 400 HCC-associated rbcDNA features"))

for (i in which(heat$gtable$layout$name %in% c("main", "row_annotation_names", "col_annotation_names"))) {
  heat$gtable$grobs[[i]]$gp$font <- 1L
}
for (i in which(heat$gtable$layout$name == "annotation_legend")) {
  for (j in seq_along(heat$gtable$grobs[[i]]$children)) {
    if (inherits(heat$gtable$grobs[[i]]$children[[j]], "text")) {
      heat$gtable$grobs[[i]]$children[[j]]$gp$font <- 1L
    }
  }
}

heat_order <- m[heat$tree_row$order, heat$tree_col$order, drop = FALSE]
heat_data <- data.frame(Sample = rownames(heat_order), anno[rownames(heat_order), ], heat_order, check.names = FALSE)

# load('/Users/xingyun/Documents/Data Report/DataReport/For manuscript（HCC）/FinalCheck_HCC/Figures/Figure2//trn_100k.RData')
# profile <- trn_100k
profile_data <- new.env(parent = emptyenv())
load("./Figures/trn_100kb.RData", envir = profile_data)
profile <- profile_data$trn_100k
stopifnot(identical(names(profile), c("chr", "start", "end", trn_ids)))
feature <- fread("./Human_model/hcc/all.hcc.tab", data.table = FALSE, check.names = FALSE, quote = "")
names(feature) <- gsub("['\"]", "", sub("^#", "", names(feature)))
names(feature)[-(1:3)] <- sub("[.]uniq[.]nodup[.]bam$", "", names(feature)[-(1:3)])
rownames(feature) <- paste0("chr", sub("^chr", "", feature[[1]]), ":", feature[[2]], "-", feature[[3]])
feature <- feature[, trn$Sample, drop = FALSE]
available_ids <- intersect(trn$Sample, names(profile))
available_trn <- trn[match(available_ids, trn$Sample), , drop = FALSE]
stopifnot(all(c("Non-HCC", "HCC") %in% available_trn$Label))
direction <- rowMeans(feature_matrix[selected_feature_ids, trn$Sample[trn$Target == 1], drop = FALSE]) -
             rowMeans(feature_matrix[selected_feature_ids, trn$Sample[trn$Target == 0], drop = FALSE])
chosen_regions <- c("chr13:60270000-60630000", "chr16:920000-1220000")
chosen_regions <- chosen_regions[!is.na(chosen_regions)]
stopifnot(length(chosen_regions) == 2L)
control_df <- t(feature[chosen_regions, available_trn$Sample[available_trn$Target == 0], drop = FALSE])
hcc_df <- t(feature[chosen_regions, available_trn$Sample[available_trn$Target == 1], drop = FALSE])
control_ratio <- control_df[, 2] / control_df[, 1]
hcc_ratio <- hcc_df[, 1] / hcc_df[, 2]
stopifnot(all(is.finite(control_ratio)), all(is.finite(hcc_ratio)), length(control_ratio) >= 30L, length(hcc_ratio) >= 30L)
plot_controls <- names(tail(sort(control_ratio), 30))
plot_hcc_dfs <- names(tail(sort(hcc_ratio), 30))
plot_ids <- c(plot_controls, plot_hcc_dfs)
plot_trn <- trn[match(plot_ids, trn$Sample), , drop = FALSE]
profile <- profile[, c("chr", "start", "end", plot_ids), drop = FALSE]
feature <- feature[, plot_ids, drop = FALSE]
regions <- features[match(chosen_regions, feature_regions), , drop = FALSE]
regions <- data.frame(chr = regions$chromosome, start = regions$start, end = regions$end,
    plot_start = c(59500000, 500000), plot_end = c(61500000, 1500000))

region_ids <- paste0("chr", regions$chr, ":", as.integer(regions$start), "-", as.integer(regions$end))

examples <- feature[region_ids, plot_ids, drop = FALSE]
panels <- list()
for (i in seq_len(nrow(regions))) {
  region <- regions[i, ]
  box <- data.frame(
    Sample = plot_trn$Sample,
    Group = factor(unname(label_labels[as.character(plot_trn$Label)]), levels = c("Non-HCC", "HCC")),
    fea = as.numeric(unlist(examples[i, plot_ids], use.names = FALSE)))
  curve <- profile[as.character(profile$chr) == as.character(region$chr) &
                     profile$start >= region$plot_start &
                     profile$end <= region$plot_end, ]
  med <- do.call(rbind, lapply(c("Non-HCC", "HCC"), function(label) {
    ids <- plot_trn$Sample[plot_trn$Label == label]
    data.frame(curve[, 1:3],
               median = matrixStats::rowMedians(as.matrix(curve[, ids, drop = FALSE])),
               Label = label, n = length(ids))
  }))
  curve_range <- range(med$median)
  p_line <- ggplot() +
    coord_cartesian(xlim = c(region$plot_start, region$plot_end)) +
    geom_vline(aes(xintercept = c(region$start, region$end)), colour = "#FDC173", linewidth = 0.1, linetype = "dashed") +
    geom_rect(aes(xmin = region$start, xmax = region$end, ymin = curve_range[1], ymax = curve_range[2]), fill = "#FDC173", alpha = 0.1) +
    geom_line(data = med[med$Label == "Non-HCC", ], aes(x = start, y = median), linewidth = 0.5, color = "#3C5488") +
    geom_line(data = med[med$Label == "HCC", ], aes(x = start, y = median), linewidth = 0.5, color = "red4") +
    labs(title = paste0("Chr", region$chr, ":", region$plot_start, "-", region$plot_end),
         x = NULL, y = "Normalized read counts\n(in 100kb)") +
    theme_bar1 + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))
  yr <- range(box$fea, na.rm = TRUE)
  p_box <- ggplot(box, aes(x = Group, y = fea, fill = Group)) +
    geom_boxplot(outlier.shape = NA) +
    scale_fill_manual(values = c("#3C5488", "red4")) +
    stat_compare_means(comparisons = list(c("Non-HCC", "HCC")), label = "p.signif", method = "wilcox.test", label.y = yr[1] + 0.88 * diff(yr)) +
    labs(title = sub("^chr", "Chr", region_ids[i]), x = NULL, y = "Normalized read counts") +
    theme_sig2 + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5), plot.title = element_text(size = 6, hjust = 0.5))
  panels[[i]] <- plot_grid(p_box, p_line, ncol = 2, rel_widths = c(0.95, 2), align = "h", axis = "tb")
}
p_panel_B <- plot_grid(plotlist = panels, ncol = 2)
p_panel_B <- plot_grid(ggdraw() + draw_label(paste0("Ratio-selected Discovery examples: non-HCC n = ", sum(plot_trn$Target == 0), "; HCC n = ", sum(plot_trn$Target == 1)), size = 6), p_panel_B, ncol = 1, rel_heights = c(0.10, 1))

calc_percent <- function(gr_regions, ann) {
  hits <- findOverlaps(gr_regions, ann)
  if (length(hits) == 0) return(0)
  ov <- pintersect(gr_regions[queryHits(hits)], ann[subjectHits(hits)])
  return(sum(width(GenomicRanges::reduce(ov))) / sum(width(gr_regions)) * 100)
}

ann_intergenic <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_intergenic')
ann_promoter <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_promoters')
ann_exons <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_exons')
ann_firstexons <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_firstexons')
ann_introns <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_introns')
ann_UTR5 <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_5UTRs')
ann_UTR3 <- build_annotations(genome = 'hg38', annotations = 'hg38_genes_3UTRs')
strand(ann_promoter) <- "*"
strand(ann_exons) <- "*"
strand(ann_UTR5) <- "*"
strand(ann_UTR3) <- "*"
strand(ann_introns) <- "*"
strand(ann_intergenic) <- "*"

hcc.hg38 <- GRanges(selected_feature_ids)
gr_regions <- GenomicRanges::reduce(hcc.hg38)
GenomeInfoDb::seqlevelsStyle(gr_regions) <- "UCSC"
strand(gr_regions) <- "*"
total_length <- sum(width(gr_regions))

cat_promoter <- ann_promoter
assigned <- GenomicRanges::reduce(cat_promoter)

cat_UTR5 <- GenomicRanges::setdiff(ann_UTR5, assigned)
assigned <- GenomicRanges::reduce(c(assigned, cat_UTR5))

cat_UTR3 <- GenomicRanges::setdiff(ann_UTR3, assigned)
assigned <- GenomicRanges::reduce(c(assigned, cat_UTR3))

cat_exons <- GenomicRanges::setdiff(ann_exons, assigned)
assigned <- GenomicRanges::reduce(c(assigned, cat_exons))

cat_introns <- GenomicRanges::setdiff(ann_introns, assigned)
assigned <- GenomicRanges::reduce(c(assigned, cat_introns))

cat_intergenic <- GenomicRanges::setdiff(ann_intergenic, assigned)
assigned <- GenomicRanges::reduce(c(assigned, cat_intergenic))

cat_other <- GenomicRanges::setdiff(gr_regions, assigned)

df_genomic <- data.frame(
	Percentage = c(
		calc_percent(gr_regions, cat_promoter),
		calc_percent(gr_regions, cat_exons),
		calc_percent(gr_regions, cat_UTR5),
		calc_percent(gr_regions, cat_UTR3),
		calc_percent(gr_regions, cat_introns),
		calc_percent(gr_regions, cat_intergenic),
		sum(width(cat_other)) / total_length * 100
	),
	Element = c('promoter', 'exon', "5' UTR", "3' UTR", 'intron', 'intergenic\nregion', 'other'),
	Category = 'genomic'
)

df_genomic$Element <- factor(df_genomic$Element, levels = c('promoter', 'exon', "5' UTR", "3' UTR", 'intron', 'intergenic\nregion', 'other'))
col_genomic <- c('promoter' = '#E64B35FF', 'exon' = '#4DBBD5FF', "5' UTR" = '#00A087FF',
                 "3' UTR" = '#3C5488FF', 'intron' = '#F39B7FFF', 'intergenic\nregion' = '#8491B4FF', 'other' = '#CCCCCC')

p_panel_C <- ggplot(df_genomic, aes(x = Category, y = Percentage, fill = Element)) +
	geom_bar(stat = "identity", width = 0.80) +
	geom_text(aes(label = sprintf("%.1f", Percentage)), position = position_stack(vjust = 0.5), size = 6 / .pt , family = "ArialMT") +
	scale_fill_manual(values = col_genomic) +
	scale_y_continuous(expand = c(0.01, 0.01), limits = c(0, 100)) +
	labs(y = "Proportion of HCC-associated\nrbcDNA features across genomic annotations (%)") +
	theme_bar + theme(axis.text.x = element_blank(),
		axis.ticks.x = element_blank(),
    legend.position = "right",legend.title = element_blank(),legend.text = element_text(size = 6),
    legend.box.spacing = grid::unit(2, "mm"),legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0))

coverage <- fread("./Figures/top400_chromatin_background_enrichment.tsv")
coverage <- coverage[scheme == "basic", .(
  observed_mean_coverage_pct = weighted.mean(observed_mean_coverage_pct, n_features),
  background_mean_coverage_pct = weighted.mean(background_mean_coverage_pct, n_features),
  n_features = sum(n_features)
), by = annotation]
states <- unique(coverage$annotation)
state_labels <- c("Quiescent", "Polycomb repressed", "HET", "Transcription", "Enhancers", "Weak enhancers",
  "Acetylations", "Weak transcription", "Transcribed and enhancer", "Exon", "Promoters", "Others",
  "ZNF", "Bivalent promoters", "TSS", "DNase")
stopifnot(nrow(coverage) == 16L, all(coverage$n_features == length(selected_feature_ids)))
coverage[, center := length(states) + 1L - match(annotation, states)]
rowlines <- data.frame(center = seq_along(states))

coverage_limit <- max(c(coverage$observed_mean_coverage_pct, coverage$background_mean_coverage_pct)) * 1.08
p_panel_D <- ggplot(coverage, aes(y = center)) +
  geom_hline(data = rowlines, aes(yintercept = center), colour = "#E7ECEF", linewidth = 0.22) +
  geom_segment(aes(x = background_mean_coverage_pct, xend = observed_mean_coverage_pct, yend = center),
    colour = "#387A9B", linewidth = 0.6, alpha = 0.65) +
  geom_point(aes(x = background_mean_coverage_pct, fill = "Matched background"), shape = 21, colour = "#387A9B", size = 1.65, stroke = 0.5) +
  geom_point(aes(x = observed_mean_coverage_pct, fill = "Observed"), shape = 21, colour = "#387A9B", size = 1.65, stroke = 0.45) +
  scale_fill_manual(values = c(Observed = "#387A9B", `Matched background` = "white"),
    breaks = c("Observed", "Matched background")) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(shape = 21, size = 2))) +
  scale_y_continuous(breaks = length(states):1, labels = state_labels, limits = c(0.45, 16.55), expand = c(0, 0)) +
  scale_x_continuous(breaks = pretty(c(0, coverage_limit), n = 5), limits = c(-0.7, coverage_limit), expand = c(0, 0)) +
  labs(x = "Mean per-feature coverage (%)", y = "Chromatin states") +
  theme_bw(base_family = "Arial", base_size = 6) + theme(
    axis.title.x = element_text(size = 8, colour = "black", margin = margin(t = 8)),
    axis.title.y = element_text(size = 8, colour = "black"),
    axis.text.x = element_text(size = 6, colour = "black"),
    axis.text.y = element_text(size = 6, colour = "black", margin = margin(r = 7)),
    axis.ticks = element_blank(), panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#E7ECEF", linewidth = 0.25), panel.grid.minor = element_blank(),
    legend.title = element_blank(), legend.text = element_text(size = 6, colour = "black"),
    legend.key.height = grid::unit(3, "mm"), legend.key.width = grid::unit(5, "mm"),
    legend.margin = margin(0, 0, 3, 0), legend.spacing.x = grid::unit(2, "mm"),
    legend.position = "inside", legend.position.inside = c(0.98, 0.02),
    legend.justification = c(1, 0), plot.margin = margin(3, 7, 3, 2))

gmt <- strsplit(readLines("./Figures/top400_annotation/pathways/static/gene_sets.gmt"), "\t", fixed = TRUE)
gmt <- gmt[vapply(gmt, function(x) startsWith(x[1], "C2CP::"), logical(1))]
gene_sets <- setNames(lapply(gmt, function(x) x[-c(1, 2)]),
                      sub("^C2CP::", "", vapply(gmt, `[`, character(1), 1)))
stopifnot(length(selected_feature_ids) == 400L)
res <- great(GRanges(selected_feature_ids), gene_sets, "txdb:hg38",
             basal_upstream = 0, basal_downstream = 0, extension = 500000)
all_paths <- getEnrichmentTable(res)
top20_sel <- all_paths[which(all_paths$p_value_hyper < 0.05 & all_paths$fold_enrichment_hyper > 2 & !grepl("KEGG_", all_paths$id)), ]
drop_dup_paths <- c(
  # "REACTOME_MECP2_REGULATES_NEURONAL_RECEPTORS_AND_CHANNELS",
  # "REACTOME_REGULATION_OF_MECP2_EXPRESSION_AND_ACTIVITY",
  # "REACTOME_NOTCH_HLH_TRANSCRIPTION_PATHWAY",
  # "WP_FAS_LIGAND_PATHWAY_AND_STRESS_INDUCTION_OF_HEAT_SHOCK_PROTEINS",
  # "REACTOME_REGULATION_OF_GENE_EXPRESSION_IN_LATE_STAGE_BRANCHING_MORPHOGENESIS_PANCREATIC_BUD_PRECURSOR_CELLS"
)
top20_sel <- top20_sel |> dplyr::filter(!(id %in% drop_dup_paths)) |> dplyr::arrange(dplyr::desc(fold_enrichment_hyper)) |> dplyr::slice_head(n = 20)
# top20_sel <- head(top20_sel[order(top20_sel$fold_enrichment_hyper, decreasing = TRUE), ], 20)
top20_sel$id <- factor(top20_sel$id, levels = top20_sel$id)

p_panel_E <- ggplot(data = top20_sel, aes(x = fold_enrichment_hyper, y = reorder(id, fold_enrichment_hyper), fill = -log10(p_value_hyper))) +
	scale_fill_material("red") +
	geom_bar(stat = "identity", width = 0.5, alpha = 0.8) +
	scale_x_continuous(expand = c(0, 0)) +
	geom_text(size = 6 / .pt, aes(x = 0.05, label = id), hjust = 0) +
	labs(x = "Fold enrichment", y = "msigdb, canonical pathways", fill = expression(-log[10](italic(P)~"(unadjusted)"))) +
	guides(fill = guide_colorbar(barwidth = unit(2, "cm"), barheight = unit(0.25, "cm"))) +
	mytheme + theme(axis.text.x = element_text(color = "black", size = 6),axis.ticks.x = element_line(linewidth = 0.4),
					axis.ticks.y = element_blank(), axis.text.y = element_blank(),
					legend.position='bottom', plot.title = element_text(hjust = 0.5, size = 8))

if (!nrow(top20_sel)) p_panel_E <- ggplot() + annotate("text", x = 0.5, y = 0.5,
    label = "No pathways meet the preset criteria\nUnadjusted P < 0.05 and fold enrichment > 2\n(KEGG excluded)", size = 2.3, lineheight = 1.2) +
    xlim(0, 1) + ylim(0, 1) + theme_void()
cde_plots <- align_plots(p_panel_C, p_panel_D, p_panel_E, align = "h", axis = "tb")
p_comb <- plot_grid(
  heat$gtable,
  plot_grid(p_panel_B, labels = "B", label_size = 12),
  plot_grid(plotlist = cde_plots, ncol = 3, rel_widths = c(0.5, 0.7, 1), labels = c("C", "D", "E"), label_size = 12),
  ncol = 1, labels = c("A", "", ""), rel_heights = c(0.95, 0.6, 0.8))
ggsave(file.path(pdf_dir, "Figure2.pdf"), p_comb, width = 8, height = 8.5)
