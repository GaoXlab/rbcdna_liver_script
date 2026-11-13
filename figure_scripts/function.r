## clinical data

clean_text <- function(x) {
    x <- trimws(gsub("　", " ", as.character(x), fixed = TRUE))
    x[x %in% c("", "/", "NA", "N/A", "无记录", "未查", "未检测")] <- NA_character_
    x
}

parse_measurement <- function(x) {
    text <- clean_text(x)
    text <- gsub("&gt;", ">", gsub("&lt;", "<", text, fixed = TRUE), fixed = TRUE)
    text <- gsub("＞", ">", gsub("＜", "<", text, fixed = TRUE), fixed = TRUE)
    censor <- ifelse(is.na(text), "missing", ifelse(grepl("^[>]\\s*", text), "right", ifelse(grepl("^[<]\\s*",
        text), "left", "exact")))
    stripped <- sub("^[<>]\\s*", "", text)
    valid <- !is.na(stripped) & grepl("^[+-]?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$", stripped)
    bound <- suppressWarnings(as.numeric(ifelse(valid, stripped, NA_character_)))
    censor[!valid] <- "missing"
    data.frame(value = ifelse(censor == "exact", bound, NA_real_), bound = bound, censor = censor, raw = text,
        stringsAsFactors = FALSE)
}

parse_tumor_diameter <- function(x) {
    x <- clean_text(x)
    lapply_result <- lapply(x, function(text) {
        if (is.na(text))
            return(c(value = NA_real_, lesions = NA_real_))
        text <- gsub("（[^）]*）|\\([^)]*\\)", "", text)
        if (grepl("mm|毫米|多个|多发|余|约|数个|距|主瘤旁|卫星|淋巴结|癌栓|脉管|胆管|疑似",
            text, ignore.case = TRUE))
            return(c(value = NA_real_, lesions = NA_real_))
        text <- gsub("[×xX＊]", "*", text)
        chunks <- strsplit(text, "[,，;；、]")[[1]]
        lesions <- vapply(chunks, function(part) {
            m <- regmatches(part, gregexpr("[0-9]+([.][0-9]+)?", part))[[1]]
            if (!length(m))
                return(NA_real_)
            if (grepl("^(子灶)?(直径)?[0-9.]+([*][0-9.]+)*(cm|厘米)?[。.]?$", trimws(part), ignore.case = TRUE))
                return(max(as.numeric(m)))
            NA_real_
        }, numeric(1))
        if (anyNA(lesions) || !length(lesions))
            return(c(value = NA_real_, lesions = NA_real_))
        c(value = mean(lesions), lesions = length(lesions))
    })
    as.data.frame(do.call(rbind, lapply_result))
}

## genomic profiles

genomic_ranges <- function(d, chromosome = "chr", bed = TRUE) {
    stopifnot(all(d$end > d$start))
    GenomicRanges::GRanges(paste0("chr", sub("^chr", "", as.character(d[[chromosome]]))), IRanges::IRanges(as.integer(d$start) +
        as.integer(bed), as.integer(d$end)))
}

genomic_profile_summary <- function(d, ids) {
    stopifnot(all(ids %in% names(d)), length(ids) > 0)
    m <- as.matrix(d[, ids, drop = FALSE])
    d <- d[, c("chromosome", "start", "end")]
    d$median <- matrixStats::rowMedians(m, na.rm = TRUE)
    d$min <- matrixStats::rowMins(m, na.rm = TRUE)
    d$max <- matrixStats::rowMaxs(m, na.rm = TRUE)
    d$n <- rowSums(is.finite(m))
    d$feature <- paste0("chr", d$chromosome, ":", d$start, "-", d$end)
    d[d$n > 0, ]
}

genomic_boxplot <- function(d, ylab = "Normalized read counts") {
    pvalue <- wilcox.test(d$value[d$Label == "Non-HCC"], d$value[d$Label == "HCC"], exact = FALSE)$p.value
    d$Label <- factor(d$Label, levels = c("Non-HCC", "HCC"))
    ggplot2::ggplot(d, ggplot2::aes(Label, value, fill = Label)) +
        ggplot2::geom_boxplot(outlier.shape = NA,
        linewidth = 0.25) +
        ggplot2::scale_fill_manual(values = c(`Non-HCC` = "#374E55", HCC = "#E64B35"), labels = label_labels) +
        ggplot2::scale_x_discrete(labels = label_labels) +
        ggplot2::labs(x = NULL, y = ylab, subtitle = paste0("Wilcoxon P = ", format.pval(pvalue, digits = 2))) +
        ggplot2::theme_bw(base_size = 7) +
        ggplot2::theme(legend.position = "none", panel.grid = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_text(size = 6, hjust = 0.5))
}

genomic_interval_curve <- function(d, region, ylab = "Normalized read counts\n(in 100kb)") {
    d$Label <- factor(d$Label, levels = c("Non-HCC", "HCC"))
    yrange <- range(d$median, finite = TRUE)
    ggplot2::ggplot(d, ggplot2::aes(start, median, color = Label, group = Label)) +
        ggplot2::annotate("rect",
        xmin = region$start, xmax = region$end, ymin = -Inf, ymax = Inf, fill = "#FDC173", alpha = 0.15) +
        ggplot2::geom_vline(xintercept = c(region$start, region$end), color = "#FDC173", linewidth = 0.2,
            linetype = "dashed") +
        ggplot2::geom_line(linewidth = 0.35) +
        ggplot2::scale_color_manual(values = c(`Non-HCC` = "#374E55",
        HCC = "#E64B35"), labels = label_labels) +
        ggplot2::labs(x = paste0("chr", region$chr, ":", format(min(d$start), scientific = FALSE),
        "-", format(max(d$end), scientific = FALSE)), y = ylab) +
        ggplot2::theme_bw(base_size = 7) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "top", legend.title = ggplot2::element_blank(),
            legend.text = ggplot2::element_text(size = 6))
}

genomic_heatmap <- function(sampleinfo, feature_matrix, trn_ids) {
  d <- sampleinfo[match(trn_ids, sampleinfo$Sample), ]
  m <- t(feature_matrix[, trn_ids, drop = FALSE])
  stage <- ifelse(d$Target == 0, 'Non-HCC', ifelse(d$Stage %in% c('III', 'IV'), 'III_IV', d$Stage))
  afp <- ifelse(d$AFP_censor == 'missing', 'Unknown', ifelse(d$AFP_bound < 20, 'low', 'high'))
  anno <- data.frame(Gender = ifelse(is.na(d$Gender), 'Unknown', d$Gender), Age = d$Age,
    AFP = afp, Stage = ifelse(stage == 'Non-HCC', 'Non-HCC', stage),
    Label = unname(label_labels[as.character(d$Label)]), row.names = d$Sample)
  colors <- list(Gender = c(Male = '#6F99AD', Female = '#E18727', Unknown = 'grey'), AFP = c(low = '#8491B4',
    high = '#DC0000', Unknown = 'grey'), Stage = c(I = '#FDC173', II = '#FA9B58', III_IV = '#F0643F',
    `Non-HCC` = '#3C5488', Unknown = 'grey'), Label = c(`Non-HCC` = '#3C5488', HCC = 'red4'))
  z <- scale(m)
  stopifnot(all(is.finite(z)))
  lim <- max(abs(z))
  p <- pheatmap::pheatmap(
    z, cluster_cols = TRUE, cluster_rows = TRUE,
    color = c(
      grDevices::colorRampPalette(c('#084594', '#08519c', 'white'))(50),
      grDevices::colorRampPalette(c('white', '#cb181d', 'firebrick3'))(50)
    ),
    breaks = seq(-lim, lim, length.out = 101),
    treeheight_col = 0, border_color = NA, annotation_row = anno,
    annotation_colors = colors, show_rownames = FALSE,
    show_colnames = FALSE, silent = TRUE, fontsize = 6,
    main = paste0(
      'Top 1000 HCC-associated rbcDNA features\nDiscovery: Non-HCC n = ',
      sum(d$Target == 0), '; HCC n = ', sum(d$Target == 1)
    )
  )
  list(plot = p$gtable, order = m[p$tree_row$order, p$tree_col$order, drop = FALSE], annotation = anno)
}

genomic_arm_annotation <- function(d, arms) {
    g <- genomic_ranges(d, "chromosome", bed = FALSE)
    h <- GenomicRanges::findOverlaps(g, arms, ignore.strand = TRUE)
    assignments <- rep(NA_character_, nrow(d))
    if (length(h)) {
        hit <- data.frame(q = S4Vectors::queryHits(h), s = S4Vectors::subjectHits(h), width = IRanges::width(GenomicRanges::pintersect(g[S4Vectors::queryHits(h)],
            arms[S4Vectors::subjectHits(h)])))
        hit <- hit[order(hit$q, -hit$width), ]
        hit <- hit[!duplicated(hit$q), ]
        assignments[hit$q] <- as.character(S4Vectors::mcols(arms)$type[hit$s])
    }
    d$arm <- factor(assignments, levels = unique(as.character(S4Vectors::mcols(arms)$type)))
    d[!is.na(d$arm), ]
}

genomic_profile_plot <- function(d, regions = NULL) {
    ggplot2::ggplot(d, ggplot2::aes(start, median, group = SampleType, color = SampleType, fill = SampleType)) +
        ggplot2::geom_hline(yintercept = 1, linewidth = 0.2, linetype = "dashed", color = "grey") +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = min,
        ymax = max), alpha = 0.12, linewidth = 0) +
        ggplot2::geom_line(linewidth = 0.25) +
        ggplot2::facet_grid(. ~
        arm, scales = "free_x", space = "free_x", switch = "x") +
        ggplot2::scale_color_manual(values = c(Control_rbcDNA = "#E64B35",
        Control_gDNA = "#3E60AA", Discovery_Control = "#BC3C29"),
        labels = c(Control_rbcDNA = "Non-HCC rbcDNA", Control_gDNA = "Non-HCC gDNA", Discovery_Control = "Discovery Non-HCC")) +
        ggplot2::scale_fill_manual(values = c(Control_rbcDNA = "#E64B35",
        Control_gDNA = "#3E60AA", Discovery_Control = "#BC3C29"),
        labels = c(Control_rbcDNA = "Non-HCC rbcDNA", Control_gDNA = "Non-HCC gDNA", Discovery_Control = "Discovery Non-HCC")) +
        ggplot2::labs(x = NULL, y = "Median normalized read counts",
        color = NULL, fill = NULL) +
        ggplot2::theme_classic(base_size = 7) +
        ggplot2::theme(legend.position = "top",
        strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 5), panel.spacing = grid::unit(0.04,
            "cm"), axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
}

genomic_enrichment_track <- function(d) {
    ggplot2::ggplot(d, ggplot2::aes(start, 1, fill = factor(broadPeak))) +
        ggplot2::geom_tile(height = 1,
        width = median(d$end - d$start + 1)) +
        ggplot2::facet_grid(. ~ arm, scales = "free_x", space = "free_x",
        switch = "x") +
        ggplot2::scale_fill_manual(values = c(`0` = "white", `1` = "red4")) +
        ggplot2::labs(x = NULL,
        y = "Enriched") +
        ggplot2::theme_void(base_size = 6) +
        ggplot2::theme(legend.position = "none",
        strip.text = ggplot2::element_blank(), panel.spacing = grid::unit(0.04, "cm"))
}

genomic_atac_signal <- function(regions, atac, label) {
    g <- genomic_ranges(regions, "chr")
    a <- genomic_ranges(atac, "chr")
    h <- GenomicRanges::findOverlaps(g, a, ignore.strand = TRUE)
    normalized <- sweep(as.matrix(atac[, -(1:3)]), 2, colSums(atac[, -(1:3)]), "/") * 1e+07
    result <- numeric(nrow(regions))
    overlap_count <- tabulate(S4Vectors::queryHits(h), nbins = nrow(regions))
    if (length(h)) {
        values <- rowSums(normalized[S4Vectors::subjectHits(h), , drop = FALSE])
        z <- tapply(values, S4Vectors::queryHits(h), sum)
        result[as.integer(names(z))] <- z
    }
    data.frame(region = paste0("chr", sub("^chr", "", regions$chr), ":", regions$start, "-", regions$end),
        label = label, width_kb = (regions$end - regions$start)/1000, atac_sum = result, nor_atac_sum = result/((regions$end -
            regions$start)/1000), overlap_count = overlap_count, has_overlap = overlap_count > 0L)
}

genomic_gene_track <- function(genes, chromosome, start, end, xlab = NULL) {
    g <- genes[as.character(GenomicRanges::seqnames(genes)) == paste0("chr", sub("^chr", "", chromosome)) &
        BiocGenerics::start(genes) < end & BiocGenerics::end(genes) > start]
    d <- as.data.frame(g)
    if ("geneType" %in% names(d))
        d <- d[d$geneType == "protein_coding", ]
    if (nrow(d)) {
        d <- as.data.frame(data.table::as.data.table(d)[, .(start = min(start), end = max(end), isoforms_merged = .N),
            by = genename])
        d <- d[order(d$start), ]
        d$chr <- paste0("chr", sub("^chr", "", chromosome))
        d$lane <- 1 + (seq_len(nrow(d)) - 1)%%3
        d$xstart <- pmax(d$start, start)
        d$xend <- pmin(d$end, end)
        d$mid <- (d$xstart + d$xend)/2
        d$display_name <- ""
        label_end <- rep(-Inf, 3)
        for (j in order(d$mid)) {
            label_half_width <- 0.004 * (end - start) * nchar(d$genename[j])
            lane <- which.min(label_end)
            if (d$mid[j] - label_half_width > label_end[lane]) {
                d$lane[j] <- lane
                d$display_name[j] <- d$genename[j]
                label_end[lane] <- d$mid[j] + label_half_width
            }
        }
    } else d <- data.frame(xstart = numeric(), xend = numeric(), lane = numeric(), mid = numeric(), genename = character(),
        display_name = character())
    p <- ggplot2::ggplot(d) +
        ggplot2::geom_segment(ggplot2::aes(x = xstart, xend = xend, y = lane, yend = lane),
        color = "blue3", linewidth = 0.25) +
        ggplot2::geom_text(ggplot2::aes(mid, lane - 0.4, label = display_name),
        size = 1.25) +
        ggplot2::coord_cartesian(xlim = c(start, end), ylim = c(0.1, 3.3), expand = FALSE) +
        ggplot2::labs(x = xlab, y = NULL) +
        ggplot2::theme_void(base_size = 6) +
        ggplot2::theme(axis.title.x = ggplot2::element_text(size = 6,
        margin = ggplot2::margin(t = 1)))
    attr(p, "source_data") <- d
    p
}

## region annotation

genomic_region_annotation <- function(d, ref) {
    g <- genomic_ranges(d, "chr")
    a <- GenomicRanges::findOverlaps(g, ref$arms, select = "first", ignore.strand = TRUE)
    c <- GenomicRanges::findOverlaps(g, ref$cyto.hg38, select = "first", ignore.strand = TRUE)
    h <- GenomicRanges::findOverlaps(g, ref$knownGene.hg38, ignore.strand = TRUE)
    sets <- split(as.character(S4Vectors::mcols(ref$knownGene.hg38)$genename[S4Vectors::subjectHits(h)]),
        S4Vectors::queryHits(h))
    d$region <- paste0("chr", sub("^chr", "", d$chr), ":", d$start, "-", d$end)
    d$chr <- paste0("chr", sub("^chr", "", d$chr))
    d$arm <- as.character(S4Vectors::mcols(ref$arms)$type[a])
    d$cyto <- as.character(S4Vectors::mcols(ref$cyto.hg38)$type[c])
    d$overlappedGeneNumDensity <- vapply(seq_len(nrow(d)), function(i) length(unique(sets[[as.character(i)]])),
        integer(1))
    d$genename <- vapply(seq_len(nrow(d)), function(i) paste(unique(sets[[as.character(i)]]), collapse = ","),
        character(1))
    d
}

get_region_anno <- function(featurelist, filename) {
    library(stringr)
    library(ggsci)
    library(ggplot2)
    library(dbplyr)
    library(rGREAT)
    library(ggpubr)
    library(tidyr)
    library(clusterProfiler)
    library(dplyr)
    all_sig <- c()
    region_df <- tibble(region = featurelist) %>%
        tidyr::separate(region, into = c("chr", "pos"), sep = ":") %>%
        tidyr::separate(pos, into = c("start", "end"), sep = "-") %>%
        dplyr::mutate(across(start:end, as.numeric))

    print(nrow(region_df))

    up.distal.bed <- region_df[, c("chr", "start", "end")]
    colnames(up.distal.bed) <- c("chr", "start", "end")
    gr <- GRanges(up.distal.bed)
    res <- great(gr, "msigdb:C2:CP", "txdb:hg38", basal_upstream = 0, basal_downstream = 0, extension = 5e+05)

    tb <- getEnrichmentTable(res)
    sig <- tb[which(tb$p_adjust_hyper < 0.05), ]
    tb <- tb[order(tb$fold_enrichment_hyper, decreasing = TRUE), ]

    if (nrow(sig) > 0) {
        sig$label <- "C2_CP"
        all_sig <- as.data.frame(rbind(all_sig, sig))
    }
    write.xlsx(list(all_sig), "feature_region_annotation.xlsx", sheetName = filename, append = TRUE)
    return(all_sig)
}

format_table_labels <- function(x) {
    if (is.data.frame(x)) {
        names(x) <- gsub("\\bControl\\b", "Non-HCC control", names(x), perl = TRUE)
        names(x) <- sub("^n_Control$", "n_Non-HCC control", names(x))
        names(x) <- sub("^Non-HCC$", "Non-HCC control", names(x))
        names(x) <- gsub("Independent test", "Independent external test", names(x), fixed = TRUE)
        names(x) <- sub(" \\| Non-HCC$", " | Non-HCC control", names(x))
        for (i in seq_along(x)) {
            if (is.factor(x[[i]]) || is.character(x[[i]])) {
                value <- as.character(x[[i]])
                value[!is.na(value) & value %in% c("Control", "Non-HCC")] <- "Non-HCC control"
                x[[i]] <- gsub("Independent test", "Independent external test", value, fixed = TRUE)
            }
        }
        return(x)
    }
    if (is.list(x)) return(lapply(x, format_table_labels))
    x
}

write_table_workbook <- function(x, file, ...) {
    openxlsx::write.xlsx(format_table_labels(x), file, ...)
    helper <- normalizePath("./figure_scripts/export_hcc_pca_loadings.py", mustWork = TRUE)
    status <- system2("python",
        vapply(c(helper, "--repair-package", normalizePath(file, mustWork = TRUE)), shQuote, character(1)))
    stopifnot(status == 0L)
    invisible(file)
}


make_hcc_adjusted_panel <- function(sampleinfo, model_type, output_dir) {
  stopifnot(model_type %in% c("clinical", "platform"), !anyNA(sampleinfo$Sample),
            !anyDuplicated(sampleinfo$Sample), all(sampleinfo$Target %in% c(0, 1)))
  d <- subset(sampleinfo, Cohort %in% c("Test", "Independent external test"))
  stopifnot(nrow(d) > 0, all(is.finite(d$final_prob)), sd(d$final_prob) > 0)
  d$score_z <- (d$final_prob - mean(d$final_prob)) / sd(d$final_prob)
  d$age10 <- as.numeric(d$Age) / 10
  d$sex_model <- factor(as.character(d$Gender), levels = c("Female", "Male"))
  d$HBV_model <- factor(as.character(d$HBV), levels = c("Negative", "Positive"))
  d$platform_model <- factor(sub("^Illumina ", "", as.character(d$sequencing_platform)),
                             levels = c("NovaSeq 6000", "NovaSeq X Plus"))
  d$RBC_model <- suppressWarnings(as.numeric(as.character(d$RBC)))
  d$RBC_model[!is.finite(d$RBC_model)] <- NA_real_
  variables <- if (model_type == "clinical") c("score_z", "age10", "sex_model", "HBV_model", "RBC_model") else
    c("score_z", "age10", "sex_model", "platform_model")
  selected <- droplevels(d[complete.cases(d[, c("Target", variables)]), , drop = FALSE])
  stopifnot(length(unique(selected$Target)) == 2L, all(vapply(selected[, variables, drop = FALSE], function(z) length(unique(z)) > 1, logical(1))))
  warnings <- character()
  fit <- withCallingHandlers(glm(reformulate(variables, response = "Target"), data = selected, family = binomial()),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  co <- summary(fit)$coefficients
  co <- co[rownames(co) != "(Intercept)", , drop = FALSE]
  if (!fit$converged || fit$rank < length(coef(fit)) || length(warnings) || any(!is.finite(co)) ||
      any(co[, 2] > 2) || any(fitted(fit) < 1e-6 | fitted(fit) > 1 - 1e-6))
    stop("Adjusted ", model_type, " model is unstable: ", paste(warnings, collapse = "; "))
  labels <- c(score_z = "rbcDNA score\n(per SD increase)", age10 = "Age\n(per 10 years)", sex_modelMale = "Male vs female",
    HBV_modelPositive = "HBV positive\nvs negative", RBC_model = "RBC\n(per 10¹²/L)",
    `platform_modelNovaSeq X Plus` = "X Plus vs 6000")
  stopifnot(all(rownames(co) %in% names(labels)))
  tab <- data.frame(model = model_type, term = rownames(co), label = unname(labels[rownames(co)]),
    n = nrow(selected), HCC = sum(selected$Target == 1), nonHCC = sum(selected$Target == 0),
    beta = co[, 1], SE = co[, 2], OR = exp(co[, 1]), lower = exp(co[, 1]-1.96*co[, 2]),
    upper = exp(co[, 1]+1.96*co[, 2]), p_value = co[, 4],
    score_mean = mean(d$final_prob), score_sd = sd(d$final_prob), row.names = NULL)
  tab$stars <- ifelse(tab$p_value < .001, "***", ifelse(tab$p_value < .01, "**", ifelse(tab$p_value < .05, "*", "")))
  tab$label <- factor(tab$label, levels = rev(tab$label))
  tab$lo <- tab$beta - 1.96 * tab$SE
  tab$hi <- tab$beta + 1.96 * tab$SE
  limits <- range(c(tab$lo, tab$hi, 0))
  span <- max(diff(limits), 1)
  plot <- ggplot2::ggplot(tab, ggplot2::aes(x = beta, y = label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = .35, colour = "grey35") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = hi), height = .16, linewidth = .35) +
    ggplot2::geom_point(shape = 21, fill = "#E64B35", colour = "#333333", size = 1.7, stroke = .3) +
    ggplot2::geom_text(ggplot2::aes(x = hi, label = stars), hjust = -.3, size = 2.1) +
    ggplot2::scale_x_continuous(limits = c(limits[1] - .08 * span, limits[2] + .22 * span), n.breaks = 4) +
    ggplot2::labs(title = "Multivariable logistic regression",
      subtitle = paste0("Pooled test cohorts: HCC / Non-HCC: ", sum(selected$Target == 1), " / ", sum(selected$Target == 0)),
      x = "Adjusted log (odds ratio)", y = NULL) +
    ggplot2::theme_bw(base_size = 6) + ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 6, colour = "black"), axis.title = ggplot2::element_text(size = 6),
      plot.title = ggplot2::element_text(size = 6), plot.subtitle = ggplot2::element_text(size = 5), 
      plot.margin = ggplot2::margin(4, 4, 4, 4))
  list(plot = plot, table = tab, fit = fit)
}
