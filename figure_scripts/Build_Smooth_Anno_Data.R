args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])

tables <- list()

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(openxlsx)
})
source("./figure_scripts/function.r")

load("./Figures/feature_data.RData")
ref <- new.env()
load("./Figures/hg38_annotation.RData", ref)
load("./Figures/HD_deep_10sample.RData", ref)

control_info <- fread("./Human_model/modelData/sampleinfo.hcc.txt", data.table = FALSE)
trn_ids <- scan("./Human_model/modelData/hcc.trn.ids.txt", what = character(), quiet = TRUE)
control_ids <- as.character(control_info$Sample[control_info$target == 0 & control_info$Sample %in% trn_ids])
stopifnot(length(control_ids) > 0L, !anyDuplicated(control_ids))
profile_sources <- c("./Figures/HCC_used.1000kb_copyNumbersSmooth.txt",
                     "./Figures/HCC_used.100kb_copyNumbersSmooth.txt")
read_control_profile <- function(file) {
  d <- fread(file, data.table = FALSE, check.names = FALSE)
  sample_columns <- setdiff(names(d), c("feature", "chromosome", "start", "end"))
  sample_ids <- sample_columns
  stopifnot(!anyDuplicated(sample_ids), all(control_ids %in% sample_ids))
  values <- as.matrix(d[, sample_columns[match(control_ids, sample_ids)], drop = FALSE])
  stopifnot(all(is.finite(values)))
  result <- d[, c("chromosome", "start", "end")]
  result$median <- matrixStats::rowMedians(values)
  result$min <- matrixStats::rowMins(values)
  result$max <- matrixStats::rowMaxs(values)
  result$feature <- paste0("chr", sub("^chr", "", result$chromosome), ":", result$start, "-", result$end)
  result$chromosome <- sub("^chr", "", result$chromosome)
  stopifnot(!anyDuplicated(result$feature), all(result$end > result$start))
  result[result$chromosome %in% as.character(1:22), ]
}
df_nonHCC_1000k <- read_control_profile(profile_sources[1])
df_nonHCC_100k <- read_control_profile(profile_sources[2])
fwrite(df_nonHCC_1000k, "./Figures/Discovery_Control.1000kb_summary.tsv", sep = "\t")
fwrite(df_nonHCC_100k, "./Figures/Discovery_Control.100kb_summary.tsv", sep = "\t")
fwrite(data.frame(Sample = control_ids), "./Figures/Discovery_Control.profile_sample_ids.tsv", sep = "\t")
stopifnot(nrow(df_nonHCC_1000k) > 1000, nrow(df_nonHCC_100k) > 10000)

## Enriched regions
fixed <- ref$HD10_60m_1000k_MN
gdna <- ref$HD10_60m_1000k_gDNA
stopifnot(identical(fixed[, c("chromosome", "start", "end", "feature")],
                    gdna[, c("chromosome", "start", "end", "feature")]),
          all(is.finite(fixed$median)), all(is.finite(gdna$median)), all(gdna$median > 0))
fixed$fc <- fixed$median / gdna$median
chosen <- head(df_nonHCC_1000k$feature[order(df_nonHCC_1000k$median, decreasing = TRUE)],
               round(nrow(df_nonHCC_1000k) * 0.05))
selected <- fixed[fixed$fc > 1.2 & fixed$feature %in% chosen,
                  c("chromosome", "start", "end", "feature", "fc")]
peak <- fread("./Figures/result_d_0_merge_t_rbcDNA_c_gDNA.10samples.broadPeak.bed",
              data.table = FALSE)
peak$chr <- as.character(peak$chromosome)

# Peaks use BED coordinates; summary bins use 1-based coordinates.
hit <- findOverlaps(genomic_ranges(peak, "chr", bed = TRUE),
                    genomic_ranges(selected, "chromosome", bed = FALSE), ignore.strand = TRUE)
updated_rbcDNAenriched_regions <- unique(peak[unique(queryHits(hit)), c("chr", "start", "end")])
updated_rbcDNAenriched_regions$rbcDNAenriched_regions <- paste0(
  "chr", updated_rbcDNAenriched_regions$chr, ":", updated_rbcDNAenriched_regions$start,
  "-", updated_rbcDNAenriched_regions$end)
updated_rbcDNAenriched_regions$chr <- paste0("chr", updated_rbcDNAenriched_regions$chr)
stopifnot(nrow(updated_rbcDNAenriched_regions) > 0,
          !anyDuplicated(updated_rbcDNAenriched_regions$rbcDNAenriched_regions))

annotate_profile <- function(d, arms, regions) {
  d <- genomic_arm_annotation(d, arms)
  hit <- findOverlaps(genomic_ranges(d, "chromosome", bed = FALSE),
                      genomic_ranges(regions, "chr", bed = TRUE), ignore.strand = TRUE)
  d$broadPeak <- as.integer(seq_len(nrow(d)) %in% unique(queryHits(hit)))
  d$broadPeak_y <- 1
  d
}
df_nonHCC_1000kanno <- annotate_profile(df_nonHCC_1000k, ref$arms, updated_rbcDNAenriched_regions)
df_nonHCC_100kanno <- annotate_profile(df_nonHCC_100k, ref$arms, updated_rbcDNAenriched_regions)

## Region annotation and HCC feature overlap
region_anno <- genomic_region_annotation(updated_rbcDNAenriched_regions[, c("chr", "start", "end")], ref)
selected_feature_rows <- match(selected_regions, rownames(feature_matrix))
new_features <- data.frame(chr = features$chromosome[selected_feature_rows], start = features$start[selected_feature_rows], end = features$end[selected_feature_rows])
hit <- findOverlaps(genomic_ranges(region_anno, "chr"), genomic_ranges(new_features, "chr"),
                    ignore.strand = TRUE)
region_anno[["Overlapped with HCC-rbcDNA features"]] <- ifelse(
  seq_len(nrow(region_anno)) %in% unique(queryHits(hit)), "Yes", "No")
region_anno <- region_anno[, c("region", "chr", "start", "end", "arm", "cyto",
                             "overlappedGeneNumDensity", "genename", "Overlapped with HCC-rbcDNA features")]

save(updated_rbcDNAenriched_regions, df_nonHCC_1000kanno, df_nonHCC_100kanno, control_ids, profile_sources,
     file = "./Figures/trn_nonHCC_smooth_anno.RData")
tables[["updated_rbcDNAenriched_regions"]] <- updated_rbcDNAenriched_regions
tables[["enrichment_filter_1Mb"]] <- selected

tables[["TableS5_rbcDNA_enriched"]] <- region_anno

write_table_workbook(tables, "./Figures/TableS5_enriched_regions.xlsx", overwrite = TRUE)
