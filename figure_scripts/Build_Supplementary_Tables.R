args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else getwd(), mustWork = TRUE)
output_dir <- if (length(args) >= 2) args[2] else file.path(root, "Figures")
helper_dir <- if (length(args) >= 3) args[3] else file.path(root, "figure_scripts")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)
audit_dir <- tempfile("supplementary_tables_")
dir.create(audit_dir, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(openxlsx)
})
source(file.path(root, "figure_scripts/function.r"))
sample_env <- new.env()
feature_env <- new.env()
region_env <- new.env()
reference_env <- new.env()
load(file.path(root, "Figures/sampleinfo.RData"), sample_env)
load(file.path(root, "Figures/feature_data.RData"), feature_env)
load(file.path(root, "Figures/trn_nonHCC_smooth_anno.RData"), region_env)
load(file.path(root, "Figures/hg38_annotation.RData"), reference_env)
d <- sample_env$sampleinfo

required <- c("Sample", "Cohort", "Label", "Group", "Sub-Group", "InputSheet")
stopifnot(nrow(d) == 387L, all(required %in% names(d)), !anyDuplicated(d$Sample),
  !anyNA(d[, c("Sample", "Cohort", "Label", "InputSheet")]),
  all(nzchar(as.matrix(d[, c("Sample", "Cohort", "Label", "InputSheet")]))),
  identical(as.character(d$Label), ifelse(d$Target == 1L, "HCC", "Non-HCC")),
  identical(as.integer(table(d$Cohort)), c(220L, 95L, 72L)))
keys <- function(x) {
  x[, c("Individual", "Sample", "Cohort", "Label", "Sub-Group"), drop = FALSE]
}
known <- function(x) {
  x <- as.character(x)
  x[x %in% c("Unknown", "Missing", "", "/")] <- NA_character_
  x
}
clinical <- keys(d)
clinical[["Liver Disease Etiology"]] <- d$Liver.Disease.Etiology
clinical$Dataset <- d$Dataset
clinical$Age <- d$Age
clinical$Sex <- d$Gender
clinical$Smoking <- d$Smoking
clinical$Alcohol <- d$Alcohol
clinical$Cirrhosis <- d$Cirrhosis
clinical$HBV <- d$HBV
clinical$Stage <- d$stage
clinical[["Child-Pugh stage"]] <- known(d$ChildPugh)
clinical$Avg.tumorsize <- d$Avg.tumorsize
clinical$tumorsize_group <- d$tumorsize_group
clinical[["RBC (10^12/L)"]] <- d$RBC
clinical[["RDW (%)"]] <- d$RDW
clinical[["WBC (10^9/L)"]] <- d$WBC
clinical[["PLT (10^9/L)"]] <- d$PLT
clinical[["HGB (g/L)"]] <- d$HGB
clinical[["NEU (10^9/L)"]] <- d$NEU
clinical[["MON (10^9/L)"]] <- d$MON
clinical[["LYM (10^9/L)"]] <- d$LYM
clinical$NLR <- d$NLR
clinical$PLR <- d$PLR
clinical$LMR <- d$LMR
clinical[["SII (10^9/L)"]] <- d$SII
clinical[["CRP (mg/L)"]] <- d$CRP
clinical[["AFP (ng/mL)"]] <- as.character(d$AFP_raw)
clinical[["CEA (ng/mL)"]] <- d$CEA
clinical[["CA19-9 (U/mL)"]] <- d$CA199
clinical[["ALB (g/L)"]] <- d$ALB
clinical[["TBIL (umol/L)"]] <- d$TBIL
clinical[["ALB group"]] <- known(d$ALBGroup)
clinical[["TBIL group"]] <- known(d$TBILGroup)
first_columns <- c("Individual", "Sample", "Cohort", "Dataset", "Label", "Sub-Group",
  "Liver Disease Etiology", "Cirrhosis", "HBV")
clinical <- clinical[, c(first_columns, setdiff(names(clinical), first_columns)), drop = FALSE]
s1 <- clinical[d$InputSheet == "Table S1", , drop = FALSE]
s3 <- clinical[d$InputSheet == "Table S2", , drop = FALSE]
stopifnot(nrow(s1) == 315L, nrow(s3) == 72L,
  setequal(d$Sample[d$InputSheet == "Table S1"], c(feature_env$trn_ids, feature_env$test_ids)),
  setequal(d$Sample[d$InputSheet == "Table S2"], feature_env$ind_ids))
qc <- fread(file.path(root, "Figures/TotalSample_MT.noalt.log"), data.table = FALSE)
stopifnot(!anyDuplicated(qc$Sample), all(d$Sample %in% qc$Sample))
qc <- qc[match(d$Sample, qc$Sample), ]
s2 <- data.frame(Individual = d$Individual, Sample = d$Sample,
  `Sample type` = "rbcDNA", `Sequencing platform` = sub("^Illumina ", "", d$sequencing_platform),
  `Read Length` = "150bp PE", check.names = FALSE)
s2[["Library batches"]] <- known(d$library_batch)
s2 <- s2[, c("Individual", "Sample", "Sample type", "Library batches", "Sequencing platform", "Read Length")]
s2[["#Total paired reads"]] <- parse_measurement(d$Input)$value
s2[["Mapping rate (%)"]] <- 100 * d$MappingRate
s2[["#High Quality reads analyzed"]] <- qc$total_reads
s2$mt <- qc$mt
s2[["mt (%)"]] <- 100 * qc$mt / qc$total_reads
s2[["Average depth"]] <- d$Depth
s2[["#Reads after gcc"]] <- qc$gcc_reads
stopifnot(all(is.finite(s2[["#Total paired reads"]])), all(qc$total_reads > 0),
  all(qc$mt >= 0 & qc$mt <= qc$total_reads), all(qc$gcc_reads >= 0),
  all(d$MappingRate >= 0 & d$MappingRate <= 1), all(d$Depth > 0))
ranked_file <- file.path(root, "Human_model/results/2_FeatureSelection/selected_features.bed")
ranked <- fread(ranked_file, header = FALSE, select = 1:3, nrows = 400, data.table = FALSE)
regions <- paste0("chr", sub("^chr", "", ranked[[1]]), ":", ranked[[2]], "-", ranked[[3]])
stopifnot(length(regions) == 400L, !anyDuplicated(regions),
  all(regions %in% rownames(feature_env$feature_matrix)),
  all(d$Sample %in% colnames(feature_env$feature_matrix)))
m <- feature_env$feature_matrix[regions, d$Sample, drop = FALSE]
stopifnot(all(is.finite(m)), all(m >= 0))
training <- d$Cohort == "Discovery"
control <- training & d$Target == 0
hcc <- training & d$Target == 1
stopifnot(sum(control) == 126L, sum(hcc) == 94L)
coordinates <- data.frame(chr = paste0("chr", sub("^chr", "", ranked[[1]])),
  start = ranked[[2]], end = ranked[[3]], stringsAsFactors = FALSE)
feature_annotation <- genomic_region_annotation(coordinates, reference_env)
stopifnot(identical(feature_annotation$region, regions))
pvalues <- vapply(seq_len(nrow(m)), function(i) {
  stats::wilcox.test(m[i, control], m[i, hcc], exact = FALSE)$p.value
}, numeric(1))
control_median <- matrixStats::rowMedians(m[, control, drop = FALSE])
hcc_median <- matrixStats::rowMedians(m[, hcc, drop = FALSE])
s4 <- data.frame(Feature = regions, chr = coordinates$chr, start = coordinates$start, end = coordinates$end,
  check.names = FALSE)
s4[["Wilcoxon P-value"]] <- pvalues
s4[["BH adjusted P-value (400 exported features)"]] <- p.adjust(pvalues, method = "BH")
s4$Significance <- ifelse(pvalues < 0.001, "***", ifelse(pvalues < 0.01, "**", ifelse(pvalues < 0.05, "*", "ns")))
s4[["Control mean"]] <- rowMeans(m[, control, drop = FALSE])
s4[["HCC mean"]] <- rowMeans(m[, hcc, drop = FALSE])
s4[["Control median"]] <- control_median
s4[["HCC median"]] <- hcc_median
s4[["Control SD"]] <- apply(m[, control, drop = FALSE], 1, sd)
s4[["HCC SD"]] <- apply(m[, hcc, drop = FALSE], 1, sd)
s4[["Direction in Discovery"]] <- ifelse(hcc_median > control_median, "HCC high",
  ifelse(hcc_median < control_median, "HCC low", "Equal median"))
s4$arm <- feature_annotation$arm
s4$cyto <- feature_annotation$cyto
s4[["Overlapped gene count"]] <- feature_annotation$overlappedGeneNumDensity
s4[["Overlapped gene names"]] <- feature_annotation$genename
chromatin_file <- file.path(root, "figure_scripts/FeatureAnno/hcc_selected.grouped_output.txt")
chromatin <- fread(chromatin_file, data.table = FALSE, check.names = FALSE)
stopifnot(!anyDuplicated(chromatin$Region), all(regions %in% chromatin$Region))
chromatin <- chromatin[match(regions, chromatin$Region), , drop = FALSE]
for (field in setdiff(names(chromatin), "Region")) {
  s4[[paste0("Chromatin: ", field, " (%)")]] <- chromatin[[field]]
}
enriched <- region_env$updated_rbcDNAenriched_regions
stopifnot(nrow(enriched) > 0L, !anyDuplicated(enriched$rbcDNAenriched_regions))
overlaps <- findOverlaps(genomic_ranges(coordinates, "chr", bed = TRUE),
  genomic_ranges(enriched, "chr", bed = TRUE), ignore.strand = TRUE)
s4[["Overlapped with rbcDNA-enriched regions"]] <- ifelse(seq_len(nrow(s4)) %in% unique(queryHits(overlaps)), "Yes", "No")
region_annotation <- genomic_region_annotation(enriched[, c("chr", "start", "end")], reference_env)
s5 <- data.frame(region = region_annotation$region, chr = region_annotation$chr,
  start = region_annotation$start, end = region_annotation$end, arm = region_annotation$arm,
  cyto = region_annotation$cyto, check.names = FALSE)
s5[["Overlapped gene count"]] <- region_annotation$overlappedGeneNumDensity
s5[["Overlapped gene names"]] <- region_annotation$genename
s5[["Overlapped with 400 HCC-rbcDNA features"]] <- ifelse(seq_len(nrow(s5)) %in% unique(subjectHits(overlaps)), "Yes", "No")
model_file <- file.path(root, "Human_model/results/4_Classification/model.hcc.pkl")
helper_file <- file.path(helper_dir, "export_hcc_pca_loadings.py")
stopifnot(file.exists(model_file), file.exists(helper_file))
status <- system2("python",
  args = vapply(c(helper_file, model_file, audit_dir), shQuote, character(1)))
stopifnot(status == 0L)
loadings <- fread(file.path(audit_dir, "pca_loadings.tsv"), data.table = FALSE, check.names = FALSE)
pca_metadata <- jsonlite::read_json(file.path(audit_dir, "pca_metadata.json"), simplifyVector = TRUE)
stopifnot(nrow(loadings) == 400L, !anyDuplicated(loadings$Feature), setequal(regions, loadings$Feature),
  pca_metadata$PC_count == 10L, isTRUE(pca_metadata$branches_identical), isTRUE(pca_metadata$no_refit))
s6 <- loadings[match(regions, loadings$Feature), , drop = FALSE]
tables <- list(`Table S1` = s1, `Table S2` = s2, `Table S3` = s3,
  `Table S4` = s4, `Table S5` = s5, `Table S6` = s6)
tables <- format_table_labels(tables)
titles <- c("Table S1. Participant characteristics and clinical information of Dataset A (n = 315)",
  "Table S2. Data quality and technical metadata of current HCC-study samples (n = 387)",
  "Table S3. Participant characteristics and clinical information of Dataset B (n = 72)",
  "Table S4. Annotations and Discovery-cohort signal summaries of 400 HCC-associated rbcDNA features",
  paste0("Table S5. Annotations of ", nrow(s5), " updated rbcDNA-enriched regions"),
  "Table S6. Signed PCA coefficients of 400 HCC-associated rbcDNA features in the final model")
workbook <- createWorkbook(creator = "HCC supplementary tables")
modifyBaseFont(workbook, fontName = "Arial", fontSize = 10)
title_style <- createStyle(fontSize = 12, textDecoration = "bold", wrapText = TRUE, valign = "center")
header_style <- createStyle(textDecoration = "bold", fgFill = "#E7EEF3", border = "bottom", wrapText = TRUE, valign = "center")
body_style <- createStyle(wrapText = TRUE, valign = "top")
for (i in seq_along(tables)) {
  name <- names(tables)[i]
  x <- tables[[i]]
  addWorksheet(workbook, name)
  writeData(workbook, name, titles[i], startRow = 1, colNames = FALSE)
  mergeCells(workbook, name, cols = seq_len(ncol(x)), rows = 1)
  addStyle(workbook, name, title_style, rows = 1, cols = 1)
  setRowHeights(workbook, name, rows = 1, heights = 32)
  writeData(workbook, name, x, startRow = 2, withFilter = TRUE, keepNA = FALSE, headerStyle = header_style)
  if ("AFP (ng/mL)" %in% names(x)) {
    afp_values <- suppressWarnings(as.numeric(x[["AFP (ng/mL)"]]))
    for (row in which(is.finite(afp_values)))
      writeData(workbook, name, afp_values[row], startRow = row + 2L,
        startCol = match("AFP (ng/mL)", names(x)), colNames = FALSE)
  }
  setRowHeights(workbook, name, rows = 2, heights = 46)
  addStyle(workbook, name, body_style, rows = seq.int(3L, nrow(x) + 2L), cols = seq_len(ncol(x)), gridExpand = TRUE)
  widths <- rep(15, ncol(x))
  widths[grepl("original|gene names|Sub-Group|Group$|Feature|region|platform|batch", names(x), ignore.case = TRUE)] <- 30
  widths[names(x) == "Cohort"] <- 23
  widths[grepl("Pathology report|Ultrasound", names(x))] <- 60
  setColWidths(workbook, name, cols = seq_len(ncol(x)), widths = widths)
  header_height <- max(46, 14 * max(ceiling(nchar(names(x), type = "width") / pmax(1, widths - 2))) + 6)
  setRowHeights(workbook, name, rows = 2, heights = header_height)
  freezePane(workbook, name, firstActiveRow = 3, firstActiveCol = if (i <= 3L) 7 else 2)
  line_counts <- vapply(seq_len(ncol(x)), function(j) {
    text <- as.character(x[[j]])
    text[is.na(text)] <- ""
    pmax(1, ceiling(nchar(text, type = "width") / pmax(1, widths[j] - 2)))
  }, numeric(nrow(x)))
  row_heights <- pmin(409, pmax(if (i <= 3L) 42 else 28, 14 * apply(line_counts, 1, max) + 6))
  setRowHeights(workbook, name, rows = seq.int(3L, nrow(x) + 2L), heights = row_heights)
  pageSetup(workbook, name, orientation = "landscape", fitToWidth = 1, fitToHeight = 0)
}
output_file <- file.path(output_dir, "Supplementary_Tables_S1-S6.xlsx")
saveWorkbook(workbook, output_file, overwrite = TRUE)
expected_cells <- lapply(tables, function(x) {
  rows <- lapply(seq_len(nrow(x)), function(i) {
    row <- as.list(x[i, , drop = FALSE])
    if ("AFP (ng/mL)" %in% names(row)) {
      value <- suppressWarnings(as.numeric(row[["AFP (ng/mL)"]]))
      if (is.finite(value)) row[["AFP (ng/mL)"]] <- value
    }
    row
  })
  list(columns = names(x), rows = rows)
})
jsonlite::write_json(expected_cells, file.path(audit_dir, "expected_cells.json"),
  auto_unbox = TRUE, na = "null", digits = NA)
stopifnot(identical(getSheetNames(output_file), names(tables)))
for (i in seq_along(tables)) {
  expected <- tables[[i]]
  for (j in seq_along(expected)) if (is.factor(expected[[j]])) expected[[j]] <- as.character(expected[[j]])
  actual <- read.xlsx(output_file, sheet = i, rows = seq.int(2L, nrow(expected) + 2L),
    check.names = FALSE, sep.names = " ", skipEmptyRows = FALSE, na.strings = character())
  stopifnot(identical(names(actual), names(expected)), nrow(actual) == nrow(expected))
  for (j in seq_along(expected)) {
    x <- expected[[j]]
    y <- actual[[j]]
    blank <- is.na(x) | (is.character(x) & x == "")
    stopifnot(all(is.na(y[blank]) | y[blank] == ""))
    if (names(expected)[j] == "AFP (ng/mL)") {
      numeric_x <- suppressWarnings(as.numeric(x))
      numeric_y <- suppressWarnings(as.numeric(y))
      numeric_rows <- is.finite(numeric_x)
      stopifnot(isTRUE(all.equal(numeric_y[numeric_rows], numeric_x[numeric_rows], tolerance = 1e-12)))
      text_rows <- !blank & !numeric_rows
      stopifnot(identical(as.character(y[text_rows]), as.character(x[text_rows])))
    } else if (is.numeric(x)) {
      stopifnot(isTRUE(all.equal(as.numeric(y[!blank]), x[!blank], tolerance = 1e-12, check.attributes = FALSE)))
    } else {
      if (!identical(as.character(y[!blank]), as.character(x[!blank]))) {
        decoded <- gsub("&gt;", ">", gsub("&lt;", "<", as.character(x[!blank]), fixed = TRUE), fixed = TRUE)
        stopifnot(identical(as.character(y[!blank]), decoded))
      }
    }
  }
}
status <- system2("python", args = vapply(c(helper_file, "--verify-workbook",
  output_file, file.path(audit_dir, "expected_cells.json"), file.path(audit_dir, "xlsx_QA.json")), shQuote, character(1)))
stopifnot(status == 0L)
message("Saved ", output_file)
