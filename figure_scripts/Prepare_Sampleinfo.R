args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 4L)
  stop("Usage: Rscript figure_scripts/Prepare_Sampleinfo.R <project_dir> <raw_xlsx> [output_xlsx] [batch_map_tsv]")
setwd(args[1])

suppressPackageStartupMessages({
  library(readxl)
  library(xml2)
  library(data.table)
})
source("./figure_scripts/function.r")

input_file <- normalizePath(args[2], mustWork = TRUE)
output_file <- if (length(args) >= 3L) args[3] else "./Figures/HCC_sampleinfo.xlsx"
map_file <- if (length(args) >= 4L) args[4] else file.path(dirname(output_file), "library_batch_name_map.tsv")
if (identical(input_file, normalizePath(output_file, mustWork = FALSE)))
  stop("The raw input and converted output must be different files.")

sheet_names <- excel_sheets(input_file)
sheet_data <- lapply(sheet_names, function(sheet) as.data.frame(read_excel(input_file,
  sheet = sheet, range = cell_limits(c(1, 1), c(NA, NA))), check.names = FALSE))
names(sheet_data) <- sheet_names
sampleinfo <- sheet_data[[1]]
stopifnot(all(c("Sample", "platform", "实验计划批次（整合）", "depth") %in% names(sampleinfo)),
  nrow(sampleinfo) > 0L, !anyNA(clean_text(sampleinfo$Sample)), !anyDuplicated(sampleinfo$Sample))
sampleinfo$library_batch_original <- clean_text(sampleinfo[["实验计划批次（整合）"]])
batch_names <- sort(unique(sampleinfo$library_batch_original[!is.na(sampleinfo$library_batch_original)]))
batch_name_map <- data.frame(Original_batch = batch_names,
  Library_batches = sprintf("batch_%03d", seq_along(batch_names)))

package_dir <- tempfile("sampleinfo_xlsx_")
dir.create(package_dir)
utils::unzip(input_file, exdir = package_dir)
ns <- c(x = "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
  r = "http://schemas.openxmlformats.org/officeDocument/2006/relationships")
workbook <- read_xml(file.path(package_dir, "xl/workbook.xml"))
relationships <- read_xml(file.path(package_dir, "xl/_rels/workbook.xml.rels"))
rel_nodes <- xml_find_all(relationships, "//*[local-name()='Relationship']")
targets <- setNames(xml_attr(rel_nodes, "Target"), xml_attr(rel_nodes, "Id"))
sheet_nodes <- xml_find_all(workbook, ".//x:sheets/x:sheet", ns)
stopifnot(identical(xml_attr(sheet_nodes, "name"), sheet_names))
sheet_targets <- unname(targets[xml_attr(sheet_nodes, "r:id", ns)])
sheet_paths <- vapply(sheet_targets, function(target) {
  if (startsWith(target, "/")) file.path(package_dir, sub("^/", "", target)) else
    file.path(package_dir, "xl", target)
}, character(1))
sheet_xml <- lapply(sheet_paths, read_xml)
names(sheet_xml) <- sheet_names
for (sheet in sheet_names) {
  d <- sheet_data[[sheet]]
  replacements <- list()
  if ("platform" %in% names(d)) {
    if ("sequencing_platform" %in% names(d)) stop("Both platform fields exist in sheet: ", sheet)
    replacements$platform <- list(name = "sequencing_platform", value = clean_text(d$platform))
  }
  if ("实验计划批次（整合）" %in% names(d)) {
    if ("library_batch" %in% names(d)) stop("Both batch fields exist in sheet: ", sheet)
    original <- clean_text(d[["实验计划批次（整合）"]])
    if (any(!is.na(original) & !original %in% batch_name_map$Original_batch))
      stop("Batch values are absent from the primary-sheet mapping in sheet: ", sheet)
    batch <- batch_name_map$Library_batches[match(original, batch_name_map$Original_batch)]
    batch[is.na(batch)] <- "Unknown"
    replacements[["实验计划批次（整合）"]] <- list(name = "library_batch", value = batch)
  }
  for (field in names(replacements)) {
    column <- match(field, names(d))
    values <- c(replacements[[field]]$name, replacements[[field]]$value)
    for (row in seq_along(values)) {
      address <- paste0(openxlsx::int2col(column), row)
      row_node <- xml_find_first(sheet_xml[[sheet]],
        sprintf(".//x:sheetData/x:row[@r='%d']", row), ns)
      stopifnot(!inherits(row_node, "xml_missing"))
      cell <- xml_find_first(row_node, sprintf("x:c[@r='%s']", address), ns)
      if (inherits(cell, "xml_missing")) {
        cells <- xml_find_all(row_node, "x:c", ns)
        positions <- openxlsx::col2int(gsub("[0-9]", "", xml_attr(cells, "r")))
        cell <- xml_add_child(row_node, "c", r = address, .where = sum(positions < column))
      }
      xml_remove(xml_children(cell))
      if (is.na(values[row])) {
        xml_attr(cell, "t") <- NA_character_
      } else {
        xml_attr(cell, "t") <- "inlineStr"
        text <- xml_add_child(xml_add_child(cell, "is"), "t")
        xml_text(text) <- values[row]
      }
    }
  }
}
shared_file <- file.path(package_dir, "xl/sharedStrings.xml")
if (file.exists(shared_file)) {
  shared <- read_xml(shared_file)
  strings <- xml_find_all(shared, "/x:sst/x:si", ns)
  references <- lapply(sheet_xml, xml_find_all, xpath = ".//x:c[@t='s']/x:v", ns = ns)
  indices <- lapply(references, function(nodes) as.integer(xml_text(nodes)) + 1L)
  used <- sort(unique(unlist(indices, use.names = FALSE)))
  stopifnot(!anyNA(used), all(used >= 1L & used <= length(strings)))
  for (i in seq_along(references))
    xml_text(references[[i]]) <- as.character(match(indices[[i]], used) - 1L)
  xml_remove(strings[setdiff(seq_along(strings), used)])
  shared_root <- xml_root(shared)
  xml_attr(shared_root, "count") <- as.character(sum(lengths(indices)))
  xml_attr(shared_root, "uniqueCount") <- as.character(length(used))
  write_xml(shared, shared_file)
}
for (i in seq_along(sheet_xml)) write_xml(sheet_xml[[i]], sheet_paths[i])
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(map_file), recursive = TRUE, showWarnings = FALSE)
zip::zipr(normalizePath(output_file, mustWork = FALSE),
  files = list.files(package_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE),
  root = package_dir, include_directories = FALSE, mode = "mirror")
fwrite(batch_name_map, map_file, sep = "\t")
message("Converted sample information: ", normalizePath(output_file, mustWork = TRUE))
message("Batch mapping: ", normalizePath(map_file, mustWork = TRUE))
