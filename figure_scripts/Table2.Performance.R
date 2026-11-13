args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
out_dir <- if (length(args) > 1L) args[2] else "./Figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
library(openxlsx)
source("./figure_scripts/function.r")
load("./Figures/clinical_predictions.RData")
thresholds <- outer_thresholds[match(c(0.90, 0.95), outer_thresholds$target_specificity), ]
stopifnot(nrow(thresholds) == 2L, all(is.finite(thresholds$Cutoff)), !anyDuplicated(sampleinfo$Sample))
cohorts <- c("Discovery", "Test", "Independent external test")
rows <- c("Non-HCC", "Specificity", "HCC", "Stage I", "Stage II", "Stage III/IV", "Stage Unknown",
          "Child–Pugh class A", "Child–Pugh class B", "Child–Pugh class C", "Child–Pugh Unknown")
result <- data.frame(Individuals = rows, check.names = FALSE)
statistics <- list()
for (cohort in cohorts) {
  d <- sampleinfo[sampleinfo$Cohort == cohort, ]
  groups <- list(d$Target == 0, d$Target == 0, d$Target == 1,
    d$Target == 1 & d$Stage == "I", d$Target == 1 & d$Stage == "II",
    d$Target == 1 & d$Stage %in% c("III", "IV"),
    d$Target == 1 & (is.na(d$Stage) | d$Stage == "Unknown"),
    d$Target == 1 & d$ChildPugh == "A", d$Target == 1 & d$ChildPugh == "B",
    d$Target == 1 & d$ChildPugh == "C",
    d$Target == 1 & (is.na(d$ChildPugh) | d$ChildPugh == "Unknown"))
  result[[paste(cohort, "N")]] <- vapply(groups, function(x) sum(x, na.rm = TRUE), integer(1))
  for (j in 1:2) {
    values <- rep("—", length(rows))
    for (i in 2:length(rows)) {
      selected <- d[which(groups[[i]]), ]
      stopifnot(all(is.finite(selected$final_prob)))
      n <- nrow(selected)
      k <- if (i == 2L) sum(selected$final_prob < thresholds$Cutoff[j]) else sum(selected$final_prob >= thresholds$Cutoff[j])
      ci <- if (n > 0) binom.test(k, n)$conf.int else c(NA_real_, NA_real_)
      rate <- if (n > 0) k / n else NA_real_
      if (n > 0) values[i] <- sprintf("%.0f\n(%.0f–%.0f)", 100 * rate, 100 * ci[1], 100 * ci[2])
      statistics[[length(statistics) + 1L]] <- data.frame(Cohort = cohort, Group = rows[i],
        TargetSpecificity = thresholds$target_specificity[j], Cutoff = thresholds$Cutoff[j],
        N = n, Detected = if (i == 2L) NA_integer_ else k, Sensitivity = if (i == 2L) NA_real_ else rate,
        TrueNegative = if (i == 2L) k else NA_integer_, Specificity = if (i == 2L) rate else NA_real_,
        Lower95CI = ci[1], Upper95CI = ci[2])
    }
    result[[paste(cohort, thresholds$target_specificity[j])]] <- values
  }
}
statistics <- do.call(rbind, statistics)
wb <- createWorkbook()
addWorksheet(wb, "Table 2")
writeData(wb, "Table 2", "Table 2. Performance of the rbcDNA-based model for HCC detection across cohorts", startRow = 1)
mergeCells(wb, "Table 2", cols = 1:10, rows = 1)
writeData(wb, "Table 2", "Individuals\nanalyzed", startRow = 3, startCol = 1)
mergeCells(wb, "Table 2", cols = 1, rows = 3:5)
for (i in 1:3) {
  col <- 2 + (i - 1) * 3
  writeData(wb, "Table 2", c("Discovery cohort", "Test cohort", "Independent test cohort")[i], startRow = 3, startCol = col)
  mergeCells(wb, "Table 2", cols = col:(col + 2), rows = 3)
  writeData(wb, "Table 2", "N", startRow = 4, startCol = col)
  mergeCells(wb, "Table 2", cols = col, rows = 4:5)
  if (i == 1) {
    for (j in 1:2) {
      writeData(wb, "Table 2", paste0("Performance at ", c(90, 95)[j], "% specificity\n(%, 95% CI)"), startRow = 4, startCol = col + j)
      mergeCells(wb, "Table 2", cols = col + j, rows = 4:5)
    }
  } else {
    writeData(wb, "Table 2", "Performance at locked thresholds\n(%, 95% CI)", startRow = 4, startCol = col + 1)
    mergeCells(wb, "Table 2", cols = (col + 1):(col + 2), rows = 4)
    writeData(wb, "Table 2", t(c("90% specificity", "95% specificity")), startRow = 5, startCol = col + 1, colNames = FALSE)
  }
}
writeData(wb, "Table 2", result, startRow = 6, colNames = FALSE)
header <- createStyle(textDecoration = "bold", halign = "center", valign = "center", wrapText = TRUE, border = "bottom")
body <- createStyle(halign = "center", valign = "center", wrapText = TRUE)
addStyle(wb, "Table 2", header, rows = 3:5, cols = 1:10, gridExpand = TRUE)
addStyle(wb, "Table 2", body, rows = 6:16, cols = 1:10, gridExpand = TRUE)
addStyle(wb, "Table 2", createStyle(halign = "left", valign = "center", wrapText = TRUE), rows = 6:16, cols = 1, stack = TRUE)
setColWidths(wb, "Table 2", cols = 1, widths = 25)
setColWidths(wb, "Table 2", cols = c(2, 5, 8), widths = 8)
setColWidths(wb, "Table 2", cols = c(3, 4, 6, 7, 9, 10), widths = 20)
setRowHeights(wb, "Table 2", rows = 1, heights = 30)
setRowHeights(wb, "Table 2", rows = 3:5, heights = c(25, 38, 30))
setRowHeights(wb, "Table 2", rows = 6:16, heights = 34)
writeData(wb, "Table 2", "Cutoffs were locked in Discovery and applied unchanged to all cohorts; positive = score >= cutoff. Specificity is calculated in Non-HCC; all other performance estimates are sensitivity. CI: exact binomial. Unknown categories are retained.", startRow = 18)
mergeCells(wb, "Table 2", cols = 1:10, rows = 18)
addStyle(wb, "Table 2", createStyle(wrapText = TRUE, valign = "top"), rows = 18, cols = 1)
setRowHeights(wb, "Table 2", rows = 18, heights = 35)
addWorksheet(wb, "Cutoffs")
writeData(wb, "Cutoffs", thresholds)
addWorksheet(wb, "Statistics")
writeData(wb, "Statistics", statistics)
saveWorkbook(wb, file.path(out_dir, "Table2.xlsx"), overwrite = TRUE)
