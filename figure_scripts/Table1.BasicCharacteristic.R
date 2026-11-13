args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
out_dir <- if (length(args) > 1L) args[2] else "./Figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
    library(openxlsx)
    library(tableone)
})

source("./figure_scripts/function.r")
load("./Figures/sampleinfo.RData")

# 样本分组
d <- sampleinfo
d$Gender <- factor(ifelse(is.na(d$Gender), "Unknown", d$Gender),
                   levels = c("Female", "Male", "Unknown"))
d$Stage <- factor(d$Stage, levels = c("Non-HCC", "I", "II", "III", "IV", "Unknown"))
d$ChildPugh <- factor(d$ChildPugh, levels = c("A", "B", "C", "Unknown"))
d$HBV <- factor(d$HBV, levels = c("Positive", "Negative", "Unknown"))
d$Alcohol <- factor(d$Alcohol, levels = c("Current/Former", "Never", "Unknown"))
d$ControlClass[d$Target == 1] <- "Not applicable"

d$Label <- factor(d$Label, levels = c("Non-HCC", "HCC"))
d$group.label <- factor(d$Cohort, levels = c("Discovery", "Test", "Independent external test"))
continuous <- c(Age = "Age (years)", RBC = "RBC (×10¹²/L)", WBC = "WBC (×10⁹/L)",
  PLT = "PLT (×10⁹/L)", HGB = "HGB (g/L)", AFP = "AFP (ng/mL; exact values)",
  ALB = "ALB (g/L)", TBIL = "TBIL (µmol/L)")
categorical <- c(Gender = "Sex", Stage = "Tumour stage", ChildPugh = "Child–Pugh class",
  HBV = "HBV infection", ControlClass = "Non-HCC control category", Alcohol = "History of alcohol consumption",
  Cirrhosis = "Cirrhosis")
for (v in names(categorical)) {
  values <- as.character(d[[v]])
  values[is.na(values) | trimws(values) == ""] <- "Unknown"
  d[[v]] <- factor(values, levels = if (is.factor(d[[v]])) union(levels(d[[v]]), unique(values)) else unique(values))
}
d$Label <- factor(d$Label, levels = c("Non-HCC", "HCC"))
d$Gender <- droplevels(d$Gender)
vars <- c("Age", "Gender", "Alcohol", "Stage", "ChildPugh", "ControlClass", "Cirrhosis", "HBV",
          "RBC", "HGB", "WBC", "PLT", "AFP", "ALB", "TBIL")
target_vars <- setdiff(names(continuous), "TumorDiameter")
n_label_vars <- "AFP"
tumor_specific_vars <- c("TumorDiameter", "Stage", "ChildPugh")
not_tested_vars <- c(tumor_specific_vars, "ControlClass", "Label", "Group", "Sub-Group", "AFP_censor")
sampleinfo <- d

group_labels <- levels(sampleinfo$group.label)
table_list <- list()

for (lab in group_labels) {
    sub_data <- sampleinfo[sampleinfo$group.label == lab, ]
    if (nrow(sub_data) > 0) {
        tab <- CreateTableOne(vars = vars, data = sub_data, strata = "Label", test = TRUE)
        tab_mat <- print(tab, showAllLevels = TRUE, quote = FALSE, noSpaces = TRUE, printToggle = FALSE, formatOptions = list(big.mark = ","))

        # 连续变量的 P 值使用 wilcox.test。
        if ("p" %in% colnames(tab_mat)) {
            for (var in target_vars) {
                row_idx <- grep(var, rownames(tab_mat), fixed = TRUE)
                if (length(row_idx) > 0) {
                    actual_row_name <- rownames(tab_mat)[row_idx[1]]
                    g1 <- sub_data[[var]][sub_data$Label == 'Non-HCC']
                    g2 <- sub_data[[var]][sub_data$Label == 'HCC']
                    if (length(na.omit(g1)) > 0 && length(na.omit(g2)) > 0) {
                        wt <- wilcox.test(g1, g2, exact = FALSE, correct = TRUE)
                        pval <- wt$p.value
                        tab_mat[actual_row_name, "p"] <- if (pval < 0.001) "<0.001" else sprintf("%.3f", pval)
                    }
                }
            }
        }

        for (var in not_tested_vars) {
            row_idx <- grep(var, rownames(tab_mat), fixed = TRUE)
            if (length(row_idx) && "p" %in% colnames(tab_mat)) tab_mat[row_idx[1], "p"] <- "-"
        }

        for (var in n_label_vars) {
            row_idx <- grep(var, rownames(tab_mat), fixed = TRUE)
            if (length(row_idx) > 0) {
                actual_row_name <- rownames(tab_mat)[row_idx[1]]

                n_non_gc <- sum(!is.na(sub_data[sub_data$Label == 'Non-HCC', var]))
                n_gc <- sum(!is.na(sub_data[sub_data$Label == 'HCC', var]))

                if ("Non-HCC" %in% colnames(tab_mat)) {
                    tab_mat[actual_row_name, "Non-HCC"] <- paste0("(n=", n_non_gc, ") ", tab_mat[actual_row_name, "Non-HCC"])
                }
                if ("HCC" %in% colnames(tab_mat)) {
                    tab_mat[actual_row_name, "HCC"] <- paste0("(n=", n_gc, ") ", tab_mat[actual_row_name, "HCC"])
                }
            }
        }

        table_list[[lab]] <- tab_mat
    }
}

levels_col <- NULL
if (length(table_list) > 0 && "level" %in% colnames(table_list[[1]])) {
    levels_col <- table_list[[1]][, "level", drop = FALSE]
}

for (i in seq_along(table_list)) {
    cols_to_remove <- c("level", "test")
    cols_to_keep <- !colnames(table_list[[i]]) %in% cols_to_remove
    table_list[[i]] <- table_list[[i]][, cols_to_keep, drop = FALSE]
}

final_mat <- do.call(cbind, table_list)
final_df <- as.data.frame(final_mat, stringsAsFactors = FALSE)

if (!is.null(levels_col)) {
    final_df <- cbind(Variable = rownames(final_mat), Level = as.character(levels_col[, 1]), final_df, stringsAsFactors = FALSE)
} else {
    final_df <- cbind(Variable = rownames(final_mat), final_df, stringsAsFactors = FALSE)
}

colnames(final_df) <- gsub(".*\\.", "", colnames(final_df))

non_gc_cols <- which(colnames(final_df) == "Non-HCC")
current_var <- ""

for (i in 1:nrow(final_df)) {
    row_var_label <- as.character(final_df$Variable[i])
    if (row_var_label != "") {
        clean_name <- trimws(gsub(" \\(%\\)| \\(mean \\(SD\\)\\)", "", row_var_label))
        if (clean_name %in% vars) {
            current_var <- clean_name
        }
    }

    if (current_var %in% tumor_specific_vars) {
        final_df[i, non_gc_cols] <- "-"
    }
}


variable_labels <- c(continuous, categorical)
for (v in names(variable_labels)) {
    rows <- startsWith(final_df$Variable, paste0(v, " (")) | final_df$Variable == v
    final_df$Variable[rows] <- sub(v, variable_labels[[v]], final_df$Variable[rows], fixed = TRUE)
}
# 创建 Excel
result_cols <- which(colnames(final_df) %in% c("Non-HCC", "HCC"))
for (j in result_cols) {
    final_df[[j]] <- sub("^([0-9,]+) +([(][0-9.]+[)]$)", "\\1\n\\2", final_df[[j]])
}
newline_rows <- which(apply(final_df[, result_cols, drop = FALSE], 1, function(x) any(grepl("\n", x, fixed = TRUE))))

wb <- createWorkbook()
addWorksheet(wb, "Table 1")

header_style <- createStyle(halign = "center", valign = "center", textDecoration = "bold", border = "TopBottomLeftRight")
sub_header_style <- createStyle(halign = "center", textDecoration = "bold", border = "bottom")
body_style <- createStyle(halign = "left")

writeData(wb, "Table 1", final_df, startRow = 2)

current_col <- if (!is.null(levels_col)) 3 else 2
for (lab in names(table_list)) {
    n_cols <- ncol(table_list[[lab]])
    mergeCells(wb, "Table 1", cols = current_col:(current_col + n_cols - 1), rows = 1)
    writeData(wb, "Table 1", lab, startCol = current_col, startRow = 1)
    addStyle(wb, "Table 1", style = header_style, rows = 1, cols = current_col:(current_col + n_cols - 1), gridExpand = TRUE)
    current_col <- current_col + n_cols
}

addStyle(wb, "Table 1", style = sub_header_style, rows = 2, cols = 1:ncol(final_df))
addStyle(wb, "Table 1", style = body_style, rows = 3:(nrow(final_df) + 2), cols = 1:ncol(final_df), gridExpand = TRUE)

result_style <- createStyle(halign = "left", valign = "center", wrapText = TRUE)
addStyle(wb, "Table 1", result_style, rows = 3:(nrow(final_df) + 2), cols = result_cols, gridExpand = TRUE, stack = TRUE)
setRowHeights(wb, "Table 1", rows = newline_rows + 2, heights = 30)

setColWidths(wb, "Table 1", cols = 1, widths = 35)
setColWidths(wb, "Table 1", cols = 2:ncol(final_df), widths = 18)

saveWorkbook(wb, file.path(out_dir, 'Table1.xlsx'), overwrite = TRUE)
