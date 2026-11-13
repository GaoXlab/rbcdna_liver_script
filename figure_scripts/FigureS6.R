args <- commandArgs(trailingOnly = TRUE)
excel_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])


source("./figure_scripts/plot_function.r")

source("./figure_scripts/function.r")
load("./Figures/clinical_predictions.RData")
thresholds <- outer_thresholds
comparison_specificities <- c(0.90, 0.95)

data <- sampleinfo
data$StagePanel <- ifelse(data$Stage %in% c("III", "IV"), "III/IV", data$Stage)
data$StagePanel <- factor(data$StagePanel, levels = c("Non-HCC", "I", "II", "III/IV", "Unknown"))
all_method_summary <- list()

for (threshold in c(20, 400)) {
  positive <- afp_positive(data, threshold)
  for (target in c(0, 1)) {
    summary <- summarise_detection(data, positive, strata = if (target == 1)
      "StagePanel"
      else "ControlClass", target_class = target)
    summary$AFP_cutoff <- threshold
    summary$Method <- "AFP"
    summary$PositiveRule <- "AFP ≥ cutoff; censored results classified only when certain"
    all_method_summary[[length(all_method_summary) + 1]] <- summary
  }
}

all_method_summary <- do.call(rbind, all_method_summary)

conditional_rbc <- list()

for (afp_cut in c(20, 400)) {
  afp_class <- afp_positive(data, afp_cut)
  for (target_spec in comparison_specificities) {
    threshold <- thresholds[thresholds$target_specificity == target_spec, ]
    for (afp_group in c("AFP positive", "AFP negative")) {
      eligible <- !is.na(afp_class) & afp_class == (afp_group == "AFP positive")
      selected <- data[eligible, ]
      summary <- summarise_detection(selected, selected$final_prob >= threshold$Cutoff, strata = NULL,
        target_class = 1)
      summary$AFPGroup <- afp_group
      summary$AFP_cutoff <- afp_cut
      summary$TargetSpecificity <- target_spec
      summary$DiscoverySpecificity <- threshold$actual_specificity
      summary$rbcDNA_cutoff <- threshold$Cutoff
      conditional_rbc[[length(conditional_rbc) + 1]] <- summary
    }
  }
}

conditional_rbc <- do.call(rbind, conditional_rbc)

s5_rows <- list()

for (afp_cut in c(20, 400)) {
  s5_rows[[length(s5_rows) + 1]] <- data.frame(Patients = "AFP-available individuals", Model = "AFP",
    Threshold = paste0("AFP >= ", afp_cut, " ng/mL"), AFP_cutoff = afp_cut, AFPGroup = "All", TargetSpecificity = NA_real_,
    DiscoverySpecificity = NA_real_)
  for (afp_group in c("AFP positive", "AFP negative")) for (target_spec in comparison_specificities) {
    achieved <- thresholds$actual_specificity[thresholds$target_specificity == target_spec]
    s5_rows[[length(s5_rows) + 1]] <- data.frame(Patients = paste0(afp_group, " HCC\n(AFP ", if (afp_group ==
      "AFP positive")
      ">="
      else "<", " ", afp_cut, " ng/mL)"), Model = "rbcDNA", Threshold = sprintf("At %.0f%% specificity",
        100 * target_spec), AFP_cutoff = afp_cut, AFPGroup = afp_group, TargetSpecificity = target_spec,
      DiscoverySpecificity = achieved)
  }
}

s5_wide <- do.call(rbind, s5_rows)

for (cohort in levels(data$Cohort)) {
  for (metric in c("Specificity", "Sensitivity")) {
    cell <- character(nrow(s5_wide))
    for (i in seq_len(nrow(s5_wide))) {
      row <- s5_wide[i, ]
      if (row$Model == "AFP") {
        selected <- all_method_summary[all_method_summary$Cohort == cohort & all_method_summary$Group ==
          "Total" & all_method_summary$AFP_cutoff == row$AFP_cutoff & all_method_summary$metric ==
          metric, ]
      } else if (metric == "Sensitivity") {
        selected <- conditional_rbc[conditional_rbc$Cohort == cohort & conditional_rbc$AFPGroup ==
          row$AFPGroup & conditional_rbc$AFP_cutoff == row$AFP_cutoff & conditional_rbc$TargetSpecificity ==
          row$TargetSpecificity, ]
      } else {
        cell[i] <- "/"
        next
      }
      stopifnot(nrow(selected) == 1)
      cell[i] <- if (selected$n > 0)
      sprintf("%.1f (%.1f-%.1f)\n%d/%d", 100 * selected$rate, 100 * selected$lower, 100 * selected$upper,
        selected$detected, selected$n)
      else "NA\n0/0"
    }
    s5_wide[[paste(cohort, metric, sep = "_")]] <- cell
  }
}

write_table_workbook(format_table_labels(list(Summary = s5_wide, AFP_statistics = all_method_summary,
  rbcDNA_statistics = conditional_rbc)), file.path(excel_dir, "FigureS6.xlsx"),
  rowNames = FALSE, overwrite = TRUE)
