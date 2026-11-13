args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])


suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})
source("./figure_scripts/function.r")

## Sample information
raw <- as.data.frame(read_excel("./Figures/HCC_sampleinfo.xlsx",
  range = cell_limits(c(1, 1), c(NA, NA))), check.names = FALSE)
raw$Sample <- clean_text(raw$Sample)
stopifnot(nrow(raw) == 387L, !anyNA(raw$Sample), !anyDuplicated(raw$Sample))
raw$InputSheet <- ifelse(grepl("^Dataset A", raw$Dataset), "Table S1", "Table S2")

trn_ids <- scan("./Human_model/modelData/hcc.trn.ids.txt", what = character(), quiet = TRUE)
test_ids <- scan("./Human_model/modelData/hcc.test.ids.txt", what = character(), quiet = TRUE)
ind_ids <- scan("./Human_model/modelData/hcc.indp.ids.txt", what = character(), quiet = TRUE)
ids <- c(trn_ids, test_ids, ind_ids)

stopifnot(length(trn_ids) == 220L, length(test_ids) == 95L, length(ind_ids) == 72L,
          !anyNA(ids), !anyDuplicated(ids), setequal(raw$Sample, ids),
          setequal(raw$Sample[raw$InputSheet == "Table S1"], c(trn_ids, test_ids)),
          setequal(raw$Sample[raw$InputSheet == "Table S2"], ind_ids))

model_info <- unique(rbind(
  fread("./Human_model/modelData/sampleinfo.hcc.indp.txt", data.table = FALSE),
  fread("./Human_model/modelData/sampleinfo.hcc.txt", data.table = FALSE)
))
stopifnot(!anyDuplicated(model_info$Sample), all(raw$Sample %in% model_info$Sample))

sampleinfo <- raw
stopifnot(all(c("sequencing_platform", "library_batch", "depth") %in% names(sampleinfo)))
sampleinfo$Individual <- sub("^GLR", "GL", sampleinfo$Sample)
sampleinfo[["Liver Disease Etiology"]] <- sampleinfo$Liver.Disease.Etiology
sampleinfo$Label <- clean_text(sampleinfo$Label)
sampleinfo$Label[sampleinfo$Label == "Control"] <- "Non-HCC"
sampleinfo$Target <- as.integer(model_info$target[match(sampleinfo$Sample, model_info$Sample)])
stopifnot(all(sampleinfo$Target %in% c(0L, 1L)),
          identical(sampleinfo$Label, ifelse(sampleinfo$Target == 1L, "HCC", "Non-HCC")))

stopifnot("Cirrhosis" %in% names(sampleinfo),
  all(sampleinfo$Cirrhosis %in% c("Yes", "No", "Unknown")))

sampleinfo$Group <- clean_text(sampleinfo$Group)
sampleinfo$Group[sampleinfo$Target == 0L] <- "Non-HCC"
sampleinfo[["Sub-Group"]] <- clean_text(sampleinfo[["Sub-Group"]])
sampleinfo$Stage <- ifelse(sampleinfo$Target == 0, "Non-HCC",
                         ifelse(sampleinfo$stage %in% c("I", "II", "III", "IV"),
                                sampleinfo$stage, "Unknown"))
sampleinfo$Stage2 <- ifelse(sampleinfo$Target == 0, "Non-HCC",
                          ifelse(sampleinfo$Stage %in% c("I", "II"), "early",
                                 ifelse(sampleinfo$Stage %in% c("III", "IV"), "advanced", "Unknown")))
control_map <- c(
  `No liver abnormality` = "No abnormality",
  `Benign liver finding control` = "Benign finding",
  `Hepatic steatosis control` = "Hepatic steatosis control",
  `High-risk non-HCC control` = "High-risk control"
)
sampleinfo$ControlClass <- NA_character_
controls <- sampleinfo$Target == 0
sampleinfo$ControlClass[controls] <- unname(control_map[sampleinfo[["Sub-Group"]][controls]])
stopifnot(!anyNA(sampleinfo$ControlClass[controls]))

sampleinfo$Cohort <- factor(
  ifelse(sampleinfo$Sample %in% trn_ids, "Discovery",
         ifelse(sampleinfo$Sample %in% test_ids, "Test", "Independent external test")),
  levels = c("Discovery", "Test", "Independent external test")
)
sampleinfo$source_key <- c(Discovery = "TRAIN_CV", Test = "test", `Independent external test` = "ind")[
  as.character(sampleinfo$Cohort)]
expected_dataset <- ifelse(sampleinfo$Sample %in% trn_ids, "Dataset A, discovery cohort",
  ifelse(sampleinfo$Sample %in% test_ids, "Dataset A, test cohort",
    "Dataset B, independent external test cohort"))
stopifnot(identical(as.character(sampleinfo$Dataset), expected_dataset),
  all(sampleinfo$Alcohol %in% c("Current/Former", "Never", "Unknown")),
  all(sampleinfo$Smoking %in% c("Current/Former", "Never", "Unknown")))
sampleinfo$Age <- as.numeric(sampleinfo$Age)
sampleinfo$AgeGroup <- sampleinfo$Age_level
sampleinfo$ChildPugh <- clean_text(sampleinfo[["Child-Pugh stage"]])
sampleinfo$ChildPugh[!sampleinfo$ChildPugh %in% c("A", "B", "C")] <- "Unknown"
sampleinfo$TumorDiameter <- suppressWarnings(as.numeric(sampleinfo$Avg.tumorsize))
sampleinfo$TumorGroup <- sampleinfo$tumorsize_group

numeric_map <- c(RBC = "RBC", HGB = "HGB", WBC = "WBC", PLT = "PLT", ALB = "ALB",
                 TBIL = "TBIL", CEA = "CEA", CRP = "CRP",
                 chrM = "chrM%", InputDNA = "Input",
                 MappingRate = "rate1", Depth = "depth")
for (field in names(numeric_map)) {
  sampleinfo[[field]] <- parse_measurement(sampleinfo[[numeric_map[[field]]]])$value
}
stopifnot(all(is.finite(sampleinfo$Depth)), all(sampleinfo$Depth > 0))
for (field in c("NEU", "MON", "LYM")) {
  value <- suppressWarnings(as.numeric(as.character(sampleinfo[[field]])))
  value[!is.finite(value) | value < 0] <- NA_real_
  sampleinfo[[field]] <- value
}
platelet_count <- sampleinfo$PLT
platelet_count[!is.finite(platelet_count) | platelet_count < 0] <- NA_real_
sampleinfo$NLR <- with(sampleinfo, ifelse(LYM > 0, NEU / LYM, NA_real_))
sampleinfo$PLR <- with(sampleinfo, ifelse(LYM > 0, platelet_count / LYM, NA_real_))
sampleinfo$LMR <- with(sampleinfo, ifelse(MON > 0, LYM / MON, NA_real_))
sampleinfo$SII <- with(sampleinfo, ifelse(LYM > 0, platelet_count * NEU / LYM, NA_real_))
sampleinfo$RDW <- parse_measurement(sampleinfo$RDW)$value
sampleinfo$CA199_raw <- sampleinfo$CA199
sampleinfo$CA199 <- parse_measurement(sampleinfo$CA199)$value

afp <- parse_measurement(sampleinfo$AFP)
sampleinfo$AFP_raw <- sampleinfo$AFP
sampleinfo$AFP <- afp$value
sampleinfo$AFP_bound <- afp$bound
sampleinfo$AFP_censor <- afp$censor
sampleinfo$AFPGroup <- sampleinfo$AFP_level
sampleinfo$ALBGroup <- sampleinfo$ALB_level
sampleinfo$TBILGroup <- sampleinfo$TBIL_level

## Predictive scores
# pred_outer <- fread("./Human_model/results/4_Classification/hcc_prediction_outer1000d.csv", data.table = FALSE)
pred_outer <- fread("./Human_model/results/4_Classification/hcc_prediction_outer.csv", data.table = FALSE)
# pred_test <- fread("./_model/results/4_Classification/hcc_prediction_test.csv", data.table = FALSE)
pred_test <- fread("./Human_model/results/4_Classification/hcc_prediction_test.csv", data.table = FALSE)
pred_ind <- fread("./Human_model/results/4_Classification/hcc_prediction_indp.csv", data.table = FALSE)

align_prediction <- function(pred_df, ids, score_column) {
  stopifnot(!anyDuplicated(pred_df$Sample), setequal(pred_df$Sample, ids),
            score_column %in% names(pred_df))
  stopifnot(is.numeric(pred_df[[score_column]]), all(is.finite(pred_df[[score_column]])),
            all(pred_df[[score_column]] >= 0 & pred_df[[score_column]] <= 1))
  data.frame(Sample = pred_df$Sample, final_prob = pred_df[[score_column]])
}
p <- rbind(align_prediction(pred_outer, trn_ids, "voting"),
           align_prediction(pred_test, test_ids, "voting"),
           align_prediction(pred_ind, ind_ids, "voting"))
stopifnot(identical(as.integer(pred_outer$target), sampleinfo$Target[match(pred_outer$Sample, sampleinfo$Sample)]),
          !anyDuplicated(p$Sample), setequal(sampleinfo$Sample, p$Sample))
sampleinfo$final_prob <- p$final_prob[match(sampleinfo$Sample, p$Sample)]
stopifnot(all(is.finite(sampleinfo$final_prob)),
          all(sampleinfo$final_prob >= 0 & sampleinfo$final_prob <= 1))
sampleinfo <- sampleinfo[order(sampleinfo$Cohort, sampleinfo$Target, sampleinfo$Sample), ]

## Outer1000d results for Discovery evaluation and plots
HCC_outer_pred <- sampleinfo[sampleinfo$Cohort == "Discovery", ]
HCC_test_pred <- sampleinfo[sampleinfo$Cohort == "Test", ]
HCC_ind_pred <- sampleinfo[sampleinfo$Cohort == "Independent external test", ]


## Other cancer clinical metadata and predictions
otherca_ids <- scan("./Human_model/modelData/hcc.otherca.ids.txt", what = character(), quiet = TRUE)
otherca_info <- fread("./Human_model/modelData/sampleinfo.hcc.otherca.txt",
                      data.table = FALSE, colClasses = list(character = "Sample"))
pred_otherca <- fread("./Human_model/results/4_Classification/hcc_prediction_otherca.csv",
                      data.table = FALSE, colClasses = list(character = "Sample"))
HCC_otherca_pred <- as.data.frame(read_excel("./Figures/HCC_sampleinfo.xlsx",
  sheet = "OtherCA", col_types = "text", trim_ws = FALSE, .name_repair = "check_unique"),
  check.names = FALSE)
stopifnot(length(otherca_ids) == 224L, !anyNA(otherca_ids), !anyDuplicated(otherca_ids),
          !any(otherca_ids %in% ids),
          all(c("Sample", "Stage") %in% names(HCC_otherca_pred)),
          !anyNA(HCC_otherca_pred$Sample), !anyDuplicated(HCC_otherca_pred$Sample),
          setequal(HCC_otherca_pred$Sample, otherca_ids),
          !anyDuplicated(otherca_info$Sample), setequal(otherca_info$Sample, otherca_ids),
          "source_key" %in% names(pred_otherca), all(pred_otherca$source_key == "otherca"))
otherca_scores <- align_prediction(pred_otherca, otherca_ids, "voting")
HCC_otherca_pred <- HCC_otherca_pred[match(otherca_ids, HCC_otherca_pred$Sample), , drop = FALSE]
otherca_info <- otherca_info[match(otherca_ids, otherca_info$Sample), , drop = FALSE]
stopifnot(all(otherca_info$target == 0L), !anyNA(otherca_info$SubGroup))
HCC_otherca_pred$Target <- as.integer(otherca_info$target)
HCC_otherca_pred$SubGroup <- otherca_info$SubGroup
HCC_otherca_pred$Stage <- clean_text(HCC_otherca_pred[["Stage"]])
HCC_otherca_pred$Cohort <- "OtherCA"
HCC_otherca_pred$source_key <- "otherca"
HCC_otherca_pred$final_prob <- otherca_scores$final_prob[match(otherca_ids, otherca_scores$Sample)]
rownames(HCC_otherca_pred) <- NULL

## Specificity thresholds
get_thresholds <- function(negatives) {
  stopifnot(length(negatives) == sum(HCC_outer_pred$Target == 0L), all(is.finite(negatives)))
  candidates <- sort(unique(c(negatives, Inf)))
  actual <- vapply(candidates, function(cut) mean(negatives < cut), numeric(1))
  do.call(rbind, lapply(c(0.9, 0.95, 0.98, 0.99), function(target) {
    cutoff <- candidates[which(actual >= target)[1]]
    data.frame(target_specificity = target, Cutoff = cutoff,
               actual_specificity = mean(negatives < cutoff), negatives = length(negatives),
               positive_rule = "score >= cutoff")
  }))
}
outer_thresholds <- get_thresholds(HCC_outer_pred$final_prob[HCC_outer_pred$Target == 0])
locked_cutoffs <- jsonlite::fromJSON("./Human_model/results/4_Classification/hcc_cutoffs.json")
for (key in names(locked_cutoffs)) {
    target <- as.numeric(sub("%", "", key, fixed = TRUE)) / 100
    i <- which(abs(outer_thresholds$target_specificity - target) < 1e-8)
    if (length(i)) {
        outer_thresholds$Cutoff[i] <- locked_cutoffs[[key]]$threshold
        outer_thresholds$actual_specificity[i] <- mean(HCC_outer_pred$final_prob[HCC_outer_pred$Target == 0] < outer_thresholds$Cutoff[i])
    }
}
primary_specificity <- 0.9
comparison_specificities <- c(primary_specificity, 0.98)

## Selected feature counts
feature <- fread("./Human_model/hcc/all.hcc.tab", data.table = FALSE, check.names = FALSE, quote = "")
names(feature) <- gsub("['\"]", "", sub("^#", "", names(feature)))
names(feature)[-(1:3)] <- sub("[.]uniq[.]nodup[.]bam$", "", names(feature)[-(1:3)])
stopifnot(nrow(feature) == 1000L, !anyDuplicated(names(feature)),
          all(sampleinfo$Sample %in% names(feature)[-(1:3)]))
features <- feature[, 1:3]
names(features) <- c("chromosome", "start", "end")
features$chromosome <- sub("^chr", "", as.character(features$chromosome))
region <- paste0("chr", features$chromosome, ":", features$start, "-", features$end)
selected_bed <- fread("./Human_model/hcc/all.hcc.bed.out", header = FALSE,
                      select = 1:3, data.table = FALSE)
selected_region <- paste0("chr", sub("^chr", "", selected_bed[[1]]), ":",
                         selected_bed[[2]], "-", selected_bed[[3]])
stopifnot(nrow(selected_bed) == 1000L, !anyDuplicated(selected_region),
          !anyDuplicated(region), setequal(region, selected_region))
feature_matrix <- as.matrix(feature[, sampleinfo$Sample])
storage.mode(feature_matrix) <- "double"
rownames(feature_matrix) <- region
stopifnot(all(is.finite(feature_matrix)), all(feature_matrix >= 0))


## Discovery 100 kb profiles
profile_dir <- "./Human_model/modelData/trim_gcc_r100k_0start"
profile_index <- fread(file.path(profile_dir, "sorted.tab.index"), skip = 1L,
                       header = FALSE, sep = "\t", quote = "'",
                       col.names = c("chr", "start", "end"),
                       colClasses = c("character", "integer", "integer"),
                       data.table = FALSE)
profile_regions <- with(profile_index, paste0(chr, ":", start, "-", end))
stopifnot(nrow(profile_index) == 24888L, !anyNA(profile_index),
          all(profile_index$start >= 0L), all(profile_index$end > profile_index$start),
          !anyDuplicated(profile_regions))
profile_columns <- lapply(trn_ids, function(id) {
  path <- file.path(profile_dir, "cleaned", paste0(id, ".raw"))
  column <- fread(path, header = TRUE, sep = "\t", quote = "'",
                  colClasses = "numeric", data.table = FALSE, check.names = FALSE)
  if (!identical(names(column), paste0(id, ".uniq.nodup.bam")) ||
      nrow(column) != nrow(profile_index) || any(!is.finite(column[[1]])) ||
      any(column[[1]] < 0)) {
    stop("Invalid 100 kb profile for ", id)
  }
  column[[1]]
})
names(profile_columns) <- trn_ids
trn_100k <- cbind(profile_index, as.data.frame(profile_columns, check.names = FALSE))
rownames(trn_100k) <- profile_regions
stopifnot(identical(names(trn_100k), c("chr", "start", "end", trn_ids)))

save(sampleinfo, file = "./Figures/sampleinfo.RData")
save(HCC_outer_pred, HCC_test_pred, HCC_ind_pred, HCC_otherca_pred, file = "./Figures/prediction.RData")
save(sampleinfo, outer_thresholds, primary_specificity, comparison_specificities, file = "./Figures/clinical_predictions.RData")

model_selected <- fread("./Human_model/results/2_FeatureSelection/selected_features.bed", header = FALSE, select = 1:3, data.table = FALSE)
selected_regions <- paste0("chr", sub("^chr", "", model_selected[[1]]), ":", model_selected[[2]], "-", model_selected[[3]])
model_feature_count <- length(selected_regions)
stopifnot(model_feature_count == 400L, !anyDuplicated(selected_regions),
          all(selected_regions %in% rownames(feature_matrix)))
save(trn_ids, test_ids, ind_ids, features, feature_matrix, outer_thresholds, primary_specificity, comparison_specificities, selected_regions, model_feature_count, file = "./Figures/feature_data.RData")
save(trn_100k, file = "./Figures/trn_100kb.RData")
