args <- commandArgs(trailingOnly = TRUE)
pdf_dir <- if (length(args) > 1) args[2] else "./Figures"
if (length(args)) setwd(args[1])


suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})
source("./figure_scripts/plot_function.r")

load("./Figures/sampleinfo.RData")
load("./Figures/feature_data.RData")

## Cohort design
counts <- as.data.frame(table(sampleinfo$Cohort, sampleinfo$Label))
cohort_counts <- vapply(levels(sampleinfo$Cohort), function(cohort) {
  data <- sampleinfo[sampleinfo$Cohort == cohort, ]
  sprintf("%d individuals\n\n%d HCC patients\n%d Non-HCC individuals",
          nrow(data), sum(data$Target == 1), sum(data$Target == 0))
}, character(1))
dataset_a_n <- sum(sampleinfo$InputSheet == "Table S1")
cohort_labels <- c(
  sprintf("Discovery cohort\n(%g%% Dataset A)", 100 * length(trn_ids) / dataset_a_n),
  sprintf("Test cohort\n(%g%% Dataset A)", 100 * length(test_ids) / dataset_a_n),
  "Independent external\ntest cohort")

nodes <- data.frame(
  id = c("datasetA", "datasetB", "discovery", "test", "external", "discovery_counts",
         "test_counts", "external_counts", "training", "cutoff", "validation"),
  x = c(0.375, 0.86, 0.22, 0.6, 0.86, 0.22, 0.6, 0.86, 0.22, 0.22, 0.74),
  y = c(0.94, 0.94, 0.805, 0.805, 0.805, 0.6, 0.6, 0.6, 0.34, 0.11, 0.11),
  width = c(0.69, 0.23, 0.38, 0.23, 0.23, 0.38, 0.23, 0.23, 0.38, 0.38, 0.47),
  height = c(0.08, 0.08, 0.12, 0.12, 0.12, 0.24, 0.24, 0.24, 0.13, 0.1, 0.1),
  label = c("Dataset A (Table S1)", "Dataset B (Table S2)", cohort_labels, cohort_counts,
            "Feature selection and model training\nwith 5-fold cross-validation",
            "Optimal cutoff determination", "Model prediction and\nclinical relevance assessment"),
  fill = c("white", "white", "#F0949E", "#9FCFFC", "#B6B1FE", "white", "white",
           "white", "white", "white", "white"))
flows <- data.frame(from = c("discovery_counts", "training"), to = c("training", "cutoff"))

a <- plot_flow_diagram(nodes, flows, text_size = 2.4) +
  annotate("segment", x = 0.41, xend = 0.455, y = 0.11, yend = 0.11, linewidth = 0.4) +
  annotate("segment", x = 0.455, xend = 0.455, y = 0.11, yend = 0.6, linewidth = 0.4) +
  annotate("segment", x = 0.455, xend = 0.485, y = 0.6, yend = 0.6, linewidth = 0.4,
           arrow = grid::arrow(length = grid::unit(1.7, "mm"))) +
  annotate("segment", x = c(0.6, 0.86), xend = c(0.6, 0.86), y = 0.48, yend = 0.16,
           linewidth = 0.4, arrow = grid::arrow(length = grid::unit(1.7, "mm"))) +
  annotate("rect", xmin = 0.434, xmax = 0.476, ymin = 0.21, ymax = 0.47,
           fill = "#E0EAE9", color = "#60747A", linewidth = 0.35) +
  annotate("text", x = 0.455, y = 0.34, label = "Model locked", angle = 90, size = 2.4)

## Experimental schematic from the supplied reference, page 1
reference_png <- tempfile(fileext = ".png")
status <- system2("gs", c(
  "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-dFirstPage=1", "-dLastPage=1",
  "-dAlignToPixels=0", "-dGridFitTT=2", "-dUseFastColor=true", "-sDEVICE=pngalpha",
  "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4", "-r300",
  paste0("-sOutputFile=", shQuote(reference_png)), shQuote("./Figures/manuscript_reference.pdf")))
stopifnot(status == 0L)
page <- magick::image_read(reference_png)
unlink(reference_png)

info <- magick::image_info(page)
crop <- sprintf("%dx%d+%d+%d", round(info$width[1] * 0.88), round(info$height[1] * 0.17),
                round(info$width[1] * 0.06), round(info$height[1] * 0.41))
fixed <- magick::image_crop(page[1], crop, repage = TRUE)
b <- ggdraw() + draw_image(fixed)

g <- plot_grid(a, b, ncol = 1, rel_heights = c(1.55, 1), labels = c("A", "B"), label_size = 11)
ggsave(file.path(pdf_dir, "Figure1.pdf"), plot = g, width = 8, height = 6.4, units = "in",
       device = cairo_pdf, dpi = 180, bg = "white", limitsize = FALSE)
