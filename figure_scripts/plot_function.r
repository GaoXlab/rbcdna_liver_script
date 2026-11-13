library(ggplot2)
options(device = function(...) grDevices::pdf(file = NULL, ...))
if (!"Arial" %in% names(grDevices::pdfFonts())) grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)

cohort_colors <- c(Discovery = "#A50F15", Test = "#293E90", `Independent external test` = "#478AC9")
cohort_labels <- c(Discovery = "Discovery", Test = "Test", `Independent external test` = "Independent external test")
label_colors <- c(`Non-HCC` = "#687F87", HCC = "#A50F15")
label_labels <- c(`Non-HCC` = "Non-HCC", HCC = "HCC")
theme_sig <- theme_classic(base_size = 8, base_family = "Arial") +
    theme(strip.background = element_blank(),
    legend.title = element_blank(), axis.text = element_text(color = "black"), plot.title = element_text(size = 9),
    panel.spacing = grid::unit(1, "lines"))
theme_bar <- theme_sig +
    theme(panel.border = element_rect(fill = NA, linewidth = 0.35), axis.line = element_blank())
theme_set(theme_sig)

## sensitivity and specificity

binomial_interval <- function(k, n) {
    if (n == 0L)
        return(c(rate = NA_real_, lower = NA_real_, upper = NA_real_))
    ci <- stats::binom.test(k, n)$conf.int
    c(rate = k/n, lower = ci[1], upper = ci[2])
}

summarise_detection <- function(data, positive, strata = NULL, target_class = 1, cohort_col = "Cohort") {
    stopifnot(length(positive) == nrow(data))
    if (!is.logical(positive))
        positive <- as.logical(positive)
    levels_cohort <- if (is.factor(data[[cohort_col]]))
        levels(droplevels(data[[cohort_col]])) else unique(as.character(data[[cohort_col]]))
    groups <- if (is.null(strata))
        "Total" else c("Total", if (is.factor(data[[strata]])) levels(droplevels(data[[strata]][data$Target == target_class])) else unique(as.character(data[[strata]][data$Target ==
        target_class])))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    result <- list()
    for (cohort in levels_cohort) for (group in groups) {
        idx <- which(data$Target == target_class & as.character(data[[cohort_col]]) == cohort & !is.na(positive))
        if (group != "Total")
            idx <- idx[!is.na(data[[strata]][idx]) & as.character(data[[strata]][idx]) == group]
        n <- length(idx)
        detected <- if (target_class == 1)
            sum(positive[idx]) else sum(!positive[idx])
        ci <- binomial_interval(detected, n)
        result[[length(result) + 1]] <- data.frame(Cohort = cohort, Group = group, n = n, detected = detected,
            rate = ci[["rate"]], lower = ci[["lower"]], upper = ci[["upper"]], eligible = sum(data$Target ==
                target_class & as.character(data[[cohort_col]]) == cohort & (if (group == "Total") TRUE else !is.na(data[[strata]]) &
                as.character(data[[strata]]) == group)), metric = ifelse(target_class == 1, "Sensitivity",
                "Specificity"))
    }
    result <- do.call(rbind, result)
    result$Cohort <- factor(result$Cohort, levels = levels_cohort)
    result$Group <- factor(result$Group, levels = groups)
    result$Label <- ifelse(result$n > 0, sprintf("%d%%\n%d/%d", round(100 * result$rate), result$detected,
        result$n), "NA\n(0)")
    result$Stratum <- result$Group
    result$N <- result$n
    result$Detected <- result$detected
    result$Rate <- result$rate
    result$Lower <- result$lower
    result$Upper <- result$upper
    result
}

plot_detection <- function(summary, ylab, xlab = "", show_legend = FALSE, colors = NULL) {
    d <- summary[summary$n > 0 & is.finite(summary$rate), ]
    if (!"LabelY" %in% names(d)) {
        d$LabelY <- NA_real_
        for (idx in split(seq_len(nrow(d)), d$Group, drop = TRUE)) {
            idx <- idx[order(-d$rate[idx], as.integer(d$Cohort[idx]))]
            yy <- pmin(0.75, d$rate[idx] - 0.25)
            if (length(yy) > 1L) for (j in 2:length(yy)) yy[j] <- min(yy[j], yy[j - 1L] - 0.20)
            if (min(yy) < 0.09) yy <- yy + 0.09 - min(yy)
            d$LabelY[idx] <- yy
        }
    }
    if (is.null(colors))
        colors <- cohort_colors
    absent <- setdiff(unique(as.character(d$Cohort)), names(colors))
    if (length(absent))
        colors <- c(colors, stats::setNames(rep(c("#91D1C2", "#F39B80", "#8492B4"), length.out = length(absent)),
            absent))
    ggplot(d, aes(x = Group, y = rate, color = Cohort, group = Cohort)) +
        geom_errorbar(aes(ymin = lower,
        ymax = upper), position = position_dodge(0.65), width = 0.1, linewidth = 0.35) +
        geom_point(position = position_dodge(0.65),
        size = 1.8) +
        geom_text(aes(y = LabelY, label = Label), position = position_dodge(0.65), vjust = 0.5, size = 1.8,
        color = "black", lineheight = 0.95) +
        scale_color_manual(values = colors, drop = FALSE,
            labels = if (all(names(colors) %in% names(cohort_labels))) cohort_labels else waiver()) +
        scale_y_continuous(labels = scales::label_percent(accuracy = 1),
        breaks = seq(0, 1, 0.25)) +
        coord_cartesian(ylim = c(0, 1.05), clip = "off") +
        labs(x = xlab,
        y = ylab) +
        theme_bar +
        theme(legend.position = if (show_legend)
        "bottom" else "none", axis.text.x = element_text(size = 6.5), plot.margin = margin(6, 5, 5, 5))
}

measurement_positive <- function(bound, censor, cutoff) {
    positive <- rep(NA, length(bound))
    positive[censor == "exact" & !is.na(bound)] <- bound[censor == "exact" & !is.na(bound)] >= cutoff
    positive[censor == "right" & !is.na(bound) & bound >= cutoff] <- TRUE
    positive[censor == "left" & !is.na(bound) & bound <= cutoff] <- FALSE
    positive
}

afp_positive <- function(data, cutoff = 20) measurement_positive(data$AFP_bound, data$AFP_censor, cutoff)

## ROC and clinical plots

theme_base_custom <- function(base_family = "") {
  font_normal <- 8; font_small <- 6; font_label = 12
  theme_classic(base_family = base_family) +
    theme(
      axis.title = element_text(size = font_normal, color = "black"),
      axis.text = element_text(size = font_small, color = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      legend.title = element_text(size = font_normal, color = "black"),
      legend.text = element_text(size = font_small, color = "black"),
      plot.title = element_text(size = font_normal, color = "black", hjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text(size = font_normal, color = "black")
    )
}

get_roc_curve_info <- function(roc_obj, label, color, fill_color = color, boot_n = 2000) {
  set.seed(1234)
  sp_obj <- pROC::ci.sp(roc_obj, sensitivities = seq(0, 100, 1), boot.n = boot_n, conf.level = 0.95)
  ci_df <- data.frame(
    Sens = as.numeric(gsub("%", "", rownames(sp_obj))),
    Sp_inv_low = 100 - as.numeric(sp_obj[, 3]),
    Sp_inv_up = 100 - as.numeric(sp_obj[, 1])
  )
  ci_df <- na.omit(ci_df)
  ci_df <- ci_df[order(ci_df$Sens), ]
  ci_auc <- pROC::ci.auc(roc_obj)
  list(
    roc_df = data.frame(Sp_inv = 100 - roc_obj$specificities, Sens = roc_obj$sensitivities),
    poly_df = data.frame(x = c(ci_df$Sp_inv_low, rev(ci_df$Sp_inv_up)), y = c(ci_df$Sens, rev(ci_df$Sens))),
    auc_text = paste0(label, ": ", round(ci_auc[2], 0), " (", round(ci_auc[1], 0), "-", round(ci_auc[3], 0), ")"),
    color = color,
    fill_color = fill_color
  )
}

plot_auc_panel <- function(curves, title, label_y, test_text_y = NULL, test_text = NULL) {
  p <- ggplot() +
    annotate("segment", x = 0, y = 0, xend = 100, yend = 100, color = "grey", linewidth = 0.4)
  for (curve in curves) {
    p <- p +
      geom_polygon(data = curve$poly_df, aes(x = x, y = y), fill = curve$fill_color) +
      geom_path(data = curve$roc_df, aes(x = Sp_inv, y = Sens), color = curve$color, linewidth = 1)
  }
  p <- p + annotate("text", x = 100, y = label_y[1], label = "AUC (%, 95CI%)", color = "black", size = 7 / .pt, hjust = 1)
  for (i in seq_along(curves)) {
    p <- p + annotate("text", x = 100, y = label_y[i + 1], label = curves[[i]]$auc_text, color = curves[[i]]$color, size = 6 / .pt, hjust = 1)
  }
  if (!is.null(test_text) && !is.null(test_text_y)) {
    for (i in seq_along(test_text)) {
      p <- p + annotate("text", x = 100, y = test_text_y[i], label = test_text[i], color = "black", size = 7 / .pt, hjust = 1)
    }
  }
  p + scale_x_continuous(name = "100-Specificity (%)", breaks = seq(0, 100, 20), expand = expansion(mult = c(0.04, 0.04))) +
      scale_y_continuous(name = "Sensitivity (%)", breaks = seq(0, 100, 20), expand = expansion(mult = c(0.04, 0.04))) +
      coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
      labs(title = title) +
      theme_base_custom()
}

plot_score_box <- function(data, x = "Label", y = "final_prob", color = NULL, facet = NULL, ylab = "rbcDNA predictive score",
    xlab = "", log_y = FALSE, statistics = TRUE, exclude_groups = "Unknown") {
    d <- data[!is.na(data[[x]]) & is.finite(data[[y]]), ]
    if (log_y)
        d <- d[d[[y]] > 0, ]
    if (is.character(d[[x]]))
        d[[x]] <- factor(d[[x]], levels = unique(d[[x]]))
    if (is.null(color)) {
        p <- ggplot(d, aes(x = .data[[x]], y = .data[[y]], fill = .data[[x]])) +
            geom_boxplot(outlier.shape = NA,
            linewidth = 0.3, width = 0.65) +
            geom_point(position = position_jitter(width = 0.18, seed = 1234),
            size = 0.35, alpha = 0.6)
        if (x == "Label")
            p <- p +
            scale_fill_manual(values = label_colors, labels = label_labels) else p <- p +
            scale_fill_manual(values = setNames(rep("white", nlevels(d[[x]])), levels(d[[x]])))
    } else {
        colors <- if (color == "Cohort")
            cohort_colors else label_colors
        p <- ggplot(d, aes(x = .data[[x]], y = .data[[y]], color = .data[[color]])) +
            geom_boxplot(outlier.shape = NA,
            linewidth = 0.3, width = 0.65, position = position_dodge(0.7)) +
            geom_point(position = position_jitterdodge(jitter.width = 0.15,
            dodge.width = 0.7, seed = 1234), size = 0.35, alpha = 0.65) +
            scale_color_manual(values = colors, labels = if (color == "Cohort") cohort_labels else if (color == "Label") label_labels else waiver())
    }
    if (!is.null(facet))
        p <- p +
        facet_wrap(stats::reformulate(facet), nrow = 1, labeller = labeller(Label = label_labels))
    if (x == "Label")
        p <- p + scale_x_discrete(labels = label_labels)
    if (log_y)
        p <- p +
        scale_y_log10()
    p <- p +
        labs(x = xlab, y = ylab) +
        theme_sig +
        theme(legend.position = "none", axis.text.x = element_text(size = 6,
        angle = 35, hjust = 1))
    if (statistics) {
        p <- p + ggpubr::stat_compare_means(
            data = d[!as.character(d[[x]]) %in% exclude_groups, , drop = FALSE],
            aes(x = .data[[x]], y = .data[[y]],
                label = after_stat(paste(method, p.signif, sep = ", "))),
            method.args = list(exact = FALSE), label.x.npc = "center", label.y = Inf,
            hjust = 0.5, vjust = 1.3, size = 2.1, inherit.aes = FALSE)
    }
    p
}

plot_correlation <- function(data, x, y = "final_prob", facet = NULL, xlab = NULL, ylab = NULL, log_x = FALSE,
    annotation_position = "auto") {
    d <- data[is.finite(data[[x]]) & is.finite(data[[y]]), ]
    if (log_x)
        d <- d[d[[x]] > 0, ]
    if (is.null(xlab))
        xlab <- x
    if (is.null(ylab))
        ylab <- "rbcDNA predictive score"
    if (annotation_position == "auto")
        annotation_position <- if (nrow(d) && all(d$Target == 0))
            "top" else "bottom"
    annotation <- list()
    facet_levels <- if (is.null(facet))
        "All" else unique(as.character(d[[facet]]))
    for (f in facet_levels) for (i in seq_along(levels(data$Cohort))) {
        c <- levels(data$Cohort)[i]
        s <- d[d$Cohort == c & (if (is.null(facet))
            TRUE else as.character(d[[facet]]) == f), ]
        if (nrow(s) < 3 || length(unique(s[[x]])) < 2 || length(unique(s[[y]])) < 2)
            next
        ct <- suppressWarnings(cor.test(s[[x]], s[[y]], method = "spearman", exact = FALSE))
        a <- data.frame(Cohort = c, label = sprintf("rho=%.2f, %s, n=%d", ct$estimate, if (ct$p.value <
            0.001)
            "P<0.001" else paste0("P=", format.pval(ct$p.value, digits = 2)), nrow(s)), ypos = if (annotation_position ==
            "top")
            0.96 - 0.06 * (i - 1) else 0.04 + 0.06 * (i - 1))
        a$xpos <- if (log_x)
            min(d[[x]][if (is.null(facet)) rep(TRUE, nrow(d)) else as.character(d[[facet]]) == f], na.rm = TRUE) else -Inf
        if (!is.null(facet))
            a[[facet]] <- f
        annotation[[length(annotation) + 1]] <- a
    }
    p <- ggplot(d, aes(x = .data[[x]], y = .data[[y]], color = Cohort)) +
        geom_point(size = 0.5, alpha = 0.7) +
        scale_color_manual(values = cohort_colors, labels = cohort_labels) +
        labs(x = xlab, y = ylab) +
        theme_bar +
        theme(legend.position = "none")
    if (length(annotation))
        p <- p +
        geom_text(data = do.call(rbind, annotation), aes(x = xpos, y = ypos, label = label,
            color = Cohort), hjust = -0.03, size = 2, inherit.aes = FALSE)
    if (!is.null(facet))
        p <- p +
        facet_wrap(stats::reformulate(facet), nrow = 1, labeller = labeller(Label = label_labels))
    if (log_x)
        p <- p +
        scale_x_log10()
    p +
        coord_cartesian(ylim = c(0, 1))
}

plot_table <- function(data, widths = NULL, text_size = 7) {
    theme <- gridExtra::ttheme_minimal(base_size = text_size, base_family = "Arial", core = list(fg_params = list(hjust = 0.5,
        x = 0.5), bg_params = list(fill = c("#F4F7F7", "white"), col = NA)), colhead = list(fg_params = list(fontface = "plain"),
        bg_params = list(fill = "white", col = NA)))
    g <- gridExtra::tableGrob(data, rows = NULL, theme = theme)
    if (!is.null(widths))
        g$widths <- grid::unit(widths, "null")
    g
}

plot_flow_diagram <- function(nodes, edges = NULL, limits = c(0, 1, 0, 1), text_size = 2.5) {
    if (!"angle" %in% names(nodes))
        nodes$angle <- 0
    p <- ggplot() +
        geom_rect(data = nodes, aes(xmin = x - width/2, xmax = x + width/2, ymin = y - height/2,
        ymax = y + height/2, fill = fill), color = "#60747A", linewidth = 0.35) +
        geom_text(data = nodes,
        aes(x, y, label = label, angle = angle), size = text_size, lineheight = 0.95) +
        scale_fill_identity()
    if (!is.null(edges) && nrow(edges)) {
        segments <- merge(edges, nodes[, c("id", "x", "y", "width", "height")], by.x = "from", by.y = "id")
        segments <- merge(segments, nodes[, c("id", "x", "y", "width", "height")], by.x = "to", by.y = "id",
            suffixes = c("_from", "_to"))
        vertical <- abs(segments$y_to - segments$y_from) >= abs(segments$x_to - segments$x_from)
        segments$x <- segments$x_from + ifelse(vertical, 0, sign(segments$x_to - segments$x_from) * segments$width_from/2)
        segments$xend <- segments$x_to - ifelse(vertical, 0, sign(segments$x_to - segments$x_from) *
            segments$width_to/2)
        segments$y <- segments$y_from + ifelse(vertical, sign(segments$y_to - segments$y_from) * segments$height_from/2,
            0)
        segments$yend <- segments$y_to - ifelse(vertical, sign(segments$y_to - segments$y_from) * segments$height_to/2,
            0)
        p <- p +
            geom_segment(data = segments, aes(x, y, xend = xend, yend = yend), arrow = grid::arrow(length = grid::unit(1.7,
            "mm")), linewidth = 0.4)
    }
    p +
        coord_cartesian(xlim = limits[1:2], ylim = limits[3:4], expand = FALSE) +
        theme_void()
}

## screening simulation

simulate_screening <- function(parameters, count_rows, joint_counts, N = 1000, population = 1e+05, seed = 1234) {
    set.seed(seed)
    tools <- c("US + AFP", "AFPpublic", "AFP", "rbcDNA", "rbcDNA + AFP")
    study_tools <- c("AFP", "rbcDNA", "rbcDNA + AFP")
    outcomes <- c("Both positive", "AFP only", "rbcDNA only", "Both negative")
    joint_parameters <- joint_counts
    stopifnot(all(c("Class", "Outcome", "count") %in% names(joint_parameters)), !anyDuplicated(joint_parameters[,
        c("Class", "Outcome")]), all(joint_parameters$count >= 0))
    joint_parameters$prior <- 0.5
    joint_parameters$alpha <- joint_parameters$count + joint_parameters$prior
    joint_probabilities <- list()
    parameter_rows <- list()
    for (class in c("Early-stage HCC", "Non-HCC")) {
        cells <- joint_parameters[joint_parameters$Class == class, ]
        cells <- cells[match(outcomes, cells$Outcome), ]
        stopifnot(nrow(cells) == 4, !anyNA(cells), sum(cells$count) > 0)
        gamma_draws <- matrix(rgamma(N * 4, shape = rep(cells$alpha, each = N)), nrow = N)
        probabilities <- gamma_draws/rowSums(gamma_draws)
        colnames(probabilities) <- outcomes
        joint_probabilities[[class]] <- probabilities
        metric <- if (class == "Early-stage HCC")
            "sensitivity" else "specificity"
        success_cells <- if (class == "Early-stage HCC")
            list(AFP = c(1, 2), rbcDNA = c(1, 3), `rbcDNA + AFP` = c(1, 2, 3)) else list(AFP = c(3, 4), rbcDNA = c(2, 4), `rbcDNA + AFP` = 4)
        for (tool in study_tools) {
            success <- success_cells[[tool]]
            supplied_count <- count_rows[count_rows$tool == tool & count_rows$metric == metric, ]
            stopifnot(nrow(supplied_count) == 1, supplied_count$n == sum(cells$count), supplied_count$k ==
                sum(cells$count[success]))
            parameter_rows[[length(parameter_rows) + 1]] <- data.frame(tool = tool, metric = metric,
                mode = supplied_count$k/supplied_count$n, alpha = sum(cells$alpha[success]), beta = sum(cells$alpha[-success]),
                origin = "Paired four-outcome Dirichlet posterior, prior 0.5 per cell; OR is derived from the shared outcomes")
        }
    }
    adherence_inputs <- parameters[parameters$tool %in% study_tools & parameters$metric == "adherence",
        ]
    stopifnot(nrow(adherence_inputs) == 3, length(unique(adherence_inputs$mode)) == 1, length(unique(adherence_inputs$lower)) ==
        1, length(unique(adherence_inputs$upper)) == 1)
    adherence_fit <- epiR::epi.betabuster(mode = adherence_inputs$mode[1], conf = 0.975, imsure = "greater than",
        x = adherence_inputs$lower[1], max.shape1 = 500)
    blood_adherence <- rbeta(N, adherence_fit$shape1, adherence_fit$shape2)
    for (tool in study_tools) parameter_rows[[length(parameter_rows) + 1]] <- data.frame(tool = tool,
        metric = "adherence", mode = adherence_inputs$mode[1], alpha = adherence_fit$shape1, beta = adherence_fit$shape2,
        origin = paste0(adherence_inputs$origin[1], "; one common blood-test adherence draw for all study methods"))
    prevalence <- rbeta(N, 410, 9590)
    cases <- rbinom(N, population, prevalence)
    controls <- population - cases
    blood_cases <- rbinom(N, cases, blood_adherence)
    blood_controls <- rbinom(N, controls, blood_adherence)
    case_cells <- t(vapply(seq_len(N), function(i) as.integer(rmultinom(1, blood_cases[i], joint_probabilities[["Early-stage HCC"]][i,
        ])), integer(4)))
    control_cells <- t(vapply(seq_len(N), function(i) as.integer(rmultinom(1, blood_controls[i], joint_probabilities[["Non-HCC"]][i,
        ])), integer(4)))
    colnames(case_cells) <- colnames(control_cells) <- outcomes
    draws <- list()
    for (tool in tools) {
        if (tool %in% study_tools) {
            positive_cells <- switch(tool, AFP = c(1, 2), rbcDNA = c(1, 3), `rbcDNA + AFP` = c(1, 2,
                3))
            sensitivity <- rowSums(joint_probabilities[["Early-stage HCC"]][, positive_cells, drop = FALSE])
            specificity <- 1 - rowSums(joint_probabilities[["Non-HCC"]][, positive_cells, drop = FALSE])
            adherence <- blood_adherence
            screened_cases <- blood_cases
            screened_controls <- blood_controls
            TP <- rowSums(case_cells[, positive_cells, drop = FALSE])
            FP <- rowSums(control_cells[, positive_cells, drop = FALSE])
        } else {
            rates <- list()
            for (metric in c("sensitivity", "specificity", "adherence")) {
                supplied <- parameters[parameters$tool == tool & parameters$metric == metric, ]
                stopifnot(nrow(supplied) == 1, is.finite(supplied$mode), is.finite(supplied$lower))
                fit <- epiR::epi.betabuster(mode = supplied$mode, conf = 0.975, imsure = "greater than",
                  x = supplied$lower, max.shape1 = 500)
                parameter_rows[[length(parameter_rows) + 1]] <- data.frame(tool = tool, metric = metric,
                  mode = supplied$mode, alpha = fit$shape1, beta = fit$shape2, origin = supplied$origin)
                rates[[metric]] <- rbeta(N, fit$shape1, fit$shape2)
            }
            sensitivity <- rates$sensitivity
            specificity <- rates$specificity
            adherence <- rates$adherence
            screened_cases <- rbinom(N, cases, adherence)
            screened_controls <- rbinom(N, controls, adherence)
            TP <- rbinom(N, screened_cases, sensitivity)
            FP <- rbinom(N, screened_controls, 1 - specificity)
        }
        FN <- screened_cases - TP
        TN <- screened_controls - FP
        draws[[tool]] <- data.frame(tool = tool, draw = seq_len(N), sensitivity = sensitivity, specificity = specificity,
            adherence = adherence, prevalence = prevalence, cases = cases, controls = controls, screened_cases = screened_cases,
            screened_controls = screened_controls, TP = TP, FP = FP, FN = FN, TN = TN, fnr = ifelse(screened_cases >
                0, FN/screened_cases, NA_real_), npv = ifelse(TN + FN > 0, TN/(TN + FN), NA_real_), population_missed_fraction = ifelse(cases >
                0, (cases - TP)/cases, NA_real_))
    }
    joint_draws <- list()
    for (class in c("Early-stage HCC", "Non-HCC")) {
        probabilities <- joint_probabilities[[class]]
        counts <- if (class == "Early-stage HCC")
            case_cells else control_cells
        for (i in seq_along(outcomes)) joint_draws[[length(joint_draws) + 1]] <- data.frame(Class = class,
            Outcome = outcomes[i], draw = seq_len(N), probability = probabilities[, i], simulated_count = counts[,
                i])
    }
    list(draws = do.call(rbind, draws), parameters = do.call(rbind, parameter_rows), joint_parameters = joint_parameters,
        joint_draws = do.call(rbind, joint_draws))
}
