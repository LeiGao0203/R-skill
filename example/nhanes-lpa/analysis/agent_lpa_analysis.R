#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1)

required <- c("haven", "mclust", "ggplot2")
missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Required packages are missing: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(haven)
  library(mclust)
  library(ggplot2)
})

# Resolve paths from the script location so that the command works from the
# repository root or from any working directory.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "analysis/agent_lpa_analysis.R"
target_dir <- normalizePath(file.path(dirname(normalizePath(script_path, mustWork = TRUE)), ".."), mustWork = TRUE)
raw_dir <- file.path(target_dir, "data", "raw")
derived_dir <- file.path(target_dir, "data", "derived")
results_dir <- file.path(target_dir, "results")
figures_dir <- file.path(target_dir, "figures")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

write_csv <- function(x, path) {
  write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

read_selected_xpt <- function(file, columns) {
  path <- file.path(raw_dir, file)
  if (!file.exists(path)) stop("Missing NHANES file: ", path)
  x <- haven::read_xpt(path)
  if (!all(columns %in% names(x))) {
    stop("Missing required variables in ", file, ": ",
         paste(setdiff(columns, names(x)), collapse = ", "))
  }
  x[, columns, drop = FALSE]
}

format_md <- function(x, digits = 3) {
  y <- x
  y[] <- lapply(y, function(v) {
    if (is.numeric(v)) {
      format(round(v, digits), nsmall = digits, trim = TRUE, scientific = FALSE)
    } else {
      v <- as.character(v)
      v[is.na(v)] <- ""
      v
    }
  })
  lines <- c(
    paste0("| ", paste(names(y), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(y)), collapse = " | "), " |"),
    apply(y, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  )
  paste(lines, collapse = "\n")
}

seed <- 20260716L
set.seed(seed)
indicators <- c("BMXBMI", "BMXWAIST", "SBP_MEAN")
indicator_labels <- c(
  BMXBMI = "Body mass index",
  BMXWAIST = "Waist circumference",
  SBP_MEAN = "Mean systolic blood pressure"
)
indicator_units <- c(BMXBMI = "kg/m^2", BMXWAIST = "cm", SBP_MEAN = "mmHg")
external_indicators <- c("LBXGH", "LBXTC", "LBDHDD")
external_labels <- c(
  LBXGH = "HbA1c",
  LBXTC = "Total cholesterol",
  LBDHDD = "HDL cholesterol"
)
external_units <- c(LBXGH = "%", LBXTC = "mg/dL", LBDHDD = "mg/dL")

weighted_mean <- function(x, w) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  if (!any(keep)) return(NA_real_)
  sum(x[keep] * w[keep]) / sum(w[keep])
}

weighted_proportion <- function(x, w) {
  keep <- !is.na(x) & is.finite(w) & w > 0
  if (!any(keep)) return(NA_real_)
  sum(w[keep] * x[keep]) / sum(w[keep])
}

all_permutations <- function(x) {
  if (length(x) == 1L) return(list(x))
  unlist(lapply(seq_along(x), function(i) {
    lapply(all_permutations(x[-i]), function(rest) c(x[i], rest))
  }), recursive = FALSE)
}

match_profile_means <- function(reference, candidate) {
  permutations <- all_permutations(seq_len(nrow(reference)))
  distances <- vapply(permutations, function(p) {
    sum((reference - candidate[p, , drop = FALSE])^2)
  }, numeric(1))
  best <- permutations[[which.min(distances)]]
  list(mapping = best, distance = min(distances))
}

# The local XPT files include the three LPA indicators and three laboratory
# variables reserved for external validation.
raw_files <- sort(list.files(raw_dir, pattern = "[.]XPT$", full.names = FALSE))
needed_files <- c("DEMO_J.XPT", "BMX_J.XPT", "BPX_J.XPT", "GHB_J.XPT", "TCHOL_J.XPT", "HDL_J.XPT")
if (!all(needed_files %in% raw_files)) {
  stop("Expected local files are missing: ", paste(setdiff(needed_files, raw_files), collapse = ", "))
}

demo <- read_selected_xpt(
  "DEMO_J.XPT",
  c("SEQN", "RIDSTATR", "RIDAGEYR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA")
)
bmx <- read_selected_xpt("BMX_J.XPT", c("SEQN", "BMXBMI", "BMXWAIST"))
bpx <- read_selected_xpt("BPX_J.XPT", c("SEQN", paste0("BPXSY", 1:4)))
ghb <- read_selected_xpt("GHB_J.XPT", c("SEQN", "LBXGH"))
tchol <- read_selected_xpt("TCHOL_J.XPT", c("SEQN", "LBXTC"))
hdl <- read_selected_xpt("HDL_J.XPT", c("SEQN", "LBDHDD"))

if (any(vapply(list(demo, bmx, bpx, ghb, tchol, hdl), function(x) anyDuplicated(x$SEQN) > 0, logical(1)))) {
  stop("SEQN is not unique in at least one input file")
}

sbp_columns <- paste0("BPXSY", 1:4)
bpx$SBP_MEAN <- rowMeans(bpx[, sbp_columns, drop = FALSE], na.rm = TRUE)
bpx$SBP_MEAN[is.nan(bpx$SBP_MEAN)] <- NA_real_
bpx$SBP_N_READINGS <- rowSums(!is.na(bpx[, sbp_columns, drop = FALSE]))

dat <- Reduce(
  function(x, y) merge(x, y, by = "SEQN", all = FALSE, sort = FALSE),
  list(demo, bmx, bpx[, c("SEQN", "SBP_MEAN", "SBP_N_READINGS")])
)
external_data <- Reduce(
  function(x, y) merge(x, y, by = "SEQN", all = TRUE, sort = FALSE),
  list(ghb, tchol, hdl)
)
dat <- merge(dat, external_data, by = "SEQN", all.x = TRUE, sort = FALSE)

# Adult MEC-examined participants are used because BMI, waist, and BP are
# examination measurements. Complete cases are required by ordinary Mclust.
adult <- dat[!is.na(dat$RIDSTATR) & dat$RIDSTATR == 2 &
             !is.na(dat$RIDAGEYR) & dat$RIDAGEYR >= 20, , drop = FALSE]
complete <- adult[complete.cases(adult[, indicators, drop = FALSE]), , drop = FALSE]

flow <- data.frame(
  stage = c("DEMO rows", "Inner merge of DEMO/BMX/BPX", "MEC examined", "Adults age >=20", "Complete cases"),
  n = c(nrow(demo), nrow(dat), sum(dat$RIDSTATR == 2, na.rm = TRUE), nrow(adult), nrow(complete)),
  rule = c("DEMO_J.XPT", "Merge by SEQN", "RIDSTATR == 2", "RIDAGEYR >= 20", "BMI, waist, and mean SBP all observed")
)

missingness <- data.frame(
  indicator = indicators,
  label = unname(indicator_labels[indicators]),
  unit = unname(indicator_units[indicators]),
  adult_n = nrow(adult),
  missing_n = vapply(adult[indicators], function(x) sum(is.na(x)), integer(1))
)
missingness$missing_pct <- 100 * missingness$missing_n / missingness$adult_n

raw_values <- as.matrix(complete[, indicators, drop = FALSE])
centers <- colMeans(raw_values)
scales <- apply(raw_values, 2, sd)
if (any(!is.finite(scales) | scales <= 0)) stop("An indicator has no positive complete-case SD")
z_values <- scale(raw_values, center = centers, scale = scales)
colnames(z_values) <- paste0("z_", indicators)

analysis_data <- cbind(
  complete[, c("SEQN", "RIDAGEYR", "RIDSTATR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA",
               "SBP_N_READINGS", indicators, external_indicators)],
  as.data.frame(z_values)
)
write_csv(analysis_data, file.path(derived_dir, "analysis_data.csv"))

# mclust is fit to standardized continuous indicators. WTMEC2YR, SDMVPSU,
# and SDMVSTRA are retained for future survey-aware sensitivity analyses, but
# ordinary Mclust() does not use the NHANES complex sampling design.
model_names <- c("EEI", "VVI", "EEE", "VVV")
candidate_fits <- list()
candidate_rows <- list()

for (model_name in model_names) {
  for (g in 1:6) {
    key <- paste(g, model_name, sep = "_")
    set.seed(seed + g + 100L * match(model_name, model_names))
    fit <- tryCatch(
      mclust::Mclust(z_values, G = g, modelNames = model_name, verbose = FALSE),
      error = function(e) e
    )
    if (inherits(fit, "error") || is.null(fit)) {
      candidate_rows[[key]] <- data.frame(
        G = g, model = model_name, status = "error", logLik = NA_real_, df = NA_real_,
        AIC = NA_real_, BIC = NA_real_, SABIC = NA_real_, ICL = NA_real_,
        min_class_n = NA_integer_, min_class_prop = NA_real_,
        avg_max_posterior = NA_real_, uncertain_lt_0_70 = NA_real_,
        relative_entropy = NA_real_, quality_ok = FALSE, selected = FALSE,
        error_message = conditionMessage(fit)
      )
      next
    }

    candidate_fits[[key]] <- fit
    posterior <- as.matrix(fit$z)
    class_n <- tabulate(fit$classification, nbins = g)
    max_posterior <- apply(posterior, 1, max)
    entropy <- -sum(posterior * log(pmax(posterior, .Machine$double.eps)))
    relative_entropy <- if (g == 1) 1 else 1 - entropy / (nrow(z_values) * log(g))
    bic <- 2 * fit$loglik - fit$df * log(nrow(z_values))
    sabic <- 2 * fit$loglik - fit$df * log((nrow(z_values) + 2) / 24)

    candidate_rows[[key]] <- data.frame(
      G = g, model = model_name, status = "ok", logLik = fit$loglik, df = fit$df,
      AIC = 2 * fit$loglik - 2 * fit$df, BIC = bic, SABIC = sabic,
      ICL = bic - 2 * entropy, min_class_n = min(class_n),
      min_class_prop = min(class_n) / nrow(z_values),
      avg_max_posterior = mean(max_posterior),
      uncertain_lt_0_70 = mean(max_posterior < 0.70),
      relative_entropy = relative_entropy, quality_ok = FALSE, selected = FALSE,
      error_message = ""
    )
  }
}

model_selection <- do.call(rbind, candidate_rows)
model_selection$quality_ok <- with(
  model_selection,
  status == "ok" & G >= 2 & min_class_prop >= 0.05 &
    avg_max_posterior >= 0.80 & uncertain_lt_0_70 <= 0.20
)

eligible <- which(model_selection$quality_ok & is.finite(model_selection$BIC))
fallback <- FALSE
if (!length(eligible)) {
  eligible <- which(model_selection$status == "ok" & model_selection$G >= 2)
  fallback <- TRUE
}
if (!length(eligible)) stop("No usable G >= 2 candidate model converged")

# mclust BIC is 2 logLik - p log(n), so larger BIC is better. ICL and
# classification diagnostics remain visible in model_selection.csv/report.
selected_index <- eligible[which.max(model_selection$BIC[eligible])]
model_selection$selected[selected_index] <- TRUE
selected_row <- model_selection[selected_index, , drop = FALSE]
selected_key <- paste(selected_row$G, selected_row$model, sep = "_")
final_fit <- candidate_fits[[selected_key]]
if (is.null(final_fit)) stop("Selected fit is unavailable")
model_selection <- model_selection[order(-model_selection$BIC, model_selection$G, model_selection$model), ]
write_csv(model_selection, file.path(results_dir, "model_selection.csv"))

G <- as.integer(selected_row$G)
classification <- as.integer(final_fit$classification)
posterior <- as.matrix(final_fit$z)
colnames(posterior) <- paste0("posterior_class_", seq_len(G))
max_posterior <- apply(posterior, 1, max)

posterior_classification <- data.frame(
  SEQN = complete$SEQN,
  assigned_class = classification,
  posterior,
  max_posterior = max_posterior,
  uncertain_lt_0_70 = max_posterior < 0.70
)
write_csv(posterior_classification, file.path(results_dir, "posterior_classification.csv"))

average_posterior <- do.call(rbind, lapply(seq_len(G), function(k) {
  data.frame(
    assigned_class = k,
    n_assigned = sum(classification == k),
    posterior_class = seq_len(G),
    mean_probability = colMeans(posterior[classification == k, , drop = FALSE])
  )
}))
write_csv(average_posterior, file.path(results_dir, "average_posterior.csv"))

class_n <- tabulate(classification, nbins = G)
profile_z <- do.call(rbind, lapply(seq_len(G), function(k) {
  colMeans(z_values[classification == k, , drop = FALSE])
}))
profile_names <- paste0("Profile ", seq_len(G))
if (G >= 2) {
  burden <- rowMeans(profile_z)
  profile_names[which.min(burden)] <- "Lower cardiometabolic burden"
  profile_names[which.max(burden)] <- "Higher cardiometabolic burden"
}

class_sizes <- data.frame(
  profile = seq_len(G), label = profile_names, n = class_n,
  proportion = class_n / nrow(complete),
  average_assigned_posterior = vapply(seq_len(G), function(k) mean(posterior[classification == k, k]), numeric(1)),
  n_below_0_70 = vapply(seq_len(G), function(k) sum(max_posterior[classification == k] < 0.70), integer(1))
)
write_csv(class_sizes, file.path(results_dir, "class_sizes.csv"))

profile_means <- do.call(rbind, lapply(seq_len(G), function(k) {
  data.frame(
    profile = k, label = profile_names[k], indicator = indicators,
    indicator_label = unname(indicator_labels[indicators]),
    unit = unname(indicator_units[indicators]),
    mean = colMeans(raw_values[classification == k, , drop = FALSE]),
    n_hard_class = class_n[k]
  )
}))
write_csv(profile_means, file.path(results_dir, "profile_means_original_scale.csv"))

weighted_profile_sizes <- data.frame(
  profile = seq_len(G),
  label = profile_names,
  n_hard_class = class_n,
  unweighted_proportion = class_n / nrow(complete),
  weighted_proportion = vapply(seq_len(G), function(k) {
    weighted_proportion(as.numeric(classification == k), complete$WTMEC2YR)
  }, numeric(1))
)
write_csv(weighted_profile_sizes, file.path(results_dir, "weighted_profile_sizes.csv"))

external_validation <- do.call(rbind, lapply(seq_len(G), function(k) {
  do.call(rbind, lapply(external_indicators, function(v) {
    x <- as.numeric(complete[[v]][classification == k])
    w <- as.numeric(complete$WTMEC2YR[classification == k])
    observed <- is.finite(x)
    x_observed <- x[observed]
    w_observed <- w[observed]
    n_observed <- length(x_observed)
    mean_value <- if (n_observed) mean(x_observed) else NA_real_
    sd_value <- if (n_observed > 1) sd(x_observed) else NA_real_
    se_value <- if (n_observed > 1) sd_value / sqrt(n_observed) else NA_real_
    data.frame(
      profile = k,
      label = profile_names[k],
      indicator = v,
      indicator_label = unname(external_labels[v]),
      unit = unname(external_units[v]),
      n_observed = n_observed,
      mean = mean_value,
      sd = sd_value,
      se = se_value,
      lower_95 = mean_value - 1.96 * se_value,
      upper_95 = mean_value + 1.96 * se_value,
      weighted_mean = weighted_mean(x_observed, w_observed),
      weighted_n = sum(w_observed[is.finite(w_observed) & w_observed > 0]),
      stringsAsFactors = FALSE
    )
  }))
}))
external_centers <- vapply(external_indicators, function(v) {
  mean(as.numeric(complete[[v]]), na.rm = TRUE)
}, numeric(1))
external_scales <- vapply(external_indicators, function(v) {
  sd(as.numeric(complete[[v]]), na.rm = TRUE)
}, numeric(1))
external_validation$z_mean <- (external_validation$mean -
  external_centers[external_validation$indicator]) /
  external_scales[external_validation$indicator]
external_validation$z_lower_95 <- (external_validation$lower_95 -
  external_centers[external_validation$indicator]) /
  external_scales[external_validation$indicator]
external_validation$z_upper_95 <- (external_validation$upper_95 -
  external_centers[external_validation$indicator]) /
  external_scales[external_validation$indicator]
write_csv(external_validation, file.path(results_dir, "external_validation.csv"))

bootstrap_reps <- suppressWarnings(as.integer(Sys.getenv("LPA_BOOTSTRAP_REPS", "50")))
if (!is.finite(bootstrap_reps) || bootstrap_reps < 10) bootstrap_reps <- 50L
bootstrap_rows <- vector("list", bootstrap_reps)
for (b in seq_len(bootstrap_reps)) {
  bootstrap_index <- sample.int(nrow(z_values), replace = TRUE)
  bootstrap_fit <- tryCatch(
    mclust::Mclust(
      z_values[bootstrap_index, , drop = FALSE],
      G = G,
      modelNames = selected_row$model,
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(bootstrap_fit) || is.null(bootstrap_fit$classification)) {
    bootstrap_rows[[b]] <- data.frame(
      replicate = b, success = FALSE, reference_class = seq_len(G),
      bootstrap_class = NA_integer_, class_proportion = NA_real_,
      profile_distance = NA_real_
    )
    next
  }
  bootstrap_classification <- as.integer(bootstrap_fit$classification)
  bootstrap_counts <- tabulate(bootstrap_classification, nbins = G)
  if (any(bootstrap_counts == 0L)) {
    bootstrap_rows[[b]] <- data.frame(
      replicate = b, success = FALSE, reference_class = seq_len(G),
      bootstrap_class = NA_integer_, class_proportion = NA_real_,
      profile_distance = NA_real_
    )
    next
  }
  bootstrap_means <- do.call(rbind, lapply(seq_len(G), function(k) {
    colMeans(z_values[bootstrap_index, , drop = FALSE][
      bootstrap_classification == k, , drop = FALSE
    ])
  }))
  bootstrap_props <- bootstrap_counts / length(bootstrap_classification)
  matched <- match_profile_means(profile_z, bootstrap_means)
  matched_means <- bootstrap_means[matched$mapping, , drop = FALSE]
  bootstrap_rows[[b]] <- data.frame(
    replicate = b,
    success = TRUE,
    reference_class = seq_len(G),
    bootstrap_class = matched$mapping,
    class_proportion = bootstrap_props[matched$mapping],
    profile_distance = sqrt(rowSums((profile_z - matched_means)^2))
  )
}
bootstrap_results <- do.call(rbind, bootstrap_rows)
write_csv(bootstrap_results, file.path(results_dir, "bootstrap_stability.csv"))
bootstrap_success <- bootstrap_results[bootstrap_results$success, , drop = FALSE]
if (nrow(bootstrap_success)) {
  bootstrap_summary <- do.call(rbind, lapply(seq_len(G), function(k) {
    x <- bootstrap_success$class_proportion[bootstrap_success$reference_class == k]
    d <- bootstrap_success$profile_distance[bootstrap_success$reference_class == k]
    data.frame(
      profile = k,
      label = profile_names[k],
      successful_replicates = length(x),
      mean_proportion = mean(x),
      lower_95_proportion = quantile(x, 0.025, names = FALSE),
      upper_95_proportion = quantile(x, 0.975, names = FALSE),
      median_profile_distance = median(d),
      upper_95_profile_distance = quantile(d, 0.975, names = FALSE)
    )
  }))
} else {
  bootstrap_summary <- data.frame(
    profile = seq_len(G), label = profile_names,
    successful_replicates = 0L, mean_proportion = NA_real_,
    lower_95_proportion = NA_real_, upper_95_proportion = NA_real_,
    median_profile_distance = NA_real_, upper_95_profile_distance = NA_real_
  )
}
write_csv(bootstrap_summary, file.path(results_dir, "bootstrap_summary.csv"))
bootstrap_successful_reps <- sum(
  bootstrap_results$success & bootstrap_results$reference_class == 1L
)

plot_data <- do.call(rbind, lapply(seq_len(G), function(k) {
  data.frame(profile = profile_names[k], indicator = indicators, z_mean = profile_z[k, ])
}))
plot_data$indicator <- factor(plot_data$indicator, levels = indicators,
                              labels = unname(indicator_labels[indicators]))
plot_data$profile <- factor(plot_data$profile, levels = profile_names)
profile_plot <- ggplot(plot_data, aes(indicator, z_mean, group = profile, color = profile)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  labs(
    title = "NHANES 2017–2018 LPA profiles",
    subtitle = paste0("G=", G, " ", selected_row$model,
                      "; complete-case, unweighted exploratory analysis"),
    x = NULL, y = "Mean standardized indicator", color = "Profile"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_profile.png"), profile_plot,
                width = 8.2, height = 5.0, dpi = 300)

model_plot_data <- model_selection[model_selection$status == "ok", , drop = FALSE]
model_plot <- ggplot(model_plot_data, aes(x = G, y = BIC, color = model, group = model)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  geom_point(
    data = model_plot_data[model_plot_data$selected, , drop = FALSE],
    shape = 21, size = 4, fill = "#f6c85f", color = "#333333", stroke = 1.1
  ) +
  scale_x_continuous(breaks = sort(unique(model_plot_data$G))) +
  labs(
    title = "Candidate model comparison",
    subtitle = "Higher BIC is preferred for this mclust specification; highlighted point is selected",
    x = "Number of profiles (G)", y = "BIC", color = "Covariance model"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_model_selection.png"), model_plot,
                width = 8.2, height = 5.0, dpi = 300)

class_plot_data <- class_sizes
class_plot_data$label <- factor(class_plot_data$label, levels = class_plot_data$label)
class_plot <- ggplot(class_plot_data, aes(x = label, y = proportion, fill = label)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(round(100 * proportion, 1), "%")),
    vjust = -0.35, size = 3.5
  ) +
  scale_y_continuous(
    limits = c(0, max(class_plot_data$proportion) * 1.18),
    labels = function(x) paste0(round(100 * x), "%")
  ) +
  labs(
    title = "Estimated profile sizes",
    subtitle = "Hard classification counts shown as a proportion of complete cases",
    x = NULL, y = "Complete-case proportion"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_class_sizes.png"), class_plot,
                width = 8.2, height = 5.0, dpi = 300)

posterior_plot_data <- average_posterior
posterior_plot_data$assigned_label <- profile_names[posterior_plot_data$assigned_class]
posterior_plot_data$posterior_label <- paste0("Profile ", posterior_plot_data$posterior_class)
posterior_plot <- ggplot(
  posterior_plot_data,
  aes(x = posterior_label, y = assigned_label, fill = mean_probability)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", mean_probability)), size = 3.5) +
  scale_fill_gradient(low = "#f4f1de", high = "#1f77b4", limits = c(0, 1)) +
  labs(
    title = "Average posterior probability matrix",
    subtitle = "Rows are hard-assigned profiles; diagonal cells should be highest",
    x = "Posterior profile", y = "Hard-assigned profile", fill = "Mean probability"
  ) +
  theme_minimal(base_size = 11)
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_posterior_heatmap.png"), posterior_plot,
                width = 7.2, height = 5.2, dpi = 300)

external_plot <- ggplot(
  external_validation,
  aes(
    x = indicator_label, y = z_mean, color = label,
    ymin = z_lower_95, ymax = z_upper_95, group = label
  )
) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_pointrange(position = position_dodge(width = 0.45)) +
  labs(
    title = "External validation using unused laboratory indicators",
    subtitle = "Hard-class means standardized across observed laboratory values; 95% CI is descriptive",
    x = NULL, y = "Standardized mean", color = "LPA profile"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_external_validation.png"), external_plot,
                width = 8.2, height = 5.2, dpi = 300)

weighted_sizes_long <- rbind(
  data.frame(profile = weighted_profile_sizes$label, estimate = weighted_profile_sizes$unweighted_proportion,
             method = "Unweighted hard classification"),
  data.frame(profile = weighted_profile_sizes$label, estimate = weighted_profile_sizes$weighted_proportion,
             method = "WTMEC2YR sensitivity description")
)
weighted_sizes_long$profile <- factor(weighted_sizes_long$profile, levels = profile_names)
weighted_plot <- ggplot(weighted_sizes_long, aes(profile, estimate, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(
    title = "Profile proportions: unweighted versus weight sensitivity",
    subtitle = "Weights are used only for descriptive sensitivity after hard classification",
    x = NULL, y = "Proportion", fill = "Summary"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1), legend.position = "bottom")
ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_weight_sensitivity.png"), weighted_plot,
                width = 8.2, height = 5.2, dpi = 300)

if (nrow(bootstrap_success)) {
  bootstrap_plot <- ggplot(
    bootstrap_summary,
    aes(x = label, y = mean_proportion, ymin = lower_95_proportion,
        ymax = upper_95_proportion)
  ) +
    geom_pointrange(color = "#2c7fb8") +
    geom_point(data = weighted_profile_sizes, aes(x = label, y = unweighted_proportion),
               inherit.aes = FALSE, color = "#d95f0e", size = 2.4) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    labs(
      title = "Bootstrap stability of profile proportions",
      subtitle = paste0("Successful replicates: ", unique(bootstrap_summary$successful_replicates), "; orange points show observed proportions"),
      x = NULL, y = "Profile proportion"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 18, hjust = 1))
  ggplot2::ggsave(file.path(figures_dir, "nhanes_lpa_bootstrap_stability.png"), bootstrap_plot,
                  width = 8.2, height = 5.2, dpi = 300)
}

session_lines <- c(
  paste0("Seed: ", seed),
  paste0("Input XPT files found: ", paste(raw_files, collapse = ", ")),
  paste0("Selected model: G=", G, " ", selected_row$model),
  paste0("Analysis N: ", nrow(complete)),
  capture.output(sessionInfo())
)
session_lines <- sub("[[:space:]]+$", "", session_lines)
writeLines(session_lines, file.path(results_dir, "session_info.txt"), useBytes = TRUE)

selected_profile_text <- paste(
  apply(profile_means[profile_means$profile == selected_row$G[1] * 0 + 1, c("indicator_label", "mean")], 1,
        function(r) paste0(r[[1]], "=", format(round(as.numeric(r[[2]]), 2), nsmall = 2))),
  collapse = "; "
)
report <- c(
  "# NHANES 2017–2018 minimal exploratory LPA",
  "",
  paste0("Run time: ", format(Sys.time(), tz = "Asia/Shanghai")),
  paste0("Analysis N: ", nrow(complete), "; random seed: ", seed, "."),
  "",
  "## Skill and analysis specification",
  "",
  "This run followed `advanced-stats/latent-profile-analysis/SKILL.md`, `references/model-selection.md`, and `references/datasets.md`. The three pre-specified continuous indicators were BMI (BMXBMI), waist circumference (BMXWAIST), and the mean of available BPXSY1–BPXSY4 systolic readings (SBP_MEAN).",
  "",
  paste0("The local raw directory contained: ", paste(raw_files, collapse = ", "), ". Only DEMO_J.XPT, BMX_J.XPT, and BPX_J.XPT were needed for these three indicators; the other local files were not used."),
  "",
  "## Sample selection and missingness",
  "",
  "Files were merged by SEQN. Participants were restricted to MEC-examined adults (RIDSTATR == 2 and RIDAGEYR >= 20). Ordinary `mclust` requires observed indicators, so complete cases on all three indicators were analyzed; no imputation was performed.",
  "",
  format_md(flow, 0),
  "",
  format_md(missingness, 2),
  "",
  "## Standardization and model selection",
  "",
  "The three LPA indicators were standardized using the complete-case mean and SD. The derived file also keeps HbA1c, total cholesterol, HDL cholesterol, MEC weight (WTMEC2YR), PSU (SDMVPSU), and strata (SDMVSTRA). Candidate models were G=1–6 with `EEI`, `VVI`, `EEE`, and `VVV` covariance structures. `mclust` BIC/AIC/SABIC/ICL were calculated with the larger BIC/ICL values indicating better relative fit.",
  "",
  "For a non-singleton candidate to be considered eligible, the minimum class proportion had to be at least 5%, mean maximum posterior probability at least 0.80, and the proportion with maximum posterior below 0.70 no more than 20%. The selected model was the eligible candidate with the largest BIC; ICL and classification diagnostics are retained for joint interpretation.",
  "",
  paste0("Selected model: G=", G, " ", selected_row$model,
         if (fallback) ". No candidate met all guardrails, so the best available G>=2 model by BIC was used." else "."),
  "",
  format_md(model_selection[, c("G", "model", "status", "BIC", "SABIC", "ICL", "min_class_n",
                                "min_class_prop", "avg_max_posterior", "uncertain_lt_0_70",
                                "relative_entropy", "quality_ok", "selected")], 3),
  "",
  "## Classification quality and key results",
  "",
  format_md(class_sizes, 3),
  "",
  format_md(average_posterior, 3),
  "",
  paste0("Overall mean maximum posterior probability was ", round(mean(max_posterior), 3),
         "; ", sum(max_posterior < 0.70), " of ", nrow(complete), " participants (",
         round(100 * mean(max_posterior < 0.70), 1),
         "%) had maximum posterior probability below 0.70 and were retained."),
  "",
  "Original-scale hard-class profile means:",
  "",
  format_md(profile_means[, c("profile", "label", "indicator_label", "unit", "mean", "n_hard_class")], 3),
  "",
  paste0("The accompanying figure plots standardized profile means. For orientation, Profile 1 has: ", selected_profile_text, "."),
  "",
  "## External validation and survey-weight sensitivity",
  "",
  "HbA1c, total cholesterol, and HDL cholesterol were not used to define the LPA profiles. Their hard-class summaries provide exploratory external validation; weighted means and weighted class proportions are descriptive sensitivity summaries only, because ordinary `mclust` did not incorporate the NHANES complex survey design.",
  "",
  format_md(external_validation[, c("profile", "label", "indicator_label", "unit", "n_observed", "mean", "lower_95", "upper_95", "weighted_mean")], 3),
  "",
  format_md(weighted_profile_sizes, 3),
  "",
  "## Bootstrap stability",
  "",
  paste0("The final model was refit on ", bootstrap_reps, " bootstrap samples. ", bootstrap_successful_reps, " replicates produced a complete matched solution. Profile labels were aligned to the original solution by minimizing squared distances between standardized profile means."),
  "",
  format_md(bootstrap_summary, 3),
  "",
  "## Limitations",
  "",
  "- Complete-case analysis can change the target population and may be biased if missingness is informative.",
  "- Ordinary `mclust::Mclust()` does not use NHANES WTMEC2YR, SDMVPSU, or SDMVSTRA. Weighted summaries are sensitivity descriptions after hard classification, not a complex-survey LPA or nationally representative latent-class estimate.",
  "- Gaussian mixtures are sensitive to skewness, outliers, covariance restrictions, initialization, and local solutions. The candidate comparison is not a substitute for replication or substantive validation.",
  "- The three indicators define the profiles and should not be reused as independent external validation variables. Downstream analyses should account for classification uncertainty.",
  "- The data are cross-sectional; profiles are descriptive and do not establish causality or clinical subtypes.",
  "",
  "## Output files",
  "",
  "The script is `analysis/agent_lpa_analysis.R`. Outputs include `data/derived/analysis_data.csv`, `results/model_selection.csv`, `results/class_sizes.csv`, `results/average_posterior.csv`, `results/external_validation.csv`, `results/weighted_profile_sizes.csv`, `results/bootstrap_stability.csv`, `results/bootstrap_summary.csv`, `results/analysis_report.md`, `results/session_info.txt`, and the professional analysis figures in `figures/`."
)
writeLines(report, file.path(results_dir, "analysis_report.md"), useBytes = TRUE)

cat("Completed: N=", nrow(complete), "; selected G=", G, " ", selected_row$model,
    "; mean max posterior=", round(mean(max_posterior), 3), "\n", sep = "")
