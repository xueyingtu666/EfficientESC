# EfficientESC Monte Carlo result summaries --------------------------------
#
# This file consumes replication-level output from R/run_simulation.R. It
# never reads unit-level data and never alters the mathematical specification.

.result_required_columns <- c(
  "scenario_id", "replication_id", "method", "status", "n_obs", "tau_truth",
  "tau_hat", "estimated_se", "covered", "interval_length", "A_selected",
  "p0", "p1", "plan_p0_A1", "plan_p1_A1",
  "plan_p0_A12", "plan_p1_A12", "plan_p0_A123", "plan_p1_A123",
  "oracle_A", "oracle_p0", "oracle_p1",
  "finite_budget_criterion", "finite_budget_criterion_gap",
  "asymptotic_variance_reference", "asymptotic_variance_gap",
  "integer_normalized_variance", "selected_oracle_A"
)

.method_order <- c(
  "fixed_A1_adaptive", "fixed_A12_adaptive", "fixed_A123_adaptive",
  "fixed_A1_balanced", "fixed_A12_balanced", "fixed_A123_balanced",
  "Regret-optimal", "learned_EfficientESC", "Oracle"
)

.method_labels <- c(
  fixed_A1_adaptive = "Fixed A={1}, adaptive",
  fixed_A12_adaptive = "Fixed A={1,2}, adaptive",
  fixed_A123_adaptive = "Fixed A={1,2,3}, adaptive",
  fixed_A1_balanced = "Fixed A={1}, balanced",
  fixed_A12_balanced = "Fixed A={1,2}, balanced",
  fixed_A123_balanced = "Fixed A={1,2,3}, balanced",
  "Regret-optimal" = "Regret-optimal",
  learned_EfficientESC = "EfficientESC",
  Oracle = "Oracle"
)

# The three main methods (Regret-optimal, EfficientESC, Oracle) share one
# visual class: solid lines and filled-circle markers at equal width/size.
.method_colors <- stats::setNames(
  c("#F7A6AC", "#9B8AC4", "#EEC78A", "#EEE9A2",
    "#CBE4B1", "#B3DDCB", "#4E9B8F", "#F7B2C7", "#B8E5FA"),
  .method_order
)

.method_lty <- stats::setNames(
  c(5, 5, 5, 2, 2, 2, 1, 1, 1),
  .method_order
)

.method_pch <- stats::setNames(
  c(17L, 17L, 17L, 15L, 15L, 15L, 16L, 16L, 16L),
  .method_order
)

.core_methods <- c("Regret-optimal", "learned_EfficientESC", "Oracle")

validate_replication_results <- function(raw) {
  if (!is.data.frame(raw)) stop("`raw` must be a data frame.", call. = FALSE)
  missing <- setdiff(.result_required_columns, names(raw))
  if (length(missing)) {
    stop("Raw results are missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!nrow(raw)) stop("Raw results contain no rows.", call. = FALSE)
  key <- paste(raw$scenario_id, raw$replication_id, raw$method, sep = "::")
  if (anyDuplicated(key)) stop("Raw results contain duplicate replication-method rows.", call. = FALSE)
  if (anyNA(raw$scenario_id) || anyNA(raw$replication_id) || anyNA(raw$method)) {
    stop("Raw result keys must be nonmissing.", call. = FALSE)
  }
  invisible(raw)
}

read_replication_results <- function(path) {
  if (!file.exists(path)) stop("Raw result file not found: ", path, call. = FALSE)
  extension <- tolower(tools::file_ext(path))
  raw <- switch(
    extension,
    rds = readRDS(path),
    csv = utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    stop("Raw results must be an .rds or .csv file.", call. = FALSE)
  )
  validate_replication_results(raw)
  raw
}

.successful_results <- function(raw) {
  validate_replication_results(raw)
  ok <- raw$status == "ok"
  if (!any(ok)) stop("No successful replication-method rows are available.", call. = FALSE)
  raw[ok, , drop = FALSE]
}

.ordered_methods <- function(method) {
  factor(method, levels = c(.method_order, setdiff(sort(unique(method)), .method_order)))
}

summarize_inference <- function(raw) {
  dat <- .successful_results(raw)
  groups <- split(dat, interaction(dat$scenario_id, dat$method, drop = TRUE))
  rows <- lapply(groups, function(x) {
    error <- x$tau_hat - x$tau_truth
    data.frame(
      scenario_id = x$scenario_id[1L],
      method = x$method[1L],
      n_obs = unique(x$n_obs),
      n_rep = nrow(x),
      mean_estimate = mean(x$tau_hat),
      bias = mean(error),
      empirical_variance = if (nrow(x) > 1L) stats::var(x$tau_hat) else NA_real_,
      empirical_sd = if (nrow(x) > 1L) stats::sd(x$tau_hat) else NA_real_,
      mse = mean(error^2),
      average_estimated_se = mean(x$estimated_se),
      coverage = mean(as.numeric(x$covered)),
      average_interval_length = mean(x$interval_length),
      average_asymptotic_variance_gap = if (all(is.na(x$asymptotic_variance_gap))) {
        NA_real_
      } else {
        mean(x$asymptotic_variance_gap, na.rm = TRUE)
      },
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$.method_order <- .ordered_methods(out$method)
  out <- out[order(out$scenario_id, out$.method_order), setdiff(names(out), ".method_order")]
  rownames(out) <- NULL
  out
}

# Monte Carlo normalized variance used in the paper figure. This is exactly
# n * Var(tau_hat), not a plug-in estimate of the design criterion.
summarize_normalized_variance <- function(raw) {
  dat <- .successful_results(raw)
  groups <- split(dat, interaction(dat$scenario_id, dat$method, drop = TRUE))
  rows <- lapply(groups, function(x) {
    n_values <- unique(x$n_obs)
    if (length(n_values) != 1L) stop("Each scenario must have one n_obs value.")
    r <- nrow(x)
    variance <- if (r > 1L) stats::var(x$tau_hat) else NA_real_
    central_fourth <- if (r > 1L) mean((x$tau_hat - mean(x$tau_hat))^4) else NA_real_
    variance_of_variance <- if (r > 1L) {
      max(0, (central_fourth - ((r - 3) / (r - 1)) * variance^2) / r)
    } else {
      NA_real_
    }
    normalized <- n_values * variance
    mc_se <- n_values * sqrt(variance_of_variance)
    data.frame(
      scenario_id = x$scenario_id[1L],
      method = x$method[1L],
      n_obs = n_values,
      n_rep = r,
      monte_carlo_variance = variance,
      normalized_variance = normalized,
      mc_se = mc_se,
      mc_lower = pmax(0, normalized - stats::qnorm(0.975) * mc_se),
      mc_upper = normalized + stats::qnorm(0.975) * mc_se,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$.method_order <- .ordered_methods(out$method)
  out <- out[order(out$.method_order, out$n_obs), setdiff(names(out), ".method_order")]
  rownames(out) <- NULL
  out
}

summarize_finite_budget_reference <- function(raw) {
  dat <- .successful_results(raw)
  dat <- dat[dat$method == "learned_EfficientESC", , drop = FALSE]
  if (!nrow(dat)) stop("EfficientESC rows are required for the finite-budget reference.")
  groups <- split(dat, dat$scenario_id)
  rows <- lapply(groups, function(x) {
    reference <- x$finite_budget_criterion - x$finite_budget_criterion_gap
    reference <- reference[is.finite(reference)]
    if (!length(reference) || diff(range(reference)) > 1e-10) {
      stop("Finite-budget reference is not uniquely recorded within a scenario.")
    }
    data.frame(
      scenario_id = x$scenario_id[1L],
      n_obs = unique(x$n_obs),
      finite_budget_reference = reference[1L],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$n_obs), , drop = FALSE]
  rownames(out) <- NULL
  out
}

summarize_reference_attainment <- function(
    normalized_variance,
    finite_budget_reference,
    relative_tolerance = 0.05) {
  learned <- normalized_variance[
    normalized_variance$method == "learned_EfficientESC", , drop = FALSE
  ]
  out <- merge(
    learned, finite_budget_reference,
    by = c("scenario_id", "n_obs"), sort = FALSE
  )
  out <- out[order(out$n_obs), , drop = FALSE]
  out$relative_reference_deviation <- abs(
    out$normalized_variance - out$finite_budget_reference
  ) / out$finite_budget_reference
  out$reference_covered_by_mc_interval <-
    out$mc_lower <= out$finite_budget_reference &
      out$finite_budget_reference <= out$mc_upper
  out$within_relative_tolerance <-
    out$relative_reference_deviation <= relative_tolerance
  eligible <- out$within_relative_tolerance & out$reference_covered_by_mc_interval
  out$starts_two_consecutive_attainment <- eligible & c(eligible[-1L], FALSE)
  first <- which(out$starts_two_consecutive_attainment)[1L]
  out$first_confirmed_attainment_n <- if (is.na(first)) NA_integer_ else out$n_obs[first]
  out$relative_tolerance <- relative_tolerance
  out
}

assignment_rule_diagnostics <- function(raw) {
  dat <- .successful_results(raw)
  learned <- dat[dat$method == "learned_EfficientESC", c(
    "scenario_id", "replication_id", "n_obs", "A_selected", "p0", "p1",
    "plan_p0_A1", "plan_p1_A1", "plan_p0_A12", "plan_p1_A12",
    "plan_p0_A123", "plan_p1_A123", "oracle_A", "oracle_p0", "oracle_p1",
    "asymptotic_variance_gap", "selected_oracle_A"
  ), drop = FALSE]
  names(learned)[names(learned) == "p0"] <- "selected_p0"
  names(learned)[names(learned) == "p1"] <- "selected_p1"
  if (!nrow(learned)) stop("Learned method rows are required.", call. = FALSE)
  if (anyNA(learned[, c("oracle_A", "oracle_p0", "oracle_p1")])) {
    stop("Every EfficientESC row must record the fixed oracle.", call. = FALSE)
  }
  candidate_index <- match(learned$oracle_A, c("{1}", "{1,2}", "{1,2,3}"))
  if (anyNA(candidate_index)) stop("Unknown fixed-oracle outcome set.", call. = FALSE)
  p0_columns <- c("plan_p0_A1", "plan_p0_A12", "plan_p0_A123")
  p1_columns <- c("plan_p1_A1", "plan_p1_A12", "plan_p1_A123")
  learned$p0 <- vapply(seq_len(nrow(learned)), function(i) {
    learned[[p0_columns[candidate_index[i]]]][i]
  }, numeric(1L))
  learned$p1 <- vapply(seq_len(nrow(learned)), function(i) {
    learned[[p1_columns[candidate_index[i]]]][i]
  }, numeric(1L))
  joined <- learned
  joined$recovered_A <- joined$A_selected == joined$oracle_A
  joined$error_p0 <- joined$p0 - joined$oracle_p0
  joined$error_p1 <- joined$p1 - joined$oracle_p1
  joined$absolute_error_p0 <- abs(joined$error_p0)
  joined$absolute_error_p1 <- abs(joined$error_p1)
  joined$assignment_rmse <- sqrt((joined$error_p0^2 + joined$error_p1^2) / 2)
  joined
}

summarize_design_selection <- function(raw) {
  diagnostics <- assignment_rule_diagnostics(raw)
  groups <- split(diagnostics, diagnostics$scenario_id)
  rows <- lapply(groups, function(x) {
    recovered <- x$recovered_A
    conditional_rmse <- if (any(recovered)) {
      sqrt(mean(c(x$error_p0[recovered]^2, x$error_p1[recovered]^2)))
    } else {
      NA_real_
    }
    data.frame(
      scenario_id = x$scenario_id[1L],
      n_obs = unique(x$n_obs),
      n_rep = nrow(x),
      oracle_A = x$oracle_A[1L],
      design_recovery_probability = mean(recovered),
      mean_absolute_error_p0 = mean(x$absolute_error_p0),
      mean_absolute_error_p1 = mean(x$absolute_error_p1),
      assignment_rule_rmse = sqrt(mean(c(x$error_p0^2, x$error_p1^2))),
      assignment_rule_rmse_given_A_recovered = conditional_rmse,
      mean_asymptotic_variance_gap = mean(x$asymptotic_variance_gap),
      median_asymptotic_variance_gap = stats::median(x$asymptotic_variance_gap),
      p90_asymptotic_variance_gap = unname(stats::quantile(
        x$asymptotic_variance_gap, 0.90
      )),
      max_asymptotic_variance_gap = max(x$asymptotic_variance_gap),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

summarize_selection_probabilities <- function(raw) {
  diagnostics <- assignment_rule_diagnostics(raw)
  count <- stats::aggregate(
    replication_id ~ scenario_id + A_selected,
    data = diagnostics,
    FUN = length
  )
  names(count)[names(count) == "replication_id"] <- "selection_count"
  candidates <- c("{1}", "{1,2}", "{1,2,3}")
  complete <- expand.grid(
    scenario_id = unique(diagnostics$scenario_id),
    A_selected = candidates,
    stringsAsFactors = FALSE
  )
  out <- merge(complete, count, by = c("scenario_id", "A_selected"), all.x = TRUE)
  out$selection_count[is.na(out$selection_count)] <- 0L
  totals <- stats::aggregate(
    replication_id ~ scenario_id, data = diagnostics, FUN = length
  )
  names(totals)[2L] <- "n_rep"
  out <- merge(out, totals, by = "scenario_id", sort = TRUE)
  out$selection_probability <- out$selection_count / out$n_rep
  out$.candidate_order <- match(out$A_selected, candidates)
  out <- out[order(out$scenario_id, out$.candidate_order), setdiff(names(out), ".candidate_order")]
  rownames(out) <- NULL
  out
}

summarize_planning_diagnostics <- function(raw) {
  required <- c(
    "scenario_id", "replication_id", "status", "n_obs", "B", "n_pilot",
    "K_plan", "A_selected", "recovered_A", "selected_p0", "selected_p1",
    "oracle_p0", "oracle_p1",
    "plan_finite_budget_criterion_A1",
    "plan_finite_budget_criterion_A12",
    "plan_finite_budget_criterion_A123",
    "asymptotic_variance_gap"
  )
  if (!is.data.frame(raw) || length(setdiff(required, names(raw)))) {
    stop("Planning diagnostics are missing required columns.", call. = FALSE)
  }
  dat <- raw[raw$status == "ok", , drop = FALSE]
  if (!nrow(dat)) stop("No successful planning diagnostics are available.", call. = FALSE)
  groups <- split(dat, interaction(dat$scenario_id, drop = TRUE))
  rows <- lapply(groups, function(x) {
    d12 <- x$plan_finite_budget_criterion_A1 -
      x$plan_finite_budget_criterion_A12
    d312 <- x$plan_finite_budget_criterion_A123 -
      x$plan_finite_budget_criterion_A12
    selected <- factor(
      x$A_selected, levels = c("{1}", "{1,2}", "{1,2,3}")
    )
    probabilities <- prop.table(table(selected))
    recovery <- mean(as.logical(x$recovered_A))
    data.frame(
      scenario_id = x$scenario_id[1L],
      n_obs = unique(x$n_obs),
      B = unique(x$B),
      n_pilot = unique(x$n_pilot),
      K_plan = unique(x$K_plan),
      n_rep = nrow(x),
      design_recovery_probability = recovery,
      design_recovery_mc_se = sqrt(recovery * (1 - recovery) / nrow(x)),
      assignment_rule_rmse = sqrt(mean(c(
        (x$selected_p0 - x$oracle_p0)^2,
        (x$selected_p1 - x$oracle_p1)^2
      ))),
      mean_plan_difference_A1_A12 = mean(d12),
      sd_plan_difference_A1_A12 = stats::sd(d12),
      mean_plan_difference_A123_A12 = mean(d312),
      sd_plan_difference_A123_A12 = stats::sd(d312),
      selection_probability_A1 = unname(probabilities["{1}"]),
      selection_probability_A12 = unname(probabilities["{1,2}"]),
      selection_probability_A123 = unname(probabilities["{1,2,3}"]),
      mean_asymptotic_variance_gap = mean(x$asymptotic_variance_gap),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$K_plan, out$n_obs), , drop = FALSE]
  rownames(out) <- NULL
  out
}

make_design_recovery_results <- function(
    raw_path,
    prefix = "design_recovery",
    summary_dir = file.path("results", "summary"),
    figures_dir = "figures") {
  if (!file.exists(raw_path)) stop("Planning raw file not found: ", raw_path, call. = FALSE)
  extension <- tolower(tools::file_ext(raw_path))
  raw <- switch(
    extension,
    rds = readRDS(raw_path),
    csv = utils::read.csv(raw_path, stringsAsFactors = FALSE, check.names = FALSE),
    stop("Planning raw results must be an .rds or .csv file.", call. = FALSE)
  )
  summary <- summarize_planning_diagnostics(raw)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- list(
    summary_csv = file.path(summary_dir, paste0(prefix, "_planning_summary.csv")),
    figure = file.path(figures_dir, paste0(prefix, "_design_convergence.pdf")),
    session_info = file.path(summary_dir, paste0(prefix, "_session_info.txt"))
  )
  utils::write.csv(summary, paths$summary_csv, row.names = FALSE, na = "")
  write_design_convergence_figure(summary, paths$figure)
  write_session_information(paths$session_info)
  list(summary = summary, paths = paths)
}

make_planning_results <- make_design_recovery_results

.format_markdown_value <- function(x, digits) {
  if (is.numeric(x)) {
    ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "f"))
  } else if (is.logical(x)) {
    ifelse(is.na(x), "NA", ifelse(x, "TRUE", "FALSE"))
  } else {
    as.character(x)
  }
}

write_markdown_table <- function(data, path, digits = 4L, title = NULL) {
  if (!is.data.frame(data) || !ncol(data)) stop("`data` must be a nonempty data frame.")
  formatted <- as.data.frame(
    lapply(data, .format_markdown_value, digits = digits),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  lines <- c(
    if (!is.null(title)) c(paste0("# ", title), "") else character(),
    paste0("| ", paste(names(formatted), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(formatted)), collapse = " | "), " |"),
    apply(formatted, 1L, function(x) paste0("| ", paste(x, collapse = " | "), " |"))
  )
  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}

.expanded_range <- function(x, fraction = 0.04) {
  limits <- range(x, finite = TRUE)
  if (!all(is.finite(limits))) stop("Plot values must contain finite observations.")
  if (diff(limits) == 0) {
    width <- max(abs(limits[1L]) * fraction, 1)
    limits + c(-width, width)
  } else {
    limits + c(-1, 1) * diff(limits) * fraction
  }
}

.linear_n_positions <- function(n) {
  if (!is.numeric(n) || anyNA(n) || any(!is.finite(n)) || any(n <= 0)) {
    stop("Observational sample sizes must be positive finite numbers.", call. = FALSE)
  }
  n
}

.n_axis_ticks <- function(n) {
  n <- .linear_n_positions(n)
  lower <- max(1000, ceiling(min(n) / 1000) * 1000)
  upper <- floor(max(n) / 1000) * 1000
  if (lower <= upper) {
    return(seq(lower, upper, by = 1000))
  }
  pretty(range(n), n = 8L)
}

write_normalized_variance_figure <- function(
    normalized_variance,
    path,
    finite_budget_reference = NULL,
    asymptotic_reference = NULL) {
  required <- c(
    "method", "n_obs", "normalized_variance"
  )
  if (length(setdiff(required, names(normalized_variance)))) {
    stop("Normalized-variance table is missing plotting columns.")
  }
  present <- .method_order[.method_order %in% unique(normalized_variance$method)]
  if (!length(present)) stop("No recognized comparison methods are available.")
  x <- sort(unique(normalized_variance$n_obs))
  x_plot <- .linear_n_positions(x)
  x_ticks <- .n_axis_ticks(x)
  y <- c(
    normalized_variance$normalized_variance,
    if (!is.null(finite_budget_reference)) {
      finite_budget_reference$finite_budget_reference
    } else numeric(),
    asymptotic_reference
  )
  y_limits <- .expanded_range(y)
  grDevices::cairo_pdf(
    path, width = 1500 / 140, height = 900 / 140,
    family = "sans"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(1, 2), nrow = 2L), heights = c(1.4, 5.6))
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  line_width <- ifelse(present %in% .core_methods, 2.6, 2.0)
  point_size <- ifelse(present %in% .core_methods, 1.0, 0.8)
  reference_labels <- c(
    if (!is.null(finite_budget_reference)) "Finite-sample criterion" else character(),
    if (length(asymptotic_reference) == 1L && is.finite(asymptotic_reference))
      "Asymptotic criterion" else character()
  )
  reference_colors <- c(
    if (!is.null(finite_budget_reference)) "#5F6B78" else character(),
    if (length(asymptotic_reference) == 1L && is.finite(asymptotic_reference))
      "#20262E" else character()
  )
  reference_lty <- c(
    if (!is.null(finite_budget_reference)) 6 else numeric(),
    if (length(asymptotic_reference) == 1L && is.finite(asymptotic_reference))
      3 else numeric()
  )
  # legend() fills entries column-wise, so with ncol = 4 the nine methods in
  # .method_order occupy columns 1-3 (adaptive, balanced, then
  # Regret-optimal/EfficientESC/Oracle) and the two criteria land in column 4.
  graphics::legend(
    "center", legend = c(unname(.method_labels[present]), reference_labels),
    col = c(.method_colors[present], reference_colors),
    lty = c(.method_lty[present], reference_lty),
    lwd = c(line_width, rep(2.2, length(reference_labels))),
    pch = c(.method_pch[present], rep(NA_integer_, length(reference_labels))),
    pt.cex = c(point_size, rep(1, length(reference_labels))),
    ncol = 4, cex = 1.05, bty = "n", x.intersp = 0.7, y.intersp = 1.05
  )
  graphics::par(mar = c(4.6, 4.8, 0.5, 1), las = 1,
                cex.axis = 1.1, cex.lab = 1.25, mgp = c(2.8, 0.8, 0))
  graphics::plot(
    NA_real_, NA_real_, xlim = .expanded_range(x_plot), ylim = y_limits,
    xlab = "Observational sample size (n)",
    ylab = expression(n %.% Var(hat(tau))),
    xaxt = "n", bty = "l"
  )
  graphics::axis(
    1, at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE),
    cex.axis = 1.1, gap.axis = -1
  )
  graphics::abline(h = graphics::axTicks(2), col = "#E6E6E6", lwd = 0.8)
  if (!is.null(finite_budget_reference)) {
    finite_budget_reference <- finite_budget_reference[
      order(finite_budget_reference$n_obs), , drop = FALSE
    ]
    graphics::lines(
      finite_budget_reference$n_obs,
      finite_budget_reference$finite_budget_reference,
      lty = 6, lwd = 2.2, col = "#5F6B78"
    )
  }
  if (length(asymptotic_reference) == 1L && is.finite(asymptotic_reference)) {
    graphics::abline(h = asymptotic_reference, lty = 3, lwd = 2.2, col = "#20262E")
  }
  for (method in present) {
    values <- normalized_variance[normalized_variance$method == method, ]
    values <- values[order(values$n_obs), ]
    values_x <- .linear_n_positions(values$n_obs)
    is_core <- method %in% .core_methods
    graphics::lines(
      values_x, values$normalized_variance,
      type = "o", pch = .method_pch[method],
      lty = .method_lty[method],
      lwd = if (is_core) 2.6 else 2.0,
      cex = if (is_core) 1.0 else 0.8,
      col = .method_colors[method]
    )
  }
  invisible(path)
}

write_design_convergence_figure <- function(design, path) {
  required <- c("n_obs", "design_recovery_probability", "assignment_rule_rmse")
  if (length(setdiff(required, names(design)))) {
    stop("Design summary is missing convergence plotting columns.")
  }
  design <- design[order(design$n_obs), ]
  x <- design$n_obs
  x_plot <- x
  x_range <- range(x)
  x_span <- diff(x_range)
  if (!is.finite(x_span) || x_span <= 0) x_span <- max(1, abs(x_range[1L]))
  x_limits <- x_range + c(-0.025, 0.025) * x_span
  x_ticks <- .n_axis_ticks(x)
  if (!isTRUE(l10n_info()[["UTF-8"]])) {
    old_ctype <- Sys.getlocale("LC_CTYPE")
    utf8_ctype <- if (.Platform$OS.type == "windows") ".UTF-8" else "C.UTF-8"
    new_ctype <- suppressWarnings(Sys.setlocale("LC_CTYPE", utf8_ctype))
    if (is.na(new_ctype) || !nzchar(new_ctype)) {
      stop("A UTF-8 LC_CTYPE locale is required to render the varrho label.")
    }
    on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_ctype)), add = TRUE)
  }
  grDevices::cairo_pdf(
    path, width = 1500 / 140, height = 700 / 140,
    family = "sans"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(1, 2), mar = c(5, 5, 2, 1), las = 1)
  graphics::plot(
    x_plot, design$design_recovery_probability,
    type = "o", pch = 16, lwd = 3.0, col = "#000000",
    xlim = x_limits, xaxt = "n", bty = "l",
    xlab = "Observational sample size (n)",
    ylab = expression(P(hat(A) == A^"*")),
    main = "(a) Outcome-set recovery"
  )
  graphics::axis(1, at = x, labels = FALSE, tcl = -0.2)
  graphics::axis(
    1, at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE),
    cex.axis = 0.65, gap.axis = -1
  )
  graphics::abline(h = 1, lty = 2, col = "#B8E5FA")
  graphics::plot(
    x_plot, design$assignment_rule_rmse,
    type = "o", pch = 16, lwd = 3.0, col = "#000000",
    xlim = x_limits, xaxt = "n", bty = "l",
    xlab = "Observational sample size (n)",
    ylab = expression(RMSE(hat("\u03F1")[hat(A)], "\u03F1"[A^"*"]^"*")),
    main = "(b) Assignment-rule recovery"
  )
  graphics::axis(1, at = x, labels = FALSE, tcl = -0.2)
  graphics::axis(
    1, at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE),
    cex.axis = 0.65, gap.axis = -1
  )
  invisible(path)
}

write_session_information <- function(path, packages = c(
    "stats", "utils", "graphics", "grDevices", "parallel")) {
  versions <- vapply(
    packages,
    function(package) as.character(utils::packageVersion(package)),
    character(1)
  )
  lines <- c(
    "EfficientESC simulation result-generation session",
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    "",
    "Package versions:",
    paste0(names(versions), ": ", versions),
    "",
    "sessionInfo():",
    capture.output(utils::sessionInfo())
  )
  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}

make_variance_results <- function(
    raw_path,
    prefix = "variance_K5_1000",
    summary_dir = file.path("results", "summary"),
    figures_dir = "figures",
    relative_tolerance = 0.05) {
  if (!exists("population_truth", mode = "function")) {
    stop("Source R/dgp.R before calling make_variance_results().", call. = FALSE)
  }
  raw <- read_replication_results(raw_path)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  inference <- summarize_inference(raw)
  normalized <- summarize_normalized_variance(raw)
  finite_reference <- summarize_finite_budget_reference(raw)
  attainment <- summarize_reference_attainment(
    normalized, finite_reference, relative_tolerance = relative_tolerance
  )
  asymptotic_reference <- as.numeric(
    population_truth()$oracle_design$asymptotic_variance
  )
  paths <- list(
    inference_csv = file.path(summary_dir, paste0(prefix, "_inference_summary.csv")),
    normalized_variance_csv = file.path(summary_dir, paste0(prefix, "_normalized_variance.csv")),
    finite_budget_reference_csv = file.path(
      summary_dir, paste0(prefix, "_finite_budget_reference.csv")
    ),
    reference_attainment_csv = file.path(
      summary_dir, paste0(prefix, "_reference_attainment.csv")
    ),
    figure = file.path(figures_dir, paste0(prefix, "_normalized_variance.pdf")),
    session_info = file.path(summary_dir, paste0(prefix, "_session_info.txt"))
  )
  utils::write.csv(inference, paths$inference_csv, row.names = FALSE, na = "")
  utils::write.csv(normalized, paths$normalized_variance_csv, row.names = FALSE, na = "")
  utils::write.csv(
    finite_reference, paths$finite_budget_reference_csv,
    row.names = FALSE, na = ""
  )
  utils::write.csv(
    attainment, paths$reference_attainment_csv,
    row.names = FALSE, na = ""
  )
  write_normalized_variance_figure(
    normalized, paths$figure, finite_reference, asymptotic_reference
  )
  write_session_information(paths$session_info)
  list(
    inference = inference,
    normalized_variance = normalized,
    finite_budget_reference = finite_reference,
    reference_attainment = attainment,
    asymptotic_reference = asymptotic_reference,
    paths = paths
  )
}

make_results <- function(
    raw_path,
    prefix = sub(
      "_replications$", "",
      tools::file_path_sans_ext(basename(raw_path))
    ),
    summary_dir = file.path("results", "summary"),
    figures_dir = "figures") {
  if (!grepl("^[A-Za-z0-9_.-]+$", prefix)) stop("Invalid output prefix.", call. = FALSE)
  raw <- read_replication_results(raw_path)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

  inference <- summarize_inference(raw)
  normalized_variance <- summarize_normalized_variance(raw)
  assignment <- assignment_rule_diagnostics(raw)
  design <- summarize_design_selection(raw)
  selection <- summarize_selection_probabilities(raw)
  paths <- list(
    inference_csv = file.path(summary_dir, paste0(prefix, "_inference_summary.csv")),
    inference_md = file.path(summary_dir, paste0(prefix, "_inference_summary.md")),
    normalized_variance_csv = file.path(
      summary_dir, paste0(prefix, "_normalized_variance.csv")
    ),
    design_csv = file.path(summary_dir, paste0(prefix, "_design_summary.csv")),
    selection_csv = file.path(summary_dir, paste0(prefix, "_selection_probabilities.csv")),
    assignment_csv = file.path(summary_dir, paste0(prefix, "_assignment_diagnostics.csv")),
    session_info = file.path(summary_dir, paste0(prefix, "_session_info.txt")),
    normalized_variance_figure = file.path(
      figures_dir, paste0(prefix, "_normalized_variance.pdf")
    ),
    design_convergence_figure = file.path(
      figures_dir, paste0(prefix, "_design_convergence.pdf")
    )
  )
  utils::write.csv(inference, paths$inference_csv, row.names = FALSE, na = "")
  write_markdown_table(inference, paths$inference_md, title = paste(prefix, "inference summary"))
  utils::write.csv(
    normalized_variance, paths$normalized_variance_csv, row.names = FALSE, na = ""
  )
  utils::write.csv(design, paths$design_csv, row.names = FALSE, na = "")
  utils::write.csv(selection, paths$selection_csv, row.names = FALSE, na = "")
  utils::write.csv(assignment, paths$assignment_csv, row.names = FALSE, na = "")
  write_session_information(paths$session_info)
  write_normalized_variance_figure(
    normalized_variance, paths$normalized_variance_figure
  )
  write_design_convergence_figure(design, paths$design_convergence_figure)

  structure(
    list(
      inference = inference,
      normalized_variance = normalized_variance,
      design = design,
      selection = selection,
      assignment = assignment,
      paths = paths,
      raw_md5 = unname(tools::md5sum(raw_path)),
      raw_warnings = unique(raw$warning_messages[nzchar(raw$warning_messages)]),
      raw_errors = unique(raw$error_message[nzchar(raw$error_message)])
    ),
    class = "efficientesc_results"
  )
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) < 1L) {
    stop(
      paste(
        "Usage: Rscript --vanilla R/make_results.R",
        "<raw-results.rds> [output-prefix]"
      ),
      call. = FALSE
    )
  }
  raw_path <- arguments[1L]
  prefix <- if (length(arguments) >= 2L) arguments[2L] else
    sub("_replications$", "", tools::file_path_sans_ext(basename(raw_path)))
  result <- make_results(raw_path = raw_path, prefix = prefix)
  cat("Generated EfficientESC summaries from:", raw_path, "\n")
  cat(paste(unlist(result$paths, use.names = FALSE), collapse = "\n"), "\n")
}
