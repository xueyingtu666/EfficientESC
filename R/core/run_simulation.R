# EfficientESC Monte Carlo orchestration -----------------------------------
#
# This file contains only simulation orchestration. Mathematical estimators
# live in R/efficientesc.R and the structural DGP lives in R/dgp.R.

.required_simulation_functions <- c(
  "efficientesc_dgp_parameters", "generate_observational_sample",
  "generate_pilot_sample", "generate_final_sample", "measurement_cost",
  "generate_final_crn_pool", "realize_final_sample_from_crn_pool",
  "simulation_budget_allocation", "finite_budget_truth",
  "integer_normalized_variance_truth",
  "population_truth", "select_learned_design",
  "estimate_final_efficientesc", "estimate_oracle_design_efficientesc",
  "estimate_naive_observational", "oracle_population_design",
  "regret_optimal_design", "regret_optimal_estimate",
  "outcome_set_label"
)

assert_simulation_dependencies <- function() {
  missing <- .required_simulation_functions[
    !vapply(.required_simulation_functions, exists, logical(1), mode = "function")
  ]
  if (length(missing)) {
    stop(
      "Source R/dgp.R and R/efficientesc.R before R/run_simulation.R. Missing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

make_scenario_grid <- function(
    B = 1000,
    K_plan = 2L,
    L_final = 2L,
    alpha = 0.05,
    params = efficientesc_dgp_parameters()) {
  grid <- expand.grid(
    B = as.numeric(B),
    K_plan = as.integer(K_plan),
    L_final = as.integer(L_final),
    alpha = as.numeric(alpha),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  allocations <- lapply(grid$B, simulation_budget_allocation, params = params)
  grid$n_obs <- vapply(allocations, `[[`, integer(1), "n_obs")
  grid$effective_pilot_budget <- vapply(
    allocations, `[[`, numeric(1), "effective_pilot_budget"
  )
  grid$lambda_pilot <- vapply(allocations, `[[`, numeric(1), "lambda_pilot")
  grid$n_pilot <- vapply(allocations, `[[`, integer(1), "n_pilot")
  grid$final_budget <- vapply(allocations, `[[`, numeric(1), "final_budget")
  grid$h_n <- vapply(allocations, `[[`, numeric(1), "h_n")
  grid$scenario_id <- sprintf("scenario_%03d", seq_len(nrow(grid)))
  grid <- grid[, c("scenario_id", setdiff(names(grid), "scenario_id"))]
  rownames(grid) <- NULL
  grid
}

recommended_variance_n_grid <- function() {
  seq.int(500L, 10000L, by = 500L)
}

recommended_recovery_n_grid <- function() {
  seq.int(500L, 10000L, by = 500L)
}

budget_grid_from_n <- function(
    n_grid,
    params = efficientesc_dgp_parameters()) {
  as.numeric(n_grid) / params$asymptotic_h
}

# Backward-compatible names now refer to the bounded nine-method grid.
recommended_simulation_n_grid <- recommended_variance_n_grid
recommended_simulation_budget_grid <- function(
    params = efficientesc_dgp_parameters()) {
  budget_grid_from_n(recommended_variance_n_grid(), params)
}

recommended_recovery_budget_grid <- function(
    params = efficientesc_dgp_parameters()) {
  budget_grid_from_n(recommended_recovery_n_grid(), params)
}

default_curve_smoke_config <- function(
    n_rep = 20L,
    B = recommended_simulation_budget_grid()) {
  config <- default_simulation_config()
  config$n_rep <- as.integer(n_rep)
  config$checkpoint_every <- 1L
  config$resume <- FALSE
  config$output_prefix <- "smoke"
  config$scenarios <- make_scenario_grid(B = B, K_plan = 5L, L_final = 2L)
  config
}

default_planning_diagnostic_config <- function(
    n_rep = 100L,
    B = recommended_recovery_budget_grid(),
    K_plan = 5L,
    workers = 1L,
    output_prefix = "planning_diagnostic",
    checkpoint_every = 100L,
    resume = TRUE) {
  config <- default_simulation_config()
  config$n_rep <- as.integer(n_rep)
  config$workers <- as.integer(workers)
  config$checkpoint_every <- as.integer(checkpoint_every)
  config$resume <- isTRUE(resume)
  config$output_prefix <- output_prefix
  config$scenarios <- make_scenario_grid(B = B, K_plan = K_plan)
  validate_simulation_config(config)
  config
}

default_simulation_config <- function() {
  list(
    n_rep = 5L,
    master_seed = 20260823L,
    workers = 1L,
    checkpoint_every = 1L,
    resume = FALSE,
    output_dir = file.path("results", "raw"),
    output_prefix = "smoke",
    scenarios = make_scenario_grid(K_plan = 5L, L_final = 2L)
  )
}

default_variance_simulation_config <- function(
    n_rep = 1000L,
    workers = 4L,
    output_prefix = "variance_sigma_h_K5_1000",
    checkpoint_every = 100L,
    resume = TRUE) {
  config <- default_simulation_config()
  config$n_rep <- as.integer(n_rep)
  config$workers <- as.integer(workers)
  config$checkpoint_every <- as.integer(checkpoint_every)
  config$resume <- isTRUE(resume)
  config$output_prefix <- as.character(output_prefix)
  config$scenarios <- make_scenario_grid(
    B = recommended_simulation_budget_grid(),
    K_plan = 5L,
    L_final = 2L
  )
  validate_simulation_config(config)
  config
}

default_design_recovery_config <- function(
    n_rep = 1000L,
    workers = 4L,
    output_prefix = "design_recovery_sigma_h_K5_1000",
    checkpoint_every = 100L,
    resume = TRUE) {
  default_planning_diagnostic_config(
    n_rep = n_rep,
    B = recommended_recovery_budget_grid(),
    K_plan = 5L,
    workers = workers,
    output_prefix = output_prefix,
    checkpoint_every = checkpoint_every,
    resume = resume
  )
}

# Retained for existing commands; the main full run is the variance experiment.
default_main_simulation_config <- default_variance_simulation_config

validate_simulation_config <- function(config) {
  required <- c(
    "n_rep", "master_seed", "workers", "checkpoint_every", "resume",
    "output_dir", "output_prefix", "scenarios"
  )
  missing <- setdiff(required, names(config))
  if (length(missing)) {
    stop("Simulation config is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  integer_positive <- c("n_rep", "workers", "checkpoint_every")
  for (nm in integer_positive) {
    if (length(config[[nm]]) != 1L || !is.finite(config[[nm]]) || config[[nm]] < 1) {
      stop(nm, " must be a positive scalar.", call. = FALSE)
    }
  }
  if (!grepl("^[A-Za-z0-9_.-]+$", config$output_prefix)) {
    stop("output_prefix may contain only letters, digits, dot, underscore, and hyphen.", call. = FALSE)
  }
  scenario_required <- c(
    "scenario_id", "B", "n_obs", "effective_pilot_budget", "lambda_pilot",
    "n_pilot", "final_budget", "h_n", "K_plan", "L_final", "alpha"
  )
  if (!is.data.frame(config$scenarios) ||
      length(setdiff(scenario_required, names(config$scenarios)))) {
    stop("scenarios must be a data frame with the required simulation columns.", call. = FALSE)
  }
  s <- config$scenarios
  if (anyDuplicated(s$scenario_id) || any(s$B <= 0) || any(s$n_obs < 2L) ||
      any(s$lambda_pilot <= 0 | s$lambda_pilot >= 1) || any(s$h_n <= 0) ||
      any(s$n_pilot < s$K_plan) || any(s$final_budget <= 0) ||
      any(s$K_plan < 2L) || any(s$L_final < 2L) ||
      any(s$alpha <= 0 | s$alpha >= 1)) {
    stop("Invalid scenario values.", call. = FALSE)
  }
  expected <- lapply(s$B, simulation_budget_allocation)
  expected_matrix <- do.call(rbind, lapply(expected, function(x) c(
    n_obs = x$n_obs,
    effective_pilot_budget = x$effective_pilot_budget,
    lambda_pilot = x$lambda_pilot,
    n_pilot = x$n_pilot,
    final_budget = x$final_budget,
    h_n = x$h_n
  )))
  observed_matrix <- as.matrix(s[, colnames(expected_matrix), drop = FALSE])
  if (!isTRUE(all.equal(observed_matrix, expected_matrix, tolerance = 1e-12))) {
    stop("Scenario allocation columns are inconsistent with main.tex.", call. = FALSE)
  }
  invisible(config)
}

# Methods holding their own final-stage RNG slot in the shared seed grid.
# "Regret-optimal" is RNG-free (cell means and OLS only), so it records the
# replication-level slot as fold metadata instead of claiming a new slot:
# extending the shared grid would change n_components in deterministic_seed()
# and thereby re-seed every existing stream.
.seed_fold_methods <- c(
  "fixed_A1_adaptive",
  "fixed_A12_adaptive",
  "fixed_A123_adaptive",
  "fixed_A1_balanced",
  "fixed_A12_balanced",
  "fixed_A123_balanced",
  "learned_EfficientESC",
  "Oracle"
)

.method_names <- c(.seed_fold_methods, "Regret-optimal")

.seed_components <- c(
  "replication", "observational", "pilot", "planning_folds",
  "final_potential", "final_assignment",
  paste0("folds_", .seed_fold_methods)
)
.seed_max_replications <- 100000L
.simulation_engine_version <- "2026-09-maintex-sigma-h-v12-regret-matched-se"

# Collision-free, order-independent mapping on the supported simulation grid.
# The affine multiplier is coprime to 2,147,483,646, so distinct semantic slots
# map to distinct R integer seeds.  The bound is checked rather than silently
# wrapping or relying on a lossy string hash.
deterministic_seed <- function(master_seed, scenario_id, replication_id, component) {
  master_seed <- as.integer(master_seed)
  replication_id <- as.integer(replication_id)
  scenario_index <- suppressWarnings(as.integer(sub("^scenario_", "", scenario_id)))
  component_index <- match(component, .seed_components)
  modulus <- 2147483646
  n_components <- length(.seed_components)
  max_scenarios <- floor(modulus / (.seed_max_replications * n_components))
  if (length(master_seed) != 1L || is.na(master_seed) || master_seed < 0L) {
    stop("`master_seed` must be one nonnegative integer.", call. = FALSE)
  }
  if (length(scenario_index) != 1L || is.na(scenario_index) ||
      scenario_index < 1L || scenario_index > max_scenarios) {
    stop(sprintf("`scenario_id` must be scenario_001 through scenario_%03d.", max_scenarios), call. = FALSE)
  }
  if (length(replication_id) != 1L || is.na(replication_id) ||
      replication_id < 1L || replication_id > .seed_max_replications) {
    stop(sprintf("`replication_id` must be between 1 and %d.", .seed_max_replications), call. = FALSE)
  }
  if (is.na(component_index)) {
    stop("Unknown deterministic-seed component: ", component, call. = FALSE)
  }
  slot <- ((scenario_index - 1) * .seed_max_replications +
    (replication_id - 1)) * n_components + (component_index - 1)
  base <- as.double(master_seed) %% modulus
  as.integer((base + as.double(slot) * 104729) %% modulus + 1)
}

make_replication_seed_map <- function(master_seed, scenario_id, replication_id) {
  components <- c(
    "observational", "pilot", "planning_folds",
    "final_potential", "final_assignment",
    paste0("folds_", .seed_fold_methods)
  )
  seeds <- vapply(
    components,
    function(component) deterministic_seed(
      master_seed, scenario_id, replication_id, component
    ),
    integer(1)
  )
  as.list(seeds)
}

.candidate_designs <- list(c(1L), c(1L, 2L), c(1L, 2L, 3L))

.sample_sizes <- function(scenario, params) {
  allocation <- simulation_budget_allocation(scenario$B, params)
  budget <- allocation$B
  n_pilot <- allocation$n_pilot
  if (n_pilot < scenario$K_plan) {
    stop("Pilot sample size is smaller than K_plan.", call. = FALSE)
  }
  list(
    budget = budget,
    effective_pilot_budget = allocation$effective_pilot_budget,
    final_budget = allocation$final_budget,
    n_pilot = as.integer(n_pilot)
  )
}

.final_sample_size <- function(scenario, A, params) {
  n <- floor(scenario$final_budget / measurement_cost(A, params))
  if (n < scenario$L_final) stop("Final sample size is smaller than L_final.", call. = FALSE)
  as.integer(n)
}

.population_design_metrics <- function(A, rule, h_n, params, truth = population_truth(params)) {
  label <- outcome_set_label(A)
  idx <- match(label, truth$oracle_table$A)
  if (is.na(idx)) stop("Unknown candidate outcome set: ", label, call. = FALSE)
  probability <- assignment_probability(rule, c(0, 1), params$assignment_bounds)
  p0 <- probability[1L]
  p1 <- probability[2L]
  if (any(!is.finite(c(p0, p1))) || any(c(p0, p1) <= 0 | c(p0, p1) >= 1)) {
    stop("Assignment rule must lie strictly between zero and one.", call. = FALSE)
  }
  m10 <- .population_moment_m(A, 1, 0, params)
  m00 <- .population_moment_m(A, 0, 0, params)
  m11 <- .population_moment_m(A, 1, 1, params)
  m01 <- .population_moment_m(A, 0, 1, params)
  V_E <- 0.5 * (m10 / p0 + m00 / (1 - p0) + m11 / p1 + m01 / (1 - p1))
  V_O <- truth$oracle_table$V_O[idx]
  cost <- measurement_cost(A, params)
  list(
    V_O = V_O,
    V_E = V_E,
    cost = cost,
    finite_budget_criterion = V_O + h_n * cost * V_E,
    asymptotic_variance_reference =
      V_O + params$asymptotic_h * cost * V_E,
    p0 = p0,
    p1 = p1
  )
}

.constant_rule <- function(p0, p1) {
  c(as.numeric(p0), as.numeric(p1))
}

.capture_conditions <- function(expr) {
  warnings <- character()
  value <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = identity
  )
  list(
    value = if (inherits(value, "error")) NULL else value,
    warnings = unique(warnings),
    error = if (inherits(value, "error")) conditionMessage(value) else character()
  )
}

.planning_diagnostics <- function(selection) {
  tab <- selection$table
  get_value <- function(A, column) {
    idx <- match(A, tab$A)
    if (is.na(idx) || !column %in% names(tab)) return(NA_real_)
    as.numeric(tab[[column]][idx])
  }
  suffixes <- c("A1", "A12", "A123")
  labels <- c("{1}", "{1,2}", "{1,2,3}")
  out <- list()
  for (j in seq_along(labels)) {
    out[[paste0("plan_finite_budget_criterion_", suffixes[j])]] <-
      get_value(labels[j], "finite_budget_criterion")
    out[[paste0("plan_p0_", suffixes[j])]] <- get_value(labels[j], "p0")
    out[[paste0("plan_p1_", suffixes[j])]] <- get_value(labels[j], "p1")
  }
  out
}

.planning_rule_for <- function(selection, A) {
  label <- outcome_set_label(A)
  index <- match(label, selection$table$A)
  if (is.na(index)) stop("Planning results do not contain candidate ", label, ".")
  c(selection$table$p0[index], selection$table$p1[index])
}

.base_result_row <- function(scenario, replication_id, seeds, sizes, params, plan_diag) {
  c(list(
    scenario_id = as.character(scenario$scenario_id),
    replication_id = as.integer(replication_id),
    master_seed = NA_integer_,
    replication_seed = deterministic_seed(
      attr(seeds, "master_seed"), scenario$scenario_id, replication_id, "replication"
    ),
    observational_seed = seeds$observational,
    pilot_seed = seeds$pilot,
    planning_fold_seed = seeds$planning_folds,
    n_obs = as.integer(scenario$n_obs),
    n_pilot = sizes$n_pilot,
    B = as.numeric(scenario$B),
    budget = sizes$budget,
    effective_pilot_budget = sizes$effective_pilot_budget,
    final_budget = sizes$final_budget,
    lambda_pilot = as.numeric(scenario$lambda_pilot),
    h_n = as.numeric(scenario$h_n),
    K_plan = as.integer(scenario$K_plan),
    L_final = as.integer(scenario$L_final),
    alpha = as.numeric(scenario$alpha),
    tau_truth = as.numeric(population_truth(params)$tau)
  ), plan_diag)
}

.assemble_method_row <- function(base, method, A, rule, n_final, fit_capture,
                                 design_metrics, finite_budget_reference, runtime_sec,
                                 selected_oracle_A, assignment_distance,
                                 final_seed, final_assignment_seed,
                                 final_fold_seed) {
  fit <- fit_capture$value
  ok <- !is.null(fit)
  interval <- if (ok) fit$interval else c(NA_real_, NA_real_)
  estimate <- if (ok) as.numeric(fit$estimate) else NA_real_
  row <- c(base, list(
    method = method,
    status = if (ok) "ok" else "error",
    warning_messages = paste(fit_capture$warnings, collapse = " | "),
    error_message = paste(fit_capture$error, collapse = " | "),
    A_selected = outcome_set_label(A),
    p0 = assignment_probability(rule, 0)[1L],
    p1 = assignment_probability(rule, 1)[1L],
    n_final = as.integer(n_final),
    final_seed = as.integer(final_seed),
    final_assignment_seed = as.integer(final_assignment_seed),
    final_fold_seed = as.integer(final_fold_seed),
    tau_hat = estimate,
    bias = estimate - base$tau_truth,
    estimated_se = if (ok) as.numeric(fit$se) else NA_real_,
    ci_lower = as.numeric(interval[1L]),
    ci_upper = as.numeric(interval[2L]),
    covered = if (ok) interval[1L] <= base$tau_truth && base$tau_truth <= interval[2L] else NA,
    interval_length = if (ok) diff(interval) else NA_real_,
    V_O_hat = if (ok) as.numeric(fit$V_O) else NA_real_,
    V_E_hat = if (ok) as.numeric(fit$V_E) else NA_real_,
    finite_budget_criterion = design_metrics$finite_budget_criterion,
    finite_budget_criterion_gap =
      design_metrics$finite_budget_criterion - finite_budget_reference,
    asymptotic_variance_reference =
      design_metrics$asymptotic_variance_reference,
    asymptotic_variance_gap =
      design_metrics$asymptotic_variance_reference -
        base$oracle_asymptotic_variance,
    integer_normalized_variance = integer_normalized_variance_truth(
      design_metrics$V_O, design_metrics$V_E, base$n_obs, n_final
    ),
    selected_oracle_A = as.logical(selected_oracle_A),
    assignment_distance = as.numeric(assignment_distance),
    runtime_sec = as.numeric(runtime_sec)
  ))
  as.data.frame(row, stringsAsFactors = FALSE, optional = TRUE)
}

.naive_method_row <- function(base, observational, scenario, params, plan_diag,
                              finite_budget_reference, runtime_sec) {
  cap <- .capture_conditions(estimate_naive_observational(observational, alpha = scenario$alpha))
  fit <- cap$value
  ok <- !is.null(fit)
  interval <- if (ok) fit$interval else c(NA_real_, NA_real_)
  estimate <- if (ok) as.numeric(fit$estimate) else NA_real_
  as.data.frame(c(base, list(
    method = "naive_observational",
    status = if (ok) "ok" else "error",
    warning_messages = paste(cap$warnings, collapse = " | "),
    error_message = paste(cap$error, collapse = " | "),
    A_selected = NA_character_, p0 = NA_real_, p1 = NA_real_, n_final = 0L,
    final_seed = NA_integer_, final_fold_seed = NA_integer_,
    tau_hat = estimate,
    bias = estimate - base$tau_truth,
    estimated_se = if (ok) as.numeric(fit$se) else NA_real_,
    ci_lower = interval[1L], ci_upper = interval[2L],
    covered = if (ok) interval[1L] <= base$tau_truth && base$tau_truth <= interval[2L] else NA,
    interval_length = if (ok) diff(interval) else NA_real_,
    V_O_hat = NA_real_, V_E_hat = NA_real_,
    finite_budget_criterion = NA_real_, finite_budget_criterion_gap = NA_real_,
    asymptotic_variance_reference = NA_real_, asymptotic_variance_gap = NA_real_,
    integer_normalized_variance = NA_real_, selected_oracle_A = NA,
    assignment_distance = NA_real_, runtime_sec = runtime_sec
  )), stringsAsFactors = FALSE, optional = TRUE)
}

# Error row for a comparator whose planning failed before a design existed.
# Other methods are unaffected: their designs do not depend on this planning.
.method_error_row <- function(base, method, capture) {
  as.data.frame(c(base, list(
    method = method,
    status = "error",
    warning_messages = paste(capture$warnings, collapse = " | "),
    error_message = paste(capture$error, collapse = " | "),
    A_selected = NA_character_, p0 = NA_real_, p1 = NA_real_, n_final = 0L,
    final_seed = NA_integer_, final_assignment_seed = NA_integer_,
    final_fold_seed = NA_integer_,
    tau_hat = NA_real_, bias = NA_real_,
    estimated_se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
    covered = NA, interval_length = NA_real_,
    V_O_hat = NA_real_, V_E_hat = NA_real_,
    finite_budget_criterion = NA_real_, finite_budget_criterion_gap = NA_real_,
    asymptotic_variance_reference = NA_real_, asymptotic_variance_gap = NA_real_,
    integer_normalized_variance = NA_real_, selected_oracle_A = NA,
    assignment_distance = NA_real_, runtime_sec = NA_real_
  )), stringsAsFactors = FALSE, optional = TRUE)
}

run_one_replication <- function(scenario, replication_id, master_seed,
                                params = efficientesc_dgp_parameters(),
                                spec = default_efficientesc_spec()) {
  assert_simulation_dependencies()
  start <- proc.time()[["elapsed"]]
  seeds <- make_replication_seed_map(master_seed, scenario$scenario_id, replication_id)
  attr(seeds, "master_seed") <- as.integer(master_seed)
  sizes <- .sample_sizes(scenario, params)

  # 1. Observational sample.
  observational <- generate_observational_sample(
    scenario$n_obs, seed = seeds$observational, params = params, keep_truth = FALSE
  )$observed

  # 2. Independent randomized pilot, measuring A_P = {1,2,3}.
  pilot <- generate_pilot_sample(
    sizes$n_pilot, seed = seeds$pilot, params = params, keep_truth = FALSE
  )$observed

  # 3--5. Planning cross-fitting, candidate criteria, and learned selection.
  selection <- select_learned_design(
    observational = observational,
    pilot = pilot,
    h_n = scenario$h_n,
    K = scenario$K_plan,
    seed = seeds$planning_folds,
    params = params,
    spec = spec
  )
  plan_diag <- .planning_diagnostics(selection)
  oracle <- oracle_population_design(params)
  finite_reference <- finite_budget_truth(scenario$h_n, params)$reference_design
  base <- .base_result_row(scenario, replication_id, seeds, sizes, params, plan_diag)
  base$master_seed <- as.integer(master_seed)
  base$oracle_A <- outcome_set_label(oracle$A)
  base$oracle_p0 <- assignment_probability(
    oracle$rule, 0, params$assignment_bounds
  )[1L]
  base$oracle_p1 <- assignment_probability(
    oracle$rule, 1, params$assignment_bounds
  )[1L]

  truth <- population_truth(params)
  oracle_metrics <- .population_design_metrics(
    oracle$A, oracle$rule, scenario$h_n, params, truth
  )
  base$oracle_asymptotic_variance <-
    oracle_metrics$asymptotic_variance_reference
  learned_metrics <- .population_design_metrics(
    selection$A, selection$rule, scenario$h_n, params, truth
  )

  # Regret-optimal comparator: its own planning on the shared observational
  # and pilot samples and the same remaining main budget. Failures affect
  # only its own row.
  regret <- .capture_conditions(
    regret_optimal_design(observational, pilot, sizes$final_budget, params)
  )

  designs <- list(
    fixed_A1_adaptive = list(
      A = c(1L), rule = .planning_rule_for(selection, c(1L))
    ),
    fixed_A12_adaptive = list(
      A = c(1L, 2L), rule = .planning_rule_for(selection, c(1L, 2L))
    ),
    fixed_A123_adaptive = list(
      A = c(1L, 2L, 3L), rule = .planning_rule_for(selection, c(1L, 2L, 3L))
    ),
    fixed_A1_balanced = list(A = c(1L), rule = .constant_rule(0.5, 0.5)),
    fixed_A12_balanced = list(A = c(1L, 2L), rule = .constant_rule(0.5, 0.5)),
    fixed_A123_balanced = list(A = c(1L, 2L, 3L), rule = .constant_rule(0.5, 0.5)),
    learned_EfficientESC = list(A = selection$A, rule = selection$rule),
    Oracle = list(A = oracle$A, rule = oracle$rule)
  )
  if (!is.null(regret$value)) {
    designs[["Regret-optimal"]] <- list(
      A = regret$value$A, rule = regret$value$rule
    )
  }

  rows <- vector("list", length(designs))
  final_sizes <- vapply(
    designs,
    function(design) .final_sample_size(scenario, design$A, params),
    integer(1L)
  )
  final_pool <- generate_final_crn_pool(
    n = max(final_sizes),
    potential_seed = seeds$final_potential,
    assignment_seed = seeds$final_assignment,
    params = params
  )
  for (j in seq_along(designs)) {
    method <- names(designs)[j]
    design <- designs[[j]]
    n_final <- final_sizes[j]
    # Only methods with their own slot draw fold streams; Regret-optimal is
    # RNG-free and records the replication-level slot for schema consistency.
    fold_seed <- if (method %in% .seed_fold_methods) {
      seeds[[paste0("folds_", method)]]
    } else {
      deterministic_seed(master_seed, scenario$scenario_id, replication_id, "replication")
    }

    # 6. The fresh final potential-outcome pool is independent of planning.
    # Designs are evaluated with common random numbers; each marginal final
    # experiment has its prescribed assignment law and experimental Y is absent.
    final <- realize_final_sample_from_crn_pool(
      pool = final_pool,
      n = n_final,
      A = design$A,
      assignment_rule = design$rule,
      params = params,
      keep_truth = FALSE
    )$observed

    # 7--8. The estimator independently refits all final-stage nuisances.
    # Regret-optimal is the one comparator with its own estimator: the
    # adapted Epanomeritakis-Viviano plug-in, not the ESC final estimator.
    cap <- if (identical(method, "Regret-optimal")) {
      .capture_conditions(
        regret_optimal_estimate(observational, final, regret$value, params)
      )
    } else {
      .capture_conditions(
        estimate_final_efficientesc(
          observational, final, A = design$A, assignment_rule = design$rule,
          L = scenario$L_final, seed = seeds[[paste0("folds_", method)]],
          alpha = scenario$alpha, spec = spec
        )
      )
    }
    pop_metrics <- if (method == "learned_EfficientESC") learned_metrics else
      .population_design_metrics(design$A, design$rule, scenario$h_n, params, truth)
    design_probability <- assignment_probability(
      design$rule, c(0, 1), params$assignment_bounds
    )
    oracle_probability <- assignment_probability(
      oracle$rule, c(0, 1), params$assignment_bounds
    )
    rule_distance <- sqrt(mean((design_probability - oracle_probability)^2))
    rows[[j]] <- .assemble_method_row(
      base, method, design$A, design$rule, n_final, cap, pop_metrics,
      finite_reference$finite_budget_criterion,
      proc.time()[["elapsed"]] - start,
      selected_oracle_A = identical(
        as.integer(design$A), as.integer(oracle$A)
      ),
      assignment_distance = rule_distance,
      final_seed = seeds$final_potential,
      final_assignment_seed = seeds$final_assignment,
      final_fold_seed = fold_seed
    )
  }
  if (is.null(regret$value)) {
    rows[[length(rows) + 1L]] <- .method_error_row(base, "Regret-optimal", regret)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

run_one_planning_replication <- function(
    scenario, replication_id, master_seed,
    params = efficientesc_dgp_parameters(),
    spec = default_efficientesc_spec()) {
  assert_simulation_dependencies()
  start <- proc.time()[["elapsed"]]
  seeds <- make_replication_seed_map(master_seed, scenario$scenario_id, replication_id)
  sizes <- .sample_sizes(scenario, params)
  observational <- generate_observational_sample(
    scenario$n_obs, seeds$observational, params, keep_truth = FALSE
  )$observed
  pilot <- generate_pilot_sample(
    sizes$n_pilot, seeds$pilot, params, keep_truth = FALSE
  )$observed
  selection <- select_learned_design(
    observational = observational,
    pilot = pilot,
    h_n = scenario$h_n,
    K = scenario$K_plan,
    seed = seeds$planning_folds,
    params = params,
    spec = spec
  )
  oracle <- oracle_population_design(params)
  oracle_metrics <- .population_design_metrics(
    oracle$A, oracle$rule, scenario$h_n, params
  )
  learned_metrics <- .population_design_metrics(
    selection$A, selection$rule, scenario$h_n, params
  )
  finite_reference <- finite_budget_truth(scenario$h_n, params)$reference_design
  diag <- .planning_diagnostics(selection)
  selected_probability <- assignment_probability(
    selection$rule, c(0, 1), params$assignment_bounds
  )
  oracle_probability <- assignment_probability(
    oracle$rule, c(0, 1), params$assignment_bounds
  )
  as.data.frame(c(list(
    scenario_id = as.character(scenario$scenario_id),
    replication_id = as.integer(replication_id),
    master_seed = as.integer(master_seed),
    n_obs = as.integer(scenario$n_obs),
    B = as.numeric(scenario$B),
    n_pilot = as.integer(sizes$n_pilot),
    lambda_pilot = as.numeric(scenario$lambda_pilot),
    h_n = as.numeric(scenario$h_n),
    K_plan = as.integer(scenario$K_plan),
    status = "ok",
    warning_messages = "",
    error_message = "",
    A_selected = outcome_set_label(selection$A),
    recovered_A = identical(as.integer(selection$A), as.integer(oracle$A)),
    selected_p0 = selected_probability[1L],
    selected_p1 = selected_probability[2L],
    oracle_p0 = oracle_probability[1L],
    oracle_p1 = oracle_probability[2L],
    finite_budget_criterion = learned_metrics$finite_budget_criterion,
    finite_budget_criterion_gap = learned_metrics$finite_budget_criterion -
      finite_reference$finite_budget_criterion,
    asymptotic_variance_reference =
      learned_metrics$asymptotic_variance_reference,
    asymptotic_variance_gap = learned_metrics$asymptotic_variance_reference -
      oracle_metrics$asymptotic_variance_reference,
    runtime_sec = proc.time()[["elapsed"]] - start
  ), diag), stringsAsFactors = FALSE, optional = TRUE)
}

run_one_planning_replication_safe <- function(
    scenario, replication_id, master_seed,
    params = efficientesc_dgp_parameters(),
    spec = default_efficientesc_spec()) {
  warnings <- character()
  tryCatch(
    withCallingHandlers(
      run_one_planning_replication(
        scenario, replication_id, master_seed, params, spec
      ),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) data.frame(
      scenario_id = as.character(scenario$scenario_id),
      replication_id = as.integer(replication_id),
      master_seed = as.integer(master_seed),
      n_obs = as.integer(scenario$n_obs),
      B = as.numeric(scenario$B),
      n_pilot = as.integer(scenario$n_pilot),
      lambda_pilot = as.numeric(scenario$lambda_pilot),
      h_n = as.numeric(scenario$h_n),
      K_plan = as.integer(scenario$K_plan),
      status = "error",
      warning_messages = paste(unique(warnings), collapse = " | "),
      error_message = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  )
}

.error_replication_rows <- function(scenario, replication_id, master_seed, message,
                                    warning_messages = character()) {
  common <- data.frame(
    scenario_id = scenario$scenario_id,
    replication_id = as.integer(replication_id),
    master_seed = as.integer(master_seed),
    replication_seed = deterministic_seed(master_seed, scenario$scenario_id, replication_id, "replication"),
    method = .method_names,
    status = "error",
    warning_messages = paste(warning_messages, collapse = " | "),
    error_message = message,
    stringsAsFactors = FALSE
  )
  common
}

run_one_replication_safe <- function(scenario, replication_id, master_seed,
                                     params = efficientesc_dgp_parameters(),
                                     spec = default_efficientesc_spec()) {
  warnings <- character()
  tryCatch(
    withCallingHandlers(
      run_one_replication(scenario, replication_id, master_seed, params, spec),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) .error_replication_rows(
      scenario, replication_id, master_seed, conditionMessage(e), unique(warnings)
    )
  )
}

.bind_rows_fill <- function(rows) {
  if (!length(rows)) return(data.frame())
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  normalized <- lapply(rows, function(x) {
    missing <- setdiff(columns, names(x))
    for (nm in missing) x[[nm]] <- NA
    x[, columns, drop = FALSE]
  })
  out <- do.call(rbind, normalized)
  rownames(out) <- NULL
  out
}

.checkpoint_paths <- function(config) {
  prefix <- file.path(config$output_dir, config$output_prefix)
  list(
    checkpoint = paste0(prefix, "_checkpoint.rds"),
    raw_rds = paste0(prefix, "_replications.rds"),
    raw_csv = paste0(prefix, "_replications.csv")
  )
}

simulation_config_signature <- function(config) {
  validate_simulation_config(config)
  list(
    engine_version = .simulation_engine_version,
    n_rep = as.integer(config$n_rep),
    master_seed = as.integer(config$master_seed),
    output_prefix = as.character(config$output_prefix),
    scenarios = config$scenarios
  )
}

.write_rds_checkpoint <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (file.exists(path) && !file.remove(path)) stop("Could not replace checkpoint: ", path)
  if (!file.rename(temporary, path)) stop("Could not install checkpoint: ", path)
  invisible(path)
}

.simulation_jobs <- function(config) {
  jobs <- vector("list", nrow(config$scenarios) * config$n_rep)
  k <- 0L
  for (i in seq_len(nrow(config$scenarios))) {
    for (r in seq_len(config$n_rep)) {
      k <- k + 1L
      jobs[[k]] <- list(scenario = config$scenarios[i, , drop = FALSE], replication_id = r)
    }
  }
  jobs
}

.run_job <- function(job, master_seed) {
  run_one_replication_safe(job$scenario, job$replication_id, master_seed)
}

.run_job_batch <- function(jobs, master_seed, workers, project_dir) {
  if (workers == 1L) return(lapply(jobs, .run_job, master_seed = master_seed))
  if (.Platform$OS.type != "windows") {
    return(parallel::mclapply(
      jobs, .run_job, master_seed = master_seed, mc.cores = workers,
      mc.preschedule = FALSE, mc.set.seed = FALSE
    ))
  }
  cluster <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, function(root) {
    setwd(root)
    source(file.path("R", "core", "dgp.R"))
    source(file.path("R", "core", "efficientesc.R"))
    source(file.path("R", "core", "run_simulation.R"))
    NULL
  }, root = project_dir)
  parallel::parLapply(cluster, jobs, .run_job, master_seed = master_seed)
}

.run_planning_job <- function(job, master_seed) {
  run_one_planning_replication_safe(
    job$scenario, job$replication_id, master_seed
  )
}

.run_planning_job_batch <- function(jobs, master_seed, workers, project_dir) {
  if (workers == 1L) {
    return(lapply(jobs, .run_planning_job, master_seed = master_seed))
  }
  if (.Platform$OS.type != "windows") {
    return(parallel::mclapply(
      jobs, .run_planning_job, master_seed = master_seed,
      mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE
    ))
  }
  cluster <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, function(root) {
    setwd(root)
    source(file.path("R", "core", "dgp.R"))
    source(file.path("R", "core", "efficientesc.R"))
    source(file.path("R", "core", "run_simulation.R"))
    NULL
  }, root = project_dir)
  parallel::parLapply(cluster, jobs, .run_planning_job, master_seed = master_seed)
}

run_planning_diagnostics <- function(
    config = default_planning_diagnostic_config()) {
  assert_simulation_dependencies()
  validate_simulation_config(config)
  config$n_rep <- as.integer(config$n_rep)
  config$workers <- as.integer(config$workers)
  config$checkpoint_every <- as.integer(config$checkpoint_every)
  all_jobs <- .simulation_jobs(config)
  project_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  checkpoint_path <- file.path(
    config$output_dir, paste0(config$output_prefix, "_planning_checkpoint.rds")
  )
  signature <- simulation_config_signature(config)
  results <- list()
  completed_keys <- character()
  if (isTRUE(config$resume) && file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (is.null(checkpoint$signature) ||
        !isTRUE(all.equal(checkpoint$signature, signature, tolerance = 0))) {
      stop(
        "Planning checkpoint is incompatible with the current engine or configuration. Use a new output prefix.",
        call. = FALSE
      )
    }
    results <- checkpoint$results
    completed_keys <- checkpoint$completed_keys
  }
  job_key <- function(job) paste(job$scenario$scenario_id, job$replication_id, sep = "::")
  pending <- all_jobs[
    !vapply(all_jobs, function(job) job_key(job) %in% completed_keys, logical(1))
  ]
  started <- proc.time()[["elapsed"]]
  if (length(pending)) {
    batches <- split(pending, ceiling(seq_along(pending) / config$checkpoint_every))
    for (batch in batches) {
      batch_results <- .run_planning_job_batch(
        batch, config$master_seed, config$workers, project_dir
      )
      results <- c(results, batch_results)
      completed_keys <- c(completed_keys, vapply(batch, job_key, character(1)))
      .write_rds_checkpoint(list(
        signature = signature,
        config = config,
        completed_keys = unique(completed_keys),
        results = results,
        updated_at = Sys.time()
      ), checkpoint_path)
    }
  }
  raw <- .bind_rows_fill(results)
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(config$output_dir, paste0(config$output_prefix, "_planning_replications"))
  paths <- list(
    checkpoint = checkpoint_path,
    raw_rds = paste0(stem, ".rds"),
    raw_csv = paste0(stem, ".csv")
  )
  .write_rds_checkpoint(raw, paths$raw_rds)
  utils::write.csv(raw, paths$raw_csv, row.names = FALSE, na = "")
  structure(
    list(
      raw = raw,
      paths = paths,
      elapsed_sec = proc.time()[["elapsed"]] - started,
      config = config
    ),
    class = "efficientesc_planning_diagnostics"
  )
}

run_planning_smoke_test <- function(
    workers = 1L,
    n_rep = 10L,
    B = c(500, 1000),
    K_plan = 5L) {
  config <- default_planning_diagnostic_config(
    n_rep = n_rep, B = B, K_plan = K_plan, workers = workers,
    output_prefix = "planning_smoke"
  )
  run_planning_diagnostics(config)
}

run_simulation <- function(config = default_simulation_config()) {
  assert_simulation_dependencies()
  validate_simulation_config(config)
  config$n_rep <- as.integer(config$n_rep)
  config$workers <- as.integer(config$workers)
  config$checkpoint_every <- as.integer(config$checkpoint_every)
  paths <- .checkpoint_paths(config)
  signature <- simulation_config_signature(config)
  project_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  all_jobs <- .simulation_jobs(config)
  results <- list()
  completed_keys <- character()

  if (isTRUE(config$resume) && file.exists(paths$checkpoint)) {
    checkpoint <- readRDS(paths$checkpoint)
    if (is.null(checkpoint$signature) ||
        !isTRUE(all.equal(checkpoint$signature, signature, tolerance = 0))) {
      stop(
        "Checkpoint is incompatible with the current simulation engine or configuration. Use a new output prefix.",
        call. = FALSE
      )
    }
    results <- checkpoint$results
    completed_keys <- checkpoint$completed_keys
  }
  job_key <- function(job) paste(job$scenario$scenario_id, job$replication_id, sep = "::")
  pending <- all_jobs[!vapply(all_jobs, function(job) job_key(job) %in% completed_keys, logical(1))]
  started <- proc.time()[["elapsed"]]

  if (length(pending)) {
    batches <- split(pending, ceiling(seq_along(pending) / config$checkpoint_every))
    for (batch in batches) {
      batch_results <- .run_job_batch(batch, config$master_seed, config$workers, project_dir)
      results <- c(results, batch_results)
      completed_keys <- c(completed_keys, vapply(batch, job_key, character(1)))
      checkpoint <- list(
        signature = signature,
        config = config,
        completed_keys = unique(completed_keys),
        results = results,
        updated_at = Sys.time()
      )
      .write_rds_checkpoint(checkpoint, paths$checkpoint)
    }
  }

  raw <- .bind_rows_fill(results)
  .write_rds_checkpoint(raw, paths$raw_rds)
  utils::write.csv(raw, paths$raw_csv, row.names = FALSE, na = "")
  elapsed <- proc.time()[["elapsed"]] - started
  structure(
    list(
      raw = raw,
      runtime_sec = elapsed,
      paths = paths,
      warnings = unique(raw$warning_messages[nzchar(raw$warning_messages)]),
      errors = unique(raw$error_message[nzchar(raw$error_message)])
    ),
    class = "efficientesc_simulation_run"
  )
}

run_smoke_test <- function(workers = 1L, resume = FALSE) {
  config <- default_simulation_config()
  config$workers <- as.integer(workers)
  config$resume <- isTRUE(resume)
  result <- run_simulation(config)
  expected_rows <- config$n_rep * nrow(config$scenarios) * length(.method_names)
  stopifnot(
    nrow(result$raw) == expected_rows,
    identical(sort(unique(result$raw$replication_id)), seq_len(config$n_rep)),
    all(table(result$raw$scenario_id, result$raw$replication_id) == length(.method_names)),
    !any(result$raw$status == "error")
  )
  result
}

run_curve_smoke_test <- function(
    workers = 1L,
    n_rep = 20L,
    B = recommended_simulation_budget_grid(),
    resume = FALSE) {
  config <- default_curve_smoke_config(n_rep = n_rep, B = B)
  config$workers <- as.integer(workers)
  config$resume <- isTRUE(resume)
  result <- run_simulation(config)
  expected_rows <- config$n_rep * nrow(config$scenarios) * length(.method_names)
  stopifnot(
    nrow(result$raw) == expected_rows,
    all(table(result$raw$scenario_id, result$raw$replication_id) == length(.method_names)),
    !any(result$raw$status == "error")
  )
  result
}

validate_simulation_extensions_small <- function(master_seed = 20260823L) {
  seed_rows <- do.call(rbind, lapply(
    sprintf("scenario_%03d", 1:5),
    function(scenario_id) do.call(rbind, lapply(1:500, function(replication_id) {
      seeds <- make_replication_seed_map(master_seed, scenario_id, replication_id)
      data.frame(
        scenario_id = scenario_id,
        replication_id = replication_id,
        component = names(seeds),
        seed = unlist(seeds),
        row.names = NULL
      )
    }))
  ))
  scenario <- make_scenario_grid(B = 625, K_plan = 5L)[1L, , drop = FALSE]
  first <- run_one_replication(scenario, 1L, master_seed)
  second <- run_one_replication(scenario, 1L, master_seed)
  planning_scenarios <- make_scenario_grid(B = 2000, K_plan = c(2L, 5L))
  planning <- .bind_rows_fill(lapply(seq_len(nrow(planning_scenarios)), function(i) {
    run_one_planning_replication_safe(
      planning_scenarios[i, , drop = FALSE], 1L, master_seed
    )
  }))
  variance_config <- default_variance_simulation_config(
    n_rep = 200L,
    workers = 1L,
    output_prefix = "validation_variance_K5_200"
  )
  recovery_config <- default_design_recovery_config(
    n_rep = 200L,
    workers = 1L,
    output_prefix = "validation_recovery_K5_200"
  )
  default_variance_config <- default_variance_simulation_config()
  default_recovery_config <- default_design_recovery_config()
  method_cost_from_label <- function(labels) {
    params <- efficientesc_dgp_parameters()
    sets <- params$candidate_sets[match(
      labels, vapply(params$candidate_sets, outcome_set_label, character(1))
    )]
    vapply(sets, measurement_cost, numeric(1), params = params)
  }
  checks <- data.frame(
    check = c(
      "deterministic_seed_map_has_no_collisions",
      "crn_final_pool_shared_across_methods",
      "method_specific_final_fold_streams_unique",
      "crn_replication_is_exactly_reproducible",
      "planning_only_supports_K2_and_K5",
      "planning_only_has_no_final_estimation_columns",
      "variance_grid_runs_n500_to_n10000_by_500",
      "recovery_grid_runs_n500_to_n10000_by_500",
      "variance_config_locks_K5_and_L2",
      "recovery_config_locks_K5_and_resume",
      "default_prefixes_separate_sigma_h_results",
      "raw_schema_separates_three_variance_quantities",
      "fixed_oracle_is_recorded_in_raw_results",
      "oracle_method_remains_A12",
      "regret_optimal_method_present_and_finite"
    ),
    passed = c(
      !anyDuplicated(seed_rows$seed),
      length(unique(first$final_seed)) == 1L &&
        length(unique(first$final_assignment_seed)) == 1L,
      !anyDuplicated(first$final_fold_seed),
      identical(first[, setdiff(names(first), "runtime_sec")],
                second[, setdiff(names(second), "runtime_sec")]),
      all(planning$status == "ok") && identical(sort(planning$K_plan), c(2L, 5L)),
      !any(c("tau_hat", "estimated_se", "final_seed") %in% names(planning)),
      identical(
        variance_config$scenarios$n_obs,
        seq.int(500L, 10000L, by = 500L)
      ) &&
        isTRUE(all.equal(
          variance_config$scenarios$B,
          seq.int(500L, 10000L, by = 500L) / 0.8,
          tolerance = 1e-12
        )),
      identical(
        recovery_config$scenarios$n_obs,
        seq.int(500L, 10000L, by = 500L)
      ),
      all(variance_config$scenarios$K_plan == 5L) &&
        all(variance_config$scenarios$L_final == 2L),
      all(recovery_config$scenarios$K_plan == 5L) &&
        isTRUE(recovery_config$resume),
      identical(default_variance_config$output_prefix,
                 "variance_sigma_h_K5_1000") &&
        identical(default_recovery_config$output_prefix,
                  "design_recovery_sigma_h_K5_1000"),
      all(c(
        "finite_budget_criterion", "asymptotic_variance_reference",
        "integer_normalized_variance"
      ) %in% names(first)),
      identical(unique(first$oracle_A), "{1,2}") &&
        all(first$finite_budget_criterion_gap >= -1e-10) &&
        all(first$asymptotic_variance_gap >= -1e-10),
      identical(
        first$A_selected[first$method == "Oracle"],
        "{1,2}"
      ),
      length(unique(first$method)) == 9L &&
        all(is.finite(first$tau_hat[first$method == "Regret-optimal"])) &&
        all(first$n_final[first$method == "Regret-optimal"] > 0L) &&
        all(first$n_final[first$method == "Regret-optimal"] *
              method_cost_from_label(
                first$A_selected[first$method == "Regret-optimal"]
              ) +
              first$n_pilot * measurement_cost(c(1L, 2L, 3L)) <=
              first$B + 1e-8)
    ),
    stringsAsFactors = FALSE
  )
  checks
}
