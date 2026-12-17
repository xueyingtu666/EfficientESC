# EfficientESC simulation data-generating process.
#
# This file contains only the structural DGP, sample generators, measurement
# costs, fixed population truth, and validation routines.  Population-truth
# helpers are deliberately separate from the observed-data sample interfaces;
# no Monte Carlo estimator should receive the `truth` component returned when
# `keep_truth = TRUE`.

.assert_scalar_integer <- function(x, name, lower = 1L) {
  if (length(x) != 1L || is.na(x) || !is.finite(x) || x != as.integer(x) ||
      x < lower) {
    stop(sprintf("`%s` must be one integer >= %d.", name, lower), call. = FALSE)
  }
  as.integer(x)
}

.assert_binary <- function(x, name) {
  if (anyNA(x) || any(!x %in% c(0, 1))) {
    stop(sprintf("`%s` must contain only 0 and 1.", name), call. = FALSE)
  }
  invisible(TRUE)
}

.normalize_outcome_set <- function(A, params) {
  if (is.list(A) && length(A) == 1L) {
    A <- A[[1L]]
  }
  A <- sort(unique(as.integer(A)))
  valid <- vapply(
    params$candidate_sets,
    function(candidate) identical(A, candidate),
    logical(1L)
  )
  if (!any(valid)) {
    stop(
      "`A` must be exactly one of {1}, {1,2}, or {1,2,3}.",
      call. = FALSE
    )
  }
  A
}

outcome_set_label <- function(A, params = efficientesc_dgp_parameters()) {
  A <- .normalize_outcome_set(A, params)
  paste0("{", paste(A, collapse = ","), "}")
}

.a_wx <- function(w, x) {
  .assert_binary(w, "w")
  .assert_binary(x, "x")
  ifelse(
    x == 0,
    ifelse(w == 1, 2, 0.5),
    ifelse(w == 1, 0.5, 2)
  )
}

.b_wx <- function(w, x, coefficients = c(high = 1.9, low = 0.9)) {
  .assert_binary(w, "w")
  .assert_binary(x, "x")
  if (!is.numeric(coefficients) || length(coefficients) != 2L ||
      anyNA(coefficients) || any(!is.finite(coefficients))) {
    stop("`coefficients` must contain two finite numeric values.", call. = FALSE)
  }
  high <- unname(coefficients[1L])
  low <- unname(coefficients[2L])
  ifelse(
    x == 0,
    ifelse(w == 1, high, low),
    ifelse(w == 1, low, high)
  )
}

efficientesc_dgp_parameters <- function() {
  list(
    candidate_sets = list(1L, c(1L, 2L), c(1L, 2L, 3L)),
    pilot_outcome_set = c(1L, 2L, 3L),
    probability_x1 = 0.5,
    secondary_treatment_shift = 0.5,
    observational_logit_coefficient = 2,
    outcome_treatment_coefficient = 0.9,
    outcome_s2_coefficients = c(high = 1.9, low = 0.9),
    assignment_bounds = c(0.1, 0.9),
    cost_base = 0.85,
    cost_increment = c(`1` = 0.15, `2` = 0.15, `3` = 0.15),
    pilot_allocation_exponent = 1 / 3,
    pilot_allocation_multiplier = 3,
    asymptotic_h = 0.8,
    tau = 2.225
  )
}

validate_dgp_parameters <- function(params = efficientesc_dgp_parameters()) {
  required <- c(
    "candidate_sets", "pilot_outcome_set", "probability_x1",
    "secondary_treatment_shift", "observational_logit_coefficient",
    "outcome_treatment_coefficient", "outcome_s2_coefficients",
    "assignment_bounds", "cost_base", "cost_increment",
    "pilot_allocation_exponent", "pilot_allocation_multiplier",
    "asymptotic_h", "tau"
  )
  missing <- setdiff(required, names(params))
  if (length(missing) > 0L) {
    stop("Missing DGP parameters: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  expected_sets <- list(1L, c(1L, 2L), c(1L, 2L, 3L))
  if (!identical(params$candidate_sets, expected_sets) ||
      !identical(params$pilot_outcome_set, c(1L, 2L, 3L))) {
    stop("The candidate collection must be {{1}, {1,2}, {1,2,3}}.", call. = FALSE)
  }
  if (!isTRUE(all.equal(params$probability_x1, 0.5)) ||
      !isTRUE(all.equal(params$assignment_bounds, c(0.1, 0.9)))) {
    stop("The covariate law or assignment-rule bounds differ from main.tex.", call. = FALSE)
  }
  if (!isTRUE(all.equal(params$secondary_treatment_shift, 0.5)) ||
      !isTRUE(all.equal(params$observational_logit_coefficient, 2)) ||
      !isTRUE(all.equal(params$outcome_treatment_coefficient, 0.9)) ||
      !isTRUE(all.equal(
        unname(params$outcome_s2_coefficients), c(1.9, 0.9)
      )) ||
      !isTRUE(all.equal(params$tau, 2.225))) {
    stop("The structural DGP differs from main.tex.", call. = FALSE)
  }
  if (!isTRUE(all.equal(params$pilot_allocation_exponent, 1 / 3)) ||
      !isTRUE(all.equal(params$pilot_allocation_multiplier, 3)) ||
      !isTRUE(all.equal(params$asymptotic_h, 0.8))) {
    stop("The pilot-allocation rate or asymptotic relative-budget ratio differs from main.tex.", call. = FALSE)
  }
  invisible(TRUE)
}

.with_preserved_rng <- function(expr) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expr)
}

.with_dgp_seed <- function(seed, expr) {
  .with_preserved_rng({
    if (length(seed) == 1L) {
      seed <- .assert_scalar_integer(seed, "seed", lower = 0L)
      set.seed(seed, kind = "L'Ecuyer-CMRG")
    } else {
      if (!is.numeric(seed) || anyNA(seed) || length(seed) != 7L) {
        stop("`seed` must be an integer seed or a 7-element L'Ecuyer state.", call. = FALSE)
      }
      RNGkind("L'Ecuyer-CMRG")
      assign(".Random.seed", as.integer(seed), envir = .GlobalEnv)
    }
    force(expr)
  })
}

make_dgp_rng_streams <- function(
    master_seed,
    stream_names = c("observational", "pilot", "final")) {
  master_seed <- .assert_scalar_integer(master_seed, "master_seed", lower = 0L)
  if (length(stream_names) < 1L || anyNA(stream_names) ||
      any(!nzchar(stream_names)) || anyDuplicated(stream_names)) {
    stop("`stream_names` must contain unique, nonempty names.", call. = FALSE)
  }
  .with_preserved_rng({
    set.seed(master_seed, kind = "L'Ecuyer-CMRG")
    state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    streams <- vector("list", length(stream_names))
    names(streams) <- stream_names
    for (i in seq_along(stream_names)) {
      streams[[i]] <- state
      state <- parallel::nextRNGStream(state)
    }
    streams
  })
}

.draw_potential_outcomes <- function(n, params) {
  n <- .assert_scalar_integer(n, "n")
  X <- stats::rbinom(n, size = 1L, prob = params$probability_x1)
  U <- stats::runif(n, min = -1, max = 1)
  V <- stats::rnorm(n)
  Z <- stats::rnorm(n)
  eps0 <- stats::rnorm(n)
  eps1 <- stats::rnorm(n)

  S1_0 <- U
  S1_1 <- U + params$secondary_treatment_shift
  S2_0 <- V
  S2_1 <- V + params$secondary_treatment_shift
  S3_0 <- V + Z
  S3_1 <- V + params$secondary_treatment_shift + Z

  a0 <- .a_wx(0, X)
  a1 <- .a_wx(1, X)
  b0 <- .b_wx(0, X, params$outcome_s2_coefficients)
  b1 <- .b_wx(1, X, params$outcome_s2_coefficients)
  Y0 <- 0.5 * X + a0 * S1_0 +
    b0 * S2_0 + eps0
  Y1 <- params$outcome_treatment_coefficient + 0.5 * X +
    a1 * S1_1 + b1 * S2_1 + eps1

  data.frame(
    unit_id = seq_len(n), X = X, U = U, V = V, Z = Z,
    eps0 = eps0, eps1 = eps1,
    S1_0 = S1_0, S1_1 = S1_1,
    S2_0 = S2_0, S2_1 = S2_1,
    S3_0 = S3_0, S3_1 = S3_1,
    Y0 = Y0, Y1 = Y1,
    check.names = FALSE
  )
}

generate_potential_outcomes <- function(
    n,
    seed,
    params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)
  .with_dgp_seed(seed, .draw_potential_outcomes(n, params))
}

.realized_column <- function(potential, prefix, W) {
  separator <- if (identical(prefix, "Y")) "" else "_"
  value0 <- potential[[paste0(prefix, separator, "0")]]
  value1 <- potential[[paste0(prefix, separator, "1")]]
  ifelse(W == 1, value1, value0)
}

.sample_result <- function(observed, potential, W, keep_truth) {
  if (!is.logical(keep_truth) || length(keep_truth) != 1L || is.na(keep_truth)) {
    stop("`keep_truth` must be TRUE or FALSE.", call. = FALSE)
  }
  truth <- if (keep_truth) {
    transform(potential, W = W)
  } else {
    NULL
  }
  list(observed = observed, truth = truth)
}

generate_observational_sample <- function(
    n,
    seed,
    params = efficientesc_dgp_parameters(),
    keep_truth = FALSE) {
  validate_dgp_parameters(params)
  .with_dgp_seed(seed, {
    potential <- .draw_potential_outcomes(n, params)
    propensity <- stats::plogis(params$observational_logit_coefficient * potential$U)
    W <- stats::rbinom(n, size = 1L, prob = propensity)
    observed <- data.frame(
      unit_id = potential$unit_id,
      Y = .realized_column(potential, "Y", W),
      W = W,
      X = potential$X,
      S1 = .realized_column(potential, "S1", W),
      S2 = .realized_column(potential, "S2", W),
      S3 = .realized_column(potential, "S3", W),
      check.names = FALSE
    )
    .sample_result(observed, potential, W, keep_truth)
  })
}

generate_pilot_sample <- function(
    n,
    seed,
    params = efficientesc_dgp_parameters(),
    keep_truth = FALSE) {
  validate_dgp_parameters(params)
  .with_dgp_seed(seed, {
    potential <- .draw_potential_outcomes(n, params)
    W <- stats::rbinom(n, size = 1L, prob = 0.5)
    observed <- data.frame(
      unit_id = potential$unit_id,
      W = W,
      X = potential$X,
      S1 = .realized_column(potential, "S1", W),
      S2 = .realized_column(potential, "S2", W),
      S3 = .realized_column(potential, "S3", W),
      check.names = FALSE
    )
    .sample_result(observed, potential, W, keep_truth)
  })
}

assignment_probability <- function(rule, x, bounds = c(0.1, 0.9)) {
  .assert_binary(x, "x")
  probability <- if (is.function(rule)) {
    rule(x)
  } else {
    if (!is.numeric(rule) || length(rule) != 2L || anyNA(rule)) {
      stop("`rule` must be a function or numeric c(p0, p1).", call. = FALSE)
    }
    unname(rule[x + 1L])
  }
  if (!is.numeric(probability) || length(probability) != length(x) ||
      anyNA(probability) || any(probability < bounds[1L]) ||
      any(probability > bounds[2L])) {
    stop("Assignment probabilities violate the prescribed bounds.", call. = FALSE)
  }
  as.numeric(probability)
}

generate_final_sample <- function(
    n,
    A,
    assignment_rule,
    seed,
    params = efficientesc_dgp_parameters(),
    keep_truth = FALSE) {
  validate_dgp_parameters(params)
  A <- .normalize_outcome_set(A, params)
  .with_dgp_seed(seed, {
    potential <- .draw_potential_outcomes(n, params)
    probability <- assignment_probability(
      assignment_rule,
      potential$X,
      params$assignment_bounds
    )
    W <- stats::rbinom(n, size = 1L, prob = probability)
    observed <- data.frame(
      unit_id = potential$unit_id,
      W = W,
      X = potential$X,
      check.names = FALSE
    )
    for (k in A) {
      observed[[paste0("S", k)]] <- .realized_column(
        potential,
        paste0("S", k),
        W
      )
    }
    .sample_result(observed, potential, W, keep_truth)
  })
}

# Common-random-number pool for comparing final experimental designs.  The
# pool is generated after planning and is independent of the observational and
# pilot samples.  Estimators receive only the observed realization returned by
# `realize_final_sample_from_crn_pool`, never this latent pool.
generate_final_crn_pool <- function(
    n,
    potential_seed,
    assignment_seed,
    params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)
  n <- .assert_scalar_integer(n, "n")
  potential <- generate_potential_outcomes(n, potential_seed, params)
  assignment_uniform <- .with_dgp_seed(assignment_seed, stats::runif(n))
  structure(
    list(
      potential = potential,
      assignment_uniform = assignment_uniform
    ),
    class = "efficientesc_final_crn_pool"
  )
}

realize_final_sample_from_crn_pool <- function(
    pool,
    n,
    A,
    assignment_rule,
    params = efficientesc_dgp_parameters(),
    keep_truth = FALSE) {
  validate_dgp_parameters(params)
  if (!inherits(pool, "efficientesc_final_crn_pool") ||
      !is.data.frame(pool$potential) ||
      !is.numeric(pool$assignment_uniform) ||
      nrow(pool$potential) != length(pool$assignment_uniform)) {
    stop("`pool` must be a valid EfficientESC final CRN pool.", call. = FALSE)
  }
  n <- .assert_scalar_integer(n, "n")
  if (n > nrow(pool$potential)) {
    stop("`n` cannot exceed the size of the final CRN pool.", call. = FALSE)
  }
  A <- .normalize_outcome_set(A, params)
  potential <- pool$potential[seq_len(n), , drop = FALSE]
  probability <- assignment_probability(
    assignment_rule, potential$X, params$assignment_bounds
  )
  W <- as.integer(pool$assignment_uniform[seq_len(n)] <= probability)
  observed <- data.frame(
    unit_id = potential$unit_id,
    W = W,
    X = potential$X,
    check.names = FALSE
  )
  for (k in A) {
    observed[[paste0("S", k)]] <- .realized_column(
      potential, paste0("S", k), W
    )
  }
  .sample_result(observed, potential, W, keep_truth)
}

measurement_cost <- function(A, params = efficientesc_dgp_parameters()) {
  A <- .normalize_outcome_set(A, params)
  params$cost_base + sum(params$cost_increment[as.character(A)])
}

# Finite-B simulation allocation in Section sec:simulation and
# Appendix app:simulation-dgp of main.tex.
simulation_budget_allocation <- function(
    B,
    params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)
  if (length(B) != 1L || !is.numeric(B) || is.na(B) || !is.finite(B) || B <= 0) {
    stop("`B` must be one positive finite total experimental budget.", call. = FALSE)
  }
  pilot_cost <- measurement_cost(params$pilot_outcome_set, params)
  effective_pilot_budget <- B / pilot_cost
  lambda_pilot <- params$pilot_allocation_multiplier *
    effective_pilot_budget^(-params$pilot_allocation_exponent)
  if (lambda_pilot >= 1) {
    stop("`B` is too small to give a pilot fraction strictly below one.", call. = FALSE)
  }
  n_obs <- floor(params$asymptotic_h * B)
  n_pilot <- floor(
    params$pilot_allocation_multiplier *
      effective_pilot_budget^(1 - params$pilot_allocation_exponent)
  )
  final_budget <- (1 - lambda_pilot) * B
  h_n <- n_obs / final_budget
  list(
    B = as.numeric(B),
    n_obs = as.integer(n_obs),
    pilot_cost = pilot_cost,
    effective_pilot_budget = effective_pilot_budget,
    lambda_pilot = lambda_pilot,
    n_pilot = as.integer(n_pilot),
    final_budget = final_budget,
    h_n = h_n
  )
}

unit_cost <- function(A, w, x, params = efficientesc_dgp_parameters()) {
  .assert_binary(w, "w")
  .assert_binary(x, "x")
  n <- max(length(w), length(x))
  if (!(length(w) %in% c(1L, n)) || !(length(x) %in% c(1L, n))) {
    stop("`w` and `x` must have compatible lengths.", call. = FALSE)
  }
  rep(measurement_cost(A, params), n)
}

expected_measurement_cost <- function(
    A,
    assignment_rule,
    params = efficientesc_dgp_parameters()) {
  # In this fixed DGP c_1(A, x) = c_0(A, x) = c(A), so the expectation
  # is exactly c(A) for every admissible assignment rule.
  assignment_probability(assignment_rule, c(0, 1), params$assignment_bounds)
  measurement_cost(A, params)
}

true_density_ratio <- function(x) {
  .assert_binary(x, "x")
  rep(1, length(x))
}

true_latent_propensity <- function(
    w, s1, params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)
  .assert_binary(w, "w")
  if (!is.numeric(s1) || anyNA(s1)) {
    stop("`s1` must be numeric and nonmissing.", call. = FALSE)
  }
  if (length(w) == 1L) {
    w <- rep(w, length(s1))
  }
  if (length(w) != length(s1)) {
    stop("`w` and `s1` must have compatible lengths.", call. = FALSE)
  }
  ifelse(
    w == 1,
    stats::plogis(params$observational_logit_coefficient *
                   (s1 - params$secondary_treatment_shift)),
    1 - stats::plogis(params$observational_logit_coefficient * s1)
  )
}

true_mu <- function(A, w, s1, s2 = NULL, x,
                    params = efficientesc_dgp_parameters()) {
  A <- .normalize_outcome_set(A, params)
  .assert_binary(w, "w")
  .assert_binary(x, "x")
  if (!is.numeric(s1) || anyNA(s1)) {
    stop("`s1` must be numeric and nonmissing.", call. = FALSE)
  }
  a <- .a_wx(w, x)
  b <- .b_wx(w, x, params$outcome_s2_coefficients)
  if (identical(A, 1L)) {
    return(
      params$outcome_treatment_coefficient * w + 0.5 * x + a * s1 +
        b * params$secondary_treatment_shift * w
    )
  }
  if (is.null(s2) || !is.numeric(s2) || anyNA(s2)) {
    stop("`s2` is required for outcome sets containing S2.", call. = FALSE)
  }
  params$outcome_treatment_coefficient * w + 0.5 * x + a * s1 +
    b * s2
}

true_projected_mu <- function(A, w, x,
                              params = efficientesc_dgp_parameters()) {
  .normalize_outcome_set(A, params)
  .assert_binary(w, "w")
  .assert_binary(x, "x")
  params$outcome_treatment_coefficient * w + 0.5 * x +
    params$secondary_treatment_shift * w * (
      .a_wx(w, x) + .b_wx(w, x, params$outcome_s2_coefficients)
    )
}

.population_moment_m <- function(A, w, x, params) {
  A <- .normalize_outcome_set(A, params)
  a <- .a_wx(w, x)
  b <- .b_wx(w, x, params$outcome_s2_coefficients)
  a^2 / 3 + if (2L %in% A) b^2 else 0
}

population_truth <- function(params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)

  eta <- params$observational_logit_coefficient
  q <- 1 + sinh(eta) / eta
  effect_by_x <- setNames(
    params$outcome_treatment_coefficient +
      params$secondary_treatment_shift * (
        .a_wx(1, c(0, 1)) +
          .b_wx(1, c(0, 1), params$outcome_s2_coefficients)
      ),
    c("0", "1")
  )
  effect_variance <- stats::var(effect_by_x) / 2
  rows <- lapply(params$candidate_sets, function(A) {
    label <- outcome_set_label(A, params)
    residual_variance <- if (identical(A, 1L)) {
      c(
        treated = mean(1 + .b_wx(
          1, c(0, 1), params$outcome_s2_coefficients
        )^2),
        control = mean(1 + .b_wx(
          0, c(0, 1), params$outcome_s2_coefficients
        )^2)
      )
    } else {
      c(treated = 1, control = 1)
    }
    vo <- q * sum(residual_variance) + effect_variance
    m10 <- .population_moment_m(A, 1, 0, params)
    m00 <- .population_moment_m(A, 0, 0, params)
    m11 <- .population_moment_m(A, 1, 1, params)
    m01 <- .population_moment_m(A, 0, 1, params)
    p0 <- sqrt(m10) / (sqrt(m10) + sqrt(m00))
    p1 <- sqrt(m11) / (sqrt(m11) + sqrt(m01))
    p0 <- min(max(p0, params$assignment_bounds[1L]), params$assignment_bounds[2L])
    p1 <- min(max(p1, params$assignment_bounds[1L]), params$assignment_bounds[2L])
    ve <- 0.5 * (
      m10 / p0 + m00 / (1 - p0) +
      m11 / p1 + m01 / (1 - p1)
    )
    cost <- measurement_cost(A, params)
    data.frame(
      A = label, p0 = p0, p1 = p1, V_O = vo,
      cost = cost, V_E = ve,
      asymptotic_variance = vo + params$asymptotic_h * cost * ve,
      stringsAsFactors = FALSE
    )
  })
  oracle_table <- do.call(rbind, rows)
  oracle_index <- which.min(oracle_table$asymptotic_variance)
  rownames(oracle_table) <- NULL
  list(
    tau = mean(effect_by_x),
    effect_by_x = effect_by_x,
    effect_variance = effect_variance,
    density_ratio = c(`0` = 1, `1` = 1),
    q = q,
    oracle_table = oracle_table,
    oracle_design = oracle_table[oracle_index, , drop = FALSE]
  )
}

finite_budget_truth <- function(
    h_n,
    params = efficientesc_dgp_parameters()) {
  validate_dgp_parameters(params)
  if (length(h_n) != 1L || is.na(h_n) || !is.finite(h_n) || h_n <= 0) {
    stop("`h_n` must be one positive finite number.", call. = FALSE)
  }
  truth <- population_truth(params)
  table <- truth$oracle_table
  table$finite_budget_criterion <-
    table$V_O + h_n * table$cost * table$V_E
  reference_index <- which.min(table$finite_budget_criterion)
  list(
    h_n = h_n,
    table = table,
    reference_design = table[reference_index, , drop = FALSE]
  )
}

integer_normalized_variance_truth <- function(V_O, V_E, n_obs, n_final) {
  if (any(!is.finite(c(V_O, V_E, n_obs, n_final))) ||
      any(c(V_O, V_E) < 0) || n_obs <= 0 || n_final <= 0) {
    stop("Variance components must be nonnegative and sample sizes positive.", call. = FALSE)
  }
  V_O + n_obs / n_final * V_E
}

main_tex_population_targets <- function() {
  # Fixed published calibration targets.  These values are validation data,
  # never inputs to a Monte Carlo estimator or sample generator.
  data.frame(
    A = c("{1}", "{1,2}", "{1,2,3}"),
    p0 = c(0.800000000000, 0.701702388319, 0.701702388319),
    p1 = c(0.200000000000, 0.298297611681, 0.298297611681),
    V_O = c(18.45284690919, 6.01748540785, 6.01748540785),
    cost = c(1.00, 1.15, 1.30),
    V_E = c(2.083333333333, 10.039543987952, 10.039543987952),
    asymptotic_variance = c(20.119513575857, 15.253865876768, 16.458611155323),
    stringsAsFactors = FALSE
  )
}

default_dgp_validation_tolerances <- function() {
  c(
    structural = 1e-12,
    truth = 1e-12,
    integration = 1e-9,
    cost = 1e-12,
    assignment = 1e-6,
    variance = 1e-6,
    criterion = 1e-6,
    independence_correlation = 0.02
  )
}

.validation_row <- function(check, actual, expected, tolerance) {
  error <- abs(actual - expected)
  data.frame(
    check = check,
    actual = as.numeric(actual),
    expected = as.numeric(expected),
    abs_error = as.numeric(error),
    tolerance = as.numeric(tolerance),
    passed = is.finite(error) && error <= tolerance,
    stringsAsFactors = FALSE
  )
}

validate_dgp <- function(
    params = efficientesc_dgp_parameters(),
    master_seed = 20260823L,
    n_independence = 100000L,
    tolerances = default_dgp_validation_tolerances()) {
  validate_dgp_parameters(params)
  n_independence <- .assert_scalar_integer(n_independence, "n_independence")
  required_tolerances <- names(default_dgp_validation_tolerances())
  if (!all(required_tolerances %in% names(tolerances)) ||
      anyNA(tolerances[required_tolerances]) ||
      any(tolerances[required_tolerances] < 0)) {
    stop("`tolerances` is missing a required nonnegative tolerance.", call. = FALSE)
  }

  streams <- make_dgp_rng_streams(
    master_seed,
    c("structural", "observational", "pilot", "final")
  )
  potential <- generate_potential_outcomes(5000L, streams$structural, params)
  structural_errors <- c(
    S1_0 = max(abs(potential$S1_0 - potential$U)),
    S1_1 = max(abs(potential$S1_1 - (potential$U + 0.5))),
    S2_0 = max(abs(potential$S2_0 - potential$V)),
    S2_1 = max(abs(potential$S2_1 - (potential$V + 0.5))),
    S3_0 = max(abs(potential$S3_0 - (potential$V + potential$Z))),
    S3_1 = max(abs(potential$S3_1 - (potential$V + 0.5 + potential$Z))),
    Y0 = max(abs(
      potential$Y0 -
        (0.5 * potential$X + .a_wx(0, potential$X) * potential$S1_0 +
           .b_wx(0, potential$X, params$outcome_s2_coefficients) *
             potential$S2_0 + potential$eps0)
    )),
    Y1 = max(abs(
      potential$Y1 -
        (0.9 + 0.5 * potential$X + .a_wx(1, potential$X) * potential$S1_1 +
           .b_wx(1, potential$X, params$outcome_s2_coefficients) *
             potential$S2_1 + potential$eps1)
    ))
  )

  observational <- generate_observational_sample(
    n_independence, streams$observational, params, keep_truth = TRUE
  )
  pilot <- generate_pilot_sample(
    n_independence, streams$pilot, params, keep_truth = TRUE
  )
  final <- generate_final_sample(
    n_independence, c(1L, 2L), c(0.701702388, 0.298297612),
    streams$final, params, keep_truth = TRUE
  )

  forbidden <- c(
    "U", "V", "Z", "eps0", "eps1", "Y0", "Y1", "Y",
    "S1_0", "S1_1", "S2_0", "S2_1", "S3_0", "S3_1"
  )
  pilot_leaks <- length(intersect(names(pilot$observed), forbidden))
  final_leaks <- length(intersect(names(final$observed), forbidden))
  final_columns_ok <- identical(
    names(final$observed), c("unit_id", "W", "X", "S1", "S2")
  )

  latent_columns <- c("U", "V", "Z", "eps0", "eps1")
  pair_names <- list(
    observational_pilot = c("observational", "pilot"),
    observational_final = c("observational", "final"),
    pilot_final = c("pilot", "final")
  )
  truth_samples <- list(
    observational = observational$truth,
    pilot = pilot$truth,
    final = final$truth
  )
  cross_correlations <- unlist(lapply(pair_names, function(pair) {
    correlation_matrix <- stats::cor(
      truth_samples[[pair[1L]]][latent_columns],
      truth_samples[[pair[2L]]][latent_columns]
    )
    values <- as.vector(correlation_matrix)
    names(values) <- as.vector(outer(
      rownames(correlation_matrix),
      colnames(correlation_matrix),
      paste,
      sep = "_vs_"
    ))
    values
  }))
  max_cross_correlation <- max(abs(cross_correlations))

  truth <- population_truth(params)
  truth_schema_ok <- all(
    c("asymptotic_variance") %in% names(truth$oracle_table)
  ) && all(
    c("asymptotic_variance") %in% names(truth$oracle_design)
  )
  targets <- main_tex_population_targets()
  calculated <- truth$oracle_table
  matched <- match(targets$A, calculated$A)

  expit <- function(u) {
    stats::plogis(params$observational_logit_coefficient * u)
  }
  p_treated <- stats::integrate(
    function(u) 0.5 * expit(u), -1, 1,
    subdivisions = 1000L, rel.tol = 1e-13, abs.tol = 1e-13
  )$value
  eu_treated <- stats::integrate(
    function(u) 0.5 * u * expit(u), -1, 1,
    subdivisions = 1000L, rel.tol = 1e-13, abs.tol = 1e-13
  )$value / p_treated
  q_integrated <- stats::integrate(
    function(u) 0.5 / expit(u), -1, 1,
    subdivisions = 1000L, rel.tol = 1e-13, abs.tol = 1e-13
  )$value
  allocation_1000 <- simulation_budget_allocation(1000, params)
  allocation_500 <- simulation_budget_allocation(625, params)
  finite_truth_500 <- finite_budget_truth(allocation_500$h_n, params)
  allocation_10000 <- simulation_budget_allocation(12500, params)
  finite_truth_10000 <- finite_budget_truth(allocation_10000$h_n, params)
  finite_reference_grid <- vapply(
    seq.int(500L, 10000L, by = 500L),
    function(n_obs) {
      allocation <- simulation_budget_allocation(
        n_obs / params$asymptotic_h, params
      )
      finite_budget_truth(allocation$h_n, params)$reference_design$A
    },
    character(1L)
  )
  m_high <- .population_moment_m(c(1L, 2L), 1, 0, params)
  m_low <- .population_moment_m(c(1L, 2L), 0, 0, params)
  balanced_ve_A12 <- 0.5 * (
    m_high / 0.5 + m_low / 0.5 + m_low / 0.5 + m_high / 0.5
  )
  A12_index <- match("{1,2}", truth$oracle_table$A)
  balanced_asymptotic_variance_A12 <- truth$oracle_table$V_O[A12_index] +
    params$asymptotic_h *
      truth$oracle_table$cost[A12_index] * balanced_ve_A12
  allocation_large <- simulation_budget_allocation(2.5e9, params)
  crn_pool <- generate_final_crn_pool(
    5000L, master_seed + 101L, master_seed + 102L, params
  )
  crn_A1 <- realize_final_sample_from_crn_pool(
    crn_pool, 4000L, 1L, c(0.5, 0.5), params
  )$observed
  crn_A12 <- realize_final_sample_from_crn_pool(
    crn_pool, 4000L, c(1L, 2L), c(0.5, 0.5), params
  )$observed

  checks <- list()
  add <- function(row) checks[[length(checks) + 1L]] <<- row
  add(.validation_row(
    "truth_schema_separates_asymptotic_variance",
    truth_schema_ok, 1, 0
  ))
  for (name in names(structural_errors)) {
    add(.validation_row(
      paste0("structural_", name), structural_errors[[name]], 0,
      tolerances[["structural"]]
    ))
  }
  add(.validation_row("pilot_truth_column_leaks", pilot_leaks, 0, 0))
  add(.validation_row("final_truth_column_leaks", final_leaks, 0, 0))
  add(.validation_row("final_observed_columns_exact", final_columns_ok, 1, 0))
  add(.validation_row(
    "max_cross_sample_latent_correlation", max_cross_correlation, 0,
    tolerances[["independence_correlation"]]
  ))
  add(.validation_row("tau", truth$tau, 2.225, tolerances[["truth"]]))
  add(.validation_row(
    "conditional_effect_x0", truth$effect_by_x[["0"]], 2.85,
    tolerances[["truth"]]
  ))
  add(.validation_row(
    "conditional_effect_x1", truth$effect_by_x[["1"]], 1.60,
    tolerances[["truth"]]
  ))
  add(.validation_row(
    "conditional_effect_variance", truth$effect_variance, 0.390625,
    tolerances[["truth"]]
  ))
  add(.validation_row("density_ratio_x0", truth$density_ratio[["0"]], 1, 0))
  add(.validation_row("density_ratio_x1", truth$density_ratio[["1"]], 1, 0))
  add(.validation_row("allocation_n_B1000", allocation_1000$n_obs, 800, 0))
  add(.validation_row("allocation_pilot_n_B1000", allocation_1000$n_pilot, 251, 0))
  add(.validation_row(
    "allocation_lambda_B1000", allocation_1000$lambda_pilot,
    0.327417864918332, tolerances[["truth"]]
  ))
  add(.validation_row(
    "allocation_h_n_B1000", allocation_1000$h_n,
    1.189445806351755, tolerances[["truth"]]
  ))
  add(.validation_row(
    "allocation_h_n_converges_to_0.8", allocation_large$h_n,
    0.8, 2e-3
  ))
  add(.validation_row(
    "crn_common_X", identical(crn_A1$X, crn_A12$X), 1, 0
  ))
  add(.validation_row(
    "crn_common_assignment_under_same_rule",
    identical(crn_A1$W, crn_A12$W), 1, 0
  ))
  add(.validation_row(
    "crn_observed_data_exclude_Y_and_truth",
    !any(c("Y", forbidden) %in% names(crn_A12)), 1, 0
  ))
  add(.validation_row(
    "q_numerical_integration", q_integrated, truth$q,
    tolerances[["integration"]]
  ))
  add(.validation_row(
    "q_main_tex", truth$q, 2.813430203924,
    tolerances[["integration"]]
  ))
  add(.validation_row(
    "M_high_A12", m_high, 4.943333333333,
    tolerances[["variance"]]
  ))
  add(.validation_row(
    "M_low_A12", m_low, 0.893333333333,
    tolerances[["variance"]]
  ))
  add(.validation_row(
    "E_U_given_W1_numerical_integration", eu_treated, 0.281200736688,
    5e-7
  ))
  for (i in seq_len(nrow(targets))) {
    j <- matched[i]
    label <- targets$A[i]
    add(.validation_row(
      paste0("cost_", label), calculated$cost[j], targets$cost[i],
      tolerances[["cost"]]
    ))
    add(.validation_row(
      paste0("oracle_p0_", label), calculated$p0[j], targets$p0[i],
      tolerances[["assignment"]]
    ))
    add(.validation_row(
      paste0("oracle_p1_", label), calculated$p1[j], targets$p1[i],
      tolerances[["assignment"]]
    ))
    add(.validation_row(
      paste0("V_O_", label), calculated$V_O[j], targets$V_O[i],
      tolerances[["variance"]]
    ))
    add(.validation_row(
      paste0("V_E_", label), calculated$V_E[j], targets$V_E[i],
      tolerances[["variance"]]
    ))
    add(.validation_row(
      paste0("asymptotic_variance_", label),
      calculated$asymptotic_variance[j], targets$asymptotic_variance[i],
      tolerances[["criterion"]]
    ))
  }
  add(.validation_row(
    "oracle_design_is_{1,2}", truth$oracle_design$A == "{1,2}", 1, 0
  ))
  add(.validation_row(
    "balanced_V_E_{1,2}", balanced_ve_A12, 11.673333333333,
    tolerances[["variance"]]
  ))
  add(.validation_row(
    "balanced_asymptotic_variance_h08_{1,2}",
    balanced_asymptotic_variance_A12, 16.7569520745,
    tolerances[["criterion"]]
  ))
  finite_targets_500 <- c(21.153871726216, 20.986101127475, 22.938529264818)
  for (i in seq_len(nrow(finite_truth_500$table))) {
    add(.validation_row(
      paste0("finite_budget_criterion_n500_", finite_truth_500$table$A[i]),
      finite_truth_500$table$finite_budget_criterion[i], finite_targets_500[i],
      tolerances[["criterion"]]
    ))
  }
  add(.validation_row(
    "finite_reference_all_n500_to_n10000_is_{1,2}",
    all(finite_reference_grid == "{1,2}"), 1, 0
  ))
  add(.validation_row(
    "allocation_pilot_n_n10000", allocation_10000$n_pilot, 1356, 0
  ))
  add(.validation_row(
    "allocation_h_n_n10000", allocation_10000$h_n, 0.931402314172187,
    tolerances[["truth"]]
  ))
  finite_targets_10000 <- c(20.393268397048, 16.770968087004, 18.173596262546)
  for (i in seq_len(nrow(finite_truth_10000$table))) {
    add(.validation_row(
      paste0("finite_budget_criterion_n10000_", finite_truth_10000$table$A[i]),
      finite_truth_10000$table$finite_budget_criterion[i], finite_targets_10000[i],
      tolerances[["criterion"]]
    ))
  }
  add(.validation_row(
    "finite_reference_n10000_is_{1,2}",
    finite_truth_10000$reference_design$A == "{1,2}", 1, 0
  ))

  result <- do.call(rbind, checks)
  rownames(result) <- NULL
  attr(result, "rng_streams_distinct") <- length(unique(vapply(
    streams,
    function(state) paste(state, collapse = ":"),
    character(1L)
  ))) == length(streams)
  attr(result, "cross_sample_correlations") <- cross_correlations
  attr(result, "population_truth") <- truth
  class(result) <- c("efficientesc_dgp_validation", class(result))
  result
}

print.efficientesc_dgp_validation <- function(x, ...) {
  print.data.frame(x, ...)
  cat(sprintf(
    "\nPassed: %d/%d; independent RNG streams distinct: %s\n",
    sum(x$passed), nrow(x),
    if (isTRUE(attr(x, "rng_streams_distinct"))) "yes" else "no"
  ))
  invisible(x)
}
