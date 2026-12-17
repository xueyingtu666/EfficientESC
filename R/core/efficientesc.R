# EfficientESC scores, nuisance estimation, design learning, and estimation.
#
# Each public mathematical function below cites the corresponding equation
# label in main.tex.  Feasible routines consume observed data only.  Oracle
# routines have an explicit `oracle_` prefix and return distinct S3 classes.

.esc_require_dgp <- function() {
  required <- c(
    "efficientesc_dgp_parameters", "outcome_set_label",
    "assignment_probability", "unit_cost", "population_truth"
  )
  missing <- required[!vapply(required, exists, logical(1L), mode = "function")]
  if (length(missing) > 0L) {
    stop("Source R/dgp.R before R/efficientesc.R.", call. = FALSE)
  }
  invisible(TRUE)
}

default_efficientesc_spec <- function() {
  list(
    K_plan = 2L,
    L_final = 2L,
    delta = 0.01,
    epsilon = 0.05,
    r_bounds = c(0.1, 10),
    assignment_bounds = c(0.1, 0.9),
    alpha = 0.05,
    optimizer_control = list(maxit = 500L, factr = 1e7)
  )
}

.esc_outcome_columns <- function(A) paste0("S", as.integer(A))

.esc_forbidden_truth_columns <- function(include_observed_y = FALSE) {
  columns <- c(
    "U", "V", "Z", "eps0", "eps1", "Y0", "Y1",
    "S1_0", "S1_1", "S2_0", "S2_1", "S3_0", "S3_1"
  )
  if (include_observed_y) c(columns, "Y") else columns
}

.validate_feasible_data <- function(data, A, sample = c("observational", "experimental")) {
  .esc_require_dgp()
  sample <- match.arg(sample)
  params <- efficientesc_dgp_parameters()
  A <- sort(unique(as.integer(A)))
  outcome_set_label(A, params)
  required <- c(if (sample == "observational") "Y", "W", "X", .esc_outcome_columns(A))
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) {
    stop(
      sprintf("Missing %s columns: %s.", sample, paste(missing, collapse = ", ")),
      call. = FALSE
    )
  }
  forbidden <- .esc_forbidden_truth_columns(sample == "experimental")
  leaked <- intersect(names(data), forbidden)
  if (length(leaked) > 0L) {
    stop(
      sprintf("Feasible %s data contain forbidden truth columns: %s.",
              sample, paste(leaked, collapse = ", ")),
      call. = FALSE
    )
  }
  if (anyNA(data[required])) {
    stop(sprintf("%s data contain missing required values.", sample), call. = FALSE)
  }
  if (any(!data$W %in% c(0, 1)) || any(!data$X %in% c(0, 1))) {
    stop("W and X must be binary.", call. = FALSE)
  }
  invisible(TRUE)
}

.esc_clip <- function(x, lower, upper) pmin(pmax(x, lower), upper)

.esc_formula <- function(response, A = NULL, interaction = TRUE) {
  terms <- "X"
  if (!is.null(A)) {
    s_columns <- .esc_outcome_columns(A)
    terms <- c(terms, s_columns)
    if (interaction) terms <- c(terms, paste0("X:", s_columns))
  }
  stats::as.formula(paste(response, "~", paste(terms, collapse = " + ")))
}

.fit_numeric_model <- function(data, response, formula) {
  fallback <- mean(data[[response]])
  if (nrow(data) < 2L || !is.finite(fallback)) {
    stop("Insufficient training observations for a nuisance regression.", call. = FALSE)
  }
  fit <- tryCatch(
    stats::lm(formula, data = data),
    error = function(e) NULL
  )
  structure(list(fit = fit, fallback = fallback), class = "esc_numeric_model")
}

.fit_binary_model <- function(data, response, formula) {
  fallback <- mean(data[[response]])
  if (nrow(data) < 2L || !is.finite(fallback)) {
    stop("Insufficient training observations for a binary nuisance model.", call. = FALSE)
  }
  fit <- if (fallback %in% c(0, 1)) {
    NULL
  } else {
    suppressWarnings(tryCatch(
      stats::glm(formula, data = data, family = stats::binomial()),
      error = function(e) NULL
    ))
  }
  structure(list(fit = fit, fallback = fallback), class = "esc_binary_model")
}

.predict_numeric_model <- function(model, newdata) {
  prediction <- if (is.null(model$fit)) {
    rep(model$fallback, nrow(newdata))
  } else {
    suppressWarnings(stats::predict(model$fit, newdata = newdata))
  }
  prediction[!is.finite(prediction)] <- model$fallback
  as.numeric(prediction)
}

.predict_binary_model <- function(model, newdata) {
  prediction <- if (is.null(model$fit)) {
    rep(model$fallback, nrow(newdata))
  } else {
    suppressWarnings(stats::predict(model$fit, newdata = newdata, type = "response"))
  }
  prediction[!is.finite(prediction)] <- model$fallback
  as.numeric(prediction)
}

.esc_arm_data <- function(data, w) data[data$W == w, , drop = FALSE]

# Nuisance collection eta_A: eq:nuisance-collection.
# rho observed-data representation and clipping: eq:propensity-clipping.
# r observed-data representation and clipping: eq:density-ratio-clipping.
fit_feasible_nuisance_bundle <- function(
    observational,
    experimental,
    A,
    stage = c("planning", "final"),
    fold = 1L,
    fit_id = NULL,
    spec = default_efficientesc_spec()) {
  stage <- match.arg(stage)
  .validate_feasible_data(observational, A, "observational")
  .validate_feasible_data(experimental, A, "experimental")
  A <- sort(unique(as.integer(A)))
  if (nrow(observational) < 10L || nrow(experimental) < 10L) {
    stop("At least 10 observations from each sample are required per training fold.", call. = FALSE)
  }
  if (is.null(fit_id)) {
    fit_id <- paste(stage, outcome_set_label(A), fold, sep = ":")
  }

  mu <- vector("list", 2L)
  a_model <- vector("list", 2L)
  b_model <- vector("list", 2L)
  e_model <- vector("list", 2L)
  mu_bar <- vector("list", 2L)
  pooled <- rbind(
    transform(observational[c("W", "X", .esc_outcome_columns(A))], G = 1),
    transform(experimental[c("W", "X", .esc_outcome_columns(A))], G = 0)
  )

  for (w in 0:1) {
    index <- w + 1L
    obs_w <- .esc_arm_data(observational, w)
    exp_w <- .esc_arm_data(experimental, w)
    pooled_w <- .esc_arm_data(pooled, w)
    if (nrow(obs_w) < 5L || nrow(exp_w) < 5L) {
      stop(sprintf("Treatment arm %d is too small in a training fold.", w), call. = FALSE)
    }
    mu[[index]] <- .fit_numeric_model(obs_w, "Y", .esc_formula("Y", A, TRUE))
    a_model[[index]] <- .fit_binary_model(
      pooled_w, "G", .esc_formula("G", A, TRUE)
    )
    b_model[[index]] <- .fit_binary_model(
      pooled_w, "G", stats::as.formula("G ~ X")
    )
    e_data <- transform(observational, arm_indicator = as.integer(W == w))
    e_model[[index]] <- .fit_binary_model(
      e_data, "arm_indicator", stats::as.formula("arm_indicator ~ X")
    )
    projected_data <- exp_w
    projected_data$pseudo_mu <- .predict_numeric_model(mu[[index]], exp_w)
    mu_bar[[index]] <- .fit_numeric_model(
      projected_data, "pseudo_mu", stats::as.formula("pseudo_mu ~ X")
    )
  }

  pooled_all <- rbind(
    transform(observational[c("X")], G = 1),
    transform(experimental[c("X")], G = 0)
  )
  t_model <- .fit_binary_model(pooled_all, "G", stats::as.formula("G ~ X"))

  structure(
    list(
      mode = "feasible", stage = stage, fold = as.integer(fold),
      fit_id = as.character(fit_id), A = A, mu = mu, mu_bar = mu_bar,
      a = a_model, b = b_model, e = e_model, t = t_model,
      pi_observational = nrow(observational) / (nrow(observational) + nrow(experimental)),
      spec = spec
    ),
    class = "efficientesc_feasible_nuisance"
  )
}

predict_feasible_nuisances <- function(bundle, newdata) {
  if (!inherits(bundle, "efficientesc_feasible_nuisance") || bundle$mode != "feasible") {
    stop("`bundle` must come from fit_feasible_nuisance_bundle().", call. = FALSE)
  }
  required <- c("W", "X", .esc_outcome_columns(bundle$A))
  if (!all(required %in% names(newdata)) || anyNA(newdata[required])) {
    stop("Prediction data do not contain the required observed columns.", call. = FALSE)
  }
  spec <- bundle$spec
  result <- data.frame(row_id = seq_len(nrow(newdata)))
  for (w in 0:1) {
    index <- w + 1L
    result[[paste0("mu", w)]] <- .predict_numeric_model(bundle$mu[[index]], newdata)
    result[[paste0("mu_bar", w)]] <- .predict_numeric_model(bundle$mu_bar[[index]], newdata)
    a_hat <- .esc_clip(
      .predict_binary_model(bundle$a[[index]], newdata), spec$delta, 1 - spec$delta
    )
    b_hat <- .esc_clip(
      .predict_binary_model(bundle$b[[index]], newdata), spec$delta, 1 - spec$delta
    )
    e_hat <- .esc_clip(
      .predict_binary_model(bundle$e[[index]], newdata), spec$epsilon, 1 - spec$epsilon
    )
    rho_raw <- a_hat / (1 - a_hat) * (1 - b_hat) / b_hat * e_hat
    result[[paste0("rho", w)]] <- .esc_clip(
      rho_raw, spec$epsilon, 1 - spec$epsilon
    )
  }
  t_hat <- .esc_clip(
    .predict_binary_model(bundle$t, newdata), spec$delta, 1 - spec$delta
  )
  pi_hat <- bundle$pi_observational
  r_raw <- (1 - pi_hat) / pi_hat * t_hat / (1 - t_hat)
  result$r <- .esc_clip(r_raw, spec$r_bounds[1L], spec$r_bounds[2L])
  result <- result[c("row_id", "mu1", "mu0", "mu_bar1", "mu_bar0",
                     "rho1", "rho0", "r")]
  attr(result, "mode") <- "feasible"
  attr(result, "fit_id") <- bundle$fit_id
  result
}

.esc_make_folds <- function(n, K, seed_state) {
  K <- as.integer(K)
  if (length(K) != 1L || is.na(K) || K < 2L || n < 2L * K) {
    stop("K must be >= 2 and each sample must contain at least 2K rows.", call. = FALSE)
  }
  .with_dgp_seed(seed_state, sample(rep(seq_len(K), length.out = n)))
}

# Planning cross-fitting: subsec:pbdl. Final cross-fitting: subsec:final_estimation.
crossfit_feasible_nuisances <- function(
    observational,
    experimental,
    A,
    K = 2L,
    seed = 1L,
    stage = c("planning", "final"),
    spec = default_efficientesc_spec()) {
  stage <- match.arg(stage)
  .validate_feasible_data(observational, A, "observational")
  .validate_feasible_data(experimental, A, "experimental")
  A <- sort(unique(as.integer(A)))
  streams <- make_dgp_rng_streams(seed, c("observational_folds", "experimental_folds"))
  obs_fold <- .esc_make_folds(nrow(observational), K, streams[[1L]])
  exp_fold <- .esc_make_folds(nrow(experimental), K, streams[[2L]])
  prediction_names <- c("mu1", "mu0", "mu_bar1", "mu_bar0", "rho1", "rho0", "r")
  obs_predictions <- as.data.frame(matrix(NA_real_, nrow(observational), length(prediction_names)))
  exp_predictions <- as.data.frame(matrix(NA_real_, nrow(experimental), length(prediction_names)))
  names(obs_predictions) <- prediction_names
  names(exp_predictions) <- prediction_names
  audit <- vector("list", K)

  for (k in seq_len(K)) {
    obs_train <- which(obs_fold != k)
    exp_train <- which(exp_fold != k)
    obs_eval <- which(obs_fold == k)
    exp_eval <- which(exp_fold == k)
    fit_id <- paste(stage, outcome_set_label(A), seed, k, sep = ":")
    bundle <- fit_feasible_nuisance_bundle(
      observational[obs_train, , drop = FALSE],
      experimental[exp_train, , drop = FALSE],
      A = A, stage = stage, fold = k, fit_id = fit_id, spec = spec
    )
    obs_pred <- predict_feasible_nuisances(bundle, observational[obs_eval, , drop = FALSE])
    exp_pred <- predict_feasible_nuisances(bundle, experimental[exp_eval, , drop = FALSE])
    obs_predictions[obs_eval, ] <- obs_pred[prediction_names]
    exp_predictions[exp_eval, ] <- exp_pred[prediction_names]
    audit[[k]] <- list(
      stage = stage, fold = k, fit_id = fit_id,
      observational_train_rows = obs_train,
      observational_evaluation_rows = obs_eval,
      experimental_train_rows = exp_train,
      experimental_evaluation_rows = exp_eval
    )
  }
  obs_predictions$row_id <- seq_len(nrow(observational))
  obs_predictions$fold <- obs_fold
  exp_predictions$row_id <- seq_len(nrow(experimental))
  exp_predictions$fold <- exp_fold
  obs_predictions <- obs_predictions[c("row_id", "fold", prediction_names)]
  exp_predictions <- exp_predictions[c("row_id", "fold", prediction_names)]
  structure(
    list(
      mode = "feasible", stage = stage, A = A, K = K,
      observational = obs_predictions,
      experimental = exp_predictions,
      audit = audit
    ),
    class = "efficientesc_feasible_crossfit"
  )
}

# Explicit oracle/debug-only nuisance interface.  This is not called by any
# feasible fitting or estimation routine.
oracle_nuisance_predictions <- function(
    data,
    A,
    params = efficientesc_dgp_parameters()) {
  A <- sort(unique(as.integer(A)))
  outcome_set_label(A, params)
  required <- c("W", "X", .esc_outcome_columns(A))
  if (!all(required %in% names(data))) {
    stop("Oracle prediction data lack required observed variables.", call. = FALSE)
  }
  n <- nrow(data)
  mu_for_arm <- function(w) {
    true_mu(
      A = A, w = rep(w, n), s1 = data$S1,
      s2 = if (2L %in% A) data$S2 else NULL,
      x = data$X, params = params
    )
  }
  result <- data.frame(
    row_id = seq_len(n),
    mu1 = mu_for_arm(1),
    mu0 = mu_for_arm(0),
    mu_bar1 = true_projected_mu(A, rep(1, n), data$X, params),
    mu_bar0 = true_projected_mu(A, rep(0, n), data$X, params),
    rho1 = true_latent_propensity(rep(1, n), data$S1),
    rho0 = true_latent_propensity(rep(0, n), data$S1),
    r = true_density_ratio(data$X)
  )
  attr(result, "mode") <- "oracle_debug"
  class(result) <- c("efficientesc_oracle_predictions", class(result))
  result
}

.validate_prediction_frame <- function(predictions, n) {
  required <- c("mu1", "mu0", "mu_bar1", "mu_bar0", "rho1", "rho0", "r")
  if (!all(required %in% names(predictions)) || nrow(predictions) != n ||
      anyNA(predictions[required])) {
    stop("Nuisance predictions have invalid dimensions or missing components.", call. = FALSE)
  }
  invisible(TRUE)
}

# Observational orthogonal score: eq:observational-score.
score_observational <- function(observational, tau, predictions) {
  if (!all(c("Y", "W") %in% names(observational))) {
    stop("Observational score requires Y and W.", call. = FALSE)
  }
  .validate_prediction_frame(predictions, nrow(observational))
  if (length(tau) != 1L || !is.finite(tau)) stop("`tau` must be scalar.", call. = FALSE)
  with(
    predictions,
    observational$W * (observational$Y - mu1) / rho1 -
      (1 - observational$W) * (observational$Y - mu0) / rho0 +
      mu_bar1 - mu_bar0 - tau
  )
}

# Experimental orthogonal score: eq:experimental-score.
score_experimental <- function(experimental, predictions, assignment_rule,
                               bounds = c(0.1, 0.9)) {
  if (!all(c("W", "X") %in% names(experimental))) {
    stop("Experimental score requires W and X.", call. = FALSE)
  }
  if ("Y" %in% names(experimental)) {
    stop("Experimental Y must not enter the estimator.", call. = FALSE)
  }
  .validate_prediction_frame(predictions, nrow(experimental))
  probability <- assignment_probability(assignment_rule, experimental$X, bounds)
  with(
    predictions,
    r * (
      experimental$W / probability * (mu1 - mu_bar1) -
        (1 - experimental$W) / (1 - probability) * (mu0 - mu_bar0)
    )
  )
}

# Population components: eq:fixed-design-variance-components.
population_score_variances <- function(observational_scores, experimental_scores) {
  c(V_O = mean(observational_scores^2), V_E = mean(experimental_scores^2))
}

# Population-level asymptotic variance: eq:fixed-design-asymptotic-variance.
asymptotic_design_variance <- function(V_O, V_E, expected_cost, h) {
  V_O + h * expected_cost * V_E
}

# Finite-budget criterion: eq:population-design-criterion and eq:plan-v.
finite_budget_design_criterion <- function(V_O, V_E, expected_cost, h_n) {
  V_O + h_n * expected_cost * V_E
}

# Exact normalized variance under the realized integer final sample size.
integer_normalized_variance <- function(V_O, V_E, n, m) {
  V_O + n / m * V_E
}

# New planning target definition immediately before eq:plan-vo.
planning_target_estimate <- function(crossfit) {
  if (!inherits(crossfit, "efficientesc_feasible_crossfit") ||
      crossfit$stage != "planning") {
    stop("Planning target requires planning-stage feasible cross-fit predictions.", call. = FALSE)
  }
  mean(crossfit$observational$mu_bar1 - crossfit$observational$mu_bar0)
}

# Observational planning variance: eq:plan-vo.
planning_observational_variance <- function(observational, crossfit, tau_plan = NULL) {
  if (is.null(tau_plan)) tau_plan <- planning_target_estimate(crossfit)
  scores <- score_observational(observational, tau_plan, crossfit$observational)
  mean((scores - mean(scores))^2)
}

# Pilot importance weighting and experimental variance: eq:plan-ve.
pilot_importance_weight <- function(pilot, candidate_rule,
                                    pilot_rule = c(0.5, 0.5),
                                    bounds = c(0.1, 0.9)) {
  candidate_probability <- assignment_probability(candidate_rule, pilot$X, bounds)
  pilot_probability <- assignment_probability(pilot_rule, pilot$X, c(0.001, 0.999))
  pilot$W * candidate_probability / pilot_probability +
    (1 - pilot$W) * (1 - candidate_probability) / (1 - pilot_probability)
}

planning_experimental_variance <- function(
    pilot, crossfit, candidate_rule, pilot_rule = c(0.5, 0.5),
    bounds = c(0.1, 0.9)) {
  scores <- score_experimental(pilot, crossfit$experimental, candidate_rule, bounds)
  weights <- pilot_importance_weight(pilot, candidate_rule, pilot_rule, bounds)
  mean(weights * scores^2)
}

# Expected cost: eq:plan-cost.
estimated_design_cost <- function(
    experimental, A, assignment_rule,
    params = efficientesc_dgp_parameters()) {
  probability <- assignment_probability(
    assignment_rule, experimental$X, params$assignment_bounds
  )
  c1 <- unit_cost(A, rep(1, nrow(experimental)), experimental$X, params)
  c0 <- unit_cost(A, rep(0, nrow(experimental)), experimental$X, params)
  mean(c1 * probability + c0 * (1 - probability))
}

evaluate_planning_design <- function(
    observational, pilot, crossfit, A, assignment_rule, h_n,
    params = efficientesc_dgp_parameters()) {
  tau_plan <- planning_target_estimate(crossfit)
  V_O <- planning_observational_variance(observational, crossfit, tau_plan)
  V_E <- planning_experimental_variance(pilot, crossfit, assignment_rule)
  cost <- estimated_design_cost(pilot, A, assignment_rule, params)
  list(
    tau_plan = tau_plan, V_O = V_O, V_E = V_E, cost = cost,
    finite_budget_criterion = finite_budget_design_criterion(
      V_O, V_E, cost, h_n
    )
  )
}

# Assignment-rule optimization and learned design: eq:learned-design.
optimize_assignment_rule <- function(
    pilot, crossfit, A,
    params = efficientesc_dgp_parameters(),
    control = default_efficientesc_spec()$optimizer_control) {
  bounds <- params$assignment_bounds
  objective <- function(probability) {
    V_E <- planning_experimental_variance(pilot, crossfit, probability, bounds = bounds)
    cost <- estimated_design_cost(pilot, A, probability, params)
    cost * V_E
  }
  fit <- stats::optim(
    par = c(0.5, 0.5), fn = objective, method = "L-BFGS-B",
    lower = rep(bounds[1L], 2L), upper = rep(bounds[2L], 2L), control = control
  )
  list(rule = unname(fit$par), objective = fit$value, convergence = fit$convergence)
}

select_learned_design <- function(
    observational, pilot,
    h_n = efficientesc_dgp_parameters()$asymptotic_h,
    K = default_efficientesc_spec()$K_plan,
    seed = 1L,
    params = efficientesc_dgp_parameters(),
    spec = default_efficientesc_spec()) {
  rows <- list()
  fits <- list()
  for (i in seq_along(params$candidate_sets)) {
    A <- params$candidate_sets[[i]]
    label <- outcome_set_label(A, params)
    crossfit <- crossfit_feasible_nuisances(
      observational, pilot, A, K, seed, "planning", spec
    )
    optimized <- optimize_assignment_rule(pilot, crossfit, A, params)
    evaluated <- evaluate_planning_design(
      observational, pilot, crossfit, A, optimized$rule, h_n, params
    )
    rows[[i]] <- data.frame(
      A = label, p0 = optimized$rule[1L], p1 = optimized$rule[2L],
      V_O = evaluated$V_O, V_E = evaluated$V_E, cost = evaluated$cost,
      finite_budget_criterion = evaluated$finite_budget_criterion,
      convergence = optimized$convergence
    )
    fits[[label]] <- crossfit
  }
  table <- do.call(rbind, rows)
  selected <- which.min(table$finite_budget_criterion)
  structure(
    list(
      mode = "feasible", A = params$candidate_sets[[selected]],
      rule = c(table$p0[selected], table$p1[selected]),
      table = table, planning_fits = fits
    ),
    class = "efficientesc_learned_design"
  )
}

# Oracle design: eq:oracle-design.  This fixed-truth interface is intentionally
# separate from select_learned_design().
oracle_population_design <- function(
    params = efficientesc_dgp_parameters()) {
  truth <- population_truth(params)
  A <- params$candidate_sets[[match(truth$oracle_design$A, truth$oracle_table$A)]]
  structure(
    list(
      mode = "oracle", A = A,
      rule = c(truth$oracle_design$p0, truth$oracle_design$p1),
      truth = truth$oracle_design
    ),
    class = "efficientesc_oracle_design"
  )
}

# Final estimator: eq:final-estimator.  This function always refits nuisance
# models with stage="final" and has no argument through which planning fits can
# be reused.
estimate_final_efficientesc <- function(
    observational,
    final_experimental,
    A,
    assignment_rule,
    L = default_efficientesc_spec()$L_final,
    seed = 1001L,
    alpha = default_efficientesc_spec()$alpha,
    spec = default_efficientesc_spec()) {
  .validate_feasible_data(observational, A, "observational")
  .validate_feasible_data(final_experimental, A, "experimental")
  crossfit <- crossfit_feasible_nuisances(
    observational, final_experimental, A, L, seed, "final", spec
  )
  obs_zero <- score_observational(observational, 0, crossfit$observational)
  exp_score <- score_experimental(
    final_experimental, crossfit$experimental, assignment_rule,
    efficientesc_dgp_parameters()$assignment_bounds
  )
  fold_estimates <- vapply(seq_len(L), function(fold) {
    mean(obs_zero[crossfit$observational$fold == fold]) +
      mean(exp_score[crossfit$experimental$fold == fold])
  }, numeric(1L))
  tau_hat <- mean(fold_estimates)
  obs_score <- score_observational(observational, tau_hat, crossfit$observational)

  # Estimated final variance: eq:final-variance-estimator.
  V_O <- mean((obs_score - mean(obs_score))^2)
  V_E <- mean((exp_score - mean(exp_score))^2)
  asymptotic_variance <- integer_normalized_variance(
    V_O, V_E, nrow(observational), nrow(final_experimental)
  )
  estimator_variance <- asymptotic_variance / nrow(observational)
  se <- sqrt(estimator_variance)
  critical <- stats::qnorm(1 - alpha / 2)
  interval <- c(lower = tau_hat - critical * se, upper = tau_hat + critical * se)
  structure(
    list(
      mode = "feasible", A = sort(unique(as.integer(A))),
      rule = assignment_rule, estimate = tau_hat, V_O = V_O, V_E = V_E,
      asymptotic_variance = asymptotic_variance,
      estimator_variance = estimator_variance,
      se = se, interval = interval,
      observational_scores = obs_score, experimental_scores = exp_score,
      final_fits = crossfit
    ),
    class = "efficientesc_final_estimate"
  )
}

estimate_oracle_design_efficientesc <- function(
    observational, final_experimental, oracle_design,
    L = default_efficientesc_spec()$L_final, seed = 2001L,
    alpha = default_efficientesc_spec()$alpha,
    spec = default_efficientesc_spec()) {
  if (!inherits(oracle_design, "efficientesc_oracle_design") ||
      oracle_design$mode != "oracle") {
    stop("`oracle_design` must come from oracle_population_design().", call. = FALSE)
  }
  estimate_final_efficientesc(
    observational, final_experimental, oracle_design$A, oracle_design$rule,
    L, seed, alpha, spec
  )
}

estimate_naive_observational <- function(observational, alpha = 0.05) {
  .validate_feasible_data(observational, 1L, "observational")
  treated <- observational$Y[observational$W == 1]
  control <- observational$Y[observational$W == 0]
  estimate <- mean(treated) - mean(control)
  se <- sqrt(stats::var(treated) / length(treated) + stats::var(control) / length(control))
  critical <- stats::qnorm(1 - alpha / 2)
  list(
    method = "naive_observational", estimate = estimate, se = se,
    interval = c(lower = estimate - critical * se, upper = estimate + critical * se)
  )
}

# Regret-optimal comparator (method label "Regret-optimal") ----------------
#
# Adaptation of Epanomeritakis & Viviano, "Learning What to Learn:
# Experimental Design when Combining Experimental with Observational
# Evidence" (arXiv:2510.23434v3), route 1, to this paper's constraint set
# (one shared measurement set A per unit, one randomization probability per
# X stratum, per-unit cost). The math is pinned by the validated reference
# implementation: within-(W,X)-cell observational OLS, first-order
# sensitivities of tau at the observational plug-in (paper Example 4),
# Example 7 linear-bias weights, Theorem 1 regret with the 0/0 = 1
# convention, and Remark 4 bias-aware Neyman allocation on the same
# assignment bounds as EfficientESC. Planning consumes only the shared
# observational and pilot samples and the common budget; latent truth never
# enters. The final estimator is the method's own linear plug-in with
# gamma = 1 on the measured coordinates of the chosen set - it is
# deliberately NOT estimate_final_efficientesc(). V_O/V_E returned below are
# the method's model-based variance decomposition (diagnostics only); the
# paper figure uses the Monte Carlo variance across replications.

.regret_x_levels <- function(obs) {
  x <- sort(unique(obs$X))
  if (!identical(as.numeric(x), c(0, 1))) {
    stop("X must be binary {0,1}.", call. = FALSE)
  }
  as.numeric(x)
}

.regret_wx_key <- function(w, x) paste0("w", w, "x", x)

# Observational within-cell OLS of Y on [1, S1, S2, S3]. Consistency needs
# only a correctly specified cell-conditional mean (route 1 assumes it).
.regret_obs_cells <- function(obs) {
  cells <- list()
  for (w in c(0, 1)) for (x in .regret_x_levels(obs)) {
    idx <- obs$W == w & obs$X == x
    n <- sum(idx)
    if (n < 5) {
      stop("Observational cell (", w, ",", x, ") has n < 5.", call. = FALSE)
    }
    Z <- cbind(1, as.matrix(obs[idx, c("S1", "S2", "S3"), drop = FALSE]))
    y <- obs$Y[idx]
    Qinv <- tryCatch(solve(crossprod(Z)), error = function(e) {
      stop("Observational cell (", w, ",", x, ") design is singular.", call. = FALSE)
    })
    coef <- drop(Qinv %*% crossprod(Z, y))
    cells[[.regret_wx_key(w, x)]] <- list(
      w = w, x = x, n = n, Z = Z, y = y, Qinv = Qinv, coef = coef,
      m_obs = colMeans(Z[, -1, drop = FALSE])
    )
  }
  cells
}

.regret_q_hat <- function(obs) {
  tab <- table(factor(obs$X, levels = c(0, 1)))
  q <- as.numeric(tab) / sum(tab)
  stats::setNames(q, c("0", "1"))
}

# Gradient of tau at the observational plug-in (paper Example 4), plus the
# all-observational plug-in h and its per-coordinate sensitivities.
.regret_omega_and_h <- function(obs, cells, q) {
  h <- 0
  for (x in c(0, 1)) {
    k1 <- .regret_wx_key(1, x)
    k0 <- .regret_wx_key(0, x)
    d <- cells[[k1]]$coef[1] + sum(cells[[k1]]$coef[-1] * cells[[k1]]$m_obs) -
      cells[[k0]]$coef[1] - sum(cells[[k0]]$coef[-1] * cells[[k0]]$m_obs)
    h <- h + q[[as.character(x)]] * d
  }
  omega_m <- list()
  omega_beta <- list()
  omega_alpha <- list()
  for (w in c(0, 1)) for (x in c(0, 1)) {
    key <- .regret_wx_key(w, x)
    sign <- if (w == 1) 1 else -1
    omega_m[[key]] <- sign * q[[as.character(x)]] * cells[[key]]$coef[-1]
    omega_beta[[key]] <- sign * q[[as.character(x)]] * cells[[key]]$m_obs
    omega_alpha[[key]] <- sign * q[[as.character(x)]]
  }
  list(h = h, omega_m = omega_m, omega_beta = omega_beta, omega_alpha = omega_alpha)
}

# Per-unit influence scores of h (through cell coefficients, cell means, q).
# Cell-level pieces carry the ratio scale n/n_c: per-unit influence of a cell
# statistic T is (1{c_i}/P(c)) dT/dunit, P(c) = n_c/n.
.regret_obs_influence <- function(obs, cells, q) {
  psi <- numeric(nrow(obs))
  n_o <- nrow(obs)
  for (x in c(0, 1)) {
    k1 <- .regret_wx_key(1, x)
    k0 <- .regret_wx_key(0, x)
    g <- list()
    gp <- list()
    for (k in c(k1, k0)) {
      cell <- cells[[k]]
      resid <- cell$y - drop(cell$Z %*% cell$coef)
      fc <- n_o / cell$n
      # Calibrated scales: coefficient IF = n_o (Z'Z)^-1 z_i e_i; cell-mean
      # IF = (n_o/n_c)(S_i - m_c), the ratio-estimator scale.
      psi_coef <- (cell$Z * resid) %*% (cell$Qinv * n_o)
      zbar <- c(1, cell$m_obs)
      psi_mean <- fc * (cell$Z[, -1, drop = FALSE] -
        rep(cell$m_obs, each = nrow(cell$Z)))
      psi_g <- drop(zbar %*% t(psi_coef)) + drop(psi_mean %*% cell$coef[-1])
      g[[k]] <- cell$coef[1] + sum(cell$coef[-1] * cell$m_obs)
      gp[[k]] <- psi_g
    }
    d <- g[[k1]] - g[[k0]]
    in_x <- obs$X == x
    w1 <- in_x & obs$W == 1
    w0 <- in_x & obs$W == 0
    psi_d <- numeric(nrow(obs))
    psi_d[w1] <- gp[[k1]]
    psi_d[w0] <- -gp[[k0]]
    psi <- psi + (as.numeric(in_x) - q[[as.character(x)]]) * d +
      q[[as.character(x)]] * psi_d
  }
  psi
}

# Observational influence of the final mixed-sample plug-in, holding the
# realized design and experimental means fixed. All observational rows are
# reused: this introduces no sample splitting or selection correction.
# Measured means come from the experiment, so only unmeasured observational
# means contribute a mean IF. Combine coefficient, mean and q scores before
# squaring to retain their within-observation covariance.
.regret_final_obs_influence <- function(obs, cells, q, A, m_exp) {
  n_o <- nrow(obs)
  psi <- numeric(n_o)
  excluded <- setdiff(1:3, A)
  for (x in c(0, 1)) {
    contrast <- 0
    qx <- q[[as.character(x)]]
    for (w in c(0, 1)) {
      key <- .regret_wx_key(w, x)
      cell <- cells[[key]]
      sign <- if (w == 1) 1 else -1
      m <- cell$m_obs
      m[A] <- m_exp[[key]]
      resid <- cell$y - drop(cell$Z %*% cell$coef)
      psi_coef <- (cell$Z * resid) %*% (cell$Qinv * n_o)
      psi_cell <- drop(psi_coef %*% c(1, m))
      if (length(excluded)) {
        centered <- sweep(cell$Z[, excluded + 1L, drop = FALSE],
                          2L, cell$m_obs[excluded], "-")
        psi_cell <- psi_cell + (n_o / cell$n) *
          drop(centered %*% cell$coef[excluded + 1L])
      }
      idx <- obs$X == x & obs$W == w
      psi[idx] <- psi[idx] + sign * qx * psi_cell
      contrast <- contrast + sign * sum(cell$coef * c(1, m))
    }
    psi <- psi + (as.numeric(obs$X == x) - qx) * contrast
  }
  psi
}

# Pilot cell covariance of the measured secondaries; falls back to the
# observational cell covariance below 5 pilot units (warning recorded).
.regret_pilot_covariances <- function(pilot, obs, A) {
  V <- list()
  fallback <- character(0)
  cols <- paste0("S", sort(as.integer(A)))
  for (w in c(0, 1)) for (x in c(0, 1)) {
    key <- .regret_wx_key(w, x)
    idx <- pilot$W == w & pilot$X == x
    if (sum(idx) >= 5) {
      V[[key]] <- stats::cov(as.matrix(pilot[idx, cols, drop = FALSE]))
    } else {
      fallback <- c(fallback, key)
      oidx <- obs$W == w & obs$X == x
      V[[key]] <- stats::cov(as.matrix(obs[oidx, cols, drop = FALSE]))
    }
  }
  list(V = V, fallback = fallback)
}

# Design variance for set A at rule p, expected counts (planning stage).
# p = c(p0, p1): P(W=1 | X=x) per stratum, same parameterization as ESC.
.regret_design_alpha <- function(cells, q, omega, V, A, n_A, p) {
  alpha <- 0
  for (x in c(0, 1)) {
    nx <- n_A * q[[as.character(x)]]
    px <- if (x == 0) p[1] else p[2]
    for (w in c(0, 1)) {
      key <- .regret_wx_key(w, x)
      wa <- omega$omega_m[[key]][sort(as.integer(A))]
      pw <- if (w == 1) px else 1 - px
      alpha <- alpha + drop(t(wa) %*% V[[key]] %*% wa) / (nx * pw)
    }
  }
  alpha
}

regret_optimal_design <- function(
    observational,
    pilot,
    final_budget,
    params = efficientesc_dgp_parameters()) {
  .validate_feasible_data(observational, c(1L, 2L, 3L), "observational")
  .validate_feasible_data(pilot, c(1L, 2L, 3L), "experimental")
  if (length(final_budget) != 1L || !is.finite(final_budget) || final_budget <= 0) {
    stop("`final_budget` must be one positive finite number.", call. = FALSE)
  }
  obs <- observational
  cells <- .regret_obs_cells(obs)
  q <- .regret_q_hat(obs)
  omega <- .regret_omega_and_h(obs, cells, q)
  all_sens <- unlist(omega$omega_m)
  zero_bias_forced <- all(is.finite(all_sens)) && all(abs(all_sens) > 0)
  rows <- lapply(params$candidate_sets, function(A) {
    cost <- measurement_cost(A, params)
    n_A <- floor(final_budget / cost)
    covs <- .regret_pilot_covariances(pilot, obs, A)
    a_x <- vapply(c(0, 1), function(x) {
      wa <- omega$omega_m[[.regret_wx_key(1, x)]][sort(as.integer(A))]
      drop(t(wa) %*% covs$V[[.regret_wx_key(1, x)]] %*% wa)
    }, numeric(1))
    b_x <- vapply(c(0, 1), function(x) {
      wa <- omega$omega_m[[.regret_wx_key(0, x)]][sort(as.integer(A))]
      drop(t(wa) %*% covs$V[[.regret_wx_key(0, x)]] %*% wa)
    }, numeric(1))
    bounds <- params$assignment_bounds
    p <- vapply(seq_len(2), function(i) {
      s <- c(sqrt(a_x[i]), sqrt(b_x[i]))
      if (sum(s) <= 0) (bounds[1] + bounds[2]) / 2 else
        min(bounds[2], max(bounds[1], s[1] / (s[1] + s[2])))
    }, numeric(1))
    alpha_design <- .regret_design_alpha(cells, q, omega, covs$V, A, n_A, p)
    excluded <- setdiff(1:3, as.integer(A))
    beta_lin <- if (!length(excluded)) 0 else sum(vapply(c(0, 1), function(w)
      sum(abs(omega$omega_m[[.regret_wx_key(w, 0)]][excluded])) +
        sum(abs(omega$omega_m[[.regret_wx_key(w, 1)]][excluded])),
      numeric(1)))
    data.frame(
      A = outcome_set_label(A, params), cost = cost, n_A = n_A,
      p0 = p[1], p1 = p[2], alpha_design = alpha_design,
      beta_linear = beta_lin,
      pilot_fallback = if (length(covs$fallback)) {
        paste(covs$fallback, collapse = "|")
      } else "",
      stringsAsFactors = FALSE
    )
  })
  table <- do.call(rbind, rows)
  # Retain h's design-independent observational variance in the existing
  # planning criterion. This proxy is not the final mixed-sample variance;
  # regret_optimal_estimate() recomputes that variance at the realized means.
  psi <- .regret_obs_influence(obs, cells, q)
  v_obs <- sum(psi^2) / nrow(obs)^2
  table$alpha <- table$alpha_design + v_obs
  alpha_star <- min(table$alpha)
  beta_star_lin <- min(table$beta_linear)
  table$alpha_ratio <- table$alpha / alpha_star
  table$beta_ratio <- if (beta_star_lin > 0) {
    (table$beta_linear / beta_star_lin)^2
  } else {
    ifelse(table$beta_linear > 0, Inf, 1)
  }
  table$regret <- pmax(table$alpha_ratio, table$beta_ratio)
  best <- which.min(table$regret + table$alpha / 1e12) # tie-break by alpha
  structure(
    list(
      table = table, chosen_row = best, A = params$candidate_sets[[best]],
      rule = c(table$p0[best], table$p1[best]),
      alpha_star = alpha_star, beta_star_linear = beta_star_lin,
      v_obs = v_obs, h_obs = omega$h, zero_bias_forced = zero_bias_forced,
      pilot_fallback = table$pilot_fallback[best],
      cells = cells, q = q, omega = omega
    ),
    class = "efficientesc_regret_optimal_design"
  )
}

# Final estimate on the realized main sample. Uses experimental cell means for
# measured coordinates and observational means elsewhere (gamma = 1 on E(A)).
# V_O/V_E mirror the ESC estimator's schema: the model-based observational and
# experimental variance components of this method (recorded diagnostics; the
# figure's normalized variance is the Monte Carlo variance over replications).
regret_optimal_estimate <- function(
    observational,
    final_experimental,
    design,
    params = efficientesc_dgp_parameters()) {
  if (!inherits(design, "efficientesc_regret_optimal_design")) {
    stop("`design` must come from regret_optimal_design().", call. = FALSE)
  }
  A <- sort(unique(as.integer(design$A)))
  .validate_feasible_data(observational, c(1L, 2L, 3L), "observational")
  .validate_feasible_data(final_experimental, A, "experimental")
  cells <- design$cells
  q <- design$q
  cols <- paste0("S", A)
  tau <- 0
  v_exp <- 0
  n_wx <- list()
  m_exp <- list()
  for (w in c(0, 1)) for (x in c(0, 1)) {
    key <- .regret_wx_key(w, x)
    idx <- final_experimental$W == w & final_experimental$X == x
    n <- sum(idx)
    if (n < 2) {
      stop("Main cell (", w, ",", x, ") has n < 2.", call. = FALSE)
    }
    Sm <- as.matrix(final_experimental[idx, cols, drop = FALSE])
    n_wx[[key]] <- n
    m_exp[[key]] <- colMeans(Sm)
    v_exp <- v_exp + drop(t(design$omega$omega_m[[key]][A]) %*%
      stats::cov(Sm) %*% design$omega$omega_m[[key]][A]) / n
  }
  measured <- A
  for (x in c(0, 1)) {
    term <- 0
    for (w in c(0, 1)) {
      key <- .regret_wx_key(w, x)
      sign <- if (w == 1) 1 else -1
      cell <- cells[[key]]
      for (k in 1:3) {
        mval <- if (k %in% measured) m_exp[[key]][match(k, measured)] else
          cell$m_obs[k]
        term <- term + sign * cell$coef[-1][k] * mval
      }
      term <- term + sign * cell$coef[1]
    }
    tau <- tau + q[[as.character(x)]] * term
  }
  psi_obs <- .regret_final_obs_influence(observational, cells, q, A, m_exp)
  v_obs <- sum(psi_obs^2) / nrow(observational)^2
  se <- sqrt(v_obs + v_exp)
  interval <- c(
    lower = tau - stats::qnorm(0.975) * se,
    upper = tau + stats::qnorm(0.975) * se
  )
  list(
    estimate = tau, se = se, interval = interval,
    V_O = v_obs, V_E = v_exp, n_cells = n_wx
  )
}

.esc_check_row <- function(check, passed, actual, tolerance, detail = "") {
  data.frame(
    check = check, passed = isTRUE(passed), actual = as.numeric(actual),
    tolerance = as.numeric(tolerance), detail = detail,
    stringsAsFactors = FALSE
  )
}

# Small, directly executable validation checks requested for efficientesc.R.
validate_efficientesc_small <- function(
    master_seed = 20260824L,
    n_observational = 800L,
    n_experimental = 600L,
    n_population = 100000L) {
  streams <- make_dgp_rng_streams(
    master_seed,
    c("observational", "pilot", "final", "population_observational", "population_final")
  )
  oracle_design <- oracle_population_design()
  oracle_rule <- unname(oracle_design$rule)
  observational <- generate_observational_sample(
    n_observational, streams$observational
  )$observed
  pilot <- generate_pilot_sample(n_experimental, streams$pilot)$observed
  final <- generate_final_sample(
    n_experimental, c(1L, 2L), oracle_rule, streams$final
  )$observed

  planning <- crossfit_feasible_nuisances(
    observational, pilot, c(1L, 2L), K = 2L, seed = master_seed,
    stage = "planning"
  )
  dimensions_ok <-
    nrow(planning$observational) == nrow(observational) &&
    nrow(planning$experimental) == nrow(pilot) &&
    identical(
      names(planning$observational)[3:9],
      c("mu1", "mu0", "mu_bar1", "mu_bar0", "rho1", "rho0", "r")
    ) && !anyNA(planning$observational) && !anyNA(planning$experimental)

  hand_obs <- data.frame(Y = c(5, 2), W = c(1, 0), X = c(0, 1), S1 = c(0.5, -0.2))
  hand_pred <- data.frame(
    mu1 = c(3, 4), mu0 = c(1, 1), mu_bar1 = c(2, 3), mu_bar0 = c(1, 2),
    rho1 = c(0.5, 0.4), rho0 = c(0.6, 0.5), r = c(1, 1)
  )
  arm_index_error <- max(abs(
    score_observational(hand_obs, 1.5, hand_pred) - c(3.5, -2.5)
  ))

  population_obs <- generate_observational_sample(
    n_population, streams$population_observational
  )$observed
  population_exp <- generate_final_sample(
    n_population, c(1L, 2L), oracle_rule,
    streams$population_final
  )$observed
  oracle_obs_predictions <- oracle_nuisance_predictions(population_obs, c(1L, 2L))
  oracle_exp_predictions <- oracle_nuisance_predictions(population_exp, c(1L, 2L))
  mean_obs_score <- mean(score_observational(
    population_obs, 2.225, oracle_obs_predictions
  ))
  mean_exp_score <- mean(score_experimental(
    population_exp, oracle_exp_predictions, oracle_rule
  ))
  population_mean_error <- max(abs(c(mean_obs_score, mean_exp_score)))

  no_self <- all(vapply(planning$audit, function(entry) {
    length(intersect(entry$observational_train_rows,
                     entry$observational_evaluation_rows)) == 0L &&
      length(intersect(entry$experimental_train_rows,
                       entry$experimental_evaluation_rows)) == 0L
  }, logical(1L)))

  leaked_obs <- observational
  leaked_obs$U <- seq_len(nrow(leaked_obs))
  leaked_rejected <- inherits(try(
    fit_feasible_nuisance_bundle(leaked_obs, pilot, c(1L, 2L)), silent = TRUE
  ), "try-error")
  old_truth_functions <- mget(
    c("true_mu", "true_projected_mu", "true_latent_propensity", "true_density_ratio"),
    envir = .GlobalEnv
  )
  on.exit(list2env(old_truth_functions, envir = .GlobalEnv), add = TRUE)
  for (name in names(old_truth_functions)) {
    assign(name, function(...) stop("truth function touched"), envir = .GlobalEnv)
  }
  feasible_without_truth <- !inherits(try(
    fit_feasible_nuisance_bundle(observational, pilot, c(1L, 2L)),
    silent = TRUE
  ), "try-error")
  list2env(old_truth_functions, envir = .GlobalEnv)

  final_estimate <- estimate_final_efficientesc(
    observational, final, c(1L, 2L), oracle_rule,
    L = 2L, seed = master_seed
  )
  final_variance_schema_ok <- all(
    c("asymptotic_variance", "estimator_variance", "se") %in%
      names(final_estimate)
  )
  final_variance_identity_ok <- final_variance_schema_ok &&
    isTRUE(all.equal(
      final_estimate$asymptotic_variance,
      final_estimate$V_O +
        nrow(observational) / nrow(final) * final_estimate$V_E,
      tolerance = 1e-12
    )) &&
    isTRUE(all.equal(
      final_estimate$estimator_variance,
      final_estimate$asymptotic_variance / nrow(observational),
      tolerance = 1e-12
    )) &&
    isTRUE(all.equal(
      final_estimate$se,
      sqrt(final_estimate$asymptotic_variance / nrow(observational)),
      tolerance = 1e-12
    ))
  planning_ids <- vapply(planning$audit, `[[`, character(1L), "fit_id")
  final_ids <- vapply(final_estimate$final_fits$audit, `[[`, character(1L), "fit_id")
  fits_separate <-
    planning$stage == "planning" && final_estimate$final_fits$stage == "final" &&
    length(intersect(planning_ids, final_ids)) == 0L

  final_with_y <- final
  final_with_y$Y <- 0
  y_rejected <- inherits(try(
    estimate_final_efficientesc(
      observational, final_with_y, c(1L, 2L), oracle_rule
    ), silent = TRUE
  ), "try-error")

  candidate_selection <- select_learned_design(
    observational, pilot, K = 2L, seed = master_seed
  )
  candidate_obs_folds <- lapply(
    candidate_selection$planning_fits,
    function(fit) fit$observational$fold
  )
  candidate_exp_folds <- lapply(
    candidate_selection$planning_fits,
    function(fit) fit$experimental$fold
  )
  common_planning_folds <-
    all(vapply(candidate_obs_folds[-1L], identical, logical(1L),
               candidate_obs_folds[[1L]])) &&
    all(vapply(candidate_exp_folds[-1L], identical, logical(1L),
               candidate_exp_folds[[1L]]))
  fixed_oracle_is_A12 <- identical(oracle_design$A, c(1L, 2L))
  interface_separate <-
    inherits(planning, "efficientesc_feasible_crossfit") &&
    planning$mode == "feasible" &&
    inherits(oracle_design, "efficientesc_oracle_design") &&
    oracle_design$mode == "oracle" &&
    !"planning_fits" %in% names(formals(estimate_final_efficientesc))

  checks <- rbind(
    .esc_check_row(
      "nuisance_dimensions_and_arm_indexing",
      dimensions_ok && arm_index_error <= 1e-12,
      arm_index_error, 1e-12,
      sprintf("obs=%d, exp=%d, seven arm-indexed nuisance columns", nrow(observational), nrow(pilot))
    ),
    .esc_check_row(
      "population_score_means",
      population_mean_error <= 0.03,
      population_mean_error, 0.03,
      sprintf("mean psi_O=%.8f; mean psi_E=%.8f", mean_obs_score, mean_exp_score)
    ),
    .esc_check_row(
      "crossfit_excludes_evaluation_rows", no_self,
      as.numeric(no_self), 0, "training/evaluation intersections are empty"
    ),
    .esc_check_row(
      "feasible_rejects_truth_and_does_not_call_truth_functions",
      leaked_rejected && feasible_without_truth,
      as.numeric(leaked_rejected && feasible_without_truth), 0,
      "latent U rejected; feasible fit succeeds while truth functions throw"
    ),
    .esc_check_row(
      "final_refits_do_not_reuse_planning_fits", fits_separate,
      length(intersect(planning_ids, final_ids)), 0,
      "planning/final fit-id intersection"
    ),
    .esc_check_row(
      "final_asymptotic_variance_and_se_identity",
      final_variance_identity_ok,
      as.numeric(final_variance_identity_ok), 0,
      "sigmahat=VOhat+(n/m)VEhat; Varhat=sigmahat/n; SE=sqrt(sigmahat/n)"
    ),
    .esc_check_row(
      "experimental_Y_rejected", y_rejected,
      as.numeric(y_rejected), 0, "final estimator rejects an experimental Y column"
    ),
    .esc_check_row(
      "oracle_and_feasible_interfaces_separate", interface_separate,
      as.numeric(interface_separate), 0,
      "distinct constructors, modes, and S3 classes"
    ),
    .esc_check_row(
      "candidate_designs_share_planning_folds", common_planning_folds,
      as.numeric(common_planning_folds), 0,
      "all candidate A use the single planning partition from Algorithm 1"
    ),
    .esc_check_row(
      "fixed_oracle_is_A12", fixed_oracle_is_A12,
      as.numeric(fixed_oracle_is_A12), 0,
      "the oracle from sigma_h^2 is fixed at {1,2}"
    ),
    .esc_check_row(
      "oracle_rule_matches_main_tex",
      max(abs(oracle_rule - c(0.701702388, 0.298297612))) <= 1e-6,
      max(abs(oracle_rule - c(0.701702388, 0.298297612))), 1e-6,
      "fixed-oracle assignment probabilities"
    )
  )
  attr(checks, "final_estimate") <- final_estimate$estimate
  attr(checks, "final_se") <- final_estimate$se
  checks
}
