# Section D.3.8: four secondary outcomes and eight valid candidate sets.
experiment_E5 <- function(d) data.frame(variant='four_outcomes',n_obs=d$n_grid,
  B=d$n_grid/.8,planning_only=FALSE)

install_four_outcome_regret <- function(engine) {
  evalq({
# Derived from the frozen binary-X regret comparator.
# Only full-outcome indexing is generalized; the regret equations and plug-in estimator stay unchanged.
# This comparator is not applied to continuous-X E6.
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
    Z <- cbind(1, as.matrix(obs[idx, .esc_outcome_columns(efficientesc_dgp_parameters()[["pilot_outcome_set"]]), drop = FALSE]))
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
  excluded <- setdiff(efficientesc_dgp_parameters()[["pilot_outcome_set"]], A)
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
  .validate_feasible_data(observational, efficientesc_dgp_parameters()[["pilot_outcome_set"]], "observational")
  .validate_feasible_data(pilot, efficientesc_dgp_parameters()[["pilot_outcome_set"]], "experimental")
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
    excluded <- setdiff(efficientesc_dgp_parameters()[["pilot_outcome_set"]], as.integer(A))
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
  .validate_feasible_data(observational, efficientesc_dgp_parameters()[["pilot_outcome_set"]], "observational")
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
      for (k in efficientesc_dgp_parameters()[["pilot_outcome_set"]]) {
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

  }, envir=engine)
  invisible(engine)
}
