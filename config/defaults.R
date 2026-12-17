complement_defaults <- function() list(
  version = 'complement-v1', n_grid = seq.int(500L,10000L,500L),
  n_fixed = 5000L, budget_multiples = 1:10, master_seed = 20260823L,
  K_plan = 5L, L_final = 2L, alpha = .05, pilot_multiplier = 3,
  n_rep = 1000L, workers = 8L, checkpoint_every = 25L,
  # E1 exceptions were explicitly confirmed by the user.
  default_ratio = .8, e1_figure1_ratio = .1,
  tie_variants = c('asymptotic_tie','finite_tie','near_A1','near_A12'),
  # Local alternatives are calibrated analytically; no exploratory run is needed.
  near_gap_constant = .5, e5_signal = .8, e5_signal_low = .2,
  e4_x_cost = .15, e4_w_cost = .10, e4_noise = .30,
  oracle_tolerance = 1e-7, continuous_quadrature_points = 400L)
