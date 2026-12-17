# Public names describe the manuscript; internal identifiers fix RNG streams.
experiment_files <- c(
  E1='R/new experiments/D.3.5_latent_unconfoundedness.R',
  E2='R/new experiments/EfficientESC+.R',
  E3='R/new experiments/D.3.6_nonunique_optimal_set.R',
  E4='R/new experiments/D.3.7_cost_and_budget.R',
  E5='R/new experiments/D.3.8_four_secondary_outcomes.R',
  E6='R/new experiments/D.3.9_continuous_covariate.R'
)
experiment_public_names <- tools::file_path_sans_ext(basename(experiment_files))
names(experiment_public_names)<-names(experiment_files)
resolve_experiment <- function(name) {
  if(name %in% names(experiment_files))return(name)
  id<-names(experiment_public_names)[match(name,experiment_public_names)]
  if(length(id)==1L&&!is.na(id))return(id)
  if(name %in% c('main','design_recovery','pilot','pilot_plus','budget_ratio'))return(name)
  stop('Unknown experiment: ',name,'; see R/new experiments/registry.R')
}
load_experiment_module <- function(experiment) {
  id<-resolve_experiment(experiment)
  if(!id %in% names(experiment_files))return(invisible(NULL))
  if(!exists(paste0('experiment_',id),envir=.GlobalEnv,inherits=FALSE))
    sys.source(unname(experiment_files[id]),envir=.GlobalEnv)
  invisible(NULL)
}
initialize_experiment <- function(experiment) {
  id<-resolve_experiment(experiment)
  switch(id,
    E1=initialize_generalized_engine(),
    E2=initialize_pilot_reuse(),
    E3=initialize_tie_budget_runtime(),
    E4=initialize_tie_budget_runtime(),
    E5=initialize_generalized_engine(),
    E6=initialize_continuous_covariate())
  invisible(NULL)
}
