# EfficientESC+: pilot reuse in the main comparison and full-budget experiment.
experiment_E2 <- function(d) data.frame(variant='original_plus',n_obs=d$n_grid,
  B=d$n_grid/.8,planning_only=FALSE)

# Stage-wise ESC pooling, not naive concatenation. Main fits are unchanged.
# Pilot uses the predeclared full set (not the pilot-selected set).
# This is a finite-sample extension with an empirical influence-function SE;
# the original design-recovery theorem is not a proof for this extension.
fit_efficientesc_plus <- function(ctx,observational,pilot,main_fit,pilot_seed) {
  e<-ctx$engine;A_p<-ctx$params$pilot_outcome_set
  pilot_fit<-e$estimate_final_efficientesc(observational,pilot,A_p,c(.5,.5),
    L=ctx$defaults$L_final,seed=pilot_seed,alpha=ctx$defaults$alpha)
  np<-nrow(pilot); nm<-length(main_fit$experimental_scores);n<-nrow(observational)
  weight<-np/(np+nm)
  # The original estimate averages fold means. Respect those weights even
  # when a stage's sample size is not divisible by L_final.
  influence<-function(fit,stage) {
    f<-fit$final_fits[[stage]]$fold
    score<-if(stage=='observational')fit$observational_scores else fit$experimental_scores
    w<-length(f)/(length(unique(f))*as.numeric(table(f)[as.character(f)]))
    z<-score*w;z-mean(z)
  }
  op<-influence(pilot_fit,'observational');om<-influence(main_fit,'observational')
  ep<-influence(pilot_fit,'experimental');em<-influence(main_fit,'experimental')
  shared_cov<-mean(op*om)/n
  obs<-weight*op+(1-weight)*om
  vo<-mean(obs^2)/n
  vp<-weight^2*mean(ep^2)/np;vm<-(1-weight)^2*mean(em^2)/nm
  variance<-vo+vp+vm
  if(!is.finite(variance)||variance<=0)stop('Invalid EfficientESC+ variance')
  estimate<-weight*pilot_fit$estimate+(1-weight)*main_fit$estimate
  se<-sqrt(variance);crit<-qnorm(1-ctx$defaults$alpha/2)
  list(estimate=estimate,se=se,interval=estimate+c(-1,1)*crit*se,
       V_O=n*vo,V_E=NA_real_,plus_weight=weight,pilot_estimate=pilot_fit$estimate,
       main_estimate=main_fit$estimate,shared_observational_covariance=shared_cov,
       variance_observational=vo,variance_pilot=vp,variance_main=vm,
       pilot_set=cost_label(A_p),se_kind='stage_IF_with_shared_observational_covariance')
}

initialize_pilot_reuse <- function() {
  evalq({
# Install the private-engine dependency checks for the pilot-reuse experiment.
if(!isTRUE(get0('.e2_dependencies_fix_loaded',envir=.GlobalEnv,inherits=FALSE))) {
  .e2_dependencies_fix_state<-new.env(parent=emptyenv())
  .e2_dependencies_fix_state$new_context<-new_context
  .e2_dependencies_fix_state$simulation_signature<-simulation_signature
  .e2_dependencies_fix_state$version<-'E2-private-engine-dependencies-v1'

  e2_dependency_check <- function(engine) {
    force(engine)
    function() {
      required<-c('efficientesc_dgp_parameters','outcome_set_label',
        'assignment_probability','unit_cost','population_truth')
      # Passing exists directly to vapply uses the callback's lookup frame.
      # Specify the same private engine that contains the baseline functions.
      missing<-required[!vapply(required,function(name)
        exists(name,envir=engine,mode='function',inherits=TRUE),logical(1L))]
      if(length(missing))stop('E2 DGP dependencies missing from private engine: ',
        paste(missing,collapse=', '),call.=FALSE)
      invisible(TRUE)
    }
  }

  new_context <- function(s,d) {
    ctx<-.e2_dependencies_fix_state$new_context(s,d)
    if(s$experiment=='E2') {
      ctx$engine$.esc_require_dgp<-e2_dependency_check(ctx$engine)
      # A namespace/configuration error must fail at initialization, before MC.
      ctx$engine$.esc_require_dgp()
    }
    ctx
  }

  simulation_signature <- function(d) {
    signature<-.e2_dependencies_fix_state$simulation_signature(d)
    if(d$experiment=='E2')signature$E2_dependencies_fix<-list(
      version=.e2_dependencies_fix_state$version,
      md5=tools::md5sum('R/new experiments/EfficientESC+.R'))
    signature
  }

  # Each PSOCK process initially sources only the unchanged common bootstrap.
  # Install this patch before get_context() constructs its private E2 engine.
  worker_replication <- function(job,config) {
    if(job$s$experiment=='E2'&&
       !isTRUE(get0('.e2_dependencies_fix_loaded',envir=.GlobalEnv,inherits=FALSE)))
      initialize_pilot_reuse()
    run_replication(job$s,job$r,config)
  }
  .e2_dependencies_fix_loaded<-TRUE
}

  }, envir=.GlobalEnv)
  invisible(NULL)
}
