# Shared final runtime for the new experiments.
# Initialization is explicit; merely loading a module does not replace globals.
initialize_generalized_engine <- function() {
  evalq({
# Repair vectorized structural coefficients in E1/E3/E4/E5/E6 only.
# The main experiment keeps its original engine and random-number streams.
if(!isTRUE(get0('.generalized_coefficients_fix_loaded',envir=.GlobalEnv,inherits=FALSE))) {
  .generalized_coefficients_fix_state<-new.env(parent=emptyenv())
  .generalized_coefficients_fix_state$new_context<-new_context
  .generalized_coefficients_fix_state$simulation_signature<-simulation_signature
  .generalized_coefficients_fix_state$experiments<-c('E1','E3','E4','E5','E6')
  .generalized_coefficients_fix_state$version<-'generalized-vector-coefficients-v1'

  repair_structural_coefficients <- function(engine) {
    coefficients<-list(
      .a_wx=function(w,x) {
        # ifelse() returns the length of its TEST. Expand a scalar arm label
        # before selecting the per-unit coefficient vector; never recycle X[1].
        w<-rep_len(w,max(length(w),length(x)))
        ifelse(w==1,2-1.5*x,.5+1.5*x)
      },
      .b_wx=function(w,x,coefficients=c(1.9,.9)) {
        w<-rep_len(w,max(length(w),length(x)))
        hi<-coefficients[1];lo<-coefficients[2]
        .cfg$b_scale*ifelse(w==1,hi+(lo-hi)*x,lo+(hi-lo)*x)
      },
      .d_wx=function(w,x) {
        w<-rep_len(w,max(length(w),length(x)))
        ifelse(w==1,.cfg$fourth_high+(.cfg$fourth_low-.cfg$fourth_high)*x,
          .cfg$fourth_low+(.cfg$fourth_high-.cfg$fourth_low)*x)
      })
    for(name in names(coefficients)) {
      fn<-coefficients[[name]];environment(fn)<-engine;engine[[name]]<-fn
    }
    invisible(engine)
  }

  new_context <- function(s,d) {
    ctx<-.generalized_coefficients_fix_state$new_context(s,d)
    if(s$experiment %in% .generalized_coefficients_fix_state$experiments)
      repair_structural_coefficients(ctx$engine)
    ctx
  }

  simulation_signature <- function(d) {
    signature<-.generalized_coefficients_fix_state$simulation_signature(d)
    if(d$experiment %in% .generalized_coefficients_fix_state$experiments)
      signature$DGP_vector_fix<-list(
        version=.generalized_coefficients_fix_state$version,
        md5=tools::md5sum('R/new experiments/shared_runtime.R'))
    signature
  }

  # PSOCK processes source the original bootstrap first. Install both required
  # E6 and DGP repairs BEFORE constructing/caching any experiment context.
  worker_replication <- function(job,config) {
    if(job$s$experiment=='E6'&&
       !isTRUE(get0('.e6_oracle_fix_loaded',envir=.GlobalEnv,inherits=FALSE)))
      initialize_continuous_oracle()
    if(job$s$experiment %in% c('E1','E3','E4','E5','E6')&&
       !isTRUE(get0('.generalized_coefficients_fix_loaded',envir=.GlobalEnv,inherits=FALSE)))
      initialize_generalized_engine()
    run_replication(job$s,job$r,config)
  }
  .generalized_coefficients_fix_loaded<-TRUE
}

  }, envir=.GlobalEnv)
  invisible(NULL)
}

initialize_tie_budget_definitions <- function() {
  evalq({
# Shared runtime for the final non-unique-optimum and cost-budget experiments.
if(!exists('.e34_v2_state',envir=.GlobalEnv,inherits=FALSE)) {
  initialize_generalized_engine()
  .e34_v2_state<-new.env(parent=emptyenv())
  .e34_v2_state$signature<-simulation_signature
  .e34_v2_state$components<-population_components
  .e34_v2_state$recovery<-recovery_metrics
  .e34_v2_state$rule_cache<-new.env(parent=emptyenv())
}
invisible(NULL)
invisible(NULL)

e34_v2_version <- function(experiment)switch(experiment,
  E3='E3-shared-gammaZ-asymptotic-tie-v2',E4='E4-known-cwx-three-recruitment-configurations-v2',
  stop('Use E3 or E4'))
e34_v2_methods <- function(experiment) {
  if(experiment=='E4')return(e4_v2_methods())
  c(unlist(lapply(list(1L,1:2,1:3),function(A)
    paste0('fixed_A',set_key(A),c('_balanced','_adaptive')))),
    'learned_EfficientESC','EfficientESC+','Regret-optimal','Oracle','Oracle+')
}
e34_v2_config <- function(experiment,workers=47L,checkpoint_every=188L) {
  if(!experiment %in% c('E3','E4'))stop('Use E3 or E4')
  if(workers<1||checkpoint_every<workers)stop('Invalid worker/checkpoint settings')
  d<-complement_defaults();d$experiment<-experiment;d$n_rep<-5000L
  d$workers<-as.integer(workers);d$checkpoint_every<-as.integer(checkpoint_every)
  if(experiment=='E4') {
    d$e4_noise<-0;d$e4_w_cost<-NULL;d$e4_wx_cost<-.10
  }
  variant<-if(experiment=='E3')'tie_A12_A123_v2' else 'known_cwx_cost3_v2'
  d$tie_variants<-if(experiment=='E3')variant else character()
  s<-data.frame(variant=variant,n_obs=d$n_grid,B=d$n_grid/.8,planning_only=FALSE,
    scenario_index=seq_along(d$n_grid),experiment=experiment,stringsAsFactors=FALSE)
  s$scenario_id<-sprintf('%s_%s_n%05d_b%09d',experiment,variant,s$n_obs,round(s$B))
  d$scenarios<-s
  d$run_dir<-file.path('results','raw','5000',if(experiment=='E3')'E3_tie_A12_A123_v2' else 'E4_cost3_v2')
  d$revision<-list(version=e34_v2_version(experiment),methods=e34_v2_methods(experiment),
    default_ratio=.8,estimation_target='true_ATE',no_reuse_of_legacy_checkpoints=TRUE)
  if(experiment=='E3')d$revision$calibration<-e3_v2_calibration() else
    d$revision$cost<-list(x=.15,wx=.10,base=.85,per_outcome=.15,
      pilot_allocation_multiplier=3,unused_pilot_rollover=FALSE,
      design_cost_information='Known conditional fee integrated over empirical pilot X for all three configurations',
      strict_stop='Check remaining >= 1.25*c_base(A) before observing the next X or assigning W')
  d
}
e34_v2_signature <- function(d) {
  out<-.e34_v2_state$signature(d)
  files<-c('R/new experiments/shared_runtime.R',if(d$experiment=='E3')
    'R/new experiments/D.3.6_nonunique_optimal_set.R' else 'R/new experiments/D.3.7_cost_and_budget.R')
  out$E34_v2<-list(version=e34_v2_version(d$experiment),files=tools::md5sum(files))
  out
}
e34_v2_new_context <- function(s,d) {
  if(!s$experiment %in% c('E3','E4')||is.null(d$revision))stop('Dedicated E3/E4 v2 configuration required')
  e<-new.env(parent=globalenv())
  for(f in c('dgp','efficientesc','run_simulation'))sys.source(paste0('R/core/',f,'.R'),envir=e)
  p<-e$efficientesc_dgp_parameters()
  p$kind<-'binary';p$b_scale<-1;p$fourth_high<-0;p$fourth_low<-0
  p$asymptotic_h<-.8;p$cost_mode<-'original';p$pilot_allocation_multiplier<-3
  p$continuous_quadrature_points<-d$continuous_quadrature_points
  e$.cfg<-p;e$.options<-d
  sys.source('R/common/generalized_dgp.R',envir=e)
  repair_structural_coefficients(e)
  if(s$experiment=='E3')e3_v2_install_engine(e,d$revision$calibration$gamma) else e4_v2_install_engine(e)
  p<-e$.cfg
  pc<-e$measurement_cost(p$pilot_outcome_set,p)
  lambda<-3*(s$B/pc)^(-1/3)
  if(lambda>=1)stop('Pilot consumes total budget')
  allocation<-list(B=s$B,n_obs=s$n_obs,lambda_pilot=lambda,
    n_pilot=as.integer(floor(3*(s$B/pc)^(2/3))),pilot_cost=pc,
    pilot_budget=lambda*s$B,final_budget=(1-lambda)*s$B,h_n=s$n_obs/((1-lambda)*s$B))
  list(engine=e,params=p,allocation=allocation,scenario=s,defaults=d)
}
e34_v2_components <- function(p,A) {
  if(identical(p$revision_kind,'E3_v2'))e3_v2_components(p,A) else .e34_v2_state$components(p,A)
}
e34_v2_population_rule <- function(ctx,A) {
  z<-population_components(ctx$params,A)
  if(ctx$scenario$experiment=='E3') {
    p<-sqrt(z$M1)/(sqrt(z$M1)+sqrt(z$M0));return(pmin(.9,pmax(.1,p)))
  }
  key<-paste(e34_v2_version('E4'),set_key(A),sep='::')
  if(exists(key,envir=.e34_v2_state$rule_cache,inherits=FALSE))
    return(get(key,envir=.e34_v2_state$rule_cache,inherits=FALSE))
  objective<-function(rule) {
    v<-population_metric(ctx,A,rule);v$cost*v$V_E
  }
  starts<-as.matrix(expand.grid(c(.1,.5,.9),c(.1,.5,.9)))
  fits<-lapply(seq_len(nrow(starts)),function(i)optim(starts[i,],objective,method='L-BFGS-B',
    lower=c(.1,.1),upper=c(.9,.9),control=list(factr=1e5,maxit=1000)))
  good<-vapply(fits,function(f)f$convergence==0&&is.finite(f$value),logical(1))
  if(!any(good))stop('E4 population rule optimization failed')
  fits<-fits[good];best<-fits[[which.min(vapply(fits,`[[`,numeric(1),'value'))]]
  result<-unname(best$par);assign(key,result,envir=.e34_v2_state$rule_cache)
  result
}
e34_v2_population_reference <- function(ctx) {
  tab<-bind_fill(lapply(ctx$params$candidate_sets,function(A) {
    rule<-population_rule(ctx,A);v<-population_metric(ctx,A,rule)
    data.frame(A=cost_label(A),valid=v$valid,p0=rule[1],p1=rule[2],V_O=v$V_O,V_E=v$V_E,
      cost=v$cost,Q_finite=v$Q,Q_asymptotic=v$V_O+.8*v$cost*v$V_E,
      score_target=v$target,tau_truth=v$tau)
  }))
  valid<-which(tab$valid);tol<-ctx$defaults$oracle_tolerance
  vf<-valid[which.min(tab$Q_finite[valid])]
  va<-valid[which.min(tab$Q_asymptotic[valid])]
  finite_sets<-tab$A[valid[abs(tab$Q_finite[valid]-tab$Q_finite[vf])<=tol]]
  asym_sets<-tab$A[valid[abs(tab$Q_asymptotic[valid]-tab$Q_asymptotic[va])<=tol]]
  if(ctx$scenario$experiment=='E3') {
    if(!setequal(asym_sets,c('{1,2}','{1,2,3}')))stop('E3 v2 population tie verification failed')
    va<-match('{1,2}',tab$A) # preregistered tie representative, independent of roundoff
  }
  list(table=tab,valid_finite=tab[vf,,drop=FALSE],valid_asymptotic=tab[va,,drop=FALSE],
    finite_sets=finite_sets,asymptotic_sets=asym_sets,recovery_sets=asym_sets,
    planning_best=tab$A[which.min(tab$Q_finite)],tau=tab$tau_truth[1])
}
e34_v2_recovery <- function(ctx,A,rule,reference) {
  out<-.e34_v2_state$recovery(ctx,A,rule,reference)
  out$selected_A123<-identical(as.integer(A),1:3)
  out$selected_tie_union<-cost_label(A) %in% c('{1,2}','{1,2,3}')
  out
}
e34_v2_row <- function(ctx,r,method,A=NULL,rule=NULL,m=NA_integer_,cap=NULL,
    extra=list(),planning_ok=TRUE) {
  fit<-if(is.null(cap))NULL else cap$value
  point<-!is.null(fit)&&length(fit$estimate)==1L&&is.finite(fit$estimate)
  se<-point&&length(fit$se)==1L&&is.finite(fit$se)&&fit$se>0
  ci<-se&&length(fit$interval)==2L&&all(is.finite(fit$interval))&&fit$interval[1]<=fit$interval[2]
  base_cap<-cap
  if(point&&!ci)base_cap$value$se<-NA_real_
  out<-method_row(ctx,r,method,A,rule,m,base_cap,extra=extra,planning_ok=planning_ok)
  out$status<-if(ci)'ok' else if(point)'point_only' else 'error'
  out$point_status<-if(point)'ok' else 'error'
  out$inference_status<-if(ci)'ok' else 'unavailable'
  out$tau_hat<-if(point)fit$estimate else NA_real_
  out$estimated_se<-if(se)fit$se else NA_real_
  out$ci_lower<-if(ci)fit$interval[1] else NA_real_
  out$ci_upper<-if(ci)fit$interval[2] else NA_real_
  out$covered<-if(ci)fit$interval[1]<=out$tau_truth&&out$tau_truth<=fit$interval[2] else NA
  out$interval_length<-if(ci)diff(fit$interval) else NA_real_
  out$revision_version<-e34_v2_version(ctx$scenario$experiment)
  if(point&&!ci)out$error_message<-paste(out$error_message,'Point estimate saved; valid Wald interval unavailable')
  out
}
e34_v2_pool_pilot <- function(ctx,obs,pilot,pilot_fit,main_fit) {
  np<-nrow(pilot);nm<-length(main_fit$experimental_scores);n<-nrow(obs);w<-np/(np+nm)
  influence<-function(fit,stage) {
    fold<-fit$final_fits[[stage]]$fold
    score<-if(stage=='observational')fit$observational_scores else fit$experimental_scores
    weights<-length(fold)/(length(unique(fold))*as.numeric(table(fold)[as.character(fold)]))
    value<-score*weights;value-mean(value)
  }
  op<-influence(pilot_fit,'observational');om<-influence(main_fit,'observational')
  ep<-influence(pilot_fit,'experimental');em<-influence(main_fit,'experimental')
  vo<-mean((w*op+(1-w)*om)^2)/n
  vp<-w^2*mean(ep^2)/np;vm<-(1-w)^2*mean(em^2)/nm
  variance<-vo+vp+vm
  if(!is.finite(variance)||variance<=0)stop('Invalid pooled stage-IF variance')
  estimate<-w*pilot_fit$estimate+(1-w)*main_fit$estimate
  se<-sqrt(variance);crit<-qnorm(1-ctx$defaults$alpha/2)
  list(estimate=estimate,se=se,interval=estimate+c(-1,1)*crit*se,V_O=n*vo,V_E=NA_real_,
    plus_weight=w,pilot_estimate=pilot_fit$estimate,main_estimate=main_fit$estimate,
    shared_observational_covariance=mean(op*om)/n,variance_observational=vo,
    variance_pilot=vp,variance_main=vm,pilot_set=cost_label(ctx$params$pilot_outcome_set),
    se_kind='actual_stage_IF_with_shared_observational_covariance')
}
e34_v2_select <- function(ctx,obs,pilot,seed)capture_fit({
  value<-ctx$engine$select_learned_design(obs,pilot,h_n=ctx$allocation$h_n,
    K=ctx$defaults$K_plan,seed=seed,params=ctx$params)
  if(any(value$table$convergence!=0L))stop('Candidate assignment optimization did not converge')
  value
})
e34_v2_seeds <- function(seeds)list(observational_seed=seeds$observational,pilot_seed=seeds$pilot,
  planning_seed=seeds$planning_folds,final_potential_seed=seeds$final_potential,
  final_assignment_seed=seeds$final_assignment,plus_pilot_fold_seed=seeds$plus_pilot)
e34_v2_run_replication <- function(s,r,d) {
  ctx<-get_context(s,d);ctx$ledger_state<-new.env(parent=emptyenv())
  result<-capture_fit(if(s$experiment=='E3')e3_v2_replication(ctx,r) else e4_v2_replication(ctx,r))
  if(!is.null(result$value)) {
    if(length(result$warnings))result$value$estimates$warning_messages<-paste(
      result$value$estimates$warning_messages,paste(result$warnings,collapse=' | '),sep=' | ')
    return(result$value)
  }
  rows<-lapply(e34_v2_methods(s$experiment),function(method) {
    extra<-list()
    if(s$experiment=='E4') {
      if(exists('ledgers',envir=ctx$ledger_state,inherits=FALSE))extra<-ctx$ledger_state$ledgers[[method]] else
        extra<-list(budget_record_complete=FALSE,actual_total_cost=NA_real_,
          execution_status='Technical failure before a complete payment ledger was available')
    }
    e34_v2_row(ctx,r,method,cap=result,extra=c(e34_v2_seeds(replication_seeds(ctx,r)),extra),planning_ok=FALSE)
  })
  list(estimates=bind_fill(rows),planning=data.frame())
}
e34_v2_worker <- function(job,config) {
  if(!isTRUE(get0('.e34_v2_installed',envir=.GlobalEnv,inherits=FALSE))) {
    initialize_tie_budget_runtime()
  }
  e34_v2_run_replication(job$s,job$r,config)
}
install_e34_v2_runtime <- function() {
  if(isTRUE(get0('.e34_v2_installed',envir=.GlobalEnv,inherits=FALSE)))return(invisible(NULL))
  for(pair in list(c('new_context','e34_v2_new_context'),c('population_components','e34_v2_components'),
      c('population_rule','e34_v2_population_rule'),c('population_reference','e34_v2_population_reference'),
      c('recovery_metrics','e34_v2_recovery'),c('simulation_signature','e34_v2_signature'),
      c('run_replication','e34_v2_run_replication'),c('worker_replication','e34_v2_worker')))
    assign(pair[1],get(pair[2],envir=.GlobalEnv),envir=.GlobalEnv)
  assign('expected_methods',function(ctx)e34_v2_methods(ctx$scenario$experiment),envir=.GlobalEnv)
  assign('.e34_v2_installed',TRUE,envir=.GlobalEnv)
  invisible(NULL)
}

  }, envir=.GlobalEnv)
  invisible(NULL)
}

initialize_tie_budget_runtime <- function() {
  initialize_tie_budget_definitions()
  install_e34_v2_runtime()
  invisible(NULL)
}
