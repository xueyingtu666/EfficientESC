.context_cache <- new.env(parent=emptyenv())
get_context <- function(s,d) {
  key<-s$scenario_id
  if(!exists(key,envir=.context_cache,inherits=FALSE)) {
    ctx<-new_context(s,d);ctx$reference<-population_reference(ctx)
    ctx$true_unit_cost<-ctx$engine$unit_cost
    assign(key,ctx,envir=.context_cache)
  }
  get(key,envir=.context_cache,inherits=FALSE)
}
replication_seeds <- function(ctx,r) {
  s<-ctx$scenario;d<-ctx$defaults
  if(s$experiment=='E2') {
    legacy_id<-sprintf('scenario_%03d',match(s$n_obs,seq(500,10000,500)))
    z<-ctx$engine$make_replication_seed_map(d$master_seed,legacy_id,r)
  } else {
    z<-list(observational=seed_for(s,r,1,d$master_seed),pilot=seed_for(s,r,2,d$master_seed),
      planning_folds=seed_for(s,r,3,d$master_seed),final_potential=seed_for(s,r,4,d$master_seed),
      final_assignment=seed_for(s,r,5,d$master_seed),folds_learned_EfficientESC=seed_for(s,r,6,d$master_seed))
  }
  z$plus_pilot<-seed_for(s,r,7,d$master_seed)
  z$pilot_cost<-seed_for(s,r,8,d$master_seed);z$main_cost<-seed_for(s,r,9,d$master_seed)
  z
}
fold_seed <- function(ctx,r,seeds,method,A=NULL,full=FALSE) {
  nm<-paste0('folds_',method)
  if(nm %in% names(seeds))return(seeds[[nm]])
  if(is.null(A))return(seed_for(ctx$scenario,r,10,ctx$defaults$master_seed))
  bits<-sum(2^(as.integer(A)-1))
  seed_for(ctx$scenario,r,(if(full)48 else 16)+bits,ctx$defaults$master_seed)
}
base_metadata <- function(ctx,r) {
  s<-ctx$scenario;a<-ctx$allocation;ref<-ctx$reference
  list(experiment=s$experiment,variant=s$variant,scenario_id=s$scenario_id,
    scenario_index=s$scenario_index,replication_id=as.integer(r),n_obs=s$n_obs,B=s$B,
    B_over_n=s$B/s$n_obs,n_over_B=s$n_obs/s$B,n_pilot=a$n_pilot,
    lambda_pilot=a$lambda_pilot,pilot_budget=a$pilot_budget,main_budget=a$final_budget,
    h_n=a$h_n,K_plan=ctx$defaults$K_plan,L_final=ctx$defaults$L_final,
    tau_truth=ref$tau,b_scale=ctx$params$b_scale,
    oracle_sets=paste(ref$recovery_sets,collapse=';'),
    population_planning_best=ref$planning_best,
    valid_oracle_Q_finite=ref$valid_finite$Q_finite,
    valid_oracle_Q_asymptotic=ref$valid_asymptotic$Q_asymptotic,
    version=ctx$defaults$version,master_seed=ctx$defaults$master_seed,
    planning_only=s$planning_only)
}
method_row <- function(ctx,r,method,A=NULL,rule=NULL,m=NA_integer_,cap=NULL,
                       family='common_budget',extra=list(),planning_ok=TRUE) {
  row<-base_metadata(ctx,r);fit<-if(!is.null(cap))cap$value else NULL
  ok<-!is.null(fit)&&length(fit$estimate)==1L&&length(fit$se)==1L&&
    is.finite(fit$estimate)&&is.finite(fit$se)&&fit$se>0
  row<-c(row,list(method=method,family=family,planning_status=if(planning_ok)'ok' else 'error',
    status=if(ctx$scenario$planning_only&&planning_ok)'design_ok' else if(ok)'ok' else 'error',
    A_selected=if(is.null(A))NA_character_ else cost_label(A),
    p0=if(is.null(rule))NA_real_ else rule[1],p1=if(is.null(rule))NA_real_ else rule[2],
    n_final=m,tau_hat=if(ok)fit$estimate else NA_real_,
    estimated_se=if(ok)fit$se else NA_real_,
    ci_lower=if(ok)fit$interval[1] else NA_real_,ci_upper=if(ok)fit$interval[2] else NA_real_,
    covered=if(ok)fit$interval[1]<=row$tau_truth&&row$tau_truth<=fit$interval[2] else NA,
    interval_length=if(ok)diff(fit$interval) else NA_real_,
    V_O_hat=if(ok)fit$V_O else NA_real_,V_E_hat=if(ok)fit$V_E else NA_real_,
    error_message=if(is.null(cap))'' else cap$error,
    warning_messages=if(is.null(cap))'' else paste(cap$warnings,collapse=' | ')))
  if(!is.null(A)&&!is.null(rule)) {
    rec<-recovery_metrics(ctx,A,rule,ctx$reference)
    metric<-population_metric(ctx,A,rule)
    row<-c(row,rec,list(esc_population_Q_of_design=metric$Q,score_target=metric$target))
  }
  if(ok)for(nm in c('plus_weight','pilot_estimate','main_estimate',
    'shared_observational_covariance','variance_observational','variance_pilot','variance_main','pilot_set','se_kind'))
    if(!is.null(fit[[nm]]))row[[nm]]<-fit[[nm]]
  for(nm in names(extra))row[[nm]]<-extra[[nm]]
  as.data.frame(row,stringsAsFactors=FALSE,row.names=NULL)
}
planning_rows <- function(ctx,r,selection) {
  if(is.null(selection))return(data.frame())
  tab<-selection$table
  cbind(as.data.frame(base_metadata(ctx,r))[rep(1,nrow(tab)),,drop=FALSE],tab,row.names=NULL)
}
representative_sets <- function(ctx) {
  if(ctx$scenario$experiment=='E5')list(1L,c(1L,2L),1:4)
  else list(1L,c(1L,2L),1:3)
}
run_replication_standard <- function(ctx,r) {
  e<-ctx$engine;p<-ctx$params;a<-ctx$allocation;s<-ctx$scenario;d<-ctx$defaults
  seeds<-replication_seeds(ctx,r)
  obs<-e$generate_observational_sample(s$n_obs,seeds$observational,p)$observed
  pilot<-e$generate_pilot_sample(a$n_pilot,seeds$pilot,p)$observed
  selected<-capture_fit(e$select_learned_design(obs,pilot,h_n=a$h_n,K=d$K_plan,
    seed=seeds$planning_folds,params=p))
  selection<-selected$value
  plans<-planning_rows(ctx,r,selection)
  provenance<-list(observational_seed=seeds$observational,pilot_seed=seeds$pilot,
    planning_seed=seeds$planning_folds,final_potential_seed=seeds$final_potential,
    final_assignment_seed=seeds$final_assignment)
  if(s$planning_only) {
    A<-if(!is.null(selection))selection$A else NULL
    rule<-if(!is.null(selection))selection$rule else NULL
    row<-method_row(ctx,r,'learned_EfficientESC',A,rule,
      cap=selected,planning_ok=!is.null(selection),extra=provenance)
    return(list(estimates=row,planning=plans))
  }
  designs<-list()
  # E2 computes only the new curve and D.4 comparison. The original nine
  # Figure-1 curves are read from frozen CSVs by the paper-overlay script.
  if(s$experiment!='E2')for(A in representative_sets(ctx)) {
    key<-set_key(A)
    designs[[paste0('fixed_A',key,'_balanced')]]<-list(A=A,rule=c(.5,.5))
    if(!is.null(selection)) {
      k<-match(cost_label(A),selection$table$A)
      designs[[paste0('fixed_A',key,'_adaptive')]]<-list(A=A,rule=c(selection$table$p0[k],selection$table$p1[k]))
    } else designs[[paste0('fixed_A',key,'_adaptive')]]<-list(A=A,rule=NULL)
  }
  if(!is.null(selection))designs$learned_EfficientESC<-list(A=selection$A,rule=selection$rule)
  else designs$learned_EfficientESC<-list(A=NULL,rule=NULL)
  if(s$experiment!='E2') {
    ref<-ctx$reference$valid_asymptotic
    designs$Oracle<-list(A=parse_set(ref$A),rule=c(ref$p0,ref$p1))
  }
  regret<-NULL
  if(s$experiment %in% c('E1','E3','E5')) {
    regret<-capture_fit(e$regret_optimal_design(obs,pilot,a$final_budget,p))
    designs[['Regret-optimal']]<-if(is.null(regret$value))list(A=NULL,rule=NULL) else regret$value
  }
  # Preserve the original main-pool size for E2; full-budget comparators
  # use a separate pool and never enlarge this one.
  pool_n<-as.integer(floor(a$final_budget/min(vapply(p$candidate_sets,e$measurement_cost,numeric(1),params=p))))
  pool<-e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,p)
  output<-list();main_fit<-NULL;learned_design<-designs$learned_EfficientESC
  for(method in names(designs)) {
    z<-designs[[method]]
    if(is.null(z$A)||is.null(z$rule)) {
      cap<-if(method=='Regret-optimal')regret else selected
      output[[method]]<-method_row(ctx,r,method,cap=cap,extra=provenance,planning_ok=FALSE)
      next
    }
    m<-as.integer(floor(a$final_budget/e$measurement_cost(z$A,p)))
    seed<-fold_seed(ctx,r,seeds,method,z$A)
    cap<-capture_fit({
      main<-e$realize_final_sample_from_crn_pool(pool,m,z$A,z$rule,p)$observed
      if(method=='Regret-optimal')e$regret_optimal_estimate(obs,main,regret$value,p)
      else e$estimate_final_efficientesc(obs,main,z$A,z$rule,L=d$L_final,seed=seed,alpha=d$alpha)
    })
    if(method=='learned_EfficientESC')main_fit<-cap$value
    extra<-c(provenance,list(final_fold_seed=seed,
      actual_pilot_cost=a$n_pilot*a$pilot_cost,
      actual_main_cost=m*e$measurement_cost(z$A,p),
      actual_total_cost=a$n_pilot*a$pilot_cost+m*e$measurement_cost(z$A,p)))
    output[[method]]<-method_row(ctx,r,method,z$A,z$rule,m,cap,extra=extra)
  }
  z<-learned_design
  plus<-if(is.null(main_fit))list(value=NULL,error='Main EfficientESC fit failed',warnings=character()) else
    capture_fit(fit_efficientesc_plus(ctx,obs,pilot,main_fit,seeds$plus_pilot))
  m<-if(is.null(z$A))NA_integer_ else as.integer(floor(a$final_budget/e$measurement_cost(z$A,p)))
  output$plus<-method_row(ctx,r,'EfficientESC+',z$A,z$rule,m,plus,
    extra=c(provenance,list(plus_pilot_fold_seed=seeds$plus_pilot,
      actual_pilot_cost=a$n_pilot*a$pilot_cost,
      actual_main_cost=if(is.na(m))NA_real_ else m*e$measurement_cost(z$A,p),
      actual_total_cost=if(is.na(m))NA_real_ else a$n_pilot*a$pilot_cost+m*e$measurement_cost(z$A,p))),
    planning_ok=!is.null(selection))
  if(s$experiment=='E2') {
    full_pool<-e$generate_final_crn_pool(as.integer(floor(s$B)),seeds$final_potential,seeds$final_assignment,p)
    for(A in representative_sets(ctx)) {
      method<-paste0('full_budget_A',set_key(A),'_balanced')
      original_method<-paste0('fixed_A',set_key(A),'_balanced')
      seed<-fold_seed(ctx,r,seeds,original_method,A,TRUE)
      m<-as.integer(floor(s$B/e$measurement_cost(A,p)))
      cap<-capture_fit({main<-e$realize_final_sample_from_crn_pool(full_pool,m,A,c(.5,.5),p)$observed
        e$estimate_final_efficientesc(obs,main,A,c(.5,.5),L=d$L_final,seed=seed,alpha=d$alpha)})
      output[[method]]<-method_row(ctx,r,method,A,c(.5,.5),m,cap,family='full_budget',
        extra=c(provenance,list(n_pilot=0L,lambda_pilot=0,pilot_budget=0,
          main_budget=s$B,h_n=s$n_obs/s$B,actual_pilot_cost=0,
          actual_main_cost=m*e$measurement_cost(A,p),actual_total_cost=m*e$measurement_cost(A,p))))
    }
  }
  list(estimates=bind_fill(output),planning=plans)
}
run_replication <- function(s,r,d) {
  ctx<-get_context(s,d)
  capture<-capture_fit(if(s$experiment=='E4')stop('Use the final dedicated cost-budget runtime') else run_replication_standard(ctx,r))
  if(!is.null(capture$value)) {
    result<-capture$value
    if(length(capture$warnings))result$estimates$warning_messages<-paste(
      result$estimates$warning_messages,paste(capture$warnings,collapse=' | '),sep=' | ')
    return(result)
  }
  methods<-expected_methods(ctx)
  rows<-lapply(methods,function(method){
    full<-startsWith(method,'full_budget_')
    method_row(ctx,r,method,cap=capture,planning_ok=FALSE,
      family=if(full)'full_budget' else 'common_budget',
      extra=if(full)list(n_pilot=0L,lambda_pilot=0,pilot_budget=0,main_budget=s$B,h_n=s$n_obs/s$B) else list())
  })
  list(estimates=bind_fill(rows),planning=data.frame())
}
expected_methods <- function(ctx) {
  if(ctx$scenario$experiment=='E4')return(c('known_expected','estimated_expected','known_strict','estimated_strict'))
  if(ctx$scenario$planning_only)return('learned_EfficientESC')
  methods<-c('learned_EfficientESC','EfficientESC+')
  if(ctx$scenario$experiment=='E2')return(c(methods,paste0('full_budget_A',c('1','12','123'),'_balanced')))
  methods<-c(methods,'Oracle',unlist(lapply(representative_sets(ctx),function(A)
    paste0('fixed_A',set_key(A),c('_balanced','_adaptive')))))
  if(ctx$scenario$experiment!='E6')methods<-c(methods,'Regret-optimal')
  methods
}
worker_replication <- function(job,config) {
  initialize_experiment(config$experiment)
  run_replication(job$s,job$r,config)
}
