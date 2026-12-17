# Additional benchmark only. This file is outside the frozen simulation folders.
install_oracle_plus_runtime <- function(experiment) {
  if(isTRUE(get0('.oracle_plus_runtime_loaded',envir=.GlobalEnv,inherits=FALSE)))return(invisible(NULL))
  if(experiment=='E2')initialize_pilot_reuse()
  if(experiment=='E6')initialize_continuous_oracle()
  if(experiment %in% c('E1','E3','E5','E6'))
    initialize_generalized_engine()
  assign('.oracle_plus_parent_signature',simulation_signature,envir=.GlobalEnv)
  assign('simulation_signature',oracle_plus_signature,envir=.GlobalEnv)
  assign('run_replication',oracle_plus_replication,envir=.GlobalEnv)
  assign('worker_replication',oracle_plus_worker,envir=.GlobalEnv)
  assign('.oracle_plus_runtime_loaded',TRUE,envir=.GlobalEnv)
  invisible(NULL)
}
oracle_plus_signature <- function(d) {
  s<-.oracle_plus_parent_signature(d)
  s$Oracle_plus_extension<-list(version='oracle-design-pilot-pooling-v1',
    files=tools::md5sum(c('R/methods/oracle_benchmarks.R',
      if(d$experiment=='E2'&&identical(d$oracle_plus_mode,'cache'))'results/raw/main_oracle_cache.rds')))
  s
}
oracle_plus_worker <- function(job,config) {
  if(!isTRUE(get0('.oracle_plus_runtime_loaded',envir=.GlobalEnv,inherits=FALSE))) {
    source('R/methods/oracle_benchmarks.R',local=FALSE)
    install_oracle_plus_runtime(config$experiment)
  }
  oracle_plus_replication(job$s,job$r,config)
}
oracle_plus_replication <- function(s,r,d) {
  ctx<-get_context(s,d);e<-ctx$engine;p<-ctx$params;a<-ctx$allocation
  ref<-ctx$reference$valid_asymptotic
  A<-parse_set(ref$A);rule<-c(ref$p0,ref$p1)
  m<-as.integer(floor(a$final_budget/e$measurement_cost(A,p)))
  seeds<-replication_seeds(ctx,r);fold<-fold_seed(ctx,r,seeds,'Oracle',A)
  extra<-list(observational_seed=seeds$observational,pilot_seed=seeds$pilot,
    final_potential_seed=seeds$final_potential,final_assignment_seed=seeds$final_assignment,
    final_fold_seed=fold,plus_pilot_fold_seed=seeds$plus_pilot,
    actual_pilot_cost=a$n_pilot*a$pilot_cost,actual_main_cost=m*e$measurement_cost(A,p),
    actual_total_cost=a$n_pilot*a$pilot_cost+m*e$measurement_cost(A,p),
    oracle_plus_definition='original_asymptotic_oracle_design_with_pilot_pooling')
  fitted<-capture_fit({
    obs<-e$generate_observational_sample(s$n_obs,seeds$observational,p)$observed
    pilot<-e$generate_pilot_sample(a$n_pilot,seeds$pilot,p)$observed
    # Preserve the EXACT original pool size, not just the same RNG seeds.
    pool_n<-as.integer(floor(a$final_budget/min(vapply(p$candidate_sets,
      e$measurement_cost,numeric(1),params=p))))
    pool<-e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,p)
    main<-e$realize_final_sample_from_crn_pool(pool,m,A,rule,p)$observed
    fit<-capture_fit(e$estimate_final_efficientesc(obs,main,A,rule,
      L=d$L_final,seed=fold,alpha=d$alpha))
    plus<-if(is.null(fit$value))list(value=NULL,error='Oracle main fit failed',warnings=character()) else
      capture_fit(fit_efficientesc_plus(ctx,obs,pilot,fit$value,seeds$plus_pilot))
    list(estimates=bind_fill(list(
      method_row(ctx,r,'Oracle',A,rule,m,fit,extra=extra),
      method_row(ctx,r,'Oracle+',A,rule,m,plus,extra=extra))),planning=data.frame())
  })
  if(!is.null(fitted$value)) {
    z<-fitted$value
    if(length(fitted$warnings))z$estimates$warning_messages<-paste(
      z$estimates$warning_messages,paste(fitted$warnings,collapse=' | '),sep=' | ')
    return(z)
  }
  list(estimates=bind_fill(lapply(c('Oracle','Oracle+'),function(method)
    method_row(ctx,r,method,A,rule,m,cap=fitted,extra=extra))),planning=data.frame())
}
read_oracle_parent_raw <- function(run_dir) {
  path<-file.path(run_dir,'replications.csv')
  if(!file.exists(path)) {
    candidates<-file.path(run_dir,c('oracle_plus_components.rds','replication_points.rds'))
    compact<-candidates[file.exists(candidates)][1]
    if(is.na(compact))stop('Need replications.csv or exported compact point components: ',run_dir)
    x<-readRDS(compact);parent<-readRDS(file.path(run_dir,'manifest.rds'))
    if(!identical(x$parent_signature,parent$signature))stop('Compact components do not match the parent manifest')
    raw<-x$rows
    attr(raw,'parent_replications_hash')<-x$parent_replications_hash
    return(raw)
  }
  header<-names(read.csv(path,nrows=0,check.names=FALSE))
  keep<-intersect(c('experiment','variant','scenario_id','scenario_index','replication_id',
    'method','status','tau_hat','n_obs','B','B_over_n','n_over_B','n_pilot','lambda_pilot',
    'pilot_budget','main_budget','h_n','K_plan','L_final','tau_truth','b_scale','planning_only',
    'valid_oracle_Q_finite','valid_oracle_Q_asymptotic','oracle_sets','version','master_seed',
    'n_final','A_selected','p0','p1','pilot_estimate','observational_seed','pilot_seed',
    'final_potential_seed','final_assignment_seed','plus_pilot_fold_seed'),header)
  classes<-setNames(rep('NULL',length(header)),header)
  classes[keep]<-'character'
  x<-read.csv(path,colClasses=classes,stringsAsFactors=FALSE,check.names=FALSE)
  text<-c('experiment','variant','scenario_id','method','status','A_selected','oracle_sets','version','planning_only')
  for(name in setdiff(keep,text))
    x[[name]]<-suppressWarnings(as.numeric(x[[name]]))
  if('planning_only' %in% names(x))x$planning_only<-x$planning_only=='TRUE'
  attr(x,'parent_replications_hash')<-unname(tools::md5sum(path))
  x
}
audit_oracle_replay <- function(parent_raw,extension_raw,d,out) {
  a<-parent_raw[parent_raw$method=='Oracle',,drop=FALSE]
  b<-extension_raw[extension_raw$method=='Oracle',,drop=FALSE]
  if(nrow(a)) {
    key<-function(x)paste(x$scenario_id,x$replication_id,sep='::')
    if(anyDuplicated(key(a))||!setequal(key(a),key(b)))stop('Oracle replay keys differ from the parent run')
    b<-b[match(key(a),key(b)),,drop=FALSE]
    if(any(a$status!=b$status))stop('Oracle replay fit statuses differ from the parent run')
    ok<-which(a$status=='ok')
    delta<-abs(a$tau_hat[ok]-b$tau_hat[ok])
    audit<-data.frame(scenario_id=a$scenario_id[ok],replication_id=a$replication_id[ok],
      parent_estimate=a$tau_hat[ok],replay_estimate=b$tau_hat[ok],absolute_difference=delta)
    write_csv(audit,file.path(out,'oracle_replay_audit.csv'))
    if(any(delta>1e-8*(1+abs(a$tau_hat[ok]))))
      stop('Oracle replay differs from saved parent estimates; inspect oracle_replay_audit.csv')
  } else if(d$experiment=='E2'&&d$n_rep==5000L) {
    old<-read.csv('results/supporting/main/variance_sigma_h_K5_5000_inference_summary.csv')
    old<-old[old$method=='Oracle',,drop=FALSE]
    now<-read.csv(file.path(out,'summary/inference.csv'))
    now<-now[now$method=='Oracle',,drop=FALSE];old<-old[match(now$n_obs,old$n_obs),,drop=FALSE]
    audit<-data.frame(n_obs=now$n_obs,original_n=old$n_rep,replay_n=now$n_success,
      mean_difference=now$mean_estimate-old$mean_estimate,
      variance_difference=now$empirical_variance-old$empirical_variance)
    write_csv(audit,file.path(out,'oracle_replay_audit.csv'))
    if(anyNA(audit)||any(audit$original_n!=audit$replay_n)||
       any(abs(audit$mean_difference)>1e-6)||any(abs(audit$variance_difference)>1e-6))
      stop('Replayed E2 Oracle differs from the frozen original; inspect oracle_replay_audit.csv')
  }
  invisible(NULL)
}
run_oracle_plus <- function(parent_run_dir,workers=8L,checkpoint_every=188L) {
  parent<-readRDS(file.path(parent_run_dir,'manifest.rds'));d<-parent$config
  if(!d$experiment %in% c('E1','E2','E3','E5','E6'))stop('Oracle+ is added only where EfficientESC+ is used')
  if(dir.exists(file.path(parent_run_dir,'RUNNING.lock')))
    stop('Parent run is still active or has a stale lock. Wait for its job to finish and inspect its log first.')
  install_oracle_plus_runtime(d$experiment)
  if(!identical(parent$signature,.oracle_plus_parent_signature(d)))
    stop('Parent source/config/R signature differs; use the same repaired source files and R environment')
  raw<-read_oracle_parent_raw(parent_run_dir)
  expected<-as.vector(outer(d$scenarios$scenario_id,seq_len(d$n_rep),paste,sep='::'))
  if(!setequal(unique(paste(raw$scenario_id,raw$replication_id,sep='::')),expected))
    stop('Parent replication jobs are incomplete; finish/consolidate the parent simulation first')
  extension<-d
  extension$oracle_plus_mode<-'replay'
  extension$parent_signature<-parent$signature
  extension$parent_run_dir<-parent_run_dir
  extension$run_dir<-file.path(parent_run_dir,'extensions','oracle_plus')
  extension$scenarios<-d$scenarios[!d$scenarios$planning_only,,drop=FALSE]
  extension$workers<-as.integer(workers);extension$checkpoint_every<-as.integer(checkpoint_every)
  if(!nrow(extension$scenarios))stop('Planning-only scenarios do not need Oracle+')
  run_experiment(extension)
  source('R/reporting/summaries.R',local=FALSE)
  summarize_run(extension$run_dir)
  extension_raw<-readRDS(file.path(extension$run_dir,'replications.rds'))
  audit_oracle_replay(raw,extension_raw,d,extension$run_dir)
  summary<-read.csv(file.path(extension$run_dir,'summary/inference.csv'))
  if(any(summary$n_attempted!=d$n_rep)||any(summary$n_success<2L)||
     any(!is.finite(summary$normalized_variance)))
    stop('Oracle+ has incomplete/invalid estimates; inspect extension summary/failures.csv')
  atomic_rds(list(signature=readRDS(file.path(extension$run_dir,'manifest.rds'))$signature,
    parent_signature=parent$signature,completed_at=Sys.time()),
    file.path(extension$run_dir,'COMPLETE.rds'))
  invisible(extension$run_dir)
}

# Exact arithmetic on saved, paired replication-level components. No model fits.
oracle_plus_cache_signature <- function(d) {
  runtime<-d;runtime$workers<-NULL;runtime$checkpoint_every<-NULL
  # This operation only combines stored numbers. Parent computational/R
  # provenance is retained, while a different LOCAL plotting R is allowed.
  list(config=runtime,Oracle_plus_extension=list(version='paired-point-cache-v1',
    files=tools::md5sum(c('R/methods/oracle_benchmarks.R',
      if(d$experiment=='E2')'results/raw/main_oracle_cache.rds'))))
}
cached_oracle_plus_rows <- function(parent_raw,d) {
  s<-d$scenarios[!d$scenarios$planning_only,,drop=FALSE]
  plus<-parent_raw[parent_raw$method=='EfficientESC+'&parent_raw$scenario_id %in% s$scenario_id,,drop=FALSE]
  key<-function(x)paste(x$scenario_id,x$replication_id,sep='::')
  expected<-as.vector(outer(s$scenario_id,seq_len(d$n_rep),paste,sep='::'))
  if(anyDuplicated(key(plus))||!setequal(key(plus),expected))
    stop('Saved EfficientESC+ replication rows are incomplete')
  if(!'pilot_estimate' %in% names(plus))
    stop('Saved raw CSV lacks pilot_estimate; use --mode replay for the separate benchmark')
  original<-parent_raw[parent_raw$method=='Oracle'&parent_raw$scenario_id %in% s$scenario_id,,drop=FALSE]
  if(d$experiment=='E2') {
    file<-'results/raw/main_oracle_cache.rds'
    if(!file.exists(file))stop('Upload the extracted original Oracle replication cache: ',file)
    original<-readRDS(file)
    original<-original[original$replication_id<=d$n_rep&original$n_obs %in% s$n_obs,,drop=FALSE]
    id<-match(paste(plus$n_obs,plus$replication_id),paste(original$n_obs,original$replication_id))
    if(anyNA(id))stop('Frozen E2 Oracle cache does not cover this replication grid')
    original<-original[id,,drop=FALSE];original$scenario_id<-plus$scenario_id
    for(nm in c('n_obs','B','n_pilot','tau_truth','master_seed','observational_seed',
      'pilot_seed','final_potential_seed','final_assignment_seed')) {
      if(!all(nm %in% names(plus))||anyNA(plus[[nm]])||
         any(abs(plus[[nm]]-original[[nm]])>1e-9))
        stop('E2 Oracle cache does not match saved sample sizes/budget/seeds: ',nm)
    }
  } else {
    if(anyDuplicated(key(original))||!setequal(key(original),expected))
      stop('Saved Oracle replication rows are incomplete; use --mode replay')
    original<-original[match(key(plus),key(original)),,drop=FALSE]
  }
  oracle_ok<-!is.na(original$status)&original$status=='ok'&is.finite(original$tau_hat)
  missing<-which(oracle_ok&!is.finite(plus$pilot_estimate))
  if(length(missing))stop(length(missing),
    ' Oracle rows lack a saved pilot estimate; no conditional curve was invented. Use --mode replay.')
  fields<-intersect(c('experiment','variant','scenario_id','scenario_index','replication_id',
    'n_obs','B','B_over_n','n_over_B','n_pilot','lambda_pilot','pilot_budget','main_budget',
    'h_n','K_plan','L_final','tau_truth','b_scale','planning_only','valid_oracle_Q_finite',
    'valid_oracle_Q_asymptotic','oracle_sets','version','master_seed'),names(plus))
  oracle<-plus[fields]
  for(nm in c('status','tau_hat','n_final','A_selected','p0','p1'))oracle[[nm]]<-original[[nm]]
  oracle$status<-ifelse(oracle_ok,'ok','error')
  oracle$error_message<-ifelse(oracle_ok,'','Saved Oracle fit is invalid')
  oracle$method<-'Oracle';oracle$family<-'common_budget';oracle$planning_status<-'ok'
  oracle$estimated_se<-NA_real_;oracle$coverage<-NA_real_
  oracle$inference_available<-FALSE
  oracle$se_kind<-'point_components_only_no_Wald_SE_reconstructed'
  pooled<-oracle;pooled$method<-'Oracle+'
  pooled$plus_weight<-pooled$n_pilot/(pooled$n_pilot+pooled$n_final)
  pooled$pilot_estimate<-plus$pilot_estimate;pooled$main_estimate<-original$tau_hat
  pooled$tau_hat<-pooled$plus_weight*pooled$pilot_estimate+
    (1-pooled$plus_weight)*pooled$main_estimate
  pooled$status<-ifelse(oracle_ok&is.finite(pooled$tau_hat),'ok','error')
  pooled$error_message<-ifelse(pooled$status=='ok','','Oracle main or cached pilot estimate is unavailable')
  pooled$cache_definition<-'same saved pilot estimate + paired Oracle main estimate'
  bind_fill(list(oracle,pooled))
}
summarize_oracle_point_rows <- function(raw,d,out) {
  groups<-split(raw,paste(raw$scenario_id,raw$method,sep='::'),drop=TRUE)
  summary<-bind_fill(lapply(groups,function(z) {
    a<-z[which(z$status=='ok'&is.finite(z$tau_hat)),,drop=FALSE]
    nr<-nrow(a);n<-z$n_obs[1];v<-if(nr>1L)var(a$tau_hat) else NA_real_
    error<-a$tau_hat-a$tau_truth
    fourth<-if(nr>1L)mean((a$tau_hat-mean(a$tau_hat))^4) else NA_real_
    vse<-if(nr>1L)n*sqrt(max(0,(fourth-((nr-3)/(nr-1))*v^2)/nr)) else NA_real_
    meta<-z[1,intersect(c('experiment','variant','scenario_id','method','family','n_obs',
      'B','B_over_n','n_over_B','tau_truth','b_scale','planning_only','valid_oracle_Q_finite',
      'valid_oracle_Q_asymptotic','oracle_sets'),names(z)),drop=FALSE]
    cbind(meta,data.frame(n_planned=d$n_rep,n_attempted=nrow(z),n_success=nr,
      n_failed=nrow(z)-nr,n_design_only=0L,complete=nrow(z)==d$n_rep,
      conditional_on_success=nr<nrow(z),mean_estimate=if(nr)mean(a$tau_hat) else NA_real_,
      bias=if(nr)mean(error) else NA_real_,bias_mcse=if(nr>1L)sd(error)/sqrt(nr) else NA_real_,
      mse=if(nr)mean(error^2) else NA_real_,normalized_mse=if(nr)n*mean(error^2) else NA_real_,
      empirical_variance=v,empirical_sd=sqrt(v),normalized_variance=n*v,variance_mcse=vse,
      variance_mc_lower=if(is.finite(vse))max(0,n*v-1.96*vse) else NA_real_,
      variance_mc_upper=if(is.finite(vse))n*v+1.96*vse else NA_real_,
      coverage=NA_real_,coverage_mcse=NA_real_,average_estimated_se=NA_real_,
      average_interval_length=NA_real_,inference_available=FALSE))
  }))
  dir.create(file.path(out,'summary'),recursive=TRUE,showWarnings=FALSE)
  write_csv(summary,file.path(out,'summary/inference.csv'))
  write_csv(raw[which(raw$status!='ok'),,drop=FALSE],file.path(out,'summary/failures.csv'))
  summary
}
run_oracle_plus_from_cache <- function(parent_run_dir) {
  parent<-readRDS(file.path(parent_run_dir,'manifest.rds'));d<-parent$config
  if(!d$experiment %in% c('E1','E2','E3','E5','E6'))stop('E4 has no plus estimator')
  if(dir.exists(file.path(parent_run_dir,'RUNNING.lock')))
    stop('Wait for the parent run to finish; inspect its lock/log if it has already exited')
  if(d$experiment=='E2'&&is.null(parent$signature$E2_dependencies_fix))
    stop('Use the E2 output after its dependency repair')
  if(d$experiment!='E2'&&is.null(parent$signature$DGP_vector_fix))
    stop('Use output generated after the DGP vector-coefficient repair')
  if(file.exists(file.path(parent_run_dir,'extensions/oracle_plus/COMPLETE.rds'))) {
    source('R/reporting/benchmarks.R',local=TRUE)
    read_oracle_plus_summary(parent_run_dir,required=TRUE)
    return(invisible(file.path(parent_run_dir,'extensions/oracle_plus')))
  }
  raw<-read_oracle_parent_raw(parent_run_dir)
  scenarios<-d$scenarios[!d$scenarios$planning_only,,drop=FALSE]
  expected<-as.vector(outer(scenarios$scenario_id,seq_len(d$n_rep),paste,sep='::'))
  eligible<-raw$scenario_id %in% scenarios$scenario_id
  if(!setequal(unique(paste(raw$scenario_id[eligible],raw$replication_id[eligible],sep='::')),expected))
    stop('Parent replication jobs are not complete')
  rows<-cached_oracle_plus_rows(raw,d)
  ext<-d;ext$oracle_plus_mode<-'cache';ext$parent_signature<-parent$signature
  ext$parent_run_dir<-parent_run_dir;ext$run_dir<-file.path(parent_run_dir,'extensions','oracle_plus')
  ext$scenarios<-d$scenarios[!d$scenarios$planning_only,,drop=FALSE]
  ext$parent_replications_hash<-attr(raw,'parent_replications_hash')
  if(is.null(ext$parent_replications_hash)||anyNA(ext$parent_replications_hash))
    stop('Missing source-data provenance for cached point estimates')
  signature<-oracle_plus_cache_signature(ext);out<-ext$run_dir
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  lock<-file.path(out,'RUNNING.lock')
  if(!dir.create(lock,showWarnings=FALSE))stop('Oracle+ output is locked: ',lock)
  lock_absolute<-normalizePath(lock,winslash='/',mustWork=TRUE)
  out_absolute<-normalizePath(out,winslash='/',mustWork=TRUE)
  if(dirname(lock_absolute)!=out_absolute||basename(lock_absolute)!='RUNNING.lock')
    stop('Unexpected Oracle+ lock path')
  on.exit(unlink(lock_absolute,recursive=TRUE),add=TRUE)
  path<-file.path(out,'manifest.rds')
  if(file.exists(path)&&!identical(readRDS(path)$signature,signature))
    stop('Oracle+ extension signature changed; archive only its extension directory before rebuilding')
  atomic_rds(list(config=ext,signature=signature,created=Sys.time()),path)
  atomic_rds(rows,file.path(out,'replications.rds'))
  write_csv(rows,file.path(out,'replications.csv'))
  write_csv(ext$scenarios,file.path(out,'scenarios.csv'))
  summary<-summarize_oracle_point_rows(rows,ext,out)
  if(any(summary$n_success<2L)||any(!is.finite(summary$normalized_variance)))
    stop('Oracle+ point estimates are invalid; inspect extension summary/failures.csv')
  atomic_rds(list(signature=signature,parent_signature=parent$signature,completed_at=Sys.time()),
    file.path(out,'COMPLETE.rds'))
  cat('Oracle+ composed from saved paired point estimates; no simulation or nuisance refitting performed.\n')
  invisible(out)
}
