# Only the missing fixed-set comparators. Parent simulation sources stay frozen.
fixed_sets_requested <- function(experiment) {
  switch(experiment,E1=list(2L,3L,c(1L,3L),c(2L,3L)),
    E5=list(c(1L,3L),c(1L,4L),1:3,c(1L,2L,4L),c(1L,3L,4L)),
    stop('Missing fixed-set extension is defined only for E1 and E5'))
}
fixed_sets_methods <- function(sets) unlist(lapply(sets,function(A)
  paste0('fixed_A',set_key(A),c('_balanced','_adaptive'))),use.names=FALSE)

install_fixed_sets_runtime <- function() {
  if(isTRUE(get0('.fixed_sets_runtime_loaded',envir=.GlobalEnv,inherits=FALSE)))return(invisible(NULL))
  initialize_generalized_engine()
  assign('.fixed_sets_parent_signature',simulation_signature,envir=.GlobalEnv)
  assign('simulation_signature',fixed_sets_signature,envir=.GlobalEnv)
  assign('run_replication',fixed_sets_replication,envir=.GlobalEnv)
  assign('worker_replication',fixed_sets_worker,envir=.GlobalEnv)
  assign('.fixed_sets_runtime_loaded',TRUE,envir=.GlobalEnv)
  invisible(NULL)
}
fixed_sets_signature <- function(d) {
  signature<-.fixed_sets_parent_signature(d)
  signature$Fixed_sets_extension<-list(version='saved-planning-new-final-fits-v1',
    files=tools::md5sum('R/methods/fixed_designs.R'),
    planning_cache=unname(tools::md5sum(d$fixed_planning_cache)))
  signature
}
fixed_sets_worker <- function(job,config) {
  if(!isTRUE(get0('.fixed_sets_runtime_loaded',envir=.GlobalEnv,inherits=FALSE))) {
    source('R/methods/fixed_designs.R',local=FALSE)
    install_fixed_sets_runtime()
  }
  fixed_sets_replication(job$s,job$r,config)
}

.fixed_planning_memory<-new.env(parent=emptyenv())
fixed_rule_cache <- function(d) {
  key<-d$fixed_planning_cache
  if(!exists(key,envir=.fixed_planning_memory,inherits=FALSE))
    assign(key,readRDS(key),envir=.fixed_planning_memory)
  get(key,envir=.fixed_planning_memory,inherits=FALSE)
}
fixed_sets_replication <- function(s,r,d) {
  ctx<-get_context(s,d);e<-ctx$engine;p<-ctx$params;a<-ctx$allocation
  methods<-fixed_sets_methods(d$fixed_extension_sets)
  outer<-capture_fit({
    seeds<-replication_seeds(ctx,r)
    cache<-fixed_rule_cache(d);i<-match(s$scenario_id,cache$scenario_id)
    # The saved parent seeds are checked on EVERY replication before fitting.
    wanted<-c(seeds$observational,seeds$pilot,seeds$final_potential,seeds$final_assignment)
    if(is.na(i)||anyNA(cache$seeds[r,i,])||any(cache$seeds[r,i,]!=wanted))
      stop('Saved parent seeds do not match fixed-set replay')
    obs<-e$generate_observational_sample(s$n_obs,seeds$observational,p)$observed
    # Keep exactly the parent's pool size: changing it changes subsequent RNG draws.
    pool_n<-as.integer(floor(a$final_budget/min(vapply(p$candidate_sets,
      e$measurement_cost,numeric(1),params=p))))
    pool<-e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,p)
    provenance<-list(observational_seed=seeds$observational,pilot_seed=seeds$pilot,
      final_potential_seed=seeds$final_potential,final_assignment_seed=seeds$final_assignment,
      fixed_extension_definition='original_budget_pool_and_seeds_saved_planning_rule')
    rows<-list()
    for(k in seq_along(d$fixed_extension_sets)) {
      A<-d$fixed_extension_sets[[k]];m<-as.integer(floor(a$final_budget/e$measurement_cost(A,p)))
      for(kind in c('balanced','adaptive')) {
        method<-paste0('fixed_A',set_key(A),'_',kind)
        rule<-if(kind=='balanced')c(.5,.5) else unname(cache$rules[r,i,k,])
        fold<-fold_seed(ctx,r,seeds,method,A)
        cap<-capture_fit({
          if(any(!is.finite(rule)))stop('Original planning table has no usable adaptive rule for ',cost_label(A))
          main<-e$realize_final_sample_from_crn_pool(pool,m,A,rule,p)$observed
          e$estimate_final_efficientesc(obs,main,A,rule,L=d$L_final,seed=fold,alpha=d$alpha)
        })
        rows[[method]]<-method_row(ctx,r,method,A,if(anyNA(rule))NULL else rule,m,cap,
          planning_ok=kind=='balanced'||all(is.finite(rule)),
          extra=c(provenance,list(final_fold_seed=fold,
            actual_pilot_cost=a$n_pilot*a$pilot_cost,actual_main_cost=m*e$measurement_cost(A,p),
            actual_total_cost=a$n_pilot*a$pilot_cost+m*e$measurement_cost(A,p))))
      }
    }
    list(estimates=bind_fill(rows),planning=data.frame())
  })
  if(!is.null(outer$value))return(outer$value)
  list(estimates=bind_fill(lapply(methods,function(method)
    method_row(ctx,r,method,cap=outer,planning_ok=FALSE))),planning=data.frame())
}

fixed_read_columns <- function(path,characters,numerics) {
  header<-names(read.csv(path,nrows=0,check.names=FALSE))
  required<-c(characters,numerics)
  if(!all(required %in% header))stop('Missing saved columns in ',path,': ',
    paste(setdiff(required,header),collapse=', '))
  classes<-setNames(rep('NULL',length(header)),header)
  classes[characters]<-'character';classes[numerics]<-'numeric'
  read.csv(path,colClasses=classes,stringsAsFactors=FALSE,check.names=FALSE)
}
prepare_fixed_rule_cache <- function(parent_dir,d,out,sets) {
  raw_file<-file.path(parent_dir,'replications.csv')
  plan_file<-file.path(parent_dir,'planning_candidates.csv')
  if(!file.exists(raw_file)||!file.exists(plan_file))
    stop('Keep parent replications.csv AND planning_candidates.csv on the server for fixed-set additions')
  hashes<-unname(tools::md5sum(c(raw_file,plan_file)))
  path<-file.path(out,'parent_planning_rules.rds')
  if(file.exists(path)) {
    old<-readRDS(path)
    if(!identical(old$source_hashes,hashes)||!identical(old$sets,sets)||
       !identical(old$scenario_id,d$scenarios$scenario_id))
      stop('Saved fixed-set rule cache does not match parent data/config')
    return(list(path=path,hashes=hashes))
  }
  raw<-fixed_read_columns(raw_file,c('scenario_id','method'),
    c('replication_id','observational_seed','pilot_seed','final_potential_seed','final_assignment_seed'))
  raw<-raw[raw$method=='learned_EfficientESC'&raw$scenario_id %in% d$scenarios$scenario_id,,drop=FALSE]
  key<-paste(raw$scenario_id,raw$replication_id,sep='::')
  expected<-as.vector(outer(d$scenarios$scenario_id,seq_len(d$n_rep),paste,sep='::'))
  if(anyDuplicated(key)||!setequal(key,expected))stop('Parent non-planning replication grid is incomplete')
  si<-match(raw$scenario_id,d$scenarios$scenario_id);ri<-raw$replication_id
  seed_names<-c('observational_seed','pilot_seed','final_potential_seed','final_assignment_seed')
  seeds<-array(NA_real_,c(d$n_rep,nrow(d$scenarios),4L),
    dimnames=list(NULL,d$scenarios$scenario_id,seed_names))
  for(j in seq_along(seed_names))seeds[cbind(ri,si,j)]<-raw[[seed_names[j]]]
  if(anyNA(seeds))stop('Parent seed provenance is missing; no unverified replay will be started')
  rm(raw);gc()
  plans<-fixed_read_columns(plan_file,c('scenario_id','A'),c('replication_id','p0','p1'))
  labels<-vapply(sets,cost_label,character(1))
  plans<-plans[plans$scenario_id %in% d$scenarios$scenario_id&plans$A %in% labels,,drop=FALSE]
  if(anyDuplicated(paste(plans$scenario_id,plans$replication_id,plans$A,sep='::')))
    stop('Duplicate saved adaptive planning rules')
  rules<-array(NA_real_,c(d$n_rep,nrow(d$scenarios),length(sets),2L),
    dimnames=list(NULL,d$scenarios$scenario_id,labels,c('p0','p1')))
  si<-match(plans$scenario_id,d$scenarios$scenario_id);ai<-match(plans$A,labels)
  ri<-plans$replication_id
  if(anyNA(ri)||any(ri<1L|ri>d$n_rep|ri!=floor(ri)))stop('Invalid planning replication IDs')
  for(j in 1:2)rules[cbind(ri,si,ai,j)]<-plans[[c('p0','p1')[j]]]
  if(any(is.finite(rules)&(rules<.1-1e-12|rules>.9+1e-12)))stop('Saved assignment rule is outside bounds')
  # Absent/failed original planning rows remain NA and become explicit adaptive failures.
  audit<-expand.grid(replication_id=seq_len(d$n_rep),scenario_id=d$scenarios$scenario_id,
    A=labels,stringsAsFactors=FALSE)
  audit$rule_available<-as.vector(is.finite(rules[,,,1])&is.finite(rules[,,,2]))
  write_csv(audit,file.path(out,'parent_planning_audit.csv'))
  if(!identical(hashes,unname(tools::md5sum(c(raw_file,plan_file)))))stop('Parent files changed during rule export')
  atomic_rds(list(scenario_id=d$scenarios$scenario_id,sets=sets,rules=rules,seeds=seeds,
    source_hashes=hashes),path)
  list(path=path,hashes=hashes)
}
run_fixed_sets_extension <- function(parent_run_dir,workers=47L,checkpoint_every=188L) {
  parent<-readRDS(file.path(parent_run_dir,'manifest.rds'));d<-parent$config
  if(d$n_rep!=5000L||!d$experiment %in% c('E1','E5'))stop('This supplement handles E1/E5, 5000 replications only')
  if(dir.exists(file.path(parent_run_dir,'RUNNING.lock')))stop('Parent run is locked; wait for completion')
  if(is.null(parent$signature$DGP_vector_fix))stop('Use results after the vector-coefficient repair')
  install_fixed_sets_runtime()
  if(!identical(parent$signature,.fixed_sets_parent_signature(d)))
    stop('Use the same repaired source files and R version as the parent simulation')
  out<-file.path(parent_run_dir,'extensions/fixed_sets')
  if(file.exists(file.path(out,'COMPLETE.rds'))) {
    source('R/reporting/benchmarks.R',local=TRUE)
    read_fixed_sets_summary(parent_run_dir,required=TRUE)
    return(invisible(out))
  }
  ext<-d;ext$parent_signature<-parent$signature;ext$parent_run_dir<-parent_run_dir;ext$run_dir<-out
  ext$scenarios<-d$scenarios[!d$scenarios$planning_only,,drop=FALSE]
  ext$fixed_extension_sets<-fixed_sets_requested(d$experiment)
  ext$workers<-as.integer(workers);ext$checkpoint_every<-as.integer(checkpoint_every)
  if(dir.exists(file.path(out,'RUNNING.lock')))stop('Fixed-set extension is already running')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  cache<-prepare_fixed_rule_cache(parent_run_dir,ext,out,ext$fixed_extension_sets)
  ext$fixed_planning_cache<-cache$path
  ext$parent_replications_hash<-cache$hashes[1]
  ext$parent_planning_hash<-cache$hashes[2]
  run_experiment(ext)
  source('R/reporting/summaries.R',local=FALSE);summarize_run(out)
  summary<-read.csv(file.path(out,'summary/inference.csv'),stringsAsFactors=FALSE)
  expected<-as.vector(outer(ext$scenarios$scenario_id,fixed_sets_methods(ext$fixed_extension_sets),paste,sep='::'))
  keys<-paste(summary$scenario_id,summary$method,sep='::')
  if(anyDuplicated(keys)||!setequal(keys,expected)||any(summary$n_attempted!=5000L)||
     any(summary$n_success<2L)||any(!is.finite(summary$normalized_variance)))
    stop('Fixed-set extension is incomplete/invalid; inspect its summary/failures.csv')
  atomic_rds(list(signature=readRDS(file.path(out,'manifest.rds'))$signature,
    parent_signature=parent$signature,completed_at=Sys.time()),file.path(out,'COMPLETE.rds'))
  invisible(out)
}
