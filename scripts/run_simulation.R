# Expensive Monte Carlo entry point. Packaged result CSVs are never overwritten.
entry<-grep('^--file=',commandArgs(FALSE),value=TRUE)[1]
source(file.path(dirname(sub('^--file=','',entry)),'_entry.R'))
source('R/new experiments/registry.R')
opts<-parse_options();experiment<-resolve_experiment(option(opts,'experiment','main'))
replications<-as.integer(option(opts,'replications','5000'))
workers<-as.integer(option(opts,'workers','1'))
batch<-as.integer(option(opts,'checkpoint-every',as.character(max(25,4*workers))))
stopifnot(replications>=2L,workers>=1L,batch>=workers)
dir.create('results/raw',recursive=TRUE,showWarnings=FALSE)

if(experiment %in% c('main','design_recovery')) {
  for(stem in c('dgp','efficientesc','run_simulation','make_results'))source(paste0('R/core/',stem,'.R'))
  config<-if(experiment=='main')default_variance_simulation_config(replications,workers,
      output_prefix=paste0('main_K5_',replications),checkpoint_every=batch) else
    default_design_recovery_config(replications,workers,
      output_prefix=paste0('design_recovery_K5_',replications),checkpoint_every=batch)
  if(!is.null(opts[['n-grid']])) {
    n<-as.integer(strsplit(opts[['n-grid']],',',fixed=TRUE)[[1]])
    config$scenarios<-config$scenarios[config$scenarios$n_obs %in% n,,drop=FALSE]
    rownames(config$scenarios)<-NULL
  }
  if(!is.null(opts[['output-prefix']]))config$output_prefix<-opts[['output-prefix']]
  if(!is.null(opts[['run-dir']]))config$output_dir<-opts[['run-dir']]
  result<-if(experiment=='main')run_simulation(config) else run_planning_diagnostics(config)
  out<-file.path(config$output_dir,paste0(config$output_prefix,'_summary'));dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(experiment=='main') {
    write.csv(summarize_inference(result$raw),file.path(out,'inference.csv'),row.names=FALSE)
    write.csv(summarize_normalized_variance(result$raw),file.path(out,'normalized_variance.csv'),row.names=FALSE)
    if(is.null(opts[['run-dir']]))saveRDS(result$raw[result$raw$method=='Oracle',,drop=FALSE],'results/raw/main_oracle_cache.rds')
  } else write.csv(summarize_planning_diagnostics(result$raw),file.path(out,'design_recovery.csv'),row.names=FALSE)
} else if(experiment %in% c('E1','E2','E3','E4','E5','E6')) {
  source('R/common/bootstrap.R')
  if(experiment %in% c('E3','E4')) {
    if(replications!=5000L)stop('The final tie/cost-budget experiments require 5000 replications')
    initialize_experiment(experiment)
    config<-e34_v2_config(experiment,workers,batch)
  } else {
    initialize_experiment(experiment)
    n<-if(is.null(opts[['n-grid']]))NULL else as.integer(strsplit(opts[['n-grid']],',',fixed=TRUE)[[1]])
    config<-make_config(experiment,replications,workers,n_grid=n,
      variant=option(opts,'variant'),checkpoint_every=batch)
  }
  if(!is.null(opts[['run-dir']]))config$run_dir<-opts[['run-dir']]
  if(experiment %in% c('E3','E4')) {
    source('R/reporting/summaries.R')
    e34_v2_preflight(config,file.path(config$run_dir,'metadata'))
  }
  run_experiment(config)
  if(experiment %in% c('E3','E4')) {
    source('R/reporting/summaries.R');e34_v2_summarize(config$run_dir)
  } else {
    source('R/reporting/summaries.R');summarize_run(config$run_dir)
  }
  out<-config$run_dir
} else if(experiment %in% c('pilot','pilot_plus','budget_ratio')) {
  module<-switch(experiment,pilot='pilot_sensitivity',pilot_plus='pilot_plus_sensitivity',
    budget_ratio='budget_ratio_sensitivity')
  source(paste0('R/sensitivity/',module,'.R'))
  if(experiment=='pilot_plus') {
    if(replications!=5000L)stop('The final pilot-plus replay requires 5000 parent replications')
    parent<-option(opts,'parent-checkpoint','results/raw/pilot_c1to5_K5_5000_checkpoint.rds')
    out<-option(opts,'run-dir','results/raw/extensions/pilot_plus_c1to5_K5_5000_v2')
    run_pilot_plus_5000(workers,batch,out=out,paths=parent,reuse_e2=FALSE)
  } else {
    prefix<-option(opts,'output-prefix',paste0(switch(experiment,pilot='pilot_c1to5',budget_ratio='budget_ratio_06to10'),'_K5_',replications))
    config<-switch(experiment,pilot=default_pilot_sensitivity_config(n_rep=replications,workers=workers,output_prefix=prefix,checkpoint_every=batch),
      budget_ratio=default_budget_ratio_config(n_rep=replications,workers=workers,output_prefix=prefix,checkpoint_every=batch))
    result<-switch(experiment,pilot=run_pilot_sensitivity(config),budget_ratio=run_budget_ratio_sensitivity(config))
    summary<-switch(experiment,pilot=summarize_pilot_sensitivity(result$raw),budget_ratio=summarize_budget_ratio(result$raw))
    out<-file.path('results/raw',paste0(prefix,'_summary'));dir.create(out,recursive=TRUE,showWarnings=FALSE)
    write.csv(summary,file.path(out,'normalized_variance.csv'),row.names=FALSE)
  }
} else stop('Unknown experiment; see README.md for supported names')
cat('Simulation output: ',out,'\n',sep='')
