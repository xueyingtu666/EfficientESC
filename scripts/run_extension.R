# Run a final extension after its matching parent simulation has completed.
entry<-grep('^--file=',commandArgs(FALSE),value=TRUE)[1]
source(file.path(dirname(sub('^--file=','',entry)),'_entry.R'))
opts<-parse_options();extension<-option(opts,'extension')
parent<-option(opts,'parent');workers<-as.integer(option(opts,'workers','1'))
batch<-as.integer(option(opts,'checkpoint-every',as.character(max(25,4*workers))))
if(is.null(parent)||is.null(extension))stop('Use --extension name --parent results/raw/...')
source('R/common/bootstrap.R')
if(extension=='fixed_sets') {
  source('R/methods/fixed_designs.R');run_fixed_sets_extension(parent,workers,batch)
} else if(extension=='oracle_plus') {
  source('R/methods/oracle_benchmarks.R')
  d<-readRDS(file.path(parent,'manifest.rds'))$config
  if(d$experiment=='E6') {
    initialize_continuous_oracle()
    initialize_generalized_engine()
    initialize_continuous_nuisance()
    source('R/methods/oracle_benchmarks.R');run_oracle_plus_from_cache(parent)
  } else run_oracle_plus(parent,workers,batch)
} else if(extension=='budget_estimation') {
  load_experiment_module('E1');run_e1_budget_bias(parent,workers,batch)
  load_experiment_module('E1');write_e1_budget_estimation_csv(parent)
} else stop('Use fixed_sets, oracle_plus, or budget_estimation')
