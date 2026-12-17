# Load the shared runtime once; repeated sources must preserve initialized engines.
if(!isTRUE(get0('.esc_runtime_bootstrapped',envir=.GlobalEnv,inherits=FALSE))) {
# All entry points set the working directory to this self-contained project.
source('config/defaults.R')
for (f in c('utilities','context','population','simulation','storage'))
  source(paste0('R/common/',f,'.R'))
source('R/new experiments/registry.R')
source('R/new experiments/shared_runtime.R')
for(id in names(experiment_files))load_experiment_module(id)
source('R/methods/fixed_designs.R')
source('R/methods/oracle_benchmarks.R')


make_config <- function(experiment,n_rep=1000L,workers=8L,n_fixed=5000L,
                        n_grid=NULL,variant=NULL,checkpoint_every=25L) {
  experiment<-resolve_experiment(experiment)
  stopifnot(experiment %in% paste0('E',1:6),n_rep>1,n_rep<=10000,
            workers>=1,n_fixed %in% c(5000L,10000L),checkpoint_every>=1)
  d <- complement_defaults(); d$n_rep<-as.integer(n_rep); d$workers<-as.integer(workers)
  d$n_fixed<-as.integer(n_fixed); d$checkpoint_every<-as.integer(checkpoint_every)
  if(!is.null(n_grid)) {
    stopifnot(length(n_grid)>0,all(n_grid %in% d$n_grid),!anyDuplicated(n_grid))
    d$n_grid<-sort(as.integer(n_grid))
  }
  s<-get(paste0('experiment_',experiment))(d)
  # Scenario slots come from the full grid even for --n-grid subsets.
  full_d<-d;full_d$n_grid<-complement_defaults()$n_grid
  full_s<-get(paste0('experiment_',experiment))(full_d)
  identify<-function(z)sprintf('%s_%s_n%05d_b%09d',experiment,z$variant,z$n_obs,round(z$B))
  s$scenario_index<-match(identify(s),identify(full_s)); s$experiment<-experiment
  s$scenario_id<-sprintf('%s_%s_n%05d_b%09d',experiment,s$variant,s$n_obs,round(s$B))
  if(!is.null(variant)) s<-s[s$variant %in% variant,,drop=FALSE]
  if(!nrow(s)) stop('No scenarios selected')
  if(any(s$scenario_index>100L)) stop('Seed grid supports at most 100 scenarios per experiment')
  d$experiment<-experiment; d$scenarios<-s
  d$run_dir<-file.path('results','raw',as.character(d$n_rep),experiment)
  d
}

.esc_runtime_bootstrapped<-TRUE
}
