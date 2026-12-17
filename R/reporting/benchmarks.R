# Read-only overlay. It never starts or resumes a simulation.
read_oracle_plus_summary <- function(run_dir,required=FALSE) {
  root<-file.path(run_dir,'extensions','oracle_plus')
  pending<-function(msg){
    if(required)stop(msg,call.=FALSE)
    message(msg);NULL
  }
  if(!file.exists(file.path(root,'COMPLETE.rds')))
    return(pending(paste0('Oracle+ pending for ',run_dir,'; run the separate Oracle+ extension job.')))
  parent<-readRDS(file.path(run_dir,'manifest.rds'))
  ext<-readRDS(file.path(root,'manifest.rds'));done<-readRDS(file.path(root,'COMPLETE.rds'))
  if(!identical(parent$signature,done$parent_signature)||!identical(ext$signature,done$signature))
    stop('Oracle+ completion marker does not match the saved parent/extension signature')
  if(!is.null(ext$config$parent_replications_hash)) {
    raw<-file.path(run_dir,'replications.csv')
    if(file.exists(raw))hash<-unname(tools::md5sum(raw)) else {
      bundle_file<-file.path(run_dir,'plot_bundle.rds')
      if(!file.exists(bundle_file))stop('Raw CSV is absent; use the official lightweight plot-bundle export')
      bundle<-readRDS(bundle_file)
      if(!identical(bundle$parent_signature,parent$signature)||
         !identical(bundle$manifest_hash,unname(tools::md5sum(file.path(run_dir,'manifest.rds')))))
        stop('Plot bundle does not match the original parent manifest')
      hash<-bundle$parent_replications_hash
    }
    if(!identical(ext$config$parent_replications_hash,hash))
      stop('Parent data changed since Oracle+ composition; rebuild its extension before plotting')
  }
  files<-names(ext$signature$Oracle_plus_extension$files)
  if(!length(files)||any(!file.exists(files))||
     !identical(ext$signature$Oracle_plus_extension$files,tools::md5sum(files)))
    stop('Oracle+ computation version changed; preserve its old output and recompute the extension separately')
  z<-read.csv(file.path(root,'summary/inference.csv'),stringsAsFactors=FALSE)
  s<-parent$config$scenarios[!parent$config$scenarios$planning_only,,drop=FALSE]
  expected<-as.vector(outer(s$scenario_id,c('Oracle','Oracle+'),paste,sep='::'))
  key<-paste(z$scenario_id,z$method,sep='::')
  if(anyDuplicated(key)||!setequal(key,expected)||any(z$n_attempted!=parent$config$n_rep)||
     any(z$n_success<2L)||any(!is.finite(z$normalized_variance)))
    stop('Oracle+ summary is incomplete or invalid')
  z$source_series<-paste0('oracle_plus_extension_',parent$config$n_rep)
  z
}
add_oracle_plus_summary <- function(z,extension) {
  if(is.null(extension))return(z)
  # Existing Oracle curves are retained. E2 D.4 receives its replayed Oracle
  # alongside Oracle+, whereas other experiments already contain Oracle.
  existing<-paste(z$scenario_id,z$method,sep='::')
  keep<-!paste(extension$scenario_id,extension$method,sep='::') %in% existing
  bind_fill(list(z,extension[keep,,drop=FALSE]))
}
variance_reference_curves <- function(z) {
  columns<-c('n_obs','valid_oracle_Q_finite','valid_oracle_Q_asymptotic')
  if(!all(columns %in% names(z)))stop('Saved summaries lack the population reference criteria')
  a<-unique(z[columns])
  if(anyDuplicated(a$n_obs)||any(!is.finite(as.matrix(a))))
    stop('Ambiguous/missing reference criteria; plot one DGP variant at a time')
  a<-a[order(a$n_obs),,drop=FALSE]
  rbind(data.frame(id='finite',n_obs=a$n_obs,value=a$valid_oracle_Q_finite,
      label='Finite-sample criterion',color='#5F6B78',lty=6L),
    data.frame(id='asymptotic',n_obs=a$n_obs,value=a$valid_oracle_Q_asymptotic,
      label='Asymptotic criterion',color='#20262E',lty=3L))
}

# Report overlays for the missing fixed-set methods. Never fit an estimator here.
read_fixed_sets_summary <- function(run_dir,required=FALSE) {
  parent<-readRDS(file.path(run_dir,'manifest.rds'));d<-parent$config
  if(!d$experiment %in% c('E1','E5')||d$n_rep!=5000L)return(NULL)
  root<-file.path(run_dir,'extensions/fixed_sets')
  if(!file.exists(file.path(root,'COMPLETE.rds'))) {
    msg<-paste0('Missing fixed-set curves pending for ',run_dir,'; run scripts/run_fixed_sets.R')
    if(required)stop(msg,call.=FALSE)
    message(msg);return(NULL)
  }
  ext<-readRDS(file.path(root,'manifest.rds'));done<-readRDS(file.path(root,'COMPLETE.rds'))
  if(!identical(parent$signature,done$parent_signature)||!identical(ext$signature,done$signature))
    stop('Fixed-set completion marker does not match its parent/extension')
  source_files<-ext$signature$Fixed_sets_extension$files
  if(!identical(source_files,tools::md5sum(names(source_files))))
    stop('Fixed-set computation version changed; preserve and rebuild only its extension')
  paths<-file.path(run_dir,c('replications.csv','planning_candidates.csv'))
  expected_hashes<-c(ext$config$parent_replications_hash,ext$config$parent_planning_hash)
  for(i in seq_along(paths))if(file.exists(paths[i])&&
      !identical(unname(tools::md5sum(paths[i])),expected_hashes[i]))
    stop('Parent data changed after fixed-set extension: ',paths[i])
  if(!file.exists(paths[1])) {
    marker<-file.path(run_dir,'plot_bundle.rds')
    if(!file.exists(marker))stop('Absent parent raw CSV: use the lightweight bundle exporter')
    bundle<-readRDS(marker)
    if(!identical(bundle$parent_signature,parent$signature)||
       !identical(bundle$manifest_hash,unname(tools::md5sum(file.path(run_dir,'manifest.rds'))))||
       !identical(bundle$parent_replications_hash,expected_hashes[1]))
      stop('Lightweight bundle does not match the fixed-set extension parent')
  }
  z<-read.csv(file.path(root,'summary/inference.csv'),stringsAsFactors=FALSE)
  methods<-unlist(lapply(ext$config$fixed_extension_sets,function(A)
    paste0('fixed_A',paste(A,collapse=''),c('_balanced','_adaptive'))),use.names=FALSE)
  expected<-as.vector(outer(ext$config$scenarios$scenario_id,methods,paste,sep='::'))
  key<-paste(z$scenario_id,z$method,sep='::')
  if(anyDuplicated(key)||!setequal(key,expected)||any(z$n_attempted!=d$n_rep)||
     any(z$n_success<2L)||any(!is.finite(z$normalized_variance)))stop('Invalid fixed-set summary')
  z$source_series<-'fixed_sets_extension_5000'
  z
}
add_fixed_sets_summary <- function(z,extra) {
  if(is.null(extra))return(z)
  if(any(paste(extra$scenario_id,extra$method,sep='::') %in% paste(z$scenario_id,z$method,sep='::')))
    stop('Fixed-set overlay would replace an existing parent method')
  bind_fill(list(z,extra))
}
read_combined_inference <- function(run_dir,write=TRUE) {
  parent<-readRDS(file.path(run_dir,'manifest.rds'))
  z<-read.csv(file.path(run_dir,'summary/inference.csv'),stringsAsFactors=FALSE)
  z$source_series<-'parent_simulation'
  if(parent$config$experiment!='E4') {
    z<-add_oracle_plus_summary(z,read_oracle_plus_summary(run_dir))
    z<-add_fixed_sets_summary(z,read_fixed_sets_summary(run_dir))
  }
  if(write) {
    write_csv(z,file.path(run_dir,'summary/combined_inference.csv'))
    write_csv(z[intersect(c('scenario_id','method','n_planned','n_attempted','n_success',
      'n_failed','n_design_only','complete','source_series'),names(z))],
      file.path(run_dir,'summary/combined_replication_audit.csv'))
  }
  z
}
