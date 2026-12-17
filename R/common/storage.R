simulation_signature <- function(d) {
  # Plot/table edits do not invalidate expensive completed simulations.
  files<-c('config/defaults.R',list.files('R/common',full.names=TRUE,pattern='[.]R$'),
    list.files('R/methods',full.names=TRUE,pattern='[.]R$'),
    list.files('R/new experiments',full.names=TRUE,pattern='[.]R$'),
    list.files('R/core',full.names=TRUE,pattern='[.]R$'))
  runtime<-d;runtime$workers<-NULL;runtime$checkpoint_every<-NULL
  list(config=runtime,files=tools::md5sum(sort(files)),R_version=as.character(getRversion()))
}
run_experiment <- function(d) {
  dir.create(d$run_dir,recursive=TRUE,showWarnings=FALSE)
  lock<-file.path(d$run_dir,'RUNNING.lock')
  if(!dir.create(lock,showWarnings=FALSE))stop('Run is locked: ',lock,
    '. If the previous process died, inspect it and remove ONLY this lock directory.')
  lock_absolute<-normalizePath(lock,winslash='/',mustWork=TRUE)
  run_absolute<-normalizePath(d$run_dir,winslash='/',mustWork=TRUE)
  if(dirname(lock_absolute)!=run_absolute||basename(lock_absolute)!='RUNNING.lock')
    stop('Unexpected lock path')
  on.exit(unlink(lock_absolute,recursive=TRUE),add=TRUE)
  writeLines(c(paste('pid',Sys.getpid()),paste('started',Sys.time())),file.path(lock,'owner.txt'))
  manifest<-file.path(d$run_dir,'manifest.rds');signature<-simulation_signature(d)
  if(file.exists(manifest)) {
    old<-readRDS(manifest)
    if(!identical(old$signature,signature))stop('Source/config/R version changed; use a separate result directory')
  } else {
    atomic_rds(list(signature=signature,created=Sys.time(),config=d),manifest)
    writeLines(capture.output(sessionInfo()),file.path(d$run_dir,'session_info.txt'))
    write_csv(d$scenarios,file.path(d$run_dir,'scenarios.csv'))
    refs<-lapply(seq_len(nrow(d$scenarios)),function(i){
      s<-d$scenarios[i,,drop=FALSE];ctx<-get_context(s,d)
      cbind(as.data.frame(base_metadata(ctx,0)),ctx$reference$table,row.names=NULL)
    })
    write_csv(bind_fill(refs),file.path(d$run_dir,'population_reference.csv'))
  }
  shard_dir<-file.path(d$run_dir,'shards');dir.create(shard_dir,showWarnings=FALSE)
  existing<-list.files(shard_dir,pattern='^batch_[0-9]+[.]rds$',full.names=TRUE)
  completed<-character()
  for(f in existing)completed<-c(completed,readRDS(f)$keys)
  if(anyDuplicated(completed))stop('Duplicate completed job keys in shards')
  jobs<-expand.grid(replication_id=seq_len(d$n_rep),scenario_row=seq_len(nrow(d$scenarios)))
  jobs$key<-paste(d$scenarios$scenario_id[jobs$scenario_row],jobs$replication_id,sep='::')
  jobs<-jobs[!jobs$key %in% completed,,drop=FALSE]
  cl<-NULL
  if(d$workers>1L&&nrow(jobs)) {
    cl<-parallel::makePSOCKcluster(d$workers)
    on.exit(if(!is.null(cl))parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(root){setwd(root);source('R/common/bootstrap.R');NULL},getwd())
  }
  batch_id<-if(length(existing))max(as.integer(sub('.*batch_([0-9]+)[.]rds','\\1',existing))) else 0L
  if(nrow(jobs))for(first in seq.int(1L,nrow(jobs),by=d$checkpoint_every)) {
    batch<-jobs[first:min(nrow(jobs),first+d$checkpoint_every-1L),,drop=FALSE]
    work<-lapply(seq_len(nrow(batch)),function(j)list(s=d$scenarios[batch$scenario_row[j],,drop=FALSE],r=batch$replication_id[j]))
    result<-if(is.null(cl))lapply(work,worker_replication,config=d) else
      parallel::parLapply(cl,work,worker_replication,config=d)
    batch_id<-batch_id+1L
    shard<-list(keys=batch$key,estimates=bind_fill(lapply(result,`[[`,'estimates')),
                planning=bind_fill(lapply(result,`[[`,'planning')))
    path<-file.path(shard_dir,sprintf('batch_%06d.rds',batch_id))
    atomic_rds(shard,path)
    write_csv(shard$estimates,sub('[.]rds$','_estimates.csv',path))
    write_csv(shard$planning,sub('[.]rds$','_planning.csv',path))
    completed<-c(completed,batch$key)
    atomic_rds(list(completed=completed,last_batch=batch_id),file.path(d$run_dir,'checkpoint.rds'))
    cat(sprintf('%s: %d / %d replication jobs saved\n',d$experiment,length(completed),nrow(d$scenarios)*d$n_rep));flush.console()
  }
  # Release worker memory before consolidation loads replication-level output.
  if(!is.null(cl)){parallel::stopCluster(cl);cl<-NULL}
  consolidate_run(d$run_dir)
  invisible(d$run_dir)
}
consolidate_run <- function(run_dir) {
  shards<-list.files(file.path(run_dir,'shards'),pattern='^batch_[0-9]+[.]rds$',full.names=TRUE)
  if(!length(shards))stop('No completed simulation shards')
  z<-lapply(shards,readRDS)
  raw<-bind_fill(lapply(z,`[[`,'estimates'));plans<-bind_fill(lapply(z,`[[`,'planning'))
  if(anyDuplicated(paste(raw$scenario_id,raw$replication_id,raw$method,sep='::')))stop('Duplicate estimate keys')
  raw<-raw[order(raw$scenario_id,raw$replication_id,raw$method),,drop=FALSE]
  write_csv(raw,file.path(run_dir,'replications.csv'))
  write_csv(plans,file.path(run_dir,'planning_candidates.csv'))
  atomic_rds(raw,file.path(run_dir,'replications.rds'))
  raw
}
