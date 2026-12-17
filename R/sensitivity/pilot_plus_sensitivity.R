# Independent point-estimation extension for the frozen pilot sensitivity run.
# Source from the appendix project root. Never changes or resumes parent runs.
source('R/sensitivity/pilot_sensitivity.R')
.pp_version <- 'pilot-plus-saved-main-v2-pilot-component-cache'
.pp_files <- c('R/sensitivity/pilot_plus_sensitivity.R','R/sensitivity/pilot_sensitivity.R',.pilot_core_files)
.pp_out <- 'results/extensions/pilot_plus_c1to5_K5_5000_v2'
.pp_parent_paths <- c('results/raw/pilot_c1_K5_5000_checkpoint.rds',
                     'results/raw/pilot_legacy_c2to5_K5_5000_checkpoint.rds')
.pp_cache <- new.env(parent=emptyenv())

pp_atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,'.tmp');saveRDS(x,tmp)
  if(file.exists(path)&&!file.copy(path,paste0(path,'.bak'),overwrite=TRUE))
    stop('Cannot preserve previous output: ',path)
  if(!file.copy(tmp,path,overwrite=TRUE))stop('Cannot replace output; .tmp retained: ',path)
  unlink(tmp);invisible(path)
}
pp_csv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  write.csv(x,path,row.names=FALSE,na='',fileEncoding='UTF-8')
}
pp_key <- function(x)paste(x$scenario_id,x$replication_id,sep='::')
pp_equal <- function(x,y,label,tol=1e-10) {
  if(length(x)!=length(y)||anyNA(x)||anyNA(y)||
     if(is.numeric(x)&&is.numeric(y))any(!is.finite(x)|!is.finite(y)|abs(x-y)>tol) else any(x!=y))
    stop('Pairing/configuration mismatch: ',label,call.=FALSE)
  invisible(TRUE)
}
pp_plus_seed <- function(n,r) {
  idx<-match(n,seq(500,10000,500))
  if(anyNA(idx)||anyNA(r)||any(r<1|r>5000))stop('Invalid plus-seed coordinates')
  # Same component=7 and E2 scenario slots as complementary seed_for().
  slot<-((100+idx-1)*10000+as.double(r)-1)*64+7
  as.integer((20260823+slot*104729)%%2147483646+1)
}
pp_parent_seed <- function(n,r,component) {
  k<-match(component,.seed_components);idx<-match(n,seq(500,10000,500))
  if(is.na(k)||anyNA(idx))stop('Unknown parent seed component')
  slot<-((idx-1)*.seed_max_replications+as.double(r)-1)*length(.seed_components)+(k-1)
  as.integer((20260823+slot*104729)%%2147483646+1)
}
pp_validate_parent <- function(x,grid=make_pilot_sensitivity_grid(),n_rep=5000L) {
  required<-c('scenario_id','replication_id','master_seed','n_obs','B','n_pilot',
    'n_final','pilot_multiplier','status','tau_hat','A_selected','p0','p1',
    'observational_seed','pilot_seed','planning_fold_seed','final_seed',
    'final_assignment_seed','final_fold_seed','tau_truth','K_plan','L_final')
  if(!is.data.frame(x)||!all(required %in% names(x)))stop('Parent schema incomplete')
  expected<-as.vector(outer(grid$scenario_id,seq_len(n_rep),paste,sep='::'))
  if(anyDuplicated(pp_key(x))||!setequal(pp_key(x),expected))stop('Parent grid/replications incomplete or duplicate')
  if(anyNA(x$status)||any(!x$status %in% c('ok','error')))stop('Invalid parent status')
  i<-match(x$scenario_id,grid$scenario_id)
  for(nm in c('n_obs','B','n_pilot','pilot_multiplier','K_plan','L_final'))
    pp_equal(x[[nm]],grid[[nm]][i],paste('parent',nm))
  pp_equal(x$master_seed,rep(20260823,nrow(x)),'parent master seed')
  pp_equal(x$tau_truth,rep(2.225,nrow(x)),'parent true ATE')
  seed_cols<-c(observational_seed='observational',pilot_seed='pilot',
    planning_fold_seed='planning_folds',final_seed='final_potential',
    final_assignment_seed='final_assignment',final_fold_seed='folds_learned_EfficientESC')
  for(nm in names(seed_cols))
    pp_equal(x[[nm]],pp_parent_seed(x$n_obs,x$replication_id,seed_cols[[nm]]),paste('parent seed',nm),0)
  ok<-x$status=='ok'
  if(any(!is.finite(x$tau_hat[ok]))||any(!x$A_selected[ok] %in% c('{1}','{1,2}','{1,2,3}')))
    stop('Invalid successful parent main estimate/design')
  costs<-c('{1}'=1,'{1,2}'=1.15,'{1,2,3}'=1.30)
  pp_equal(x$n_final[ok],floor(grid$final_budget[i[ok]]/unname(costs[x$A_selected[ok]])),
           'parent main sample size',0)
  if(any(!is.finite(x$p0[ok])|!is.finite(x$p1[ok])|
         x$p0[ok]<.1|x$p0[ok]>.9|x$p1[ok]<.1|x$p1[ok]>.9))stop('Invalid parent assignment rule')
  x<-x[order(i,x$replication_id),required,drop=FALSE];rownames(x)<-NULL;x
}
pp_read_parents <- function(paths=.pp_parent_paths) {
  if(!all(file.exists(paths)))stop('Missing original checkpoint(s): ',paste(paths[!file.exists(paths)],collapse=', '))
  blocks<-list();audit<-list()
  for(j in seq_along(paths)) {
    z<-readRDS(paths[j])
    if(!is.list(z)||is.null(z$signature)||is.null(z$blocks)||is.null(z$completed))stop('Not a parent checkpoint: ',paths[j])
    if(!z$signature$version %in% .pilot_sensitivity_versions||
       z$signature$n_rep!=5000L||z$signature$master_seed!=20260823L)stop('Unexpected parent version/config')
    pp_equal(unname(z$signature$engine),unname(tools::md5sum(.pilot_core_files)),'frozen parent engine',0)
    b<-do.call(rbind,z$blocks);rownames(b)<-NULL
    if(anyDuplicated(z$completed)||!setequal(z$completed,pp_key(b)))stop('Checkpoint completion ledger mismatch')
    blocks[[j]]<-b
    audit[[j]]<-data.frame(path=normalizePath(paths[j],winslash='/'),
      md5=unname(tools::md5sum(paths[j])),version=z$signature$version,rows=nrow(b))
  }
  x<-pp_validate_parent(do.call(rbind,blocks))
  list(rows=x,audit=do.call(rbind,audit))
}
pp_record <- function(parent,pilot_estimate=NA_real_,source='new_pilot_fit',
                      status='ok',error='',warnings='') {
  w<-parent$n_pilot/(parent$n_pilot+parent$n_final)
  valid<-status=='ok'&parent$status=='ok'&is.finite(pilot_estimate)&is.finite(parent$tau_hat)
  data.frame(scenario_id=parent$scenario_id,replication_id=parent$replication_id,
    method='EfficientESC+',n_obs=parent$n_obs,b=parent$B,pilot_multiplier=parent$pilot_multiplier,
    n_pilot=parent$n_pilot,n_main=parent$n_final,A_selected=parent$A_selected,p0=parent$p0,p1=parent$p1,
    tau_truth=parent$tau_truth,main_estimate=parent$tau_hat,pilot_estimate=pilot_estimate,
    plus_weight=w,tau_hat=ifelse(valid,w*pilot_estimate+(1-w)*parent$tau_hat,NA_real_),
    status=ifelse(valid,'ok','error'),source=source,
    observational_seed=parent$observational_seed,pilot_seed=parent$pilot_seed,
    plus_pilot_fold_seed=pp_plus_seed(parent$n_obs,parent$replication_id),
    inference_available=FALSE,error_message=error,warning_messages=warnings,
    stringsAsFactors=FALSE)
}
pp_read_e2_cache <- function(parent,e2_dir) {
  path<-file.path(e2_dir,'replications.csv');mp<-file.path(e2_dir,'manifest.rds')
  if(!file.exists(path))return(list(rows=NULL,audit=data.frame(
    source='E2 saved components unavailable; a_P=3 pilot will be fitted',rows=0L,md5='')))
  if(!file.exists(mp))stop('E2 raw CSV exists without provenance manifest')
  m<-readRDS(mp);d<-m$config
  if(d$experiment!='E2'||d$n_rep!=5000L||d$K_plan!=5L||d$L_final!=2L||
     d$pilot_multiplier!=3||is.null(m$signature$E2_dependencies_fix))stop('E2 cache is not the repaired formal E2/5000')
  files<-c('R/core/dgp.R','R/core/efficientesc.R','R/new experiments/EfficientESC+.R','R/common/utilities.R')
  for(f in files) {
    actual<-file.path(e2_dir,'../../..',f)
    if(!file.exists(actual)||is.na(m$signature$files[f]))stop('Missing E2 cache source/provenance: ',f)
    pp_equal(unname(tools::md5sum(actual)),unname(m$signature$files[f]),paste('E2 source',f),0)
  }
  # The complementary engine adds comparators after the unchanged ESC core.
  comp<-readLines(file.path(e2_dir,'../../../R/core/efficientesc.R'),warn=FALSE)
  end<-grep('^# Regret-optimal comparator',comp)[1]
  own<-readLines('R/core/efficientesc.R',warn=FALSE)
  if(is.na(end)||!identical(comp[seq_len(end-1L)],own[seq_len(end-1L)]))stop('E2 and parent ESC cores differ')
  pp_equal(unname(tools::md5sum(file.path(e2_dir,'../../../R/core/dgp.R'))),
           unname(tools::md5sum('R/core/dgp.R')),'E2 versus parent DGP',0)
  required<-c('method','n_obs','B','replication_id','status','tau_truth','n_pilot','n_final',
    'A_selected','p0','p1','main_estimate','pilot_estimate','plus_weight','tau_hat',
    'observational_seed','pilot_seed','final_potential_seed','final_assignment_seed',
    'final_fold_seed','plus_pilot_fold_seed')
  header<-names(read.csv(path,nrows=0,check.names=FALSE))
  if(!all(required %in% header))stop('E2 raw CSV lacks paired components/seeds')
  classes<-setNames(rep('NULL',length(header)),header)
  classes[required]<-'numeric';classes[c('method','status','A_selected')]<-'character'
  z<-read.csv(path,colClasses=classes,stringsAsFactors=FALSE,check.names=FALSE)
  z<-z[z$method=='EfficientESC+',,drop=FALSE]
  p<-parent[parent$pilot_multiplier==3,,drop=FALSE]
  key<-function(a)paste(a$n_obs,a$replication_id,sep='::')
  if(anyDuplicated(key(z))||!setequal(key(z),key(p)))stop('E2 plus cache grid incomplete/duplicate')
  z<-z[match(key(p),key(z)),,drop=FALSE]
  for(nm in c('n_obs','B','n_pilot','tau_truth','observational_seed','pilot_seed'))
    pp_equal(z[[nm]],p[[nm]],paste('E2 pairing',nm))
  pp_equal(z$plus_pilot_fold_seed,pp_plus_seed(p$n_obs,p$replication_id),'E2 pilot folds',0)
  ok<-z$status=='ok'&p$status=='ok'
  # Only tau_P is reused. Its fit depends on (D_O,D_P,A_P,1/2,L,seed),
  # not the E2 main optimizer, main estimate or sample size. Validate the
  # E2 source's own arithmetic, then recombine tau_P with the PARENT main.
  if(any(!is.finite(z$n_final[ok])|z$n_final[ok]<=0))stop('Invalid E2 source main size')
  source_w<-z$n_pilot/(z$n_pilot+z$n_final)
  pp_equal(z$plus_weight[ok],source_w[ok],'E2 source pooling weights',1e-12)
  pp_equal(z$tau_hat[ok],source_w[ok]*z$pilot_estimate[ok]+(1-source_w[ok])*z$main_estimate[ok],
    'E2 source internal pooling arithmetic',1e-12)
  ii<-which(ok&is.finite(z$pilot_estimate))
  rows<-if(length(ii))pp_record(p[ii,,drop=FALSE],z$pilot_estimate[ii],
    source='paired_E2_saved_pilot_component') else NULL
  diag<-data.frame(scenario_id=p$scenario_id,replication_id=p$replication_id,n=p$n_obs,
    pilot_component_reused=seq_len(nrow(p)) %in% ii,
    parent_A=p$A_selected,E2_A=z$A_selected,parent_p0=p$p0,E2_p0=z$p0,
    parent_p1=p$p1,E2_p1=z$p1,parent_n_main=p$n_final,E2_n_main=z$n_final,
    parent_main_estimate=p$tau_hat,E2_main_estimate=z$main_estimate,
    p0_difference=z$p0-p$p0,p1_difference=z$p1-p$p1,
    main_estimate_difference=z$main_estimate-p$tau_hat,
    stringsAsFactors=FALSE)
  different<-ok&(z$A_selected!=p$A_selected|z$n_final!=p$n_final|
    abs(z$p0-p$p0)>1e-10|abs(z$p1-p$p1)>1e-10)
  list(rows=rows,audit=data.frame(source=normalizePath(path,winslash='/'),rows=length(ii),
    reuse_scope='pilot_component_only_recombined_with_parent_main',
    n_main_design_different=sum(different,na.rm=TRUE),
    max_abs_p0_difference=if(any(ok))max(abs(diag$p0_difference[ok])) else NA_real_,
    max_abs_p1_difference=if(any(ok))max(abs(diag$p1_difference[ok])) else NA_real_,
    md5=unname(tools::md5sum(path)),manifest_md5=unname(tools::md5sum(mp))),
    main_diagnostics=diag)
}
pp_input_signature <- function(paths,e2_dir,reuse_e2=TRUE) {
  raw<-file.path(e2_dir,'replications.csv');mp<-file.path(e2_dir,'manifest.rds')
  list(version=.pp_version,files=tools::md5sum(.pp_files),
    parents=tools::md5sum(paths),reuse_e2=reuse_e2,
    e2_paths=if(reuse_e2&&file.exists(raw))tools::md5sum(c(raw,mp)) else NULL,
    e2_source_dir=if(reuse_e2)normalizePath(e2_dir,winslash='/',mustWork=FALSE) else 'disabled',
    R_version=as.character(getRversion()),n_rep=5000L,master_seed=20260823L)
}
pp_prepare <- function(out=.pp_out,paths=.pp_parent_paths,
                       e2_dir='results/raw/5000/E2',reuse_e2=TRUE) {
  if(!all(file.exists(paths)))stop('Parent checkpoints missing; retain them in results/raw')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  sig<-pp_input_signature(paths,e2_dir,reuse_e2);mp<-file.path(out,'manifest.rds')
  if(file.exists(mp)) {
    old<-readRDS(mp)
    if(!identical(old$signature,sig))stop('Inputs/code/R changed; use a new independent output directory')
    if(!all(file.exists(old$cache_files))||!identical(old$cache_md5,tools::md5sum(old$cache_files)))stop('Prepared parent cache changed/missing')
    return(old)
  }
  parent<-pp_read_parents(paths);p<-parent$rows
  e2<-if(reuse_e2)pp_read_e2_cache(p,e2_dir) else list(rows=NULL,
    audit=data.frame(source='E2 reuse explicitly disabled; fit all pilot components',rows=0L,md5=''))
  cache_dir<-file.path(out,'parent_cache');dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  by_scenario<-split(p,p$scenario_id)
  cache_files<-vapply(names(by_scenario),function(id){
    path<-file.path(cache_dir,paste0(id,'.rds'));pp_atomic_rds(by_scenario[[id]],path);path
  },character(1))
  cached_path<-file.path(out,'paired_E2_points.rds');pp_atomic_rds(e2$rows,cached_path)
  cache_files<-c(unname(cache_files),cached_path)
  pp_csv(parent$audit,file.path(out,'parent_provenance.csv'))
  pp_csv(e2$audit,file.path(out,'E2_cache_provenance.csv'))
  if(!is.null(e2$main_diagnostics))pp_csv(e2$main_diagnostics,file.path(out,'E2_main_comparison.csv'))
  grid<-make_pilot_sensitivity_grid();grid$b<-grid$B;grid$B<-NULL
  pp_csv(grid,file.path(out,'scenarios.csv'))
  cached<-if(is.null(e2$rows))character() else pp_key(e2$rows)
  planned<-vapply(grid$scenario_id,function(id)sum(paste(id,1:5000,sep='::') %in% cached),integer(1))
  pp_csv(data.frame(scenario_id=grid$scenario_id,n=grid$n_obs,pilot_multiplier=grid$pilot_multiplier,
    n_planned=5000L,n_reused_E2=planned,n_pilot_fits_pending=5000L-planned),file.path(out,'estimation_plan.csv'))
  obj<-list(signature=sig,created=Sys.time(),cache_files=cache_files,
    cache_md5=tools::md5sum(cache_files),out=out,grid=grid,
    cache_dir=cache_dir,paired_E2_path=cached_path,cached_keys=cached)
  pp_atomic_rds(obj,mp);writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
  obj
}
pp_parent_row <- function(id,r,cache_dir) {
  path<-file.path(cache_dir,paste0(id,'.rds'))
  if(!identical(.pp_cache$path,path)) {
    .pp_cache$rows<-readRDS(path);.pp_cache$path<-path
  }
  x<-.pp_cache$rows
  if(r>nrow(x)||x$replication_id[r]!=r||x$scenario_id[r]!=id)stop('Parent scenario cache row mismatch')
  x[r,,drop=FALSE]
}
pp_fit_one <- function(job,cache_dir) {
  p<-pp_parent_row(job$id,job$r,cache_dir)
  if(p$status!='ok')return(pp_record(p,status='error',source='parent_main_failure',error='Parent main fit failed'))
  warnings<-character();err<-''
  fit<-withCallingHandlers(tryCatch({
    e<-.pilot_engine;params<-e$efficientesc_dgp_parameters()
    obs<-e$generate_observational_sample(p$n_obs,p$observational_seed,params)$observed
    pilot<-e$generate_pilot_sample(p$n_pilot,p$pilot_seed,params)$observed
    e$estimate_final_efficientesc(obs,pilot,params$pilot_outcome_set,c(.5,.5),
      L=p$L_final,seed=pp_plus_seed(p$n_obs,p$replication_id),alpha=.05)
  },error=function(e){err<<-conditionMessage(e);NULL}),
  warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  if(is.null(fit)||!is.finite(fit$estimate))return(pp_record(p,status='error',error=err,
    warnings=paste(unique(warnings),collapse=' | ')))
  pp_record(p,fit$estimate,warnings=paste(unique(warnings),collapse=' | '))
}
pp_read_shards <- function(out) {
  paths<-list.files(file.path(out,'shards'),pattern='^batch_[0-9]+[.]rds$',full.names=TRUE)
  objects<-lapply(paths,readRDS)
  for(z in objects)if(!identical(z$keys,pp_key(z$rows)))stop('Shard key/row mismatch')
  keys<-unlist(lapply(objects,`[[`,'keys'),use.names=FALSE)
  if(anyDuplicated(keys))stop('Duplicate completed shard keys')
  list(paths=paths,objects=objects,keys=keys)
}
pp_validate_points <- function(x,parent) {
  if(anyDuplicated(pp_key(x))||!setequal(pp_key(x),pp_key(parent)))stop('Point/parent keys do not match')
  p<-parent[match(pp_key(x),pp_key(parent)),,drop=FALSE]
  for(nm in c('n_obs','pilot_multiplier','n_pilot','A_selected','p0','p1','tau_truth',
              'observational_seed','pilot_seed')) {
    ok<-!is.na(p[[nm]])
    pp_equal(x[[nm]][ok],p[[nm]][ok],paste('completed point',nm))
  }
  pp_equal(x$b,p$B,'completed point budget')
  pp_equal(x$n_main,p$n_final,'completed point main size')
  pp_equal(x$plus_pilot_fold_seed,pp_plus_seed(p$n_obs,p$replication_id),'completed pilot folds',0)
  w<-p$n_pilot/(p$n_pilot+p$n_final)
  pp_equal(x$plus_weight,w,'completed pooling weights',1e-12)
  ok<-x$status=='ok'
  if(any(ok&p$status!='ok')||any(x$method!='EfficientESC+')||any(x$inference_available))
    stop('Point-estimation definition/status mismatch')
  pp_equal(x$main_estimate[ok],p$tau_hat[ok],'completed saved main estimate')
  pp_equal(x$tau_hat[ok],w[ok]*x$pilot_estimate[ok]+(1-w[ok])*p$tau_hat[ok],
           'completed pooling arithmetic',1e-12)
  invisible(TRUE)
}
pp_summary <- function(x,n_planned=5000L) {
  if(anyDuplicated(pp_key(x)))stop('Duplicate summary point keys')
  groups<-split(x,x$scenario_id)
  do.call(rbind,lapply(groups,function(a){
    good<-a$status=='ok'&is.finite(a$tau_hat);v<-a$tau_hat[good];R<-length(v)
    variance<-if(R>1)stats::var(v) else NA_real_
    fourth<-if(R>1)mean((v-mean(v))^4) else NA_real_
    vse<-if(R>1)a$n_obs[1]*sqrt(max(0,(fourth-(R-3)/(R-1)*variance^2)/R)) else NA_real_
    error<-v-a$tau_truth[1];squared<-error^2
    data.frame(scenario_id=a$scenario_id[1],method=a$method[1],n=a$n_obs[1],b=a$b[1],
      pilot_multiplier=a$pilot_multiplier[1],n_planned=n_planned,n_attempted=nrow(a),
      n_success=R,n_failed=nrow(a)-R,conditional_on_success=R<nrow(a),
      n_reused_E2=sum(a$source=='paired_E2_saved_pilot_component'),
      mean_estimate=if(R)mean(v) else NA_real_,bias=if(R)mean(error) else NA_real_,
      bias_mcse=if(R>1)stats::sd(v)/sqrt(R) else NA_real_,
      mse=if(R)mean(squared) else NA_real_,mse_mcse=if(R>1)stats::sd(squared)/sqrt(R) else NA_real_,
      empirical_variance=variance,normalized_variance=a$n_obs[1]*variance,mc_se=vse,
      inference_available=FALSE,stringsAsFactors=FALSE)
  }))
}
pp_finalize <- function(manifest) {
  out<-manifest$out;shards<-pp_read_shards(out);cached<-readRDS(manifest$paired_E2_path)
  all<-c(if(!is.null(cached))list(cached) else list(),lapply(shards$objects,`[[`,'rows'))
  if(!length(all))stop('No point estimates have been computed')
  raw<-do.call(rbind,all);rownames(raw)<-NULL
  expected<-as.vector(outer(manifest$grid$scenario_id,1:5000,paste,sep='::'))
  if(anyDuplicated(pp_key(raw))||!setequal(pp_key(raw),expected))stop('Formal 100 x 5000 grid incomplete')
  if(any(!raw$status %in% c('ok','error'))||anyNA(raw$status)||
     any(raw$status=='ok'&!is.finite(raw$tau_hat)))stop('Invalid point-estimation status')
  raw<-raw[order(raw$pilot_multiplier,raw$n_obs,raw$replication_id),,drop=FALSE]
  main<-do.call(rbind,lapply(manifest$grid$scenario_id,function(id)
    readRDS(file.path(manifest$cache_dir,paste0(id,'.rds')))))
  pp_validate_points(raw,main)
  summary<-pp_summary(raw);summary<-summary[order(summary$pilot_multiplier,summary$n),,drop=FALSE]
  pp_equal(summary$n_attempted,rep(5000,100),'attempted formal replications',0)
  if(nrow(summary)!=100||any(summary$n_success<2))stop('Some curves lack enough valid estimates; inspect failures')
  dir.create(file.path(out,'summary'),recursive=TRUE,showWarnings=FALSE)
  pp_atomic_rds(raw,file.path(out,'point_estimates.rds'))
  pp_csv(summary,file.path(out,'summary','normalized_variance.csv'))
  fields<-c('n','pilot_multiplier','normalized_variance','mc_se','n_success','n_failed','conditional_on_success')
  pp_csv(summary[fields],file.path(out,'summary','pilot_plus_budget_sensitivity_plot_data.csv'))
  pp_csv(raw[raw$status!='ok',,drop=FALSE],file.path(out,'summary','failures.csv'))
  pp_csv(summary[c('scenario_id','n','b','pilot_multiplier','n_planned','n_attempted','n_success','n_failed','n_reused_E2')],
         file.path(out,'summary','replication_audit.csv'))
  original<-data.frame(scenario_id=main$scenario_id,replication_id=main$replication_id,
    method='learned_EfficientESC',n_obs=main$n_obs,b=main$B,pilot_multiplier=main$pilot_multiplier,
    tau_truth=main$tau_truth,tau_hat=main$tau_hat,status=main$status,source='saved_parent_main')
  original_summary<-pp_summary(original);both<-rbind(original_summary,summary)
  pp_csv(both,file.path(out,'summary','paired_original_plus_summary.csv'))
  spread<-do.call(rbind,lapply(split(both,paste(both$method,both$n)),function(a){
    if(!setequal(a$pilot_multiplier,1:5)||any(!is.finite(a$normalized_variance)))stop('Five-constant comparison incomplete')
    v<-a$normalized_variance;data.frame(method=a$method[1],n=a$n[1],min_variance=min(v),
      max_variance=max(v),absolute_range=max(v)-min(v),relative_range=(max(v)-min(v))/min(v))
  }))
  pp_csv(spread,file.path(out,'summary','constant_sensitivity_spread.csv'))
  notes<-c('EfficientESC+ pilot-budget sensitivity: a_P=1,...,5, n/b=0.8.',
    '5000 attempted replications per (n,a_P); actual valid/failed counts and MCSE are in the CSV.',
    'Saved parent main estimates/designs are unchanged. New pilot effect fits use two folds and A_P={1,2,3}, balanced.',
    'Where available, only matched a_P=3 E2 pilot components were reused and recombined with parent main points.',
    'E2 main designs/estimates are diagnostic only; original parent main points/designs remain authoritative.',
    'Only point estimates are combined. Empirical variance retains the actual shared-data dependence.',
    'No per-replication plus SE or confidence interval is reconstructed. inference_available=FALSE.',
    'Draw point/line curves without error bars or uncertainty shading; preserve MCSE in the CSV.',
    'Whether pilot reuse reduces sensitivity is determined from the completed curves/spread table.')
  writeLines(notes,file.path(out,'pilot_plus_budget_sensitivity_notes.txt'))
  outputs<-c(file.path(out,'point_estimates.rds'),list.files(file.path(out,'summary'),full.names=TRUE),
             file.path(out,'pilot_plus_budget_sensitivity_notes.txt'))
  pp_atomic_rds(list(signature=manifest$signature,completed=Sys.time(),n_rows=nrow(raw),
    output_md5=tools::md5sum(outputs)),file.path(out,'COMPLETE.rds'))
  invisible(summary)
}
run_pilot_plus_5000 <- function(workers=47L,batch=188L,out=.pp_out,
    paths=.pp_parent_paths,e2_dir='results/raw/5000/E2',
    preflight_only=FALSE,postprocess_only=FALSE,reuse_e2=TRUE) {
  if(length(workers)!=1L||is.na(workers)||workers<1||workers!=as.integer(workers)||
     length(batch)!=1L||is.na(batch)||batch<workers||batch!=as.integer(batch))stop('Invalid workers/batch')
  if(preflight_only&&postprocess_only)stop('Choose one read/prepare mode')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  lock<-file.path(out,'RUNNING.lock')
  if(!dir.create(lock,showWarnings=FALSE))stop('Output is locked; inspect owner/process/job before recovery: ',lock)
  lock_abs<-normalizePath(lock,winslash='/');out_abs<-normalizePath(out,winslash='/')
  if(dirname(lock_abs)!=out_abs||basename(lock_abs)!='RUNNING.lock')stop('Unsafe lock path')
  on.exit(unlink(lock_abs,recursive=TRUE),add=TRUE)
  writeLines(c(paste('pid',Sys.getpid()),paste('slurm_job',Sys.getenv('SLURM_JOB_ID')),
    paste('host',Sys.info()[['nodename']]),paste('started',Sys.time())),file.path(lock,'owner.txt'))
  m<-pp_prepare(out,paths,e2_dir,reuse_e2)
  if(preflight_only){
    plan<-read.csv(file.path(out,'estimation_plan.csv'))
    print(aggregate(plan[c('n_planned','n_reused_E2','n_pilot_fits_pending')],
      by=list(pilot_multiplier=plan$pilot_multiplier),FUN=sum))
    cat('20 observational sample sizes per constant; full details: estimation_plan.csv\n')
    return(invisible(m))
  }
  if(postprocess_only)return(pp_finalize(m))
  done<-pp_read_shards(out);completed<-c(m$cached_keys,done$keys)
  expected<-as.vector(outer(m$grid$scenario_id,1:5000,paste,sep='::'))
  if(anyDuplicated(completed)||!all(completed %in% expected))stop('Completed ledger overlaps or has unknown keys')
  if(file.exists(file.path(out,'COMPLETE.rds'))) {
    z<-readRDS(file.path(out,'COMPLETE.rds'))
    if(!identical(z$signature,m$signature)||!identical(z$output_md5,tools::md5sum(names(z$output_md5))))
      stop('Completion marker/output mismatch')
    cat('Already complete; audited output reused.\n');return(invisible(z))
  }
  jobs<-expand.grid(r=1:5000,id=m$grid$scenario_id,stringsAsFactors=FALSE)
  jobs$key<-paste(jobs$id,jobs$r,sep='::');jobs<-jobs[!jobs$key %in% completed,,drop=FALSE]
  dir.create(file.path(out,'shards'),showWarnings=FALSE)
  cat(sprintf('Formal grid: 500000; saved E2 points: %d; completed new points: %d; pending: %d\n',
    length(m$cached_keys),length(done$keys),nrow(jobs)));flush.console()
  cl<-NULL
  if(workers>1&&nrow(jobs)) {
    cl<-parallel::makePSOCKcluster(workers)
    on.exit(if(!is.null(cl))parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(root){setwd(root);source('R/sensitivity/pilot_plus_sensitivity.R');NULL},getwd())
  }
  batch_id<-if(length(done$paths))max(as.integer(sub('^batch_([0-9]+)[.]rds$','\\1',basename(done$paths)))) else 0L
  if(nrow(jobs))for(first in seq.int(1L,nrow(jobs),by=batch)) {
    z<-jobs[first:min(nrow(jobs),first+batch-1L),,drop=FALSE]
    work<-lapply(seq_len(nrow(z)),function(i)list(id=z$id[i],r=z$r[i]))
    rows<-if(is.null(cl))lapply(work,pp_fit_one,cache_dir=m$cache_dir) else
      parallel::parLapply(cl,work,pp_fit_one,cache_dir=m$cache_dir)
    block<-do.call(rbind,rows)
    if(all(block$status!='ok')&&all(block$source=='new_pilot_fit')&&
       length(unique(block$error_message))==1L)
      stop('Every pilot fit in this batch failed identically; no shard committed: ',block$error_message[1])
    batch_id<-batch_id+1L
    pp_atomic_rds(list(keys=pp_key(block),rows=block),file.path(out,'shards',sprintf('batch_%06d.rds',batch_id)))
    cat(sprintf('Pilot plus: %d / 500000 attempted; current batch failures %d\n',
      length(completed)+min(nrow(jobs),first+batch-1L),sum(block$status!='ok')));flush.console()
  }
  if(!is.null(cl)){parallel::stopCluster(cl);cl<-NULL}
  pp_finalize(m)
}
