# Section D.3.5: latent-unconfoundedness violations and budget sensitivity.
# Internal E1 identifiers are retained to preserve the original random streams.
experiment_E1 <- function(d) {
  scan <- data.frame(variant='budget_scan',n_obs=d$n_fixed,
                     B=d$n_fixed*d$budget_multiples,planning_only=TRUE)
  curves <- data.frame(variant='ratio_0.1',n_obs=d$n_grid,
                       B=d$n_grid/d$e1_figure1_ratio,planning_only=FALSE)
  rbind(scan,curves)
}

# New final-estimation extension for the OLD planning-only E1 budget scan.
# No changes to frozen parent sources or to completed fixed/Oracle+ extensions.
e1_budget_methods <- function() c('learned_EfficientESC','EfficientESC+','Oracle','Oracle+')
install_e1_budget_runtime <- function() {
  if(isTRUE(get0('.e1_budget_runtime_loaded',envir=.GlobalEnv,inherits=FALSE)))return(invisible(NULL))
  initialize_generalized_engine()
  assign('.e1_budget_parent_signature',simulation_signature,envir=.GlobalEnv)
  assign('simulation_signature',e1_budget_signature,envir=.GlobalEnv)
  assign('run_replication',e1_budget_replication,envir=.GlobalEnv)
  assign('worker_replication',e1_budget_worker,envir=.GlobalEnv)
  assign('.e1_budget_runtime_loaded',TRUE,envir=.GlobalEnv)
  invisible(NULL)
}
e1_budget_signature <- function(d) {
  s<-.e1_budget_parent_signature(d)
  if(d$experiment=='E1'&&!is.null(d$budget_design_cache))
    s$E1_budget_bias<-list(version='saved-design-four-core-estimators-v1',
      files=tools::md5sum('R/new experiments/D.3.5_latent_unconfoundedness.R'),
      design_cache=unname(tools::md5sum(d$budget_design_cache)))
  s
}
e1_budget_worker <- function(job,config) {
  if(!isTRUE(get0('.e1_budget_runtime_loaded',envir=.GlobalEnv,inherits=FALSE))) {
    load_experiment_module('E1');install_e1_budget_runtime()
  }
  e1_budget_replication(job$s,job$r,config)
}
.e1_budget_cache<-new.env(parent=emptyenv())
e1_budget_designs <- function(d) {
  path<-d$budget_design_cache
  if(!exists(path,envir=.e1_budget_cache,inherits=FALSE))
    assign(path,readRDS(path),envir=.e1_budget_cache)
  get(path,envir=.e1_budget_cache,inherits=FALSE)
}
e1_pool_pilot <- function(ctx,obs,pilot,main_fit,pilot_fit) {
  # Same fold-weighted IF construction as fit_efficientesc_plus, with the
  # common pilot fit evaluated ONCE and reused by the two plus estimators.
  np<-nrow(pilot);nm<-length(main_fit$experimental_scores);n<-nrow(obs);w<-np/(np+nm)
  influence<-function(fit,stage) {
    folds<-fit$final_fits[[stage]]$fold
    score<-if(stage=='observational')fit$observational_scores else fit$experimental_scores
    weights<-length(folds)/(length(unique(folds))*as.numeric(table(folds)[as.character(folds)]))
    z<-score*weights;z-mean(z)
  }
  op<-influence(pilot_fit,'observational');om<-influence(main_fit,'observational')
  ep<-influence(pilot_fit,'experimental');em<-influence(main_fit,'experimental')
  vo<-mean((w*op+(1-w)*om)^2)/n
  vp<-w^2*mean(ep^2)/np;vm<-(1-w)^2*mean(em^2)/nm
  variance<-vo+vp+vm
  if(!is.finite(variance)||variance<=0)stop('Invalid stage-pooled budget-scan variance')
  estimate<-w*pilot_fit$estimate+(1-w)*main_fit$estimate
  se<-sqrt(variance);crit<-qnorm(1-ctx$defaults$alpha/2)
  list(estimate=estimate,se=se,interval=estimate+c(-1,1)*crit*se,V_O=n*vo,V_E=NA_real_,
    plus_weight=w,pilot_estimate=pilot_fit$estimate,main_estimate=main_fit$estimate,
    shared_observational_covariance=mean(op*om)/n,variance_observational=vo,
    variance_pilot=vp,variance_main=vm,pilot_set=cost_label(ctx$params$pilot_outcome_set),
    se_kind='stage_IF_with_shared_observational_covariance')
}
e1_budget_replication <- function(s,r,d) {
  ctx<-get_context(s,d);e<-ctx$engine;p<-ctx$params;a<-ctx$allocation
  captured<-capture_fit({
    cache<-e1_budget_designs(d)
    i<-(match(s$scenario_id,cache$scenario_id)-1L)*d$n_rep+r
    saved<-cache$rows[i,,drop=FALSE];seeds<-replication_seeds(ctx,r)
    wanted<-c(seeds$observational,seeds$pilot,seeds$final_potential,seeds$final_assignment)
    actual<-unlist(saved[c('observational_seed','pilot_seed','final_potential_seed','final_assignment_seed')],use.names=FALSE)
    if(saved$scenario_id!=s$scenario_id||saved$replication_id!=r||anyNA(actual)||any(actual!=wanted))
      stop('Saved E1 budget-scan seeds do not match the parent replication')
    obs<-e$generate_observational_sample(s$n_obs,seeds$observational,p)$observed
    pilot<-e$generate_pilot_sample(a$n_pilot,seeds$pilot,p)$observed
    pool_n<-as.integer(floor(a$final_budget/min(vapply(p$candidate_sets,e$measurement_cost,numeric(1),params=p))))
    pool<-e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,p)
    pilot_fit<-capture_fit(e$estimate_final_efficientesc(obs,pilot,p$pilot_outcome_set,c(.5,.5),
      L=d$L_final,seed=seeds$plus_pilot,alpha=d$alpha))
    ref<-ctx$reference$valid_asymptotic
    planning_ok<-identical(saved$planning_status,'ok')&&!is.na(saved$A_selected)&&
      nzchar(saved$A_selected)&&all(is.finite(c(saved$p0,saved$p1)))
    designs<-list(learned_EfficientESC=list(
      A=if(planning_ok)parse_set(saved$A_selected) else NULL,
      rule=if(planning_ok)c(saved$p0,saved$p1) else NULL),
      Oracle=list(A=parse_set(ref$A),rule=c(ref$p0,ref$p1)))
    rows<-list()
    for(method in names(designs)) {
      z<-designs[[method]];valid<-!is.null(z$A)&&!is.null(z$rule)
      m<-if(valid)as.integer(floor(a$final_budget/e$measurement_cost(z$A,p))) else NA_integer_
      fold<-if(valid)fold_seed(ctx,r,seeds,method,z$A) else NA_integer_
      fit<-if(!valid)list(value=NULL,error='Original budget-scan planning failed',warnings=character()) else
        capture_fit({main<-e$realize_final_sample_from_crn_pool(pool,m,z$A,z$rule,p)$observed
          e$estimate_final_efficientesc(obs,main,z$A,z$rule,L=d$L_final,seed=fold,alpha=d$alpha)})
      plus<-if(is.null(fit$value)||is.null(pilot_fit$value))
        list(value=NULL,error=paste('Main/pilot fit unavailable',pilot_fit$error),warnings=pilot_fit$warnings) else
        capture_fit(e1_pool_pilot(ctx,obs,pilot,fit$value,pilot_fit$value))
      extra<-list(observational_seed=seeds$observational,pilot_seed=seeds$pilot,
        final_potential_seed=seeds$final_potential,final_assignment_seed=seeds$final_assignment,
        final_fold_seed=fold,plus_pilot_fold_seed=seeds$plus_pilot,
        actual_pilot_cost=a$n_pilot*a$pilot_cost,
        actual_main_cost=if(valid)m*e$measurement_cost(z$A,p) else NA_real_,
        parent_design_reused=TRUE)
      plus_method<-if(method=='Oracle')'Oracle+' else 'EfficientESC+'
      plus$warnings<-unique(c(plus$warnings,pilot_fit$warnings))
      rows[[method]]<-method_row(ctx,r,method,z$A,z$rule,m,fit,extra=extra,planning_ok=valid)
      rows[[plus_method]]<-method_row(ctx,r,plus_method,z$A,z$rule,m,plus,extra=extra,planning_ok=valid)
    }
    list(estimates=bind_fill(rows),planning=data.frame())
  })
  if(!is.null(captured$value))return(captured$value)
  list(estimates=bind_fill(lapply(e1_budget_methods(),function(method)
    method_row(ctx,r,method,cap=captured,planning_ok=FALSE))),planning=data.frame())
}
prepare_e1_budget_cache <- function(parent_dir,d,out) {
  path<-file.path(parent_dir,'replications.csv')
  if(!file.exists(path))stop('Keep the consolidated parent E1 replications.csv on the server')
  hash<-unname(tools::md5sum(path));target<-file.path(out,'parent_budget_designs.rds')
  if(file.exists(target)) {
    old<-readRDS(target)
    if(!identical(old$parent_replications_hash,hash)||!identical(old$scenario_id,d$scenarios$scenario_id))
      stop('Saved budget-design cache does not match parent data')
    return(list(path=target,hash=hash))
  }
  header<-names(read.csv(path,nrows=0,check.names=FALSE))
  chars<-c('scenario_id','method','A_selected','planning_status')
  numbers<-c('replication_id','p0','p1','observational_seed','pilot_seed','final_potential_seed','final_assignment_seed')
  if(!all(c(chars,numbers) %in% header))stop('Parent raw CSV lacks required budget-design/seed fields')
  classes<-setNames(rep('NULL',length(header)),header);classes[chars]<-'character';classes[numbers]<-'numeric'
  z<-read.csv(path,colClasses=classes,stringsAsFactors=FALSE,check.names=FALSE)
  z<-z[z$method=='learned_EfficientESC'&z$scenario_id %in% d$scenarios$scenario_id,,drop=FALSE]
  key<-paste(z$scenario_id,z$replication_id,sep='::')
  expected<-as.vector(outer(d$scenarios$scenario_id,seq_len(d$n_rep),paste,sep='::'))
  if(anyDuplicated(key)||!setequal(key,expected))stop('Parent E1 budget scan is incomplete')
  z<-z[order(match(z$scenario_id,d$scenarios$scenario_id),z$replication_id),,drop=FALSE]
  if(!identical(hash,unname(tools::md5sum(path))))stop('Parent CSV changed while exporting the designs')
  atomic_rds(list(rows=z,scenario_id=d$scenarios$scenario_id,parent_replications_hash=hash),target)
  list(path=target,hash=hash)
}
run_e1_budget_bias <- function(parent_dir,workers=47L,checkpoint_every=188L) {
  parent<-readRDS(file.path(parent_dir,'manifest.rds'));d<-parent$config
  if(d$experiment!='E1'||d$n_rep!=5000L||is.null(parent$signature$DGP_vector_fix))
    stop('Use repaired E1/5000 results')
  if(dir.exists(file.path(parent_dir,'RUNNING.lock')))stop('Parent E1 run is locked')
  install_e1_budget_runtime()
  if(!identical(parent$signature,.e1_budget_parent_signature(d)))
    stop('Use the same source files and R version as the parent E1 simulation')
  out<-file.path(parent_dir,'extensions/budget_bias')
  if(file.exists(file.path(out,'COMPLETE.rds'))) {
    load_experiment_module('E1')
    read_e1_budget_bias(parent_dir,required=TRUE);return(invisible(out))
  }
  if(dir.exists(file.path(out,'RUNNING.lock')))stop('Budget-bias extension is already running')
  ext<-d;ext$parent_signature<-parent$signature;ext$parent_run_dir<-parent_dir;ext$run_dir<-out
  ext$scenarios<-d$scenarios[d$scenarios$planning_only&d$scenarios$variant=='budget_scan',,drop=FALSE]
  if(!nrow(ext$scenarios))stop('Parent has no budget-scan scenarios')
  # Keep scenario_id and scenario_index for EXACT original design and seed pairing.
  ext$scenarios$planning_only<-FALSE;ext$scenarios$variant<-'budget_scan_bias'
  ext$workers<-as.integer(workers);ext$checkpoint_every<-as.integer(checkpoint_every)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  cache<-prepare_e1_budget_cache(parent_dir,ext,out)
  ext$budget_design_cache<-cache$path;ext$parent_replications_hash<-cache$hash
  run_experiment(ext)
  source('R/reporting/summaries.R',local=FALSE);summarize_run(out)
  z<-read.csv(file.path(out,'summary/inference.csv'))
  expected<-as.vector(outer(ext$scenarios$scenario_id,e1_budget_methods(),paste,sep='::'))
  key<-paste(z$scenario_id,z$method,sep='::')
  if(anyDuplicated(key)||!setequal(key,expected)||any(z$n_attempted!=5000L)||
     any(z$n_success<2L)||any(!is.finite(z$bias))||any(!is.finite(z$bias_mcse)))
    stop('Budget bias estimates incomplete/invalid; inspect extension failures')
  atomic_rds(list(signature=readRDS(file.path(out,'manifest.rds'))$signature,
    parent_signature=parent$signature,completed_at=Sys.time()),file.path(out,'COMPLETE.rds'))
  invisible(out)
}

# Read/plot the independent E1 budget-bias extension; never start a fit here.
read_e1_budget_bias <- function(run_dir,required=FALSE) {
  parent<-readRDS(file.path(run_dir,'manifest.rds'))
  if(parent$config$experiment!='E1'||parent$config$n_rep!=5000L)return(NULL)
  root<-file.path(run_dir,'extensions/budget_bias')
  if(!file.exists(file.path(root,'COMPLETE.rds'))) {
    msg<-'E1 budget bias is pending: run the independent E1 budget-bias job'
    if(required)stop(msg,call.=FALSE)
    message(msg);return(NULL)
  }
  ext<-readRDS(file.path(root,'manifest.rds'));done<-readRDS(file.path(root,'COMPLETE.rds'))
  if(!identical(parent$signature,done$parent_signature)||!identical(ext$signature,done$signature))
    stop('E1 budget-bias marker does not match its parent/extension')
  files<-ext$signature$E1_budget_bias$files
  if(is.null(files)||!identical(files,tools::md5sum(names(files))))stop('Budget-bias computation version changed')
  raw<-file.path(run_dir,'replications.csv')
  if(file.exists(raw))hash<-unname(tools::md5sum(raw)) else {
    marker<-file.path(run_dir,'plot_bundle.rds')
    if(!file.exists(marker))stop('Use the lightweight exporter when parent raw CSV is absent')
    bundle<-readRDS(marker)
    if(!identical(bundle$parent_signature,parent$signature)||
       !identical(bundle$manifest_hash,unname(tools::md5sum(file.path(run_dir,'manifest.rds')))))
      stop('Budget-bias lightweight bundle has mismatched parent provenance')
    hash<-bundle$parent_replications_hash
  }
  if(!identical(hash,ext$config$parent_replications_hash))stop('Parent E1 data changed after budget-bias estimation')
  z<-read.csv(file.path(root,'summary/inference.csv'),stringsAsFactors=FALSE)
  scenarios<-parent$config$scenarios
  scenarios<-scenarios[scenarios$planning_only&scenarios$variant=='budget_scan',,drop=FALSE]
  methods<-c('learned_EfficientESC','EfficientESC+','Oracle','Oracle+')
  expected<-as.vector(outer(scenarios$scenario_id,methods,paste,sep='::'))
  key<-paste(z$scenario_id,z$method,sep='::')
  if(anyDuplicated(key)||!setequal(key,expected)||any(z$n_attempted!=parent$config$n_rep)||
     any(z$n_success<2L)||any(!is.finite(z$bias))||any(!is.finite(z$bias_mcse)))
    stop('Budget-bias summary is incomplete or invalid')
  z
}
plot_e1_budget_bias <- function(z,path) {
  methods<-c('learned_EfficientESC','EfficientESC+','Oracle','Oracle+')
  styles<-method_style(methods)
  lower<-z$bias-1.96*z$bias_mcse;upper<-z$bias+1.96*z$bias_mcse
  yr<-range(c(0,lower,upper),finite=TRUE)
  padding<-max(.005,.06*diff(yr));yr<-yr+c(-padding,padding)
  pdf_device(path,width=11.5,height=6.7);on.exit(dev.off(),add=TRUE)
  layout(matrix(1:3,ncol=1L),heights=c(.5,.8,5.4))
  par(mar=c(0,.4,0,.4));plot.new()
  text(.5,.5,paste0('Fixed n = ',unique(z$n_obs),'; error bars: 95% Monte Carlo intervals for bias'),cex=.9)
  plot.new();legend('center',legend=styles$label,col=styles$color,lty=1,pch=16,
    ncol=2L,lwd=1.8,bty='n',cex=.9,x.intersp=.8,y.intersp=1.15)
  par(mar=c(4.8,5.3,.5,1.2),las=1,mgp=c(3.2,.85,0))
  plot(range(z$B_over_n),yr,type='n',xlab=expression(b/n),
    ylab=expression(Bias(hat(tau))),xaxt='n')
  sample_size_axis(z$B_over_n,scan=TRUE)
  abline(h=0,col='#777777',lty=2,lwd=1)
  for(i in seq_len(nrow(styles))) {
    a<-z[z$method==styles$method[i],,drop=FALSE];a<-a[order(a$B_over_n),,drop=FALSE]
    lo<-a$bias-1.96*a$bias_mcse;hi<-a$bias+1.96*a$bias_mcse
    ok<-is.finite(lo)&is.finite(hi)&hi>lo
    if(any(ok))arrows(a$B_over_n[ok],lo[ok],a$B_over_n[ok],hi[ok],code=3,angle=90,
      length=.03,col=grDevices::adjustcolor(styles$color[i],.65),lwd=.7)
    lines(a$B_over_n,a$bias,type='o',lwd=1.8,lty=1,pch=16,col=styles$color[i],cex=.65)
  }
  invisible(path)
}

# Budget-axis CSV reporting from saved replication rows. No generation/fitting.
# Point-estimate validity and Wald-interval validity have separate denominators.
source('R/reporting/styles.R')

write_e1_budget_estimation_csv <- function(parent_dir) {
  parent<-readRDS(file.path(parent_dir,'manifest.rds'));d<-parent$config
  if(d$experiment!='E1'||d$n_rep!=5000L||is.null(parent$signature$DGP_vector_fix))
    stop('Use the repaired E1/5000 parent')
  root<-file.path(parent_dir,'extensions/budget_bias')
  ext<-readRDS(file.path(root,'manifest.rds'));done<-readRDS(file.path(root,'COMPLETE.rds'))
  if(!identical(parent$signature,done$parent_signature)||!identical(ext$signature,done$signature))
    stop('Budget completion marker disagrees with parent/extension provenance')
  files<-ext$signature$E1_budget_bias$files
  if(is.null(files)||!identical(files,tools::md5sum(names(files))))
    stop('Budget estimation source hash changed')
  parent_csv<-file.path(parent_dir,'replications.csv')
  if(!file.exists(parent_csv)||!identical(unname(tools::md5sum(parent_csv)),ext$config$parent_replications_hash))
    stop('The consolidated parent CSV is absent or changed')
  raw_file<-file.path(root,'replications.csv')
  raw_hash<-unname(tools::md5sum(raw_file))
  header<-names(read.csv(raw_file,nrows=0,check.names=FALSE))
  chars<-c('scenario_id','method','status')
  numbers<-c('replication_id','n_obs','B','tau_truth','tau_hat','estimated_se','ci_lower','ci_upper')
  required<-c(chars,numbers)
  if(!all(required %in% header))stop('Budget raw data lacks estimate/SE/interval fields')
  classes<-setNames(rep('NULL',length(header)),header)
  classes[chars]<-'character';classes[numbers]<-'numeric'
  raw<-read.csv(raw_file,colClasses=classes,stringsAsFactors=FALSE,check.names=FALSE)
  methods<-c('learned_EfficientESC','EfficientESC+','Oracle','Oracle+')
  scenarios<-d$scenarios[d$scenarios$variant=='budget_scan'&d$scenarios$planning_only,,drop=FALSE]
  if(!nrow(scenarios)||any(scenarios$n_obs!=5000L))stop('Expected the original fixed n=5000 scan')
  group_key<-paste(raw$scenario_id,raw$method,sep='::')
  expected<-as.vector(outer(scenarios$scenario_id,methods,paste,sep='::'))
  if(!setequal(unique(group_key),expected)||anyDuplicated(paste(group_key,raw$replication_id)))
    stop('Budget raw data has a missing/extra group or duplicate replication')
  summaries<-list();tests<-list()
  mcse_prop<-function(p,n)if(n>0)sqrt(p*(1-p)/n) else NA_real_
  mean_or_na<-function(x)if(length(x))mean(x) else NA_real_
  sd_mcse<-function(x)if(length(x)>1)sd(x)/sqrt(length(x)) else NA_real_
  for(key in expected) {
    a<-raw[group_key==key,,drop=FALSE]
    if(nrow(a)!=d$n_rep||!setequal(a$replication_id,seq_len(d$n_rep)))
      stop('Budget replication attempts are incomplete: ',key)
    s<-scenarios[match(a$scenario_id[1],scenarios$scenario_id),,drop=FALSE]
    if(any(a$n_obs!=s$n_obs|abs(a$B-s$B)>1e-8)||any(!is.finite(a$tau_truth))||
       length(unique(a$tau_truth))!=1L||any(!a$status %in% c('ok','error')))
      stop('Budget axes, true ATE or status are invalid: ',key)
    point<-a$status=='ok'&is.finite(a$tau_hat)
    ci<-point&is.finite(a$estimated_se)&a$estimated_se>0&
      is.finite(a$ci_lower)&is.finite(a$ci_upper)&a$ci_lower<=a$ci_upper
    error<-a$tau_hat[point]-a$tau_truth[point]
    np<-sum(point);nc<-sum(ci);v<-if(np>1)var(a$tau_hat[point]) else NA_real_
    fourth<-if(np>1)mean((a$tau_hat[point]-mean(a$tau_hat[point]))^4) else NA_real_
    vse<-if(np>1)s$n_obs*sqrt(max(0,(fourth-((np-3)/(np-1))*v^2)/np)) else NA_real_
    base<-data.frame(variant='budget_scan_estimation',scenario_id=s$scenario_id,
      n=s$n_obs,b=s$B,b_over_n=s$B/s$n_obs,n_over_b=s$n_obs/s$B,
      method=a$method[1],method_label=method_label(a$method[1]),tau_truth=a$tau_truth[1],
      n_planned=d$n_rep,n_attempted=nrow(a),n_success=np,n_failed=sum(a$status=='error'),
      n_point_invalid=sum(!point),n_valid_ci=nc,n_ci_invalid=sum(!ci),
      conditional_on_point_success=np<nrow(a),conditional_on_ci_success=nc<nrow(a),
      stringsAsFactors=FALSE)
    summary<-base
    summary$mean_estimate<-mean_or_na(a$tau_hat[point])
    summary$bias<-mean_or_na(error);summary$bias_mcse<-sd_mcse(error)
    summary$mse<-mean_or_na(error^2);summary$mse_mcse<-sd_mcse(error^2)
    summary$empirical_variance<-v;summary$normalized_variance<-s$n_obs*v
    summary$variance_mcse<-vse
    summary$size<-if(nc)mean(a$tau_truth[ci]<a$ci_lower[ci]|a$tau_truth[ci]>a$ci_upper[ci]) else NA_real_
    summary$coverage<-if(nc)mean(a$tau_truth[ci]>=a$ci_lower[ci]&a$tau_truth[ci]<=a$ci_upper[ci]) else NA_real_
    summary$size_mcse<-mcse_prop(summary$size,nc)
    summary$coverage_mcse<-mcse_prop(summary$coverage,nc)
    summary$se_source<-if(a$method[1] %in% c('EfficientESC+','Oracle+'))
      'Actual stage IF with shared observational covariance' else 'Actual final ESC Wald SE'
    if(nc&&abs(summary$size+summary$coverage-1)>1e-12)stop('Size/coverage mismatch: ',key)
    summaries[[length(summaries)+1L]]<-summary
    for(delta in c(0,.125,.225,.325)) {
      reject<-if(nc)(a$tau_truth[ci]-delta)<a$ci_lower[ci]|(a$tau_truth[ci]-delta)>a$ci_upper[ci] else logical()
      p<-mean_or_na(reject)
      test<-base;test$null_offset<-delta;test$null_value<-base$tau_truth-delta
      test$test_type<-if(delta==0)'size' else 'power'
      test$n_valid<-nc;test$n_reject<-sum(reject)
      test$rejection_probability<-p;test$mcse<-mcse_prop(p,nc)
      tests[[length(tests)+1L]]<-test
    }
  }
  z<-bind_fill(summaries);t<-bind_fill(tests)
  if(!identical(raw_hash,unname(tools::md5sum(raw_file))))stop('Budget raw data changed during CSV export')
  out<-file.path('tables','5000','E1');dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_csv(z,file.path(out,'E1_budget_estimation.csv'))
  write_csv(t,file.path(out,'E1_budget_testing_all_methods.csv'))
  # The lightweight exporter already includes completed extension summaries.
  write_csv(z,file.path(root,'summary/estimation_with_counts.csv'))
  write_csv(t,file.path(root,'summary/testing_with_counts.csv'))
  writeLines(c('E1 budget axis: fixed n=5000; b=5000,...,50000; four methods; 5000 attempts per point.',
    'All b columns and budget labels are lowercase. Raw internal B fields stay unchanged.',
    'Bias and MSE use finite successful point estimates, independent of Wald SE validity.',
    'Size and coverage use the same valid, actually saved Wald intervals.',
    'No Oracle SE is borrowed for Oracle+; the plus stage IF includes shared observational covariance.',
    paste0('Parent CSV MD5: ',ext$config$parent_replications_hash),
    paste0('Budget raw CSV MD5: ',raw_hash),
    paste0('CSV summarizer MD5: ',unname(tools::md5sum('R/new experiments/D.3.5_latent_unconfoundedness.R')))),
    file.path(out,'E1_budget_estimation_provenance.txt'))
  cat('Saved budget estimation CSV: ',nrow(z),' rows; testing CSV: ',nrow(t),' rows.\n',sep='')
  invisible(list(inference=z,testing=t))
}
