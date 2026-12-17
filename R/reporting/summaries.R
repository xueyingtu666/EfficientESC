if(!exists('bind_fill'))source('R/common/utilities.R')
group_rows <- function(x,cols)split(x,do.call(paste,c(x[cols],sep='::')),drop=TRUE)
finite_mean <- function(x)if(length(x)&&any(is.finite(x)))mean(x[is.finite(x)]) else NA_real_
proportion_mcse <- function(p,n)if(n>0&&is.finite(p))sqrt(p*(1-p)/n) else NA_real_
summarize_run <- function(run_dir) {
  raw_path<-file.path(run_dir,'replications.csv')
  if(!file.exists(raw_path))stop('Missing raw CSV; run consolidate first: ',raw_path)
  raw<-read.csv(raw_path,stringsAsFactors=FALSE,check.names=FALSE)
  if(anyDuplicated(paste(raw$scenario_id,raw$replication_id,raw$method)))stop('Duplicate raw keys')
  manifest<-readRDS(file.path(run_dir,'manifest.rds'));planned<-manifest$config$n_rep
  groups<-group_rows(raw,c('scenario_id','method'))
  summaries<-lapply(groups,function(z){
    keep<-z$status=='ok'&is.finite(z$tau_hat)&is.finite(z$estimated_se)&z$estimated_se>0
    a<-z[keep,,drop=FALSE];nr<-nrow(a);nn<-z$n_obs[1]
    v<-if(nr>1)var(a$tau_hat) else NA_real_
    err<-a$tau_hat-a$tau_truth
    cv<-if(nr)mean(a$covered) else NA_real_
    fourth<-if(nr>1)mean((a$tau_hat-mean(a$tau_hat))^4) else NA_real_
    vse<-if(nr>1)nn*sqrt(max(0,(fourth-((nr-3)/(nr-1))*v^2)/nr)) else NA_real_
    meta<-z[1,intersect(c('experiment','variant','scenario_id','method','family','n_obs','B',
      'B_over_n','n_over_B','tau_truth','b_scale','planning_only','valid_oracle_Q_finite',
      'valid_oracle_Q_asymptotic','oracle_sets'),names(z)),drop=FALSE]
    out<-cbind(meta,data.frame(n_planned=planned,n_attempted=nrow(z),n_success=nr,
      n_failed=sum(z$status=='error'),n_design_only=sum(z$status=='design_ok'),
      complete=nrow(z)==planned,conditional_on_success=any(!keep)&!all(z$planning_only),
      mean_estimate=finite_mean(a$tau_hat),bias=finite_mean(err),
      bias_mcse=if(nr>1)sd(err)/sqrt(nr) else NA_real_,
      mse=finite_mean(err^2),mse_mcse=if(nr>1)sd(err^2)/sqrt(nr) else NA_real_,
      normalized_mse=nn*finite_mean(err^2),empirical_variance=v,empirical_sd=sqrt(v),
      normalized_variance=nn*v,variance_mcse=vse,
      variance_mc_lower=if(is.finite(vse))max(0,nn*v-1.96*vse) else NA_real_,
      variance_mc_upper=if(is.finite(vse))nn*v+1.96*vse else NA_real_,
      average_estimated_se=finite_mean(a$estimated_se),
      se_to_empirical_sd=finite_mean(a$estimated_se)/sqrt(v),coverage=cv,
      coverage_mcse=proportion_mcse(cv,nr),average_interval_length=finite_mean(a$interval_length),
      mean_n_pilot=finite_mean(z$n_pilot),mean_n_final=finite_mean(z$n_final)))
    for(nm in intersect(c('actual_total_cost','total_budget_ratio','total_budget_exceeded',
      'main_budget_exceeded','unspent_total_budget','selected_mean_cost_error','plus_weight',
      'shared_observational_covariance','variance_observational','variance_pilot','variance_main'),names(z))) {
      values<-z[[nm]]
      out[[paste0('mean_',nm)]]<-finite_mean(as.numeric(values))
      out[[paste0('n_valid_',nm)]]<-sum(!is.na(values))
    }
    if(nr) {
      tstat<-err/a$estimated_se
      out$studentized_mean<-mean(tstat);out$studentized_sd<-if(nr>1)sd(tstat) else NA_real_
      out$studentized_q025<-unname(quantile(tstat,.025));out$studentized_q975<-unname(quantile(tstat,.975))
    }
    out
  })
  summary<-bind_fill(summaries)
  primary<-raw[which(raw$method=='learned_EfficientESC'),,drop=FALSE]
  recoveries<-list();selection_probs<-list()
  if(nrow(primary))for(z in group_rows(primary,'scenario_id')) {
    z$A_selected<-trimws(as.character(z$A_selected))
    good<-!is.na(z$planning_status)&z$planning_status=='ok'&
      !is.na(z$A_selected)&nzchar(z$A_selected)
    a<-z[which(good),,drop=FALSE];nr<-nrow(a)
    out<-z[1,c('experiment','variant','scenario_id','n_obs','B','B_over_n','n_over_B','oracle_sets'),drop=FALSE]
    out$n_planned<-planned;out$n_attempted<-nrow(z);out$n_planning_success<-nr
    out$n_planning_failed<-sum(!good)
    for(nm in intersect(c('selected_oracle_set','selected_finite_oracle','selected_asymptotic_oracle',
      'selected_valid','selected_A12','selected_planning_best'),names(a))) {
      prob<-if(nr)mean(a[[nm]]) else NA_real_
      out[[paste0('prob_',nm)]]<-prob
      out[[paste0('mcse_',nm)]]<-proportion_mcse(prob,nr)
    }
    mse<-finite_mean(a$rule_squared_error)
    out$assignment_rule_rmse<-sqrt(mse)
    out$assignment_rule_rmse_mcse<-if(nr>1&&mse>0)sd(a$rule_squared_error)/sqrt(nr)/(2*sqrt(mse)) else NA_real_
    recoveries[[z$scenario_id[1]]]<-out
    # Empty-string labels come from failed-planning rows whose NA was written
    # as '' and does not round-trip through read.csv's na.strings.
    for(label in sort(unique(a$A_selected))) {
      p<-if(nr)mean(a$A_selected==label) else NA_real_
      selection_probs[[length(selection_probs)+1]]<-cbind(out[1,1:8,drop=FALSE],
        data.frame(A=label,n_valid=nr,selection_probability=p,mcse=proportion_mcse(p,nr)))
    }
  }
  tests<-lapply(groups,function(z){
    z<-z[z$status=='ok'&is.finite(z$ci_lower)&is.finite(z$ci_upper),,drop=FALSE]
    if(!nrow(z))return(NULL)
    bind_fill(lapply(c(0,.125,.225,.325),function(delta){
      null<-z$tau_truth-delta;reject<-null<z$ci_lower|null>z$ci_upper;p<-mean(reject)
      cbind(z[1,c('experiment','variant','scenario_id','method','n_obs','B'),drop=FALSE],
        data.frame(null_offset=delta,null_value=null[1],n_valid=nrow(z),n_reject=sum(reject),
          rejection_probability=p,mcse=proportion_mcse(p,nrow(z))))
    }))
  })
  dir<-file.path(run_dir,'summary');dir.create(dir,showWarnings=FALSE)
  write_csv(summary,file.path(dir,'inference.csv'))
  recovery_data<-bind_fill(recoveries)
  if(!ncol(recovery_data))recovery_data<-data.frame(variant=character(),scenario_id=character())
  selection_data<-bind_fill(selection_probs)
  if(!ncol(selection_data))selection_data<-data.frame(variant=character(),scenario_id=character())
  test_data<-bind_fill(tests)
  if(!ncol(test_data))test_data<-data.frame(variant=character(),scenario_id=character())
  write_csv(recovery_data,file.path(dir,'design_recovery.csv'))
  write_csv(selection_data,file.path(dir,'selection_probabilities.csv'))
  write_csv(test_data,file.path(dir,'testing_size_power.csv'))
  write_csv(raw[raw$status=='error',,drop=FALSE],file.path(dir,'failures.csv'))
  write_csv(summary[c('scenario_id','method','n_planned','n_attempted','n_success','n_failed','n_design_only','complete')],
    file.path(dir,'replication_audit.csv'))
  invisible(summary)
}

# Public CSVs and audit metadata for the isolated E3/E4 v2 runs. No plots.
source('R/common/utilities.R')
source('R/reporting/styles.R')
e34_v2_label <- function(method) {
  labels<-c(known_mean_expected_ESC='Pilot/main: known cost; expected-budget constraint',
    strict_both_ESC='Pilot/main: known cost; strict-budget constraint',
    pilot_mean_expected_ESC='Pilot: known cost, strict-budget constraint; main: estimated cost, expected-budget constraint')
  vapply(method,function(x)if(x %in% names(labels))unname(labels[x]) else method_label(x),character(1))
}
e34_v2_registry <- function(experiment) {
  methods<-e34_v2_methods(experiment)
  data.frame(method_label=e34_v2_label(methods),method=methods,
    estimator=ifelse(methods=='Regret-optimal','Own cellwise OLS / mixed-mean plug-in',
      ifelse(methods %in% c('EfficientESC+','Oracle+'),'Stage pooling; actual IF including shared observational covariance',
        'Final cross-fitted ESC')),
    source=if(experiment=='E3')'New gammaZ DGP; n/b=0.8; true ATE' else
      'Known conditional c_w(A,x); pilot empirical X integration in planning; true ATE',
    stringsAsFactors=FALSE)
}
e34_v2_preflight <- function(d,out) {
  rng_before<-if(exists('.Random.seed',.GlobalEnv,inherits=FALSE))get('.Random.seed',.GlobalEnv) else NULL
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  refs<-list();budgets<-list()
  for(i in seq_len(nrow(d$scenarios))) {
    s<-d$scenarios[i,,drop=FALSE];ctx<-get_context(s,d);a<-ctx$allocation
    table<-ctx$reference$table
    refs[[i]]<-cbind(data.frame(n=s$n_obs,b=s$B,n_over_b=s$n_obs/s$B,
      h_n=a$h_n,scenario_id=s$scenario_id),table)
    budgets[[i]]<-data.frame(n=s$n_obs,b=s$B,b_pilot=a$pilot_budget,b_main=a$final_budget,
      lambda_pilot=a$lambda_pilot,n_pilot_prescheduled=a$n_pilot,
      pilot_unit_mean=a$pilot_cost,pilot_unit_lower=if(d$experiment=='E4').75*a$pilot_cost else a$pilot_cost,
      pilot_unit_upper=if(d$experiment=='E4')1.25*a$pilot_cost else a$pilot_cost)
  }
  write_csv(bind_fill(refs),file.path(out,'population_reference.csv'))
  write_csv(bind_fill(budgets),file.path(out,'stage_budget_reference.csv'))
  write_csv(e34_v2_registry(d$experiment),file.path(out,'method_registry.csv'))
  if(d$experiment=='E3') {
    cal<-d$revision$calibration
    write_csv(data.frame(gamma=cal$gamma,h=cal$h,tau_truth=cal$tau,
      signed_root_residual=cal$root_residual,root_tolerance=cal$root_tolerance,
      oracle_tolerance=cal$oracle_tolerance),file.path(out,'tie_calibration.csv'))
    write_csv(cal$population_table,file.path(out,'tie_population_criterion.csv'))
  } else {
    cells<-bind_fill(lapply(list(1L,1:2,1:3),function(A) {
      g<-expand.grid(w=0:1,x=0:1);g$A<-cost_label(A)
      g$c_w<-e4_v2_cost(A,g$w,g$x);g$base_cost<-.85+.15*length(A)
      g$certified_lower<-.75*g$base_cost;g$certified_upper<-1.25*g$base_cost;g
    }))
    write_csv(cells,file.path(out,'known_fee_cells.csv'))
  }
  writeLines(c('Deterministic preflight metadata only; these are not Monte Carlo results.',
    paste0('Revision: ',d$revision$version),
    'Both experiments use n/b=0.8; n=500,1000,...,10000; formal repetitions=5000.',
    'No sample generation, nuisance fitting, replication workers or job submission in preflight.',
    if(d$experiment=='E3')'Tie is asymptotic; finite-budget criteria may favor A12. Oracle representative is A12.' else
      'All configurations know c_w(A,x). The unknown marginal mean is integrated over pilot X, not fit as a cost function.'),
    file.path(out,'README.txt'))
  rng_after<-if(exists('.Random.seed',.GlobalEnv,inherits=FALSE))get('.Random.seed',.GlobalEnv) else NULL
  stopifnot(identical(rng_before,rng_after))
  invisible(list(population=bind_fill(refs),budgets=bind_fill(budgets)))
}
e34_v2_check_manifest <- function(run_dir) {
  m<-readRDS(file.path(run_dir,'manifest.rds'))
  if(is.null(m$signature$E34_v2)||is.null(m$config$revision)||m$config$n_rep!=5000L)
    stop('Use an isolated E3/E4 v2 result directory')
  for(files in list(m$signature$files,m$signature$E34_v2$files)) {
    if(!identical(as.character(files),as.character(tools::md5sum(names(files)))))
      stop('Computation source hashes disagree with this run; preserve its exact source version')
  }
  m
}
e34_v2_summarize <- function(run_dir) {
  m<-e34_v2_check_manifest(run_dir);d<-m$config
  path<-file.path(run_dir,'replications.csv')
  if(!file.exists(path))stop('Saved replication CSV is required for CSV rebuilding; no models will be refit')
  raw_hash<-unname(tools::md5sum(path))
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  keys<-paste(raw$scenario_id,raw$method,sep='::')
  expected<-as.vector(outer(d$scenarios$scenario_id,e34_v2_methods(d$experiment),paste,sep='::'))
  if(!setequal(unique(keys),expected)||anyDuplicated(paste(keys,raw$replication_id)))
    stop('Missing/extra scenario or method, or duplicate replication keys')
  rows<-list();tests<-list();budget_rows<-list()
  mean_safe<-function(x)if(length(x))mean(x) else NA_real_
  mcse_mean<-function(x)if(length(x)>1L)sd(x)/sqrt(length(x)) else NA_real_
  mcse_prop<-function(p,n)if(n>0&&is.finite(p))sqrt(p*(1-p)/n) else NA_real_
  for(key in expected) {
    z<-raw[keys==key,,drop=FALSE]
    if(nrow(z)!=d$n_rep||!setequal(z$replication_id,seq_len(d$n_rep)))
      stop('Incomplete attempted repetitions: ',key)
    scenario<-d$scenarios[match(z$scenario_id[1],d$scenarios$scenario_id),,drop=FALSE]
    if(any(z$n_obs!=scenario$n_obs|abs(z$B-scenario$B)>1e-8)||
       any(!is.finite(z$tau_truth))||length(unique(z$tau_truth))!=1L||
       abs(z$tau_truth[1]-2.225)>1e-10)stop('Axes/true ATE mismatch: ',key)
    point<-z$point_status=='ok'&is.finite(z$tau_hat)
    ci<-point&z$inference_status=='ok'&is.finite(z$estimated_se)&z$estimated_se>0&
      is.finite(z$ci_lower)&is.finite(z$ci_upper)&z$ci_lower<=z$ci_upper
    np<-sum(point);nc<-sum(ci);error<-z$tau_hat[point]-z$tau_truth[point]
    v<-if(np>1)var(z$tau_hat[point]) else NA_real_
    fourth<-if(np>1)mean((z$tau_hat[point]-mean(z$tau_hat[point]))^4) else NA_real_
    vse<-if(np>1)scenario$n_obs*sqrt(max(0,(fourth-((np-3)/(np-1))*v^2)/np)) else NA_real_
    size<-if(nc)mean(z$tau_truth[ci]<z$ci_lower[ci]|z$tau_truth[ci]>z$ci_upper[ci]) else NA_real_
    coverage<-if(nc)mean(z$tau_truth[ci]>=z$ci_lower[ci]&z$tau_truth[ci]<=z$ci_upper[ci]) else NA_real_
    meta<-data.frame(experiment=d$experiment,variant=scenario$variant,scenario_id=scenario$scenario_id,
      n=scenario$n_obs,b=scenario$B,n_over_b=scenario$n_obs/scenario$B,method=z$method[1],
      method_label=e34_v2_label(z$method[1]),tau_truth=z$tau_truth[1],
      n_planned=d$n_rep,n_attempted=nrow(z),n_success=np,n_failed=sum(!point),
      n_valid_ci=nc,n_ci_invalid=sum(!ci),conditional_on_point_success=np<nrow(z),
      conditional_on_ci_success=nc<nrow(z),stringsAsFactors=FALSE)
    row<-meta;row$mean_estimate<-mean_safe(z$tau_hat[point])
    row$bias<-mean_safe(error);row$bias_mcse<-mcse_mean(error)
    row$mse<-mean_safe(error^2);row$mse_mcse<-mcse_mean(error^2)
    row$empirical_variance<-v;row$normalized_variance<-scenario$n_obs*v;row$variance_mcse<-vse
    row$size<-size;row$size_mcse<-mcse_prop(size,nc)
    row$coverage<-coverage;row$coverage_mcse<-mcse_prop(coverage,nc)
    row$mean_n_pilot<-mean_safe(z$n_pilot[is.finite(z$n_pilot)])
    row$mean_n_main<-mean_safe(z$n_final[is.finite(z$n_final)])
    if(nc&&abs(size+coverage-1)>1e-12)stop('Size/coverage denominators differ: ',key)
    rows[[key]]<-row
    for(delta in c(0,.125,.225,.325)) {
      reject<-if(nc)(z$tau_truth[ci]-delta)<z$ci_lower[ci]|(z$tau_truth[ci]-delta)>z$ci_upper[ci] else logical()
      test<-meta;test$null_offset<-delta;test$null_value<-meta$tau_truth-delta
      test$test_type<-if(delta==0)'size' else 'power';test$n_valid<-nc
      test$n_reject<-sum(reject);test$rejection_probability<-mean_safe(reject)
      test$mcse<-mcse_prop(test$rejection_probability,nc)
      tests[[length(tests)+1L]]<-test
    }
    if(d$experiment=='E4') {
      valid<-!is.na(z$budget_record_complete)&z$budget_record_complete&
        is.finite(z$actual_total_cost)&is.finite(z$actual_pilot_cost)&is.finite(z$actual_main_cost)
      ledger_ok<-sum(valid)==d$n_rep
      signed<-(z$actual_total_cost[valid]-scenario$B)/scenario$B
      over<-z$actual_total_cost[valid]>scenario$B
      budget<-meta[c('experiment','variant','scenario_id','n','b','method','method_label',
        'n_planned','n_attempted','n_success','n_failed','n_valid_ci')]
      budget$n_budget_valid<-sum(valid);budget$n_budget_missing<-sum(!valid)
      budget$all_repetition_ledgers_complete<-ledger_ok
      budget$mean_signed_relative_expenditure<-if(ledger_ok)mean(signed) else NA_real_
      budget$signed_relative_expenditure_mcse<-if(ledger_ok)mcse_mean(signed) else NA_real_
      budget$n_over_budget<-if(ledger_ok)sum(over) else NA_integer_
      budget$over_budget_probability<-if(ledger_ok)mean(over) else NA_real_
      budget$over_budget_mcse<-if(ledger_ok)mcse_prop(mean(over),d$n_rep) else NA_real_
      budget$partial_mean_signed_relative_expenditure<-mean_safe(signed)
      budget$mean_n_pilot<-row$mean_n_pilot;budget$mean_n_main<-row$mean_n_main
      budget$mean_unspent_budget<-if(ledger_ok)mean(scenario$B-z$actual_total_cost) else NA_real_
      budget$n_estimation_failed_with_complete_ledger<-sum(!point&valid)
      budget$n_recruitment_aborted<-sum(grepl('Aborted',z$execution_status,ignore.case=TRUE))
      budget$n_over_budget_beyond_roundoff<-if(ledger_ok)
        sum(z$actual_total_cost>scenario$B+z$budget_roundoff_tolerance) else NA_integer_
      if(any(valid&abs(z$actual_total_cost-z$actual_pilot_cost-z$actual_main_cost)>
          z$budget_roundoff_tolerance,na.rm=TRUE))stop('E4 payment ledger does not reconcile: ',key)
      if(z$method[1]=='strict_both_ESC'&&any(valid&
          z$actual_total_cost>scenario$B+z$budget_roundoff_tolerance,na.rm=TRUE))
        stop('E4 strict-both payment guarantee was violated: ',key)
      budget_rows[[key]]<-budget
    }
  }
  inference<-bind_fill(rows);testing<-bind_fill(tests)
  if(!identical(raw_hash,unname(tools::md5sum(path))))stop('Raw CSV changed during summarization')
  summary_dir<-file.path(run_dir,'summary');dir.create(summary_dir,recursive=TRUE,showWarnings=FALSE)
  write_csv(inference,file.path(summary_dir,'inference.csv'))
  write_csv(testing,file.path(summary_dir,'testing_size_power.csv'))
  write_csv(inference[c('experiment','scenario_id','n','b','method','n_planned','n_attempted',
    'n_success','n_failed','n_valid_ci','n_ci_invalid')],file.path(summary_dir,'replication_audit.csv'))
  write_csv(raw[raw$point_status!='ok'|raw$inference_status!='ok',,drop=FALSE],file.path(summary_dir,'failures.csv'))
  if(d$experiment=='E3') {
    primary<-raw[raw$method=='learned_EfficientESC',,drop=FALSE];recoveries<-list();selection<-list()
    for(sid in d$scenarios$scenario_id) {
      z<-primary[primary$scenario_id==sid,,drop=FALSE]
      good<-!is.na(z$planning_status)&z$planning_status=='ok'&!is.na(z$A_selected)&nzchar(z$A_selected)
      labels<-z$A_selected[good];n<-length(labels)
      if(any(!labels %in% c('{1}','{1,2}','{1,2,3}')))stop('Unknown E3 selected set')
      indicators<-list(A12=labels=='{1,2}',A123=labels=='{1,2,3}',tie_union=labels %in% c('{1,2}','{1,2,3}'))
      row<-data.frame(scenario_id=sid,n=z$n_obs[1],b=z$B[1],n_planned=d$n_rep,n_attempted=nrow(z),
        n_planning_success=n,n_planning_failed=sum(!good),gamma=d$revision$calibration$gamma)
      for(name in names(indicators)) {
        p<-mean_safe(indicators[[name]]);row[[paste0('prob_selected_',name)]]<-p
        row[[paste0('mcse_selected_',name)]]<-mcse_prop(p,n)
      }
      if(n&&abs(row$prob_selected_A12+row$prob_selected_A123-row$prob_selected_tie_union)>1e-12)
        stop('E3 selection union is inconsistent')
      recoveries[[sid]]<-row
      for(A in c('{1}','{1,2}','{1,2,3}'))selection[[length(selection)+1L]]<-data.frame(
        scenario_id=sid,n=z$n_obs[1],b=z$B[1],A=A,n_valid=n,n_selected=sum(labels==A),
        selection_probability=if(n)mean(labels==A) else NA_real_,
        mcse=mcse_prop(if(n)mean(labels==A) else NA_real_,n))
    }
    write_csv(bind_fill(recoveries),file.path(summary_dir,'tie_selection_probabilities.csv'))
    write_csv(bind_fill(selection),file.path(summary_dir,'selection_probabilities.csv'))
  } else {
    budgets<-bind_fill(budget_rows)
    write_csv(budgets,file.path(summary_dir,'budget_audit.csv'))
    if(any(!budgets$all_repetition_ledgers_complete))
      stop('E4 has incomplete payment ledgers. CSV diagnostics saved; no COMPLETE marker written.')
  }
  table_dir<-file.path('tables','5000',basename(run_dir));dir.create(table_dir,recursive=TRUE,showWarnings=FALSE)
  write_csv(inference,file.path(table_dir,'inference.csv'))
  write_csv(inference[c('n','b','method','method_label','tau_truth','bias','bias_mcse','mse','mse_mcse',
    'n_success','n_failed','n_valid_ci')],file.path(table_dir,paste0(d$experiment,'_bias.csv')))
  write_csv(testing,file.path(table_dir,paste0(d$experiment,'_testing.csv')))
  if(d$experiment=='E4')write_csv(bind_fill(budget_rows),file.path(table_dir,'E4_budget_audit.csv'))
  atomic_rds(list(signature=m$signature,raw_replications_md5=raw_hash,n_planned=d$n_rep,all_attempts_completed=TRUE,
    minimum_point_valid=min(inference$n_success),minimum_ci_valid=min(inference$n_valid_ci),
    completed_at=Sys.time()),file.path(run_dir,'COMPLETE.rds'))
  invisible(list(inference=inference,testing=testing))
}
