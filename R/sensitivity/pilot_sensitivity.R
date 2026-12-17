# Source in a dedicated Rscript process from the appendix project root.
# Baseline dependency checks expect functions in the global source environment.
# Baseline files and implementations are not edited.
.pilot_engine <- globalenv()
.pilot_core_files <- file.path('R/core',c('dgp.R','efficientesc.R','run_simulation.R'))
for(.pilot_file in .pilot_core_files) sys.source(.pilot_file,envir=.pilot_engine)
.pilot_sensitivity_version <- 'pilot-c1to5-v2'
# Raw rows carry the version that produced them; the combined summary accepts
# both the original 2:5 formal run and the extended 1:5 run.
.pilot_sensitivity_versions <- c('pilot-legacy-c2to5-v1', .pilot_sensitivity_version)

make_pilot_sensitivity_grid <- function(n_grid=seq(500L,10000L,500L),multipliers=1:5) {
  if(!is.numeric(n_grid) || !length(n_grid) || anyNA(n_grid) || anyDuplicated(n_grid) ||
     any(!n_grid %in% seq(500L,10000L,500L))) stop('Invalid n grid')
  if(!is.numeric(multipliers) || !length(multipliers) || anyNA(multipliers) ||
     anyDuplicated(multipliers) || any(!multipliers %in% 1:5)) stop('Use multipliers 1:5')
  rows <- lapply(sort(as.integer(multipliers)),function(mult) {
    n <- sort(as.integer(n_grid)); B <- n/.8; nb <- B/1.3
    lambda <- mult*nb^(-1/3); main <- (1-lambda)*B
    data.frame(scenario_id=sprintf('pilot_c%d_n%05d',mult,n),B=B,K_plan=5L,L_final=2L,
      alpha=.05,n_obs=n,effective_pilot_budget=nb,lambda_pilot=lambda,
      n_pilot=as.integer(floor(mult*nb^(2/3))),final_budget=main,h_n=n/main,
      pilot_multiplier=mult,seed_scenario_id=sprintf('scenario_%03d',match(n,seq(500L,10000L,500L))))
  })
  s <- do.call(rbind,rows); rownames(s)<-NULL
  if(any(s$lambda_pilot>=1) || any(s$n_pilot<5) || any(floor(s$final_budget/1.3)<2))
    stop('Infeasible allocation; no clipping or silent removal')
  s
}

default_pilot_sensitivity_config <- function(n_grid=seq(500L,10000L,500L),multipliers=1:5,
    n_rep=1000L,workers=4L,output_prefix='pilot_c1to5_K5_1000',
    checkpoint_every=100L,resume=TRUE) {
  list(scenarios=make_pilot_sensitivity_grid(n_grid,multipliers),n_rep=n_rep,workers=workers,
    output_prefix=output_prefix,checkpoint_every=checkpoint_every,resume=resume,
    output_dir='results/raw',master_seed=20260823L)
}

run_one_pilot_sensitivity <- function(scenario,replication_id,master_seed) {
  e <- .pilot_engine; params <- e$efficientesc_dgp_parameters()
  s <- scenario; s$scenario_id <- scenario$seed_scenario_id
  seeds <- e$make_replication_seed_map(master_seed,s$scenario_id,replication_id)
  attr(seeds,'master_seed') <- as.integer(master_seed)
  start <- proc.time()[['elapsed']]
  captured <- e$.capture_conditions({
    obs <- e$generate_observational_sample(s$n_obs,seeds$observational,params)$observed
    pilot <- e$generate_pilot_sample(s$n_pilot,seeds$pilot,params)$observed
    sel <- e$select_learned_design(obs,pilot,h_n=s$h_n,K=s$K_plan,
                                 seed=seeds$planning_folds,params=params)
    sizes <- list(budget=s$B,effective_pilot_budget=s$effective_pilot_budget,
                  final_budget=s$final_budget,n_pilot=s$n_pilot)
    base <- e$.base_result_row(s,replication_id,seeds,sizes,params,e$.planning_diagnostics(sel))
    base$master_seed <- as.integer(master_seed)
    oracle <- e$oracle_population_design(params)
    base$oracle_A <- e$outcome_set_label(oracle$A)
    base$oracle_p0 <- e$assignment_probability(oracle$rule,0)[1]
    base$oracle_p1 <- e$assignment_probability(oracle$rule,1)[1]
    om <- e$.population_design_metrics(oracle$A,oracle$rule,s$h_n,params)
    base$oracle_asymptotic_variance <- om$asymptotic_variance_reference
    # Original eight-method pool is always governed by fixed A={1}, cost=1.
    # Retain that size even though only EfficientESC is estimated here.
    pool_n <- as.integer(floor(s$final_budget/e$measurement_cost(1L,params)))
    pool <- e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,params)
    m <- e$.final_sample_size(s,sel$A,params)
    main <- e$realize_final_sample_from_crn_pool(pool,m,sel$A,sel$rule,params,keep_truth=FALSE)$observed
    fit <- e$.capture_conditions(e$estimate_final_efficientesc(obs,main,A=sel$A,
      assignment_rule=sel$rule,L=s$L_final,seed=seeds$folds_learned_EfficientESC,alpha=s$alpha))
    metrics <- e$.population_design_metrics(sel$A,sel$rule,s$h_n,params)
    distance <- sqrt(mean((e$assignment_probability(sel$rule,c(0,1))-
                           e$assignment_probability(oracle$rule,c(0,1)))^2))
    e$.assemble_method_row(base,'learned_EfficientESC',sel$A,sel$rule,m,fit,metrics,
      e$finite_budget_truth(s$h_n,params)$reference_design$finite_budget_criterion,
      proc.time()[['elapsed']]-start,identical(as.integer(sel$A),as.integer(oracle$A)),
      distance,seeds$final_potential,seeds$final_assignment,seeds$folds_learned_EfficientESC)
  })
  if(is.null(captured$value)) {
    out <- scenario; out$replication_id<-as.integer(replication_id); out$master_seed<-master_seed
    out$method<-'learned_EfficientESC'; out$status<-'error'; out$error_message<-paste(captured$error,collapse=' | ')
    out$warning_messages<-paste(captured$warnings,collapse=' | ')
    out$tau_hat<-NA_real_; out$estimated_se<-NA_real_; out$tau_truth<-params$tau
  } else {
    out <- captured$value
    out$warning_messages<-paste(c(out$warning_messages[nzchar(out$warning_messages)],captured$warnings),collapse=' | ')
  }
  out$scenario_id<-scenario$scenario_id; out$seed_scenario_id<-scenario$seed_scenario_id
  out$pilot_multiplier<-scenario$pilot_multiplier
  out$pilot_sensitivity_version<-.pilot_sensitivity_version
  out$observational_seed<-seeds$observational; out$pilot_seed<-seeds$pilot
  out$planning_fold_seed<-seeds$planning_folds; out$final_seed<-seeds$final_potential
  out$final_assignment_seed<-seeds$final_assignment; out$final_fold_seed<-seeds$folds_learned_EfficientESC
  rownames(out)<-NULL; out
}

run_pilot_sensitivity <- function(config=default_pilot_sensitivity_config()) {
  for(nm in c('n_rep','workers','checkpoint_every'))
    .pilot_engine$.assert_scalar_integer(config[[nm]],nm)
  .pilot_engine$.assert_scalar_integer(config$master_seed,'master_seed',lower=0L)
  if(config$n_rep>100000L || !is.logical(config$resume) || length(config$resume)!=1L || is.na(config$resume))
    stop('Invalid replication count/resume')
  s <- config$scenarios
  expected <- make_pilot_sensitivity_grid(unique(s$n_obs),unique(s$pilot_multiplier))
  if(!isTRUE(all.equal(s,expected,tolerance=1e-12))) stop('Malformed scenarios')
  if(!grepl('^[A-Za-z0-9_-]+$',config$output_prefix)) stop('Invalid output prefix')
  paths <- list(raw=file.path(config$output_dir,paste0(config$output_prefix,'_replications.rds')),
                checkpoint=file.path(config$output_dir,paste0(config$output_prefix,'_checkpoint.rds')))
  signature <- list(version=.pilot_sensitivity_version,engine=unname(tools::md5sum(.pilot_core_files)),
    module=unname(tools::md5sum('R/sensitivity/pilot_sensitivity.R')),scenarios=s,n_rep=config$n_rep,
    master_seed=config$master_seed,output_prefix=config$output_prefix)
  blocks <- list(); done <- character()
  if(file.exists(paths$checkpoint)) {
    if(!config$resume) stop('Checkpoint exists; use resume or a new prefix')
    checkpoint <- readRDS(paths$checkpoint)
    if(!identical(signature,checkpoint$signature)) stop('Checkpoint signature mismatch')
    blocks<-checkpoint$blocks; done<-checkpoint$completed
  } else if(file.exists(paths$raw)) stop('Raw exists without checkpoint; use a new prefix')
  jobs <- expand.grid(replication_id=seq_len(config$n_rep),index=seq_len(nrow(s)))
  keys <- paste(s$scenario_id[jobs$index],jobs$replication_id,sep='::')
  jobs$key<-keys; jobs<-jobs[!keys %in% done,,drop=FALSE]
  dir.create(config$output_dir,recursive=TRUE,showWarnings=FALSE)
  cl<-NULL
  if(config$workers>1L && nrow(jobs)) {
    cl<-parallel::makePSOCKcluster(config$workers)
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(root) {setwd(root); source('R/sensitivity/pilot_sensitivity.R'); NULL},getwd())
  }
  if(nrow(jobs)) for(first in seq.int(1L,nrow(jobs),by=config$checkpoint_every)) {
    batch<-jobs[first:min(nrow(jobs),first+config$checkpoint_every-1L),,drop=FALSE]
    work<-lapply(seq_len(nrow(batch)),function(i)list(s=s[batch$index[i],,drop=FALSE],r=batch$replication_id[i]))
    fn<-function(job,seed)run_one_pilot_sensitivity(job$s,job$r,seed)
    rows<-if(is.null(cl)) lapply(work,fn,seed=config$master_seed) else
      parallel::parLapply(cl,work,fn,seed=config$master_seed)
    blocks[[length(blocks)+1L]]<-.pilot_engine$.bind_rows_fill(rows)
    done<-c(done,batch$key)
    checkpoint<-list(signature=signature,config=config,completed=done,blocks=blocks)
    # Preserve the previous checkpoint if a write or replacement fails.
    temp<-paste0(paths$checkpoint,'.tmp'); backup<-paste0(paths$checkpoint,'.bak')
    saveRDS(checkpoint,temp)
    if(file.exists(paths$checkpoint) && !file.copy(paths$checkpoint,backup,overwrite=TRUE)) stop('Checkpoint backup failed')
    if(!file.copy(temp,paths$checkpoint,overwrite=TRUE)) stop('Checkpoint replacement failed; .tmp/.bak retained')
    unlink(temp)
    cat(sprintf('Pilot: %d / %d completed\n',length(done),nrow(s)*config$n_rep)); flush.console()
  }
  raw<-.pilot_engine$.bind_rows_fill(blocks)
  raw<-raw[order(raw$pilot_multiplier,raw$n_obs,raw$replication_id),,drop=FALSE]; rownames(raw)<-NULL
  stopifnot(nrow(raw)==nrow(s)*config$n_rep,!anyDuplicated(paste(raw$scenario_id,raw$replication_id)))
  saveRDS(raw,paths$raw)
  list(raw=raw,paths=paths)
}
summarize_pilot_sensitivity <- function(raw) {
  required <- c("scenario_id","replication_id","n_obs","B","pilot_multiplier","status","tau_hat")
  if (!is.data.frame(raw) || !nrow(raw) || !all(required %in% names(raw))) {
    stop("Sensitivity raw results are empty or missing required fields.",call.=FALSE)
  }
  if (anyNA(raw$scenario_id) || anyNA(raw$replication_id) ||
      anyDuplicated(paste(raw$scenario_id,raw$replication_id,sep="::")) ||
      anyNA(raw$status) || any(!raw$status %in% c("ok","error"))) {
    stop("Duplicate, missing, or invalid sensitivity replication keys/status.",call.=FALSE)
  }
  groups <- split(raw,raw$scenario_id)
  out <- lapply(groups,function(x) {
    if (length(unique(x$n_obs))!=1L || length(unique(x$B))!=1L ||
        length(unique(x$pilot_multiplier))!=1L) stop("Mixed settings within a sensitivity scenario.")
    estimates <- x$tau_hat[x$status=="ok"]
    if (any(!is.finite(estimates))) stop("A successful result contains a nonfinite estimate.")
    r <- length(estimates)
    v <- if(r>1L) stats::var(estimates) else NA_real_
    fourth <- if(r>1L) mean((estimates-mean(estimates))^4) else NA_real_
    mc_se <- if(r>1L) x$n_obs[1]*sqrt(max(0,(fourth-(r-3)/(r-1)*v^2)/r)) else NA_real_
    value <- x$n_obs[1]*v
    data.frame(scenario_id=x$scenario_id[1],n_obs=x$n_obs[1],B=x$B[1],
      pilot_multiplier=x$pilot_multiplier[1],n_attempted=nrow(x),n_success=r,
      n_failed=nrow(x)-r,failure_rate=(nrow(x)-r)/nrow(x),
      monte_carlo_variance=v,normalized_variance=value,mc_se=mc_se,
      mc_lower=pmax(0,value-stats::qnorm(.975)*mc_se),
      mc_upper=value+stats::qnorm(.975)*mc_se,
      conditional_on_success=r<nrow(x),stringsAsFactors=FALSE)
  })
  out <- do.call(rbind,out)
  out <- out[order(out$pilot_multiplier,out$n_obs),,drop=FALSE]
  rownames(out) <- NULL
  out
}

# Y-axis convention shared with R/core/make_results.R: expand the observed
# data range with ~4% padding on both sides instead of forcing limits to 0.
.expanded_range <- function(x,fraction=.04) {
  limits <- range(x,finite=TRUE)
  if(!all(is.finite(limits))) stop('Plot values must contain finite observations.',call.=FALSE)
  if(diff(limits)==0) {
    width <- max(abs(limits[1L])*fraction,1)
    limits + c(-width,width)
  } else {
    limits + c(-1,1)*diff(limits)*fraction
  }
}

write_pilot_sensitivity_figure <- function(summary,path) {
  required <- c("n_obs","pilot_multiplier","normalized_variance","n_failed")
  if (!is.data.frame(summary) || !nrow(summary) || !all(required %in% names(summary)) ||
      anyNA(summary$n_obs) || anyNA(summary$pilot_multiplier) ||
      any(!summary$pilot_multiplier %in% 1:5) ||
      anyDuplicated(paste(summary$n_obs,summary$pilot_multiplier,sep=":"))) {
    stop("Malformed pilot sensitivity summary.",call.=FALSE)
  }
  plot_values <- summary$normalized_variance
  plot_values <- plot_values[is.finite(plot_values)]
  if (!length(plot_values)) stop("No empirical variance is estimable; retain the failure table instead.",call.=FALSE)
  if (any(summary$n_failed>0)) warning(
    "Some replications failed: plotted variances condition on success; report failure counts.",call.=FALSE)
  multipliers <- sort(unique(summary$pilot_multiplier))
  colors <- c(`1`="#4D4D4D",`2`="#CD9470",`3`="#F7B2C7",`4`="#679D79",`5`="#5299B3")
  # a_P=3 is the main-experiment setting: keep the main figure's pink filled circle.
  symbols <- c(`1`=0L,`2`=17L,`3`=16L,`4`=18L,`5`=8L)
  line_types <- c(`1`=6L,`2`=2L,`3`=1L,`4`=4L,`5`=5L)
  x <- sort(unique(summary$n_obs))
  xlim <- range(x)
  if (diff(xlim)==0) xlim <- xlim+c(-1,1)*max(50,x/10)
  ylim <- .expanded_range(plot_values)
  grDevices::cairo_pdf(path,width=10.7,height=6.4,family="sans",pointsize=14)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(2,1),nrow=2L),heights=c(0.9,5.5))
  graphics::par(mar=c(4.3,4.8,0.5,1),las=1,cex.axis=1,cex.lab=1.12,mgp=c(2.8,0.8,0))
  graphics::plot(NA,xlim=xlim,ylim=ylim,xlab="Observational sample size (n)",
    ylab=expression(n %.% Var(hat(tau))),xaxt="n",bty="l")
  ticks <- if(length(x)<=10L) x else pretty(range(x),n=8L)
  graphics::axis(1,at=ticks,labels=format(ticks,big.mark=",",scientific=FALSE,trim=TRUE))
  graphics::abline(h=graphics::axTicks(2),col="#E6E6E6",lwd=.7)
  for(m in multipliers) {
    key <- as.character(m)
    values <- summary[summary$pilot_multiplier==m,,drop=FALSE]
    values <- values[order(values$n_obs),,drop=FALSE]
    graphics::lines(values$n_obs,values$normalized_variance,type="o",pch=symbols[key],
      col=colors[key],lty=line_types[key],lwd=if(m==3L) 2.5 else 1.7,cex=.8)
  }
  if (any(summary$n_failed>0)) graphics::mtext(
    "Variance among successful replications; failures reported separately",side=3,line=.1,cex=.75)
  graphics::par(mar=c(0,0,0,0))
  graphics::plot.new()
  legend_labels <- as.expression(lapply(multipliers,function(m) bquote(a[P] == .(m))))
  # Keep each key close to its label; reserve extra space after each label.
  graphics::legend("center",bty="n",ncol=if(length(multipliers)>4L) length(multipliers) else 4L,cex=1.2,x.intersp=.25,seg.len=1.6,
    text.width=max(graphics::strwidth(legend_labels,cex=1.2))+graphics::strwidth("   ",cex=1.2),
    legend=legend_labels,
    col=colors[as.character(multipliers)],lty=line_types[as.character(multipliers)],
    pch=symbols[as.character(multipliers)],lwd=ifelse(multipliers==3L,2.5,1.7))
  invisible(path)
}



make_pilot_sensitivity_results <- function(raw_path,
    summary_dir='results/summary/pilot_c1to5_K5_1000',
    figure_path='figures/pilot_c1to5_K5_1000.pdf') {
  paths<-list(summary=file.path(summary_dir,'normalized_variance.csv'),
              failures=file.path(summary_dir,'failures.csv'),figure=figure_path)
  if(any(file.exists(unlist(paths)))) stop('Outputs exist; use new output paths')
  raw_paths<-as.character(raw_path); missing<-raw_paths[!file.exists(raw_paths)]
  if(length(missing)) stop('Raw file(s) not found: ',paste(missing,collapse=', '))
  raw<-do.call(rbind,lapply(raw_paths,function(p) {
    x<-readRDS(p)
    if(!all(x$method=='learned_EfficientESC') ||
       !all(x$pilot_sensitivity_version %in% .pilot_sensitivity_versions))
      stop('Wrong pilot raw version/method in ',p)
    x }))
  summary<-summarize_pilot_sensitivity(raw)
  dir.create(summary_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(dirname(figure_path),recursive=TRUE,showWarnings=FALSE)
  write.csv(summary,paths$summary,row.names=FALSE,na='')
  write.csv(raw[raw$status=='error',,drop=FALSE],paths$failures,row.names=FALSE,na='')
  write_pilot_sensitivity_figure(summary,figure_path)
  invisible(paths)
}
