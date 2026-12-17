# Dedicated Rscript process, sourced from the appendix project root.
# Reuse the original-compatible pilot execution path without changing its code.
source('R/sensitivity/pilot_sensitivity.R')
.budget_ratio_version <- 'budget-ratio-legacy-06to10-v1'

make_budget_ratio_grid <- function(n_grid=seq(500L,10000L,500L),ratios=c(.6,.7,.8,.9,1.0)) {
  # Reuse n-grid validation and original scenario/seed identities.
  base <- make_pilot_sensitivity_grid(n_grid,3L)
  if(!is.numeric(ratios) || !length(ratios) || anyNA(ratios) || anyDuplicated(ratios) ||
     any(!ratios %in% c(.6,.7,.8,.9,1.0))) stop('Use ratios 0.6, 0.7, 0.8, 0.9, 1.0')
  rows <- lapply(sort(ratios),function(r) {
    s <- base
    s$B <- s$n_obs/r
    s$effective_pilot_budget <- s$B/1.3
    s$lambda_pilot <- 3*s$effective_pilot_budget^(-1/3)
    s$n_pilot <- as.integer(floor(3*s$effective_pilot_budget^(2/3)))
    s$final_budget <- (1-s$lambda_pilot)*s$B
    s$h_n <- s$n_obs/s$final_budget
    s$budget_ratio <- r
    s$scenario_id <- sprintf('ratio%02d_n%05d',as.integer(round(r*10)),s$n_obs)
    s
  })
  s <- do.call(rbind,rows); rownames(s)<-NULL
  if(any(s$n_pilot<5L) || any(s$lambda_pilot>=1) || any(floor(s$final_budget/1.3)<2L))
    stop('Infeasible allocation; no clipping or silent exclusion')
  s
}

default_budget_ratio_config <- function(n_grid=seq(500L,10000L,500L),ratios=c(.6,.7,.8,.9,1.0),
    n_rep=1000L,workers=4L,output_prefix='budget_ratio_legacy_06to10_K5_1000',
    checkpoint_every=100L,resume=TRUE) {
  list(scenarios=make_budget_ratio_grid(n_grid,ratios),n_rep=n_rep,workers=workers,
    output_prefix=output_prefix,checkpoint_every=checkpoint_every,resume=resume,
    output_dir='results/raw',master_seed=20260823L)
}

run_one_budget_ratio <- function(scenario,replication_id,master_seed) {
  if(!is.data.frame(scenario) || nrow(scenario)!=1L) stop('Expected one ratio scenario')
  expected <- make_budget_ratio_grid(scenario$n_obs,scenario$budget_ratio)
  if(!isTRUE(all.equal(scenario,expected,check.attributes=FALSE,tolerance=1e-12)))
    stop('Malformed ratio allocation')
  # n, pilot size, remaining budget and h_n enter the existing engine explicitly.
  # Structural DGP and nuisance fitting stay frozen; no params$asymptotic_h mutation.
  out <- run_one_pilot_sensitivity(scenario,replication_id,master_seed)
  out$budget_ratio <- scenario$budget_ratio
  out$budget_ratio_version <- .budget_ratio_version
  # These diagnostics use the frozen 0.8 asymptotic oracle; they are not valid
  # ratio-specific benchmarks. Remove them, rather than relabel or plot them.
  omit <- c('pilot_sensitivity_version','oracle_A','oracle_p0','oracle_p1',
    'oracle_asymptotic_variance','asymptotic_variance_reference','asymptotic_variance_gap',
    'selected_oracle_A','assignment_distance')
  out <- out[,setdiff(names(out),omit),drop=FALSE]
  rownames(out)<-NULL
  out
}

run_budget_ratio_sensitivity <- function(config=default_budget_ratio_config()) {
  for(nm in c('n_rep','workers','checkpoint_every'))
    .pilot_engine$.assert_scalar_integer(config[[nm]],nm)
  .pilot_engine$.assert_scalar_integer(config$master_seed,'master_seed',lower=0L)
  if(config$n_rep>100000L || !is.logical(config$resume) || length(config$resume)!=1L || is.na(config$resume))
    stop('Invalid replication count/resume')
  s <- config$scenarios
  expected <- make_budget_ratio_grid(unique(s$n_obs),unique(s$budget_ratio))
  if(!isTRUE(all.equal(s,expected,tolerance=1e-12))) stop('Malformed scenarios')
  if(!grepl('^[A-Za-z0-9_-]+$',config$output_prefix)) stop('Invalid output prefix')
  paths <- list(raw=file.path(config$output_dir,paste0(config$output_prefix,'_replications.rds')),
                checkpoint=file.path(config$output_dir,paste0(config$output_prefix,'_checkpoint.rds')))
  signature <- list(version=.budget_ratio_version,engine=unname(tools::md5sum(.pilot_core_files)),
    module=unname(tools::md5sum(c('R/sensitivity/pilot_sensitivity.R','R/sensitivity/budget_ratio_sensitivity.R'))),scenarios=s,n_rep=config$n_rep,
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
    parallel::clusterCall(cl,function(root) {setwd(root); source('R/sensitivity/budget_ratio_sensitivity.R'); NULL},getwd())
  }
  if(nrow(jobs)) for(first in seq.int(1L,nrow(jobs),by=config$checkpoint_every)) {
    batch<-jobs[first:min(nrow(jobs),first+config$checkpoint_every-1L),,drop=FALSE]
    work<-lapply(seq_len(nrow(batch)),function(i)list(s=s[batch$index[i],,drop=FALSE],r=batch$replication_id[i]))
    fn<-function(job,seed)run_one_budget_ratio(job$s,job$r,seed)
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
    cat(sprintf('Budget ratio: %d / %d completed\n',length(done),nrow(s)*config$n_rep)); flush.console()
  }
  raw<-.pilot_engine$.bind_rows_fill(blocks)
  raw<-raw[order(raw$budget_ratio,raw$n_obs,raw$replication_id),,drop=FALSE]; rownames(raw)<-NULL
  stopifnot(nrow(raw)==nrow(s)*config$n_rep,!anyDuplicated(paste(raw$scenario_id,raw$replication_id)))
  saveRDS(raw,paths$raw)
  list(raw=raw,paths=paths)
}
summarize_budget_ratio <- function(raw) {
  required <- c("scenario_id","budget_ratio","n_obs","B","replication_id","status","tau_hat")
  if(!is.data.frame(raw) || !nrow(raw) || !all(required %in% names(raw))) stop("Missing budget-ratio raw fields.")
  if(anyNA(raw[c("scenario_id","budget_ratio","n_obs","B","replication_id","status")]) ||
      any(!raw$budget_ratio %in% c(.6,.7,.8,.9,1.0)) || any(!raw$status %in% c("ok","error")) ||
      anyDuplicated(paste(raw$scenario_id,raw$replication_id,sep="::"))) stop("Invalid or duplicate budget-ratio records.")
  rows <- lapply(split(raw,raw$scenario_id),function(x) {
    if(any(vapply(x[c("n_obs","B","budget_ratio")],function(z)length(unique(z))!=1L,logical(1))) ||
        abs(x$n_obs[1]/x$B[1]-x$budget_ratio[1])>1e-12) stop("Mixed or inconsistent budget-ratio setting.")
    estimates <- x$tau_hat[x$status=="ok"]
    if(any(!is.finite(estimates))) stop("Nonfinite successful estimate.")
    r <- length(estimates)
    v <- if(r>1L) var(estimates) else NA_real_
    fourth <- if(r>1L) mean((estimates-mean(estimates))^4) else NA_real_
    mc_se <- if(r>1L) x$n_obs[1]*sqrt(max(0,(fourth-(r-3)/(r-1)*v^2)/r)) else NA_real_
    value <- x$n_obs[1]*v
    data.frame(scenario_id=x$scenario_id[1],budget_ratio=x$budget_ratio[1],n_obs=x$n_obs[1],B=x$B[1],
      n_attempted=nrow(x),n_success=r,n_failed=nrow(x)-r,failure_rate=(nrow(x)-r)/nrow(x),
      monte_carlo_variance=v,normalized_variance=value,mc_se=mc_se,
      mc_lower=pmax(0,value-qnorm(.975)*mc_se),mc_upper=value+qnorm(.975)*mc_se,
      conditional_on_success=r<nrow(x))
  })
  out <- do.call(rbind,rows); out <- out[order(out$budget_ratio,out$n_obs),,drop=FALSE]
  rownames(out) <- NULL
  out
}

write_budget_ratio_figure <- function(summary,path) {
  required <- c("n_obs","budget_ratio","normalized_variance","n_failed")
  if(!is.data.frame(summary) || !nrow(summary) || !all(required %in% names(summary)) ||
      anyNA(summary[c("n_obs","budget_ratio","n_failed")]) ||
      any(!summary$budget_ratio %in% c(.6,.7,.8,.9,1.0)) ||
      anyDuplicated(paste(summary$n_obs,summary$budget_ratio,sep=":"))) stop("Malformed budget-ratio plot data.")
  plot_values <- summary$normalized_variance
  plot_values <- plot_values[is.finite(plot_values)]
  if(!length(plot_values)) stop("No empirical variance is estimable; retain failure counts.")
  if(any(summary$n_failed>0)) warning("Variances condition on successful fits; report failures.",call.=FALSE)
  ratios <- sort(unique(summary$budget_ratio)); keys <- as.character(ratios)
  colors <- c(`0.6`="#5299B3",`0.7`="#679D79",`0.8`="#F7B2C7",`0.9`="#CD9470",`1`="#C7748B")
  # n/b=0.8 is the main-experiment setting: main figure's pink filled circle;
  # 0.6 gives up its circle and moves to a filled square.
  symbols <- c(`0.6`=15L,`0.7`=18L,`0.8`=16L,`0.9`=17L,`1`=8L)
  lines <- c(`0.6`=2L,`0.7`=3L,`0.8`=1L,`0.9`=4L,`1`=5L)
  x <- sort(unique(summary$n_obs)); xlim <- range(x)
  if(diff(xlim)==0) xlim <- xlim+c(-1,1)*max(50,x/10)
  y_limits <- .expanded_range(plot_values)
  grDevices::cairo_pdf(path,width=10.7,height=6.4,family="sans",pointsize=14)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(2,1),nrow=2L),heights=c(1.0,5.4))
  graphics::par(mar=c(4.3,4.8,0.5,1),las=1,cex.axis=1,cex.lab=1.12,mgp=c(2.8,0.8,0))
  graphics::plot(NA,xlim=xlim,ylim=y_limits,
    xlab="Observational sample size (n)",ylab=expression(n %.% Var(hat(tau))),xaxt="n",bty="l")
  ticks <- if(length(x)<=10L) x else pretty(range(x),n=8L)
  graphics::axis(1,at=ticks,labels=format(ticks,big.mark=",",scientific=FALSE,trim=TRUE))
  graphics::abline(h=graphics::axTicks(2),col="#E6E6E6",lwd=.7)
  for(r in ratios) {
    key <- as.character(r); v <- summary[summary$budget_ratio==r,,drop=FALSE]
    v <- v[order(v$n_obs),,drop=FALSE]
    graphics::lines(v$n_obs,v$normalized_variance,type="o",pch=symbols[key],col=colors[key],
      lty=lines[key],lwd=if(r==.8) 2.5 else 1.7,cex=.8)
  }
  if(any(summary$n_failed>0)) graphics::mtext("Variance among successful replications; failures reported separately",
    side=3,line=.1,cex=.75)
  graphics::par(mar=c(0,0,0,0))
  graphics::plot.new()
  legend_labels <- ifelse(ratios==.8,"n/b = 0.8",sprintf("n/b = %.1f",ratios))
  # Keep each key close to its label; reserve extra space after each label.
  graphics::legend("center",bty="n",ncol=3,cex=.95,x.intersp=.25,y.intersp=1.1,
    text.width=max(graphics::strwidth(legend_labels,cex=.95))+graphics::strwidth("   ",cex=.95),
    legend=legend_labels,
    col=colors[keys],pch=symbols[keys],lty=lines[keys],lwd=ifelse(ratios==.8,2.5,1.7))
  invisible(path)
}


make_budget_ratio_results <- function(raw_path,
    summary_dir='results/summary/budget_ratio_legacy_06to10_K5_1000',
    figure_path='figures/budget_ratio_legacy_06to10_K5_1000.pdf') {
  paths <- list(summary=file.path(summary_dir,'normalized_variance.csv'),
                failures=file.path(summary_dir,'failures.csv'),figure=figure_path)
  if(any(file.exists(unlist(paths)))) stop('Outputs exist; use new output paths')
  raw <- readRDS(raw_path)
  needed <- c('method','budget_ratio_version','pilot_multiplier')
  if(!is.data.frame(raw) || !nrow(raw) || !all(needed %in% names(raw)) ||
     anyNA(raw[,needed,drop=FALSE]) ||
     !all(raw$method=='learned_EfficientESC') ||
     !all(raw$budget_ratio_version==.budget_ratio_version) ||
     !all(raw$pilot_multiplier==3L)) stop('Wrong ratio raw version/method/pilot multiplier')
  summary <- summarize_budget_ratio(raw)
  dir.create(summary_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(dirname(figure_path),recursive=TRUE,showWarnings=FALSE)
  write.csv(summary,paths$summary,row.names=FALSE,na='')
  write.csv(raw[raw$status=='error',,drop=FALSE],paths$failures,row.names=FALSE,na='')
  write_budget_ratio_figure(summary,figure_path)
  invisible(paths)
}
