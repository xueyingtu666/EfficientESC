# Rebuild the 18 simulation figures in the manuscript from packaged CSVs.
source('R/plotting/styles.R')
source('R/plotting/common.R')
source('R/plotting/ranges.R')
source('R/plotting/budget_ratio.R')
source('R/plotting/design_recovery.R')

read_figure_data <- function(item) {
  group <- if(grepl('D[.]',item)) 'appendix' else 'main'
  read.csv(file.path('results',group,paste0(gsub(' ','_',item),'.csv')),
    stringsAsFactors=FALSE,check.names=FALSE)
}

internal_axes <- function(z) {
  for(pair in list(c('n','n_obs'),c('b','B')))
    if(pair[1] %in% names(z))names(z)[names(z)==pair[1]]<-pair[2]
  z
}

variance_input <- function(item) {
  z<-internal_axes(read_figure_data(item));refs<-NULL
  if('series' %in% names(z)) {
    refs<-z[z$series=='criterion',,drop=FALSE]
    z<-z[z$series=='method',,drop=FALSE]
    names(z)[names(z)=='id']<-'method'
    if(nrow(refs)) {
      refs<-refs[order(match(refs$id,c('finite','asymptotic')),refs$n_obs),,drop=FALSE]
      refs$color<-ifelse(refs$id=='finite','#5F6B78','#20262E')
      refs$lty<-ifelse(refs$id=='finite',6L,3L)
      refs<-refs[c('id','n_obs','value','label','color','lty')]
    } else refs<-NULL
  }
  if(is.null(refs)&&all(c('valid_oracle_Q_finite','valid_oracle_Q_asymptotic') %in% names(z))) {
    a<-unique(z[c('n_obs','valid_oracle_Q_finite','valid_oracle_Q_asymptotic')])
    stopifnot(!anyDuplicated(a$n_obs))
    a<-a[order(a$n_obs),]
    refs<-rbind(data.frame(id='finite',n_obs=a$n_obs,value=a$valid_oracle_Q_finite,
        label='Finite-sample criterion',color='#5F6B78',lty=6L),
      data.frame(id='asymptotic',n_obs=a$n_obs,value=a$valid_oracle_Q_asymptotic,
        label='Asymptotic criterion',color='#20262E',lty=3L))
  }
  stopifnot(!anyDuplicated(paste(z$n_obs,z$method)),all(is.finite(z$normalized_variance)))
  list(data=z,references=refs)
}

tie_reference_curves <- function() {
  pop<-read.csv('results/supporting/tie/metadata/population_reference.csv')
  rows<-lapply(split(pop,pop$n),function(a) {
    ok<-a$valid %in% TRUE
    data.frame(n=a$n[1],finite=min(a$Q_finite[ok]),asymptotic=min(a$Q_asymptotic[ok]))
  })
  refs<-do.call(rbind,rows);refs<-refs[order(refs$n),]
  rbind(data.frame(id='finite',n_obs=refs$n,value=refs$finite,
      label='Finite-sample criterion',color='#5F6B78',lty=6L),
    data.frame(id='asymptotic',n_obs=refs$n,value=refs$asymptotic,
      label='Asymptotic criterion',color='#20262E',lty=3L))
}

draw_tie_selection <- function(r,path) {
  fields<-c('prob_selected_A12','prob_selected_A123','prob_selected_tie_union')
  stopifnot(max(abs(r$prob_selected_A12+r$prob_selected_A123-r$prob_selected_tie_union))<1e-12)
  labels<-expression(P(hat(A)==bgroup('{',list(1,2),'}')),
    P(hat(A)==bgroup('{',list(1,2,3),'}')),
    P(hat(A)==bgroup('{',list(1,2),'}')~or~hat(A)==bgroup('{',list(1,2,3),'}')))
  mains<-c('(a) Select {1,2}','(b) Select {1,2,3}','(c) Select either optimal set')
  r<-r[order(r$n),];span<-diff(range(r$n));if(span<=0)span<-max(1,abs(r$n[1]))
  limits<-range(r$n)+c(-.025,.025)*span
  rbf_pdf(path,width=13.5,height=4.7);on.exit(dev.off(),add=TRUE)
  par(mfrow=c(1,3),mar=c(4.8,4.8,2.5,.8),cex=.95,las=1,mgp=c(2.8,.8,0))
  for(i in 1:3) {
    plot(r$n,r[[fields[i]]],type='o',pch=16,lwd=3,col='#000000',ylim=c(0,1.03),
      xlim=limits,xaxt='n',bty='l',xlab='Observational sample size (n)',
      ylab=labels[i],main=mains[i])
    axis(1,at=r$n,labels=FALSE,tcl=-.2)
    ticks<-seq(2000,10000,2000);ticks<-ticks[ticks>=min(r$n)&ticks<=max(r$n)]
    axis(1,at=ticks,labels=format(ticks,big.mark=',',scientific=FALSE,trim=TRUE),
      cex.axis=.65,gap.axis=-1)
    abline(h=1,lty=2,col='#B8E5FA')
  }
  invisible(path)
}

make_all_figures <- function(output_dir='figures') {
  output<-function(item) {
    group<-if(grepl('D[.]',item))'appendix' else 'main'
    path<-file.path(output_dir,group,paste0(gsub(' ','_',item),'.pdf'))
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    path
  }
  v<-variance_input('Figure 1')
  rbf_variance_figure(v$data,output('Figure 1'),v$references,
    width=11.2,band=1.8,plot_height=5.4,legend_cex=1.05)
  write_design_recovery_figure(read_figure_data('Figure 2'),output('Figure 2'))
  rbf_pilot_figure(internal_axes(read_figure_data('Figure D.1')),output('Figure D.1'))
  rbf_pilot_figure(internal_axes(read_figure_data('Figure D.2')),output('Figure D.2'),
    highlight_color=method_style('EfficientESC+')$color[1])
  write_budget_ratio_figure(read_figure_data('Figure D.3'),output('Figure D.3'))
  v<-variance_input('Figure D.4')
  rbf_e2_full_budget_figure(v$data,output('Figure D.4'),v$references)
  v<-variance_input('Figure D.5')
  rbf_variance_figure(v$data,output('Figure D.5'),v$references,
    width=12.6,band=2.3,plot_height=5.4,legend_cex=.95)
  r<-read_figure_data('Figure D.6')
  rbf_recovery_figure(output('Figure D.6'),r$n,r$prob_selected_oracle_set,
    r$assignment_rule_rmse,'Observational sample size (n)')
  r<-read_figure_data('Figure D.7')
  rbf_recovery_figure(output('Figure D.7'),r$b,r$prob_selected_A12,
    r$assignment_rule_rmse,'Total budget (b)',budget=TRUE)
  rbf_budget_mse_figure(read_figure_data('Figure D.8'),output('Figure D.8'))
  rbf_budget_testing_figure(read_figure_data('Figure D.9'),output('Figure D.9'))
  draw_tie_selection(read_figure_data('Figure D.10'),output('Figure D.10'))
  v<-variance_input('Figure D.11')
  rbf_variance_figure(v$data,output('Figure D.11'),tie_reference_curves(),
    width=11.2,band=1.8,plot_height=5.4,legend_cex=1.05)
  v<-variance_input('Figure D.12')
  methods<-c('known_mean_expected_ESC','strict_both_ESC','pilot_mean_expected_ESC')
  labels<-c(known_mean_expected_ESC='Pilot/main: known cost; expected-budget constraint',
    strict_both_ESC='Pilot/main: known cost; strict-budget constraint',
    pilot_mean_expected_ESC='Pilot: known cost, strict-budget constraint; main: estimated cost, expected-budget constraint')
  legend_labels<-c(known_mean_expected_ESC='Pilot/main: known cost\nExpected-budget constraint',
    strict_both_ESC='Pilot/main: known cost\nStrict-budget constraint',
    pilot_mean_expected_ESC='Pilot: known cost, strict-budget constraint\nMain: estimated cost, expected-budget constraint')
  L<-rbf_core_legend(methods,labels=unname(legend_labels[methods]));L$fit_columns<-TRUE
  rbf_variance_figure(v$data,output('Figure D.12'),width=1500/140,band=1,
    plot_height=5.4,legend_cex=1.05,labels=labels,legend_frame=L)
  v<-variance_input('Figure D.13')
  rbf_variance_figure(v$data,output('Figure D.13'),v$references,
    width=12.6,band=2.5,plot_height=5.4,legend_cex=1)
  r<-internal_axes(read_figure_data('Figure D.14'))
  rbf_recovery_figure(output('Figure D.14'),r$n_obs,r$prob_selected_oracle_set,
    r$assignment_rule_rmse,'Observational sample size (n)')
  v<-variance_input('Figure D.15')
  stopifnot(min(v$data$n_obs)==1000)
  rbf_variance_figure(v$data,output('Figure D.15'),v$references,
    width=11.2,band=1.65,plot_height=5.4,legend_cex=1.05)
  r<-internal_axes(read_figure_data('Figure D.16'))
  rbf_recovery_figure(output('Figure D.16'),r$n_obs,r$prob_selected_oracle_set,
    r$assignment_rule_rmse,'Observational sample size (n)')
  invisible(output_dir)
}
