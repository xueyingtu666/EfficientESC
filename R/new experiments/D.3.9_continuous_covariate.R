# Section D.3.9: continuous covariates, the continuous oracle and spline nuisances.
experiment_E6 <- function(d) data.frame(variant='continuous_X',n_obs=d$n_grid,
  B=d$n_grid/.8,planning_only=FALSE)

initialize_continuous_oracle <- function() {
  evalq({
# Continuous-covariate oracle with a checked symmetric convex optimum.
if(!isTRUE(get0('.e6_oracle_fix_loaded',envir=.GlobalEnv,inherits=FALSE))) {
  .e6_oracle_fix_state<-new.env(parent=emptyenv())
  .e6_oracle_fix_state$population_rule<-population_rule
  .e6_oracle_fix_state$simulation_signature<-simulation_signature
  .e6_oracle_fix_state$run_experiment<-run_experiment
  .e6_oracle_fix_state$version<-'E6-symmetric-convex-root-v1'

  e6_oracle_problem <- function(ctx,A) {
    if(ctx$scenario$experiment!='E6'||ctx$params$kind!='continuous'||
       ctx$params$cost_mode!='original')stop('E6 oracle patch requires the unchanged E6 scenario')
    z<-population_components(ctx$params,A)
    x<-z$grid$x;w<-z$grid$w
    scale<-max(1,abs(z$M0),abs(z$M1))
    # Symmetry plus strict convexity implies the unique two-dimensional
    # optimum has p1=1-p0. Verify the structural assumptions, not just the flag.
    if(max(abs(x+rev(x)-1))>1e-12||max(abs(w-rev(w)))>1e-12||
       max(abs(z$M1-rev(z$M0)))>1e-12*scale)
      stop('E6 oracle symmetry check failed; do not apply this patch to another DGP')
    c0<-ctx$engine$unit_cost(A,0,x,ctx$params)
    c1<-ctx$engine$unit_cost(A,1,x,ctx$params)
    cost<-as.numeric(c0[1])
    if(!is.finite(cost)||cost<=0||max(abs(c(c0,c1)-cost))>1e-12*max(1,cost))
      stop('E6 oracle patch requires assignment-independent constant cost')
    basis<-cbind(1-x,x)
    objective<-function(rule){
      p<-drop(basis%*%rule)
      cost*sum(w*(z$M1/p+z$M0/(1-p)))
    }
    gradient<-function(rule){
      p<-drop(basis%*%rule)
      drop(crossprod(basis,cost*w*(-z$M1/p^2+z$M0/(1-p)^2)))
    }
    derivative<-function(t){
      p<-t*(1-x)+(1-t)*x
      cost*sum(w*(1-2*x)*(-z$M1/p^2+z$M0/(1-p)^2))
    }
    curvature<-function(t){
      p<-t*(1-x)+(1-t)*x
      cost*sum(w*(1-2*x)^2*(2*z$M1/p^3+2*z$M0/(1-p)^3))
    }
    list(objective=objective,gradient=gradient,derivative=derivative,curvature=curvature)
  }

  e6_population_rule <- function(ctx,A) {
    problem<-e6_oracle_problem(ctx,A)
    lower<-.1;upper<-.9
    dl<-problem$derivative(lower);du<-problem$derivative(upper)
    if(!all(is.finite(c(dl,du))))stop('Nonfinite E6 oracle derivative')
    t<-if(dl>=0)lower else if(du<=0)upper else
      uniroot(problem$derivative,c(lower,upper),f.lower=dl,f.upper=du,tol=1e-12)$root
    rule<-c(t,1-t);g<-problem$gradient(rule)
    # Projected gradient is a KKT residual for the ORIGINAL two-dimensional
    # box, not just stationarity along the symmetric one-dimensional line.
    residual<-max(abs(rule-pmin(upper,pmax(lower,rule-g))))
    value<-problem$objective(rule)
    if(!is.finite(value)||!all(is.finite(g))||residual>1e-8||
       !is.finite(problem$curvature(t))||problem$curvature(t)<=0)
      stop(sprintf('E6 oracle optimality check failed for %s: projected gradient %.6g',
                   cost_label(A),residual))
    rule
  }

  population_rule <- function(ctx,A) {
    if(ctx$scenario$experiment=='E6')e6_population_rule(ctx,A)
    else .e6_oracle_fix_state$population_rule(ctx,A)
  }

  simulation_signature <- function(d) {
    signature<-.e6_oracle_fix_state$simulation_signature(d)
    if(d$experiment=='E6')signature$E6_oracle_fix<-list(
      version=.e6_oracle_fix_state$version,
      md5=tools::md5sum('R/new experiments/D.3.9_continuous_covariate.R'))
    signature
  }

  prepare_e6_failed_initialization <- function(d) {
    if(d$experiment!='E6')return(invisible(NULL))
    manifest<-file.path(d$run_dir,'manifest.rds')
    if(!file.exists(manifest))return(invisible(NULL))
    old<-readRDS(manifest)
    if(identical(old$signature,simulation_signature(d)))return(invisible(NULL))
    # Only migrate the exact pre-fix configuration and the initialization-only
    # failure shown in the log. Never bypass signatures for existing MC data.
    base_signature<-.e6_oracle_fix_state$simulation_signature(d)
    if(!identical(old$signature,base_signature)||
       !identical(old$config$experiment,'E6')||old$config$n_rep!=d$n_rep)
      stop('E6 manifest differs beyond this fix; preserve it and use a separate run directory')
    shard_files<-list.files(file.path(d$run_dir,'shards'),all.files=TRUE,
      no..=TRUE,recursive=TRUE,full.names=TRUE)
    protected<-file.path(d$run_dir,c('checkpoint.rds','replications.rds','replications.csv',
      'planning_candidates.csv','population_reference.csv','RUNNING.lock'))
    if(length(shard_files)||any(file.exists(protected)))
      stop('E6 contains completed/partial simulation data or a lock; no automatic migration performed')
    archive<-file.path(d$run_dir,'initialization_before_E6_oracle_fix',
      paste0(format(Sys.time(),'%Y%m%d_%H%M%S',tz='UTC'),'_',Sys.getpid()))
    if(!dir.create(archive,recursive=TRUE,showWarnings=FALSE))stop('Cannot create E6 metadata archive')
    for(name in c('scenarios.csv','session_info.txt')) {
      path<-file.path(d$run_dir,name)
      if(file.exists(path)&&!file.copy(path,file.path(archive,name),overwrite=FALSE))
        stop('Cannot archive E6 metadata: ',name)
    }
    # Move only the stale initialization manifest. No results are deleted.
    if(!file.rename(manifest,file.path(archive,'manifest.rds')))
      stop('Cannot archive the stale E6 initialization manifest')
    cat('Archived E6 failed initialization metadata at: ',archive,'\n',sep='')
    invisible(archive)
  }

  run_experiment <- function(d) {
    if(d$experiment=='E6')prepare_e6_failed_initialization(d)
    .e6_oracle_fix_state$run_experiment(d)
  }

  # run_experiment's PSOCK workers source the unchanged common bootstrap.
  # This dispatched function explicitly installs the same patch on EACH worker.
  worker_replication <- function(job,config) {
    if(job$s$experiment=='E6'&&
       !isTRUE(get0('.e6_oracle_fix_loaded',envir=.GlobalEnv,inherits=FALSE)))
      initialize_continuous_oracle()
    run_replication(job$s,job$r,config)
  }
  .e6_oracle_fix_loaded<-TRUE
}

  }, envir=.GlobalEnv)
  invisible(NULL)
}

initialize_continuous_nuisance <- function() {
  evalq({
# Final logistic and natural-cubic-spline nuisance policy.
# Controller and workers initialize oracle, structural coefficients, then nuisances.
if(!isTRUE(get0('.e6_spline_nuisance_loaded',envir=.GlobalEnv,inherits=FALSE))) {
  .e6_spline_nuisance_state<-new.env(parent=emptyenv())
  .e6_spline_nuisance_state$new_context<-new_context
  .e6_spline_nuisance_state$simulation_signature<-simulation_signature
  .e6_spline_nuisance_state$base_metadata<-base_metadata
  .e6_spline_nuisance_state$worker_replication<-worker_replication
  .e6_spline_nuisance_state$version<-'E6-logit-natural-cubic-df4-v1'
  .e6_spline_nuisance_state$df<-4L

  install_e6_spline_engine <- function(engine) {
    # Bare ns() is intentional: makepredictcall.ns stores TRAINING knots in
    # lm terms, and predict.lm reuses them on held-out data (including R 4.3).
    engine$ns<-splines::ns
    engine$.e6_spline_df<-.e6_spline_nuisance_state$df
    implementations<-list(
      .e6_spline_formula=function(formula,response) {
        variables<-setdiff(all.vars(formula),response)
        if(!response %in% c('Y','pseudo_mu')||!'X' %in% variables||
           any(!grepl('^(X|S[1-9][0-9]*)$',variables)))
          stop('Unexpected continuous E6 nuisance formula')
        x_basis<-sprintf('ns(X, df=%d, Boundary.knots=c(0,1))',.e6_spline_df)
        surrogates<-setdiff(variables,'X')
        s_basis<-sprintf('ns(%s, df=%d)',surrogates,.e6_spline_df)
        terms<-c(x_basis,s_basis)
        if(any(grepl(':',attr(stats::terms(formula),'term.labels'),fixed=TRUE)))
          terms<-c(terms,paste0(x_basis,':',s_basis))
        stats::as.formula(paste(response,'~',paste(terms,collapse=' + ')),
          env=environment(.e6_spline_formula))
      },
      .fit_numeric_model=function(data,response,formula) {
        if(nrow(data)<2L||any(!is.finite(data[[response]])))
          stop('Invalid training responses for an E6 spline nuisance')
        formula<-.e6_spline_formula(formula,response)
        # Least squares on natural-cubic spline bases is spline regression;
        # an lm object does not imply a linear function of the covariates.
        fit<-stats::lm(formula,data=data)
        if(any(!is.finite(stats::fitted(fit))))stop('Invalid E6 spline fitted values')
        structure(list(fit=fit,learner='natural_cubic_spline_least_squares',
          spline_df=.e6_spline_df,response=response),class='esc_numeric_model')
      },
      .predict_numeric_model=function(model,newdata) {
        if(is.null(model$fit))stop('Missing fitted E6 spline nuisance')
        prediction<-as.numeric(stats::predict(model$fit,newdata=newdata))
        if(length(prediction)!=nrow(newdata)||any(!is.finite(prediction)))
          stop('Invalid held-out E6 spline nuisance predictions')
        prediction
      },
      .fit_binary_model=function(data,response,formula) {
        y<-data[[response]]
        if(nrow(data)<2L||anyNA(y)||any(!y %in% c(0,1))||length(unique(y))!=2L)
          stop('E6 logistic nuisance training response must contain both binary classes')
        fit<-stats::glm(formula,data=data,family=stats::binomial(link='logit'),
          control=stats::glm.control(maxit=100L))
        if(!isTRUE(fit$converged))stop('E6 logistic nuisance did not converge')
        structure(list(fit=fit,learner='logistic_regression',response=response),
          class='esc_binary_model')
      },
      .predict_binary_model=function(model,newdata) {
        if(is.null(model$fit))stop('Missing fitted E6 logistic nuisance')
        prediction<-as.numeric(stats::predict(model$fit,newdata=newdata,type='response'))
        if(length(prediction)!=nrow(newdata)||any(!is.finite(prediction)))
          stop('Invalid held-out E6 logistic nuisance predictions')
        prediction
      })
    for(name in names(implementations)) {
      fn<-implementations[[name]];environment(fn)<-engine;engine[[name]]<-fn
    }
    invisible(engine)
  }

  new_context <- function(s,d) {
    ctx<-.e6_spline_nuisance_state$new_context(s,d)
    if(s$experiment=='E6') {
      if(ctx$params$kind!='continuous')stop('E6 spline policy requires continuous X')
      install_e6_spline_engine(ctx$engine)
    }
    ctx
  }
  simulation_signature <- function(d) {
    signature<-.e6_spline_nuisance_state$simulation_signature(d)
    if(d$experiment=='E6')signature$E6_spline_nuisance<-list(
      version=.e6_spline_nuisance_state$version,df=.e6_spline_nuisance_state$df,
      md5=tools::md5sum('R/new experiments/D.3.9_continuous_covariate.R'))
    signature
  }
  base_metadata <- function(ctx,r) {
    row<-.e6_spline_nuisance_state$base_metadata(ctx,r)
    if(ctx$scenario$experiment=='E6')row<-c(row,list(
      nuisance_policy=.e6_spline_nuisance_state$version,
      binary_learner='logistic_regression',continuous_learner='natural_cubic_spline_least_squares',
      spline_df=.e6_spline_nuisance_state$df))
    row
  }
  worker_replication <- function(job,config) {
    if(job$s$experiment!='E6')return(.e6_spline_nuisance_state$worker_replication(job,config))
    if(!isTRUE(get0('.e6_spline_nuisance_loaded',envir=.GlobalEnv,inherits=FALSE))) {
      initialize_continuous_oracle()
      initialize_generalized_engine()
      initialize_continuous_nuisance()
    }
    run_replication(job$s,job$r,config)
  }
  e6_spline_oracle_plus_worker <- function(job,config) {
    if(!isTRUE(get0('.oracle_plus_runtime_loaded',envir=.GlobalEnv,inherits=FALSE))) {
      source('R/methods/oracle_benchmarks.R',local=FALSE)
      initialize_continuous_oracle()
      initialize_generalized_engine()
      initialize_continuous_nuisance()
      install_oracle_plus_runtime('E6')
      assign('worker_replication',e6_spline_oracle_plus_worker,envir=.GlobalEnv)
    }
    oracle_plus_replication(job$s,job$r,config)
  }
  .e6_spline_nuisance_loaded<-TRUE
}

  }, envir=.GlobalEnv)
  invisible(NULL)
}

initialize_continuous_covariate <- function() {
  initialize_continuous_oracle()
  initialize_generalized_engine()
  initialize_continuous_nuisance()
  invisible(NULL)
}
