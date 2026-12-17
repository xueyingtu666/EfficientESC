# Section D.3.6: a non-unique asymptotically optimal secondary-outcome set.
experiment_E3 <- function(d) {
  z <- expand.grid(n_obs=d$n_grid,variant=d$tie_variants,stringsAsFactors=FALSE)
  z$B <- z$n_obs/.8; z$planning_only <- FALSE; z
}

# Deterministic population calibration and replication implementation for E3 v2.
e3_v2_calibration <- function() {
  C<-1+sinh(2)/2;L<-1/12+.9^2;H<-4/3+1.9^2;h<-.8
  G<-function(g)(sqrt(L+g^2)+sqrt(H+g^2))^2
  gap<-function(g)2*C*g^2+h*(1.15*G(0)-1.30*G(g))
  upper<-2
  while(gap(upper)<=0&&upper<32)upper<-2*upper
  if(gap(0)>=0||gap(upper)<=0)stop('E3 population tie is not bracketed')
  fit<-uniroot(gap,c(0,upper),tol=1e-12)
  gamma<-fit$root;var_delta<-(2.85-1.6)^2/4
  q<-c(C*(2+4.42+2*gamma^2)+var_delta+h*25/12,
    2*C*(1+gamma^2)+var_delta+h*1.15*G(0),
    2*C+var_delta+h*1.30*G(gamma))
  if(abs(q[2]-q[3])>1e-10||q[1]<=q[2]+1e-7)stop('E3 calibrated optima are incorrect')
  list(version='E3-shared-gammaZ-asymptotic-tie-v2',gamma=gamma,h=h,tau=2.225,
    root_residual=gap(gamma),root_tolerance=1e-12,oracle_tolerance=1e-7,
    bracket=c(0,upper),population_table=data.frame(A=c('{1}','{1,2}','{1,2,3}'),
      cost=c(1,1.15,1.30),Q_asymptotic=q),
    definition='Y_w_new = Y_w_original + gamma * Z for both arms; S3 unchanged')
}
e3_v2_install_engine <- function(e,gamma) {
  e$.e3_v2_original_draw<-e$.draw_potential_outcomes
  e$.cfg$e3_gamma<-gamma;e$.cfg$revision_kind<-'E3_v2'
  f<-function(n,params) {
    z<-.e3_v2_original_draw(n,params)
    z$Y0<-z$Y0+params$e3_gamma*z$Z
    z$Y1<-z$Y1+params$e3_gamma*z$Z
    z
  }
  environment(f)<-e;e$.draw_potential_outcomes<-f
  invisible(e)
}
e3_v2_components <- function(p,A) {
  if(!set_key(A) %in% c('1','12','123'))stop('E3 v2 uses only A1/A12/A123')
  g<-list(x=c(0,1),w=c(.5,.5))
  c0<-population_coefficients(p,g$x,0);c1<-population_coefficients(p,g$x,1)
  gamma<-p$e3_gamma
  residual<-function(z)1+(if(length(A)==1L)z$b^2+gamma^2 else if(length(A)==2L)gamma^2 else 0)
  moment<-function(z)z$a^2/3+(if(length(A)>=2L)z$b^2 else 0)+(if(length(A)==3L)gamma^2 else 0)
  delta<-.9+.5*(c1$a+c1$b)
  list(V_O=(1+sinh(2)/2)*sum(g$w*(residual(c0)+residual(c1)))+weighted_var(delta,g$w),
    M0=moment(c0),M1=moment(c1),valid=TRUE,target=sum(g$w*delta),tau=sum(g$w*delta),grid=g)
}
e3_v2_replication <- function(ctx,r) {
  e<-ctx$engine;p<-ctx$params;a<-ctx$allocation;d<-ctx$defaults
  seeds<-replication_seeds(ctx,r)
  obs<-e$generate_observational_sample(ctx$scenario$n_obs,seeds$observational,p)$observed
  pilot<-e$generate_pilot_sample(a$n_pilot,seeds$pilot,p)$observed
  selected<-e34_v2_select(ctx,obs,pilot,seeds$planning_folds)
  selection<-selected$value
  plans<-planning_rows(ctx,r,selection)
  pool_n<-as.integer(floor(a$final_budget/min(vapply(p$candidate_sets,e$measurement_cost,numeric(1),params=p))))
  pool<-e$generate_final_crn_pool(pool_n,seeds$final_potential,seeds$final_assignment,p)
  provenance<-e34_v2_seeds(seeds)
  pilot_fit<-capture_fit(e$estimate_final_efficientesc(obs,pilot,p$pilot_outcome_set,c(.5,.5),
    L=d$L_final,seed=seeds$plus_pilot,alpha=d$alpha))
  designs<-list()
  for(A in p$candidate_sets) {
    key<-set_key(A)
    designs[[paste0('fixed_A',key,'_balanced')]]<-list(A=A,rule=c(.5,.5))
    i<-if(!is.null(selection))match(cost_label(A),selection$table$A) else NA_integer_
    designs[[paste0('fixed_A',key,'_adaptive')]]<-list(A=A,
      rule=if(is.na(i))NULL else c(selection$table$p0[i],selection$table$p1[i]))
  }
  designs$learned_EfficientESC<-list(A=if(is.null(selection))NULL else selection$A,
    rule=if(is.null(selection))NULL else selection$rule)
  ref<-ctx$reference$valid_asymptotic
  designs$Oracle<-list(A=parse_set(ref$A),rule=c(ref$p0,ref$p1))
  regret<-capture_fit(e$regret_optimal_design(obs,pilot,a$final_budget,p))
  designs[['Regret-optimal']]<-if(is.null(regret$value))list(A=NULL,rule=NULL) else regret$value
  output<-list();main_fits<-list()
  for(method in names(designs)) {
    z<-designs[[method]];valid<-!is.null(z$A)&&!is.null(z$rule)
    m<-if(valid)as.integer(floor(a$final_budget/e$measurement_cost(z$A,p))) else NA_integer_
    fold<-if(valid)fold_seed(ctx,r,seeds,method,z$A) else NA_integer_
    cap<-if(!valid) {
      if(method=='Regret-optimal')regret else selected
    } else capture_fit({
      main<-e$realize_final_sample_from_crn_pool(pool,m,z$A,z$rule,p)$observed
      if(method=='Regret-optimal')e$regret_optimal_estimate(obs,main,regret$value,p) else
        e$estimate_final_efficientesc(obs,main,z$A,z$rule,L=d$L_final,seed=fold,alpha=d$alpha)
    })
    extra<-c(provenance,list(final_fold_seed=fold,e3_gamma=p$e3_gamma,
      tie_criterion='asymptotic_n_over_b_0.8',oracle_representative='{1,2}',
      actual_pilot_cost=a$n_pilot*a$pilot_cost,
      actual_main_cost=if(valid)m*e$measurement_cost(z$A,p) else NA_real_))
    output[[method]]<-e34_v2_row(ctx,r,method,z$A,z$rule,m,cap,extra,valid)
    if(method %in% c('learned_EfficientESC','Oracle'))main_fits[[method]]<-list(cap=cap,design=z,m=m,extra=extra)
  }
  for(method in c('learned_EfficientESC','Oracle')) {
    main<-main_fits[[method]]
    plus<-if(is.null(main$cap$value)||is.null(pilot_fit$value))
      list(value=NULL,error=paste('Main/pilot fit unavailable',main$cap$error,pilot_fit$error),warnings=character()) else
      capture_fit(e34_v2_pool_pilot(ctx,obs,pilot,pilot_fit$value,main$cap$value))
    output[[paste0(method,'_plus')]]<-e34_v2_row(ctx,r,
      if(method=='Oracle')'Oracle+' else 'EfficientESC+',main$design$A,main$design$rule,
      main$m,plus,main$extra,!is.null(main$design$rule))
  }
  list(estimates=bind_fill(output),planning=plans)
}
