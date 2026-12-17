# Truth is used ONLY for oracle benchmarks, calibration and saved diagnostics.
# No truth object is passed to select_learned_design or a feasible estimator.
population_grid <- function(p) {
  if(p$kind=='binary')list(x=c(0,1),w=c(.5,.5)) else {
    m<-p$continuous_quadrature_points
    list(x=(seq_len(m)-.5)/m,w=rep(1/m,m))
  }
}
population_coefficients <- function(p,x,w) list(
  a=if(w==1)2-1.5*x else .5+1.5*x,
  b=p$b_scale*if(w==1)1.9-x else .9+x,
  d=if(w==1)p$fourth_high+(p$fourth_low-p$fourth_high)*x else
    p$fourth_low+(p$fourth_high-p$fourth_low)*x)
population_components <- function(p,A) {
  g<-population_grid(p);c0<-population_coefficients(p,g$x,0);c1<-population_coefficients(p,g$x,1)
  info_v<-if(2L %in% A)1 else if(3L %in% A).5 else 0
  delta<-.9+.5*(c1$a+c1$b+c1$d)
  m<-stats::integrate(function(u)u*plogis(2*u),-1,1,rel.tol=1e-12)$value
  valid<-1L %in% A
  target_delta<-delta+if(!valid)m*(c1$a+c0$a) else 0
  residual<-lapply(list(c0,c1),function(z)1+(1-info_v)*z$b^2+
    (if(!(4L %in% A))z$d^2 else 0))
  if(valid)vo<-(1+sinh(2)/2)*sum(g$w*(residual[[1]]+residual[[2]]))+
    weighted_var(target_delta,g$w)
  else vo<-2*sum(g$w*(residual[[1]]+residual[[2]]+
    (1/3-m^2)*(c0$a^2+c1$a^2)))+weighted_var(target_delta,g$w)
  moment<-function(z)(if(valid)z$a^2/3 else 0)+info_v*z$b^2+
    (if(4L %in% A)z$d^2 else 0)
  list(V_O=vo,M0=moment(c0),M1=moment(c1),valid=valid,
       target=sum(g$w*target_delta),tau=sum(g$w*delta),grid=g)
}
population_expected_cost <- function(ctx,A,rule) {
  g<-population_grid(ctx$params);e<-ctx$engine
  pr<-e$assignment_probability(rule,g$x)
  sum(g$w*(e$unit_cost(A,1,g$x,ctx$params)*pr+
              e$unit_cost(A,0,g$x,ctx$params)*(1-pr)))
}
population_metric <- function(ctx,A,rule,h=ctx$allocation$h_n) {
  z<-population_components(ctx$params,A)
  pr<-ctx$engine$assignment_probability(rule,z$grid$x)
  ve<-sum(z$grid$w*(z$M1/pr+z$M0/(1-pr)))
  co<-population_expected_cost(ctx,A,rule)
  list(V_O=z$V_O,V_E=ve,cost=co,Q=z$V_O+h*co*ve,
       valid=z$valid,target=z$target,tau=z$tau)
}
population_rule <- function(ctx,A) {
  z<-population_components(ctx$params,A)
  if(ctx$params$kind=='binary'&&ctx$params$cost_mode!='heterogeneous') {
    den<-sqrt(z$M1)+sqrt(z$M0)
    return(pmin(.9,pmax(.1,ifelse(den>0,sqrt(z$M1)/den,.5))))
  }
  fit<-optim(c(.5,.5),function(r){v<-population_metric(ctx,A,r);v$cost*v$V_E},
    method='L-BFGS-B',lower=c(.1,.1),upper=c(.9,.9),control=list(factr=1e5,maxit=1000))
  if(fit$convergence!=0)stop('Population assignment optimization failed')
  unname(fit$par)
}
population_reference <- function(ctx) {
  p<-ctx$params;hn<-ctx$allocation$h_n;h<-ctx$scenario$n_obs/ctx$scenario$B
  out<-lapply(p$candidate_sets,function(A){
    r<-population_rule(ctx,A);v<-population_metric(ctx,A,r)
    data.frame(A=cost_label(A),valid=v$valid,p0=r[1],p1=r[2],V_O=v$V_O,V_E=v$V_E,
      cost=v$cost,Q_finite=v$Q,Q_asymptotic=v$V_O+h*v$cost*v$V_E,
      score_target=v$target,tau_truth=v$tau)
  })
  tab<-do.call(rbind,out);valid<-which(tab$valid)
  vf<-valid[which.min(tab$Q_finite[valid])]; va<-valid[which.min(tab$Q_asymptotic[valid])]
  tol<-ctx$defaults$oracle_tolerance
  finite_sets<-tab$A[valid[abs(tab$Q_finite[valid]-tab$Q_finite[vf])<=tol]]
  asym_sets<-tab$A[valid[abs(tab$Q_asymptotic[valid]-tab$Q_asymptotic[va])<=tol]]
  # E3 finite/local ties are evaluated against the optimal finite-budget set.
  recovery_sets<-if(ctx$scenario$experiment=='E3'&&ctx$scenario$variant!='asymptotic_tie')finite_sets else asym_sets
  list(table=tab,valid_finite=tab[vf,,drop=FALSE],valid_asymptotic=tab[va,,drop=FALSE],
    finite_sets=finite_sets,asymptotic_sets=asym_sets,recovery_sets=recovery_sets,
    planning_best=tab$A[which.min(tab$Q_finite)],tau=tab$tau_truth[1])
}
recovery_metrics <- function(ctx,A,rule,reference) {
  label<-cost_label(A);g<-population_grid(ctx$params)
  rr<-reference$table[match(reference$recovery_sets,reference$table$A),,drop=FALSE]
  distances<-vapply(seq_len(nrow(rr)),function(k){
    oracle_rule<-c(rr$p0[k],rr$p1[k])
    sum(g$w*(ctx$engine$assignment_probability(rule,g$x)-
                 ctx$engine$assignment_probability(oracle_rule,g$x))^2)
  },numeric(1))
  list(selected_oracle_set=label %in% reference$recovery_sets,
       selected_finite_oracle=label %in% reference$finite_sets,
       selected_asymptotic_oracle=label %in% reference$asymptotic_sets,
       selected_valid=1L %in% A,selected_A12=identical(as.integer(A),c(1L,2L)),
       selected_planning_best=label==reference$planning_best,
       rule_squared_error=min(distances),oracle_target_sets=paste(reference$recovery_sets,collapse=';'))
}
