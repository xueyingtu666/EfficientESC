# Sourced into a PRIVATE engine environment after the frozen implementation.
# Changes only the interfaces that previously required binary X / three nested sets.
efficientesc_dgp_parameters <- function() .cfg
validate_dgp_parameters <- function(params=efficientesc_dgp_parameters()) {
  stopifnot(params$kind %in% c('binary','continuous'),length(params$candidate_sets)>0,
            all(vapply(params$candidate_sets,function(a)all(a %in% params$pilot_outcome_set),logical(1))))
  invisible(TRUE)
}
.normalize_outcome_set <- function(A,params=efficientesc_dgp_parameters()) {
  A<-sort(unique(as.integer(A)))
  if(!length(A)||!all(A %in% params$pilot_outcome_set))stop('Unsupported outcome set')
  A
}
.a_wx <- function(w,x) ifelse(w==1,2-1.5*x,.5+1.5*x)
.b_wx <- function(w,x,coefficients=c(1.9,.9)) {
  hi<-coefficients[1];lo<-coefficients[2]
  .cfg$b_scale*ifelse(w==1,hi+(lo-hi)*x,lo+(hi-lo)*x)
}
.d_wx <- function(w,x) ifelse(w==1,.cfg$fourth_high+(.cfg$fourth_low-.cfg$fourth_high)*x,
  .cfg$fourth_low+(.cfg$fourth_high-.cfg$fourth_low)*x)
.draw_potential_outcomes <- function(n,params) {
  X<-if(params$kind=='binary')rbinom(n,1,.5) else runif(n)
  U<-runif(n,-1,1); V<-rnorm(n); Z<-rnorm(n);eps0<-rnorm(n);eps1<-rnorm(n)
  R<-if(4L %in% params$pilot_outcome_set)rnorm(n) else rep(0,n)
  out<-data.frame(unit_id=seq_len(n),X=X,U=U,V=V,Z=Z,eps0=eps0,eps1=eps1,
    S1_0=U,S1_1=U+.5,S2_0=V,S2_1=V+.5,S3_0=V+Z,S3_1=V+.5+Z,
    S4_0=R,S4_1=R+.5)
  out$Y0<-.5*X+.a_wx(0,X)*U+.b_wx(0,X,params$outcome_s2_coefficients)*V+eps0+.d_wx(0,X)*R
  out$Y1<-.9+.5*X+.a_wx(1,X)*(U+.5)+.b_wx(1,X,params$outcome_s2_coefficients)*(V+.5)+eps1+.d_wx(1,X)*(R+.5)
  out
}
.observed_from_potential <- function(z,W,A,include_y=FALSE) {
  out<-data.frame(unit_id=z$unit_id,W=W,X=z$X)
  if(include_y)out$Y<-.realized_column(z,'Y',W)
  for(k in A)out[[paste0('S',k)]]<-.realized_column(z,paste0('S',k),W)
  out
}
generate_observational_sample <- function(n,seed,params=efficientesc_dgp_parameters(),keep_truth=FALSE) {
  .with_dgp_seed(seed,{
    z<-.draw_potential_outcomes(n,params);W<-rbinom(n,1,plogis(2*z$U))
    list(observed=.observed_from_potential(z,W,params$pilot_outcome_set,TRUE),
         truth=if(keep_truth)z else NULL)
  })
}
generate_pilot_sample <- function(n,seed,params=efficientesc_dgp_parameters(),keep_truth=FALSE) {
  .with_dgp_seed(seed,{
    z<-.draw_potential_outcomes(n,params);W<-rbinom(n,1,.5)
    list(observed=.observed_from_potential(z,W,params$pilot_outcome_set),truth=if(keep_truth)z else NULL)
  })
}
assignment_probability <- function(rule,x,bounds=c(.1,.9)) {
  if(anyNA(x)||any(x<0|x>1))stop('X must lie in [0,1]')
  p<-if(is.function(rule))rule(x) else {
    if(length(rule)!=2||anyNA(rule))stop('Use two endpoint probabilities')
    (1-x)*rule[1]+x*rule[2]
  }
  if(anyNA(p)||any(p<bounds[1]-1e-12|p>bounds[2]+1e-12))stop('Invalid assignment rule')
  as.numeric(p)
}
generate_final_crn_pool <- function(n,potential_seed,assignment_seed,params=efficientesc_dgp_parameters())
  list(potential=.with_dgp_seed(potential_seed,.draw_potential_outcomes(n,params)),
       assignment_uniform=.with_dgp_seed(assignment_seed,runif(n)))
realize_final_sample_from_crn_pool <- function(pool,n,A,assignment_rule,params=efficientesc_dgp_parameters(),keep_truth=FALSE) {
  if(n<2||n>nrow(pool$potential))stop('Final pool is too small')
  z<-pool$potential[seq_len(n),,drop=FALSE]
  W<-as.integer(pool$assignment_uniform[seq_len(n)]<=assignment_probability(assignment_rule,z$X))
  list(observed=.observed_from_potential(z,W,A),truth=if(keep_truth)z else NULL)
}
.validate_feasible_data <- function(data,A,sample=c('observational','experimental')) {
  sample<-match.arg(sample);A<-.normalize_outcome_set(A)
  needed<-c('W','X',paste0('S',A),if(sample=='observational')'Y')
  if(!all(needed %in% names(data))||anyNA(data[needed]))stop('Missing observed data')
  forbidden<-c('U','V','Z','R','eps0','eps1','Y0','Y1',
    unlist(lapply(1:4,function(k)paste0('S',k,c('_0','_1')))),if(sample=='experimental')'Y')
  if(length(intersect(forbidden,names(data))))stop('Latent/potential data leaked to estimator')
  if(any(!data$W %in% 0:1)||any(data$X<0|data$X>1))stop('Invalid W/X')
  if(.cfg$kind=='binary'&&any(!data$X %in% 0:1))stop('Binary scenario requires binary X')
  invisible(TRUE)
}
unit_cost <- function(A,w,x,params=efficientesc_dgp_parameters()) {
  base<-measurement_cost(A,params)
  if(params$cost_mode=='heterogeneous')base*(1+.options$e4_x_cost*(2*x-1)+.options$e4_w_cost*(2*w-1))
  else rep(base,max(length(w),length(x)))
}
