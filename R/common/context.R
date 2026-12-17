new_context <- function(s,d) {
  e<-new.env(parent=globalenv())
  for(f in c('dgp','efficientesc','run_simulation'))
    sys.source(paste0('R/core/',f,'.R'),envir=e)
  p<-e$efficientesc_dgp_parameters()
  p$kind<-'binary'; p$b_scale<-1; p$fourth_high<-0; p$fourth_low<-0
  p$asymptotic_h<-s$n_obs/s$B; p$cost_mode<-'original'
  p$pilot_allocation_multiplier<-d$pilot_multiplier
  p$continuous_quadrature_points<-d$continuous_quadrature_points
  if(s$experiment=='E1') {
    p$candidate_sets<-unlist(lapply(1:3,function(k)combn(1:3,k,simplify=FALSE)),recursive=FALSE)
    p$cost_base<-.85; p$cost_increment<-c('1'=.15,'2'=.15,'3'=.15)
  }
  if(s$experiment %in% c('E3','E4'))stop('Use the final dedicated tie/cost-budget runtime')
  if(s$experiment=='E5') {
    p$pilot_outcome_set<-1:4
    p$candidate_sets<-lapply(0:7,function(bits)c(1L,(2:4)[as.logical(intToBits(bits)[1:3])]))
    p$cost_increment<-c(p$cost_increment,'4'=.15)
    p$fourth_high<-d$e5_signal; p$fourth_low<-d$e5_signal_low
  }
  if(s$experiment=='E6')p$kind<-'continuous'
  e$.cfg<-p; e$.options<-d
  # E2 deliberately retains all original functions and exact original RNG slots.
  if(s$experiment!='E2')sys.source('R/common/generalized_dgp.R',envir=e)
  # Binary regret adaptation allows K=4 without dropping S4; E6 omits this
  # binary-only comparator rather than silently discretizing continuous X.
  if(s$experiment=='E5')install_four_outcome_regret(e)
  pc<-e$measurement_cost(p$pilot_outcome_set,p)
  lambda<-d$pilot_multiplier*(s$B/pc)^(-1/3)
  if(lambda>=1)stop('Pilot consumes the total budget')
  allocation<-list(B=s$B,n_obs=s$n_obs,lambda_pilot=lambda,
    n_pilot=as.integer(floor(d$pilot_multiplier*(s$B/pc)^(2/3))),
    pilot_cost=pc,pilot_budget=lambda*s$B,final_budget=(1-lambda)*s$B,
    h_n=s$n_obs/((1-lambda)*s$B))
  list(engine=e,params=p,allocation=allocation,scenario=s,defaults=d)
}
