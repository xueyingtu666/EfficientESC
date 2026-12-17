# Section D.3.7: three conditional-cost and budget-recruitment settings.
experiment_E4 <- function(d) data.frame(variant='heterogeneous_logged_cost',
  n_obs=d$n_grid,B=d$n_grid/.8,planning_only=FALSE)

# Known conditional fees, three recruitment configurations. No cost-function fit.
e4_v2_methods <- function()c('known_mean_expected_ESC','strict_both_ESC','pilot_mean_expected_ESC')
e4_v2_cost <- function(A,w,x) {
  k<-max(length(w),length(x));w<-rep_len(w,k);x<-rep_len(x,k)
  if(any(!w %in% 0:1)||any(!x %in% 0:1))stop('E4 costs require binary w/x')
  (.85+.15*length(A))*(1+.15*(2*x-1)+.10*(2*w-1)*(2*x-1))
}
e4_v2_mean_cost <- function(A,rule,x=c(0,1)) {
  pr<-(1-x)*rule[1]+x*rule[2]
  mean(pr*e4_v2_cost(A,1,x)+(1-pr)*e4_v2_cost(A,0,x))
}
e4_v2_strict_prefix <- function(cost,budget,upper) {
  if(!length(cost)||any(!is.finite(cost)|cost<=0|cost>upper+1e-12)||budget<0)
    stop('Invalid fees or certified upper bound')
  before<-c(0,head(cumsum(cost),-1L))
  stop_at<-which(budget-before<upper)
  if(!length(stop_at))stop('Strict recruitment exhausted its certified pool before stopping')
  n<-stop_at[1]-1L
  spent<-if(n)sum(cost[seq_len(n)]) else 0
  if(spent>budget+64*.Machine$double.eps*max(1,budget))stop('Strict recruitment exceeded its stage budget')
  list(n=as.integer(n),spent=spent,remaining=budget-spent,
    stop_reason='Remaining stage budget is below next-unit certified upper bound')
}
e4_v2_install_engine <- function(e) {
  e$.cfg$revision_kind<-'E4_v2';e$.cfg$cost_mode<-'known_cwx_v2'
  # Bind the fee function in this private engine; feasible planning receives c_w,
  # never the population X distribution or the true integrated mean.
  e$unit_cost<-function(A,w,x,params=efficientesc_dgp_parameters())e4_v2_cost(A,w,x)
  environment(e$unit_cost)<-e
  invisible(e)
}
e4_v2_ledger <- function(ctx,np,ppaid,m,mpaid,complete,execution,mean_hat=NA_real_,
    mean_true=NA_real_,pilot_stop='',main_stop='') {
  total<-ppaid+mpaid;b<-ctx$scenario$B;tol<-64*.Machine$double.eps*max(1,b)
  list(n_pilot=np,n_final=m,actual_pilot_cost=ppaid,actual_main_cost=mpaid,
    actual_total_cost=total,budget_record_complete=complete,execution_status=execution,
    signed_relative_expenditure=(total-b)/b,total_budget_ratio=total/b,
    total_budget_exceeded=if(complete)total>b else NA,
    total_budget_exceeded_beyond_roundoff=if(complete)total>b+tol else NA,
    budget_roundoff_tolerance=tol,pilot_budget_exceeded=if(complete)ppaid>ctx$allocation$pilot_budget else NA,
    main_budget_exceeded=if(complete)mpaid>ctx$allocation$final_budget else NA,
    unspent_total_budget=b-total,pilot_stop_reason=pilot_stop,main_stop_reason=main_stop,
    true_selected_mean_cost=mean_true,estimated_selected_mean_cost=mean_hat,
    selected_mean_cost_error=mean_hat-mean_true,
    actual_h=if(is.finite(m)&&m>0)ctx$scenario$n_obs/m else NA_real_,
    cost_formula_version='known-cwx-0.15x-0.10wx-v2',unused_pilot_budget_rollover=FALSE)
}
e4_v2_replication <- function(ctx,r) {
  e<-ctx$engine;p<-ctx$params;a<-ctx$allocation;d<-ctx$defaults
  seeds<-replication_seeds(ctx,r)
  obs<-e$generate_observational_sample(ctx$scenario$n_obs,seeds$observational,p)$observed
  # Certified lower fees bound pool sizes, not the enrolled counts.
  cap_p<-as.integer(ceiling(a$pilot_budget/(.75*a$pilot_cost))+3L)
  all_pilot<-e$generate_pilot_sample(cap_p,seeds$pilot,p)$observed
  pfees<-e4_v2_cost(p$pilot_outcome_set,all_pilot$W,all_pilot$X)
  strict_pilot<-e4_v2_strict_prefix(pfees,a$pilot_budget,1.25*a$pilot_cost)
  expected_np<-as.integer(floor(a$pilot_budget/a$pilot_cost))
  ctx$ledger_state$ledgers<-setNames(lapply(e4_v2_methods(),function(method) {
    np<-if(method=='known_mean_expected_ESC')expected_np else strict_pilot$n
    paid<-if(np)sum(pfees[seq_len(np)]) else 0
    e4_v2_ledger(ctx,np,paid,0L,0,TRUE,'Aborted after pilot, before main recruitment')
  }),e4_v2_methods())
  cap_m<-as.integer(ceiling(a$final_budget/.75)+3L)
  pool<-e$generate_final_crn_pool(cap_m,seeds$final_potential,seeds$final_assignment,p)
  provenance<-e34_v2_seeds(seeds)
  output<-list();plans<-list();cache<-list()
  for(kind in c('known','strict')) {
    np<-if(kind=='known')expected_np else strict_pilot$n
    pilot<-all_pilot[seq_len(np),,drop=FALSE]
    paid<-if(np)sum(pfees[seq_len(np)]) else 0
    selected<-if(np<max(20L,2L*d$K_plan))
      list(value=NULL,error='Pilot too small for the prespecified cross-fitting procedure',warnings=character()) else
      e34_v2_select(ctx,obs,pilot,seeds$planning_folds)
    cache[[kind]]<-list(np=np,pilot=pilot,paid=paid,selected=selected)
    if(!is.null(selected$value)) {
      tab<-planning_rows(ctx,r,selected$value);tab$pilot_execution<-kind
      tab$actual_n_pilot<-np;plans[[kind]]<-tab
    }
  }
  for(method in e4_v2_methods()) {
    kind<-if(method=='known_mean_expected_ESC')'known' else 'strict'
    pilot_info<-cache[[kind]];selected<-pilot_info$selected;z<-selected$value
    pilot_stop<-if(kind=='known')'Prescheduled using true balanced mean fee' else strict_pilot$stop_reason
    if(is.null(z)) {
      ledger<-e4_v2_ledger(ctx,pilot_info$np,pilot_info$paid,0L,0,TRUE,
        'Aborted after pilot: planning unavailable',pilot_stop=pilot_stop,main_stop='Planning unavailable')
      ctx$ledger_state$ledgers[[method]]<-ledger
      output[[method]]<-e34_v2_row(ctx,r,method,cap=selected,
        extra=c(provenance,ledger),planning_ok=FALSE)
      next
    }
    # Both strict-pilot configurations share this exact pilot and learned design.
    mhat<-e4_v2_mean_cost(z$A,z$rule,pilot_info$pilot$X)
    mtrue<-e4_v2_mean_cost(z$A,z$rule)
    fullmain<-e$realize_final_sample_from_crn_pool(pool,cap_m,z$A,z$rule,p)$observed
    fees<-e4_v2_cost(z$A,fullmain$W,fullmain$X)
    if(method=='strict_both_ESC') {
      stopped<-e4_v2_strict_prefix(fees,a$final_budget,1.25*(.85+.15*length(z$A)))
      nm<-stopped$n;main_stop<-stopped$stop_reason
    } else {
      denom<-if(method=='known_mean_expected_ESC')mtrue else mhat
      nm<-as.integer(floor(a$final_budget/denom))
      main_stop<-if(method=='known_mean_expected_ESC')'Prescheduled using true mean fee' else
        'Prescheduled using pilot-integrated mean fee; no strict truncation'
    }
    if(nm<0||nm>cap_m)stop('E4 main count exceeds its certified pool')
    main_paid<-if(nm)sum(fees[seq_len(nm)]) else 0
    ledger<-e4_v2_ledger(ctx,pilot_info$np,pilot_info$paid,nm,main_paid,TRUE,
      'Recruitment complete; estimation status recorded separately',mhat,mtrue,pilot_stop,main_stop)
    ledger$certified_unit_cost_upper<-1.25*(.85+.15*length(z$A))
    ledger$certified_pilot_cost_upper<-1.25*a$pilot_cost
    ctx$ledger_state$ledgers[[method]]<-ledger
    fit<-capture_fit({
      if(nm<2L)stop('Main sample too small for final estimation')
      e$estimate_final_efficientesc(obs,fullmain[seq_len(nm),,drop=FALSE],z$A,z$rule,
        L=d$L_final,seed=seeds$folds_learned_EfficientESC,alpha=d$alpha)
    })
    output[[method]]<-e34_v2_row(ctx,r,method,z$A,z$rule,nm,fit,c(provenance,ledger),TRUE)
  }
  list(estimates=bind_fill(output),planning=bind_fill(plans))
}
