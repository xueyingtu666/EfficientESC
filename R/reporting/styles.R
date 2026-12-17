method_label <- function(x) {
  labels<-c(learned_EfficientESC='EfficientESC','EfficientESC+'='EfficientESC+',Oracle='Oracle','Oracle+'='Oracle+',
    'Regret-optimal'='Regret-optimal',known_expected='Known cost, expected budget',
    estimated_expected='Estimated cost, expected budget',known_strict='Known cost, strict budget',
    estimated_strict='Estimated cost, strict budget',
    estimated_marginal_ESC='ESC: estimated marginal cost',
    strict_budget_ESC='ESC: strict budget',
    estimated_measurement_ESC='ESC: estimated measurement costs')
  vapply(x,function(v){
    if(v %in% names(labels))return(unname(labels[v]))
    pattern<-'^(fixed|full_budget)_A([0-9]+)_(adaptive|balanced)$'
    if(grepl(pattern,v)) {
      bits<-sub(pattern,'\\2',v);set<-paste(strsplit(bits,'')[[1]],collapse=',')
      paste0('Fixed A={',set,'}, ',sub(pattern,'\\3',v),
        if(startsWith(v,'full_budget'))', full budget' else '')
    } else v
  },character(1))
}
method_style <- function(methods) {
  original<-c('fixed_A1_adaptive','fixed_A12_adaptive','fixed_A123_adaptive',
    'fixed_A1_balanced','fixed_A12_balanced','fixed_A123_balanced',
    'Regret-optimal','learned_EfficientESC','Oracle','EfficientESC+')
  colors<-setNames(c('#F7A6AC','#9B8AC4','#EEC78A','#EEE9A2','#CBE4B1','#B3DDCB',
    '#4E9B8F','#F7B2C7','#B8E5FA','#D55E00'),original)
  colors<-c(colors,'Oracle+'='#0072B2',known_expected='#F7B2C7',estimated_expected='#6B4C9A',
    known_strict='#3477A4',estimated_strict='#D55E00',
    estimated_marginal_ESC='#6B4C9A',strict_budget_ESC='#3477A4',
    estimated_measurement_ESC='#D55E00',
    full_budget_A1_balanced='#E3C24E',full_budget_A12_balanced='#7EAD5B',
    full_budget_A123_balanced='#57A695',fixed_A1234_adaptive='#A6761D',fixed_A1234_balanced='#66A61E',
    fixed_A2_adaptive='#CC79A7',fixed_A2_balanced='#CC79A7',
    fixed_A3_adaptive='#009E73',fixed_A3_balanced='#009E73',
    fixed_A13_adaptive='#8C564B',fixed_A13_balanced='#8C564B',
    fixed_A14_adaptive='#882255',fixed_A14_balanced='#882255',
    fixed_A124_adaptive='#44AA99',fixed_A124_balanced='#44AA99',
    fixed_A134_adaptive='#117733',fixed_A134_balanced='#117733',
    fixed_A23_adaptive='#332288',fixed_A23_balanced='#332288')
  missing<-setdiff(methods,names(colors));if(length(missing))colors<-c(colors,setNames(grDevices::hcl.colors(length(missing),'Dark 3'),missing))
  out<-data.frame(method=methods,label=method_label(methods),color=unname(colors[methods]),
    lty=ifelse(grepl('_adaptive$',methods),5,ifelse(grepl('_balanced$',methods),2,1)),
    pch=ifelse(grepl('_adaptive$',methods),17,ifelse(grepl('_balanced$',methods),15,16)))
  cost_methods<-c('known_expected','estimated_expected','known_strict','estimated_strict')
  k<-match(methods,cost_methods);valid<-which(!is.na(k))
  out$lty[valid]<-c(1L,2L,3L,4L)[k[valid]]
  out$pch[valid]<-c(1L,2L,15L,4L)[k[valid]]
  e4_methods<-c('estimated_marginal_ESC','strict_budget_ESC','estimated_measurement_ESC')
  k<-match(methods,e4_methods);valid<-which(!is.na(k))
  out$lty[valid]<-c(2L,3L,4L)[k[valid]]
  # An open square leaves the original pink solid circle visible at a tie.
  out$pch[valid]<-c(17L,0L,4L)[k[valid]]
  out
}
ordered_methods <- function(methods) {
  priority<-c('fixed_A1_adaptive','fixed_A2_adaptive','fixed_A3_adaptive',
    'fixed_A12_adaptive','fixed_A13_adaptive','fixed_A14_adaptive','fixed_A23_adaptive',
    'fixed_A123_adaptive','fixed_A124_adaptive','fixed_A134_adaptive','fixed_A1234_adaptive',
    'fixed_A1_balanced','fixed_A2_balanced','fixed_A3_balanced',
    'fixed_A12_balanced','fixed_A13_balanced','fixed_A14_balanced','fixed_A23_balanced',
    'fixed_A123_balanced','fixed_A124_balanced','fixed_A134_balanced','fixed_A1234_balanced',
    'Regret-optimal','learned_EfficientESC','estimated_marginal_ESC',
    'strict_budget_ESC','estimated_measurement_ESC','EfficientESC+','Oracle','Oracle+')
  c(intersect(priority,methods),setdiff(sort(methods),priority))
}
