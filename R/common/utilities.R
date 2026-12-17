bind_fill <- function(xs) {
  xs<-Filter(function(x)is.data.frame(x)&&nrow(x)>0,xs)
  if(!length(xs))return(data.frame())
  fields<-unique(unlist(lapply(xs,names)))
  xs<-lapply(xs,function(x){for(nm in setdiff(fields,names(x)))x[[nm]]<-NA; x[fields]})
  out<-do.call(rbind,xs); rownames(out)<-NULL; out
}
capture_fit <- function(expr) {
  warnings<-character(); err<-''
  value<-withCallingHandlers(tryCatch(expr,error=function(e){err<<-conditionMessage(e);NULL}),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  list(value=value,error=err,warnings=unique(warnings))
}
cost_label <- function(A) paste0('{',paste(sort(as.integer(A)),collapse=','),'}')
parse_set <- function(label) as.integer(strsplit(gsub('[{}]','',label),',',fixed=TRUE)[[1]])
set_key <- function(A) paste(sort(as.integer(A)),collapse='')
seed_for <- function(s,r,component,master=20260823L) {
  stopifnot(r>=1,r<=10000,component>=0,component<64,s$scenario_index<=100)
  ex<-as.integer(sub('E','',s$experiment)); slot<-(((ex-1)*100+s$scenario_index-1)*10000+r-1)*64+component
  as.integer((master+slot*104729)%%2147483646+1)
}
atomic_rds <- function(object,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  temp<-paste0(path,'.tmp'); saveRDS(object,temp)
  # Destination and temp stay in this run directory; retain a recovery copy.
  if(file.exists(path)&&!file.copy(path,paste0(path,'.bak'),overwrite=TRUE))stop('Backup failed: ',path)
  if(!file.copy(temp,path,overwrite=TRUE))stop('Checkpoint replacement failed: ',path)
  unlink(temp); invisible(path)
}
write_csv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(x,path,row.names=FALSE,na='',fileEncoding='UTF-8')
}
weighted_var <- function(x,w) {m<-sum(x*w);sum(w*(x-m)^2)}
subset_observed <- function(e,data,A,sample='experimental')
  data[c('unit_id',if(sample=='observational')'Y','W','X',paste0('S',A))]
