# Resolve the package root independently of the caller's working directory.
arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
if(!length(arg))stop('Run this entry point with Rscript')
root<-dirname(dirname(normalizePath(sub('^--file=','',arg[1]),mustWork=TRUE)))
if(!file.exists(file.path(root,'table of contents.csv')))stop('Cannot locate the package root')
setwd(root)
parse_options<-function(args=commandArgs(TRUE)) {
  if(length(args)%%2L)stop('Arguments must be --name value pairs')
  if(!length(args))return(list())
  keys<-args[seq(1,length(args),by=2)]
  if(any(!startsWith(keys,'--')))stop('Arguments must be --name value pairs')
  stats::setNames(as.list(args[seq(2,length(args),by=2)]),sub('^--','',keys))
}
option<-function(opts,key,default=NULL)if(is.null(opts[[key]]))default else opts[[key]]
