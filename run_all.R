# Default entry point: regenerate manuscript figures and Table D.1 from CSVs.
# This command does not run Monte Carlo simulations or change result CSVs.
arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
if(length(arg))setwd(dirname(normalizePath(sub('^--file=','',arg[1]),mustWork=TRUE)))
if(!file.exists('table of contents.csv'))stop('Cannot locate the project root')
source('R/plotting/make_figures.R')
source('R/plotting/make_tables.R')
make_all_figures()
make_paper_table()
cat('Rebuilt Figure 1, Figure 2, Figures D.1-D.16 and Table D.1.\n')
