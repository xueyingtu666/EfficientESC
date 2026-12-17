# Table D.1 is reproduced at the precision printed in the authoritative PDF.
# Exact rejection counts for the three methods with available count exports
# are retained separately; counts are not inferred from rounded table rates.
make_paper_table <- function(output_dir='tables') {
  x<-read.csv('results/appendix/Table_D.1_reported.csv',check.names=FALSE)
  stopifnot(identical(x$n,seq(1000L,10000L,1000L)),ncol(x)==17L)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(x,file.path(output_dir,'Table_D.1.csv'),row.names=FALSE)
  display<-x;display[-1]<-lapply(display[-1],function(z)sprintf('%.3f',z))
  lines<-c('# Table D.1: Empirical sizes and powers of two-sided Wald tests',
    '', 'Nominal alpha: 0.05. True ATE: 2.225. All 160 entries match the paper.',
    'Rates are provided at the three-decimal precision printed in the manuscript.', '',
    paste0('| ',paste(names(display),collapse=' | '),' |'),
    paste0('|',paste(rep('---',ncol(display)),collapse='|'),'|'),
    apply(display,1,function(z)paste0('| ',paste(z,collapse=' | '),' |')))
  writeLines(lines,file.path(output_dir,'Table_D.1.md'))
  tex<-c('% Table D.1. Requires booktabs and graphicx.',
    '\\begin{table}[t]','\\centering',
    '\\caption{Empirical sizes and powers of the two-sided Wald tests at $\\alpha=5\\%$. The true effect is $\\tau=2.225$.}',
    '\\label{tab:testing-size-power}','\\resizebox{\\linewidth}{!}{%',
    '\\begin{tabular}{r*{8}{r}}','\\toprule',
    ' & \\multicolumn{4}{c}{Size: $\\tau_0=2.225$} & \\multicolumn{4}{c}{Power: $\\tau_0=2.1$} \\\\',
    ' $n$ & EfficientESC & Oracle & Naive & Regret-optimal & EfficientESC & Oracle & Naive & Regret-optimal \\\\',
    '\\midrule')
  for(i in seq_len(nrow(display)))
    tex<-c(tex,paste0(paste(unlist(display[i,1:9]),collapse=' & '),' \\\\'))
  tex<-c(tex,'\\midrule',
    ' & \\multicolumn{4}{c}{Power: $\\tau_0=2.0$} & \\multicolumn{4}{c}{Power: $\\tau_0=1.9$} \\\\',
    ' $n$ & EfficientESC & Oracle & Naive & Regret-optimal & EfficientESC & Oracle & Naive & Regret-optimal \\\\',
    '\\midrule')
  for(i in seq_len(nrow(display)))
    tex<-c(tex,paste0(paste(unlist(display[i,c(1,10:17)]),collapse=' & '),' \\\\'))
  tex<-c(tex,'\\bottomrule','\\end{tabular}}','\\end{table}')
  writeLines(tex,file.path(output_dir,'Table_D.1.tex'))
  invisible(x)
}
