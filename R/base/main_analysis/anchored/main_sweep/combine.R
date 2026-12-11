## =============================================================================================
## Combine the array jobs of run.R into one results file per effect size
##
## Usage: Rscript combine.R <n_reps> [effects] [folder]
##   folder: default $REPL_OUT/main_sweep_anchored (dplyr); the base-R version is in $REPL_OUT/main_sweep_anchored_base
##   for every effect size: binds the job files, checks that every sample-size cell has n_reps
##   repetitions and that nothing is duplicated, and saves <folder>/../results_main_sweep_anchored_rr_<effect>.rds
##   (results_main_sweep_anchored_base_rr_<effect>.rds for the base-R version)
## RStudio: args_override=c("2"); source(".../combine.R")
## =============================================================================================
suppressPackageStartupMessages(library(dplyr))
analysis="main_sweep_anchored"
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
if (length(args)<1) stop("usage: combine.R <n_reps> [effects] [folder]")
n_reps=as.integer(args[1])
all_effects=c("1","0.75","0.5","0.25")
effects=if (length(args)>=2 && args[2]!="") strsplit(args[2],"[,:]")[[1]] else all_effects
out_dir=if (length(args)>=3 && args[3]!="") args[3] else {
  if (Sys.getenv("REPL_OUT")=="") stop("set REPL_OUT or give the folder")
  file.path(Sys.getenv("REPL_OUT"),analysis)
}
for (eff in effects){
  pattern=paste0("^results_rr_",gsub(".","\\.",eff,fixed=TRUE),"_cell[0-9]+_chunk[0-9]+\\.rds$")
  files=list.files(out_dir,pattern=pattern,full.names=TRUE)
  if (length(files)==0){cat(sprintf("effect %s: no job files yet\n",eff)); next}
  results=bind_rows(lapply(files,readRDS))
  check=results %>% group_by(ntrt,nctrl) %>% summarise(repetitions=n_distinct(sim),.groups="drop")
  complete=nrow(check)==9 && all(check$repetitions==n_reps)
  cat(sprintf("effect %s: %d job files, %d rows, %s\n",eff,length(files),nrow(results),
              if (complete) "complete" else "INCOMPLETE (failed or unfinished jobs)"))
  if (!complete) print(check)
  if (any(duplicated(results[,c("sim","method","ratio","maxuse","weighted")]))) warning("effect ",eff,": duplicated repetitions (a part was run twice)")
  out_file=file.path(dirname(out_dir),paste0("results_",basename(out_dir),"_rr_",eff,".rds"))
  saveRDS(results,out_file)
  cat("  saved:",out_file,"\n")
}
