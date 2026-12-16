## =============================================================================================
## Matching with replacement, FULL ANALYSIS, ANCHORED (time zero at onset; no duration, no alignment):
## main sweep + weighted and non-parametric bootstrap; the unanchored version is in ../../unanchored/full_analysis
## Works on the laptop (RStudio or Rscript) and on HELIOS (Slurm job array, run.slurm)
##
##   main sweep : greedy methods x ratio 1, 2, 3, all available x cox with and without cweight,
##                variance versions a, b, c (no cap)
##   bootstraps : on every analysis, B samples each:
##                weighted bootstrap (matching held fixed, one exp(1) weight per patient)
##                non-parametric bootstrap as in the main study (resample, re-match with replacement, refit)
##   no caps on reuse (decision december 2026; maxuse stays Inf)
##   every row has secs_match, secs_analysis, secs_boot and secs_npboot, so estimate_time.R can predict
##   the cost of the full run and of every reduced version (main sweep only, one bootstrap only)
##
## Same samples as the main study (anchored survival, hpc/run_branch.R): same population files,
## seed, effect order, grid and job seeds. A sample is the same when effect, cell, chunk and repetition
## within the chunk are the same, so use the SAME CHUNK SIZE as the main study's HPC run (50).
## Without replacement is not run here: it comes from the main study, on the same samples.
##
## Paths come from environment variables (laptop: ~/.Renviron; HPC: run.slurm):
##   REPL_CODE   = the R/dplyr (or R/base) folder of this repository
##   SIM_PROJECT = the project folder that contains Data/paper (populations, as in the main study)
##   REPL_OUT    = folder for the results of this repository (a subfolder per analysis is created)
##
## Usage
##   Rscript run.R <n_reps> <b_reps> [chunk_size] [effects]
##     n_reps     : repetitions per sample-size cell (full run: 2000)
##     b_reps     : bootstrap samples per analysis, the same B for both bootstraps (full run: 200; 0 = no bootstrap)
##     chunk_size : repetitions per array job (default n_reps; 50 to match the main study's samples)
##     effects    : subset with commas or colons, e.g. "0.5" or "1:0.5" (default: all four, priority order)
##   RStudio: args_override=c("2","20"); source(file.path(Sys.getenv("REPL_CODE"),"main_analysis/anchored/full_analysis/run.R"))
##   Slurm array: number of jobs = n_effects x 9 cells x ceiling(n_reps / chunk_size)
## =============================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(rlang)
  library(smd)
  library(survival)
  library(foreach)
  library(doRNG)
  library(future)
  library(doFuture)
  library(parallelly)
})

## ---- settings ---------------------------------------------------------------------------------
analysis="full_anchored"
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
if (length(args)<2) stop("usage: run.R <n_reps> <b_reps> [chunk_size] [effects]")
n_reps    =as.integer(args[1])
b_reps    =as.integer(args[2])
chunk_size=if (length(args)>=3 && args[3]!="") as.integer(args[3]) else n_reps
for (v in c("REPL_CODE","SIM_PROJECT","REPL_OUT")) if (Sys.getenv(v)=="") stop("set ",v," (laptop: ~/.Renviron; HPC: run.slurm)")
code_dir=Sys.getenv("REPL_CODE")
# as in the main study (anchored survival): seed, effect sizes (fixed order for the seeds), priority, grid
seed=11022004
all_effects=c("1","0.75","0.5","0.25")
priority=c("1","0.5","0.75","0.25")
grid=expand.grid(ntrt=c(20,30,40),nctrl=c(50,100,150))
ratio=c(1,2,3)
# greedy methods only: optimal matching is not defined with replacement;
# duration matching (reference for confounding bias) is not run with replacement, for now
matching_methods=c("exact_greedy",
                   "psm_p_greedy_noc","psm_p_greedy_caliper_01","psm_p_greedy_caliper_005",
                   "psm_m_greedy_noc","psm_m_greedy_caliper_01","psm_m_greedy_caliper_005")
# cox model with and without cweight, on the same matched data
weighted=c(TRUE,FALSE)
# no cap on reuse (decision december 2026); the column maxuse is kept for compatibility
maxuse=Inf

## effect sizes to run: given subset (in the order given) or all, priority order
effects=if (length(args)>=4 && args[4]!="") strsplit(args[4],"[,:]")[[1]] else priority
if (!all(effects %in% all_effects)) stop("effects must be among: ",paste(all_effects,collapse=", "))
data_dir=file.path(Sys.getenv("SIM_PROJECT"),"Data","paper","main_analysis","without duration","time_to_event")
# base-R version: own folder, so it never overwrites the dplyr results
version=if (basename(normalizePath(code_dir,winslash="/",mustWork=FALSE))=="base") "_base" else ""
out_dir=file.path(Sys.getenv("REPL_OUT"),paste0(analysis,version))
dir.create(file.path(out_dir,"progress"),recursive=TRUE,showWarnings=FALSE)

## ---- which part this job runs (as in the main study) -------------------------------------------
n_chunks=ceiling(n_reps/chunk_size)
n_jobs=length(effects)*nrow(grid)*n_chunks
array_id=as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID",unset="0"))
if (array_id==0){
  # no job array: every chosen effect size, whole grid, one after the other
  parts=lapply(effects,function(e) list(effect=e,cells=seq_len(nrow(grid)),reps=seq_len(n_reps),chunk=0))
} else {
  if (array_id>n_jobs) stop(sprintf("SLURM_ARRAY_TASK_ID %d larger than the number of jobs (%d = %d effects x 9 cells x %d chunks)",
                                    array_id,n_jobs,length(effects),n_chunks))
  per_effect=nrow(grid)*n_chunks
  e=effects[ceiling(array_id/per_effect)]
  k=(array_id-1)%%per_effect+1
  cell=ceiling(k/n_chunks); chunk=(k-1)%%n_chunks+1
  parts=list(list(effect=e,cells=cell,reps=((chunk-1)*chunk_size+1):min(chunk*chunk_size,n_reps),chunk=chunk))
}

## ---- functions --------------------------------------------------------------------------------------
before=ls()
for (d in c(file.path(code_dir,"functions","wrapper","time_to_event"),
            file.path(code_dir,"functions","matching"))){
  for (f in list.files(d,pattern="\\.R$",full.names=TRUE)) source(f)
}
# every function just sourced goes to the workers (RStudio uses separate sessions)
fun_names=setdiff(ls(),c(before,"before","d","f"))

## ---- parallel backend: the cores of this job ----------------------------------------------------
workers=if (Sys.getenv("SLURM_JOB_ID")!="" || Sys.getenv("SLURM_CPUS_ON_NODE")!="") availableCores() else max(1,availableCores()-1)
options(future.globals.maxSize=4*1024^3)
registerDoFuture()
if (.Platform$OS.type=="unix" && Sys.getenv("RSTUDIO")!="1") plan(multicore,workers=workers) else plan(multisession,workers=workers)
mode=if (inherits(plan(),"multicore")) "multicore" else if (inherits(plan(),"multisession")) "multisession" else class(plan())[1]
cat(sprintf("%s%s | effects %s | repetitions per cell %d | bootstrap %d (weighted and non-parametric) | chunk size %d | workers %d (%s)\n",
            analysis,version,paste(effects,collapse=","),n_reps,b_reps,chunk_size,workers,mode))

## ---- one repetition ---------------------------------------------------------------------------------
one_rep=function(trt_pop,untrt_pop,ntrti,nctrli){
  # sample: first use of the random stream of the task, as in the main study
  dftrial=trial_sampler(trtsubpop=trt_pop,ctrlsubpop=untrt_pop,ntrt=ntrti,nctrl=nctrli)
  # ratios as in the main study, plus Inf (1 to all controls within the caliper)
  available=c(ratio[ntrti*ratio<=nctrli],Inf)
  # one row per analysis: method and ratio
  # all available controls: caliper methods only, and psm_m equals psm_p there
  design=bind_rows(lapply(available,function(r){
    data.frame(method=if (is.infinite(r)) matching_methods[!grepl("_noc|psm_m",matching_methods)] else matching_methods,
               ratio=r)
  }))
  # point estimates, variance versions a, b, c and the weighted bootstrap
  rows=list()
  for (r in available){
    rows[[length(rows)+1]]=run_all_matching(data=dftrial,ratio=r,methods=design$method[design$ratio==r],landmark=730,
                                            replacement=TRUE,weighted=weighted,maxuse=maxuse,B=b_reps)
  }
  out=bind_rows(rows)
  # non-parametric bootstrap (B samples shared by all analyses); the interval uses the same z as the other versions
  if (b_reps>0) {
    npboot=nonparametric_bootstrap(data=dftrial,design=design,ntrt=ntrti,nctrl=nctrli,B=b_reps,
                                   weighted=weighted,landmark=730)
    out=out %>%
      left_join(npboot,by=c("method","ratio","weighted")) %>%
      mutate(lower_npboot=exp(log(result)-qnorm(0.975)*se_npboot),
             upper_npboot=exp(log(result)+qnorm(0.975)*se_npboot))
  }
  out %>%
    mutate(event_before=sum(dftrial$event==1),
           events_trt_2y=sum(dftrial$trt==1 & dftrial$timetotal<=730),
           events_ctrl_2y=sum(dftrial$trt==0 & dftrial$timetotal<=730),
           smdageb=smd(dftrial$ageonset,dftrial$trt)$estimate,
           smdsexb=smd(dftrial$sex,dftrial$trt)$estimate)
}

## ---- run every part ------------------------------------------------------------------------------
for (part in parts){
  eff=part$effect
  # the main study's job seed: one per effect size (fixed order), cell and chunk; chunk 0 = whole grid
  job_seed=seed+1000000*(match(eff,all_effects)-1)+(if (part$chunk==0) 0 else 1000*part$cells+part$chunk)
  tag=if (part$chunk==0) sprintf("%s_all",eff) else sprintf("%s_cell%d_chunk%03d",eff,part$cells,part$chunk)
  out_file=file.path(out_dir,sprintf("results_rr_%s.rds",tag))
  progress_file=file.path(out_dir,"progress",sprintf("progress_rr_%s.txt",tag))
  pop=readRDS(file.path(data_dir,sprintf("population_rr_%s.rds",eff)))
  trt_pop  =pop %>% filter(trt==1) %>% select(id,ageonset,sex,calendar,event,timetotal,trt)
  untrt_pop=pop %>% filter(trt==0) %>% select(id,ageonset,sex,calendar,event,timetotal,trt)
  rm(pop)
  tasks=expand.grid(rep=part$reps,cell=part$cells) %>%
    mutate(ntrt=grid$ntrt[cell],nctrl=grid$nctrl[cell],sim=(cell-1)*n_reps+rep)
  registerDoRNG(job_seed)
  writeLines(sprintf("%s start: effect %s, %d repetitions on %d workers, seed %d",format(Sys.time(),"%H:%M:%S"),eff,nrow(tasks),workers,job_seed),progress_file)
  cat(sprintf("effect %s | cells %s | repetitions %d-%d | seed %d | progress: %s\n",
              eff,paste(part$cells,collapse=","),min(part$reps),max(part$reps),job_seed,progress_file))
  start.time=proc.time()
  results=foreach(t=seq_len(nrow(tasks)),.combine=bind_rows,
                  .packages=c("dplyr","rlang","smd","survival"),
                  .export=c(fun_names,"one_rep","ratio","matching_methods","weighted","maxuse","b_reps")) %dopar% {
    t0=Sys.time()
    out=one_rep(trt_pop,untrt_pop,tasks$ntrt[t],tasks$nctrl[t])
    secs=as.numeric(difftime(Sys.time(),t0,units="secs"))
    cat(sprintf("%s repetition %d done (cell %d, %d x %d) in %.0f s\n",format(Sys.time(),"%H:%M:%S"),
                tasks$sim[t],tasks$cell[t],tasks$ntrt[t],tasks$nctrl[t],secs),file=progress_file,append=TRUE)
    out %>% mutate(effect=eff,sim=tasks$sim[t],rep=tasks$rep[t],cell=tasks$cell[t],chunk=part$chunk,
                   ntrt=tasks$ntrt[t],nctrl=tasks$nctrl[t],secs=secs,b_pilot=b_reps)
  }
  elapsed=proc.time()-start.time
  done_line=sprintf("done: effect %s, %d repetitions in %.1f minutes on %d workers = %.2f core-hours (b_reps %d)",
                    eff,nrow(tasks),elapsed["elapsed"]/60,workers,elapsed["elapsed"]*workers/3600,b_reps)
  cat(done_line,"\n")
  cat(sprintf("%s %s\n",format(Sys.time(),"%H:%M:%S"),done_line),file=progress_file,append=TRUE)
  saveRDS(results,out_file)
  cat("saved:",out_file,"\n")
  invisible(gc())
}
