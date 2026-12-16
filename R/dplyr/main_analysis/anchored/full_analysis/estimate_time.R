## =============================================================================================
## Predict the cost of the full run from a pilot (laptop or HELIOS)
##
## Every row of the pilot has secs_match, secs_analysis (point estimate + jackknife a, b, c),
## secs_boot (weighted bootstrap) and secs_npboot (non-parametric bootstrap); every repetition has
## its total time (secs). The rest of a repetition (sampling, bookkeeping) is counted as overhead and
## added to every version. The bootstrap times grow linearly with B, so they are rescaled from the
## pilot's B to the target B.
##
## Versions predicted (no caps: decision december 2026; capped rows of older pilots are left out):
##   main sweep        : no bootstrap
##   + weighted        : weighted bootstrap only
##   + non-parametric  : non-parametric bootstrap only
##   full              : both bootstraps
##
## Usage: Rscript estimate_time.R <pilot folder> [n_reps=2000] [B=200] [cpus per job=16] [jobs at once=10] [chunk size=50]
##   <pilot folder>: the folder with the job files (results_rr_*.rds), e.g. $REPL_OUT/full_anchored
##   effect sizes missing from the pilot get the average of the ones in it; all four are predicted
## RStudio: args_override=c("<folder>"); source(".../estimate_time.R")
## =============================================================================================
suppressPackageStartupMessages(library(dplyr))
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
if (length(args)<1) stop("usage: estimate_time.R <pilot folder> [n_reps] [B] [cpus per job] [jobs at once] [chunk size]")
num=function(i,default) if (length(args)>=i && args[i]!="") as.numeric(args[i]) else default
folder=args[1]; n_target=num(2,2000); B_target=num(3,200); cpus=num(4,16); at_once=num(5,10); chunk=num(6,50)
n_effects=4; n_cells=9

files=list.files(folder,pattern="^results_rr_.*\\.rds$",full.names=TRUE)
if (length(files)==0) stop("no results_rr_*.rds files in ",folder)
pilot=bind_rows(lapply(files,readRDS))
B_pilot=unique(pilot$b_pilot)
if (length(B_pilot)!=1) stop("the pilot files mix different B: ",paste(B_pilot,collapse=", "))
boot_scale=if (B_pilot>0) B_target/B_pilot else NA_real_
# secs_match is repeated on the rows of the same matched dataset (one per value of weighted): count it once
w1=pilot$weighted[1]
# pilots without the non-parametric bootstrap have no secs_npboot
if (!"secs_npboot" %in% names(pilot)) pilot$secs_npboot=NA_real_
has_np=any(!is.na(pilot$secs_npboot))
per_rep=pilot %>%
  mutate(match=ifelse(weighted==w1,secs_match,0),capped=!is.infinite(maxuse),
         used=rowSums(cbind(match,secs_analysis,secs_boot,secs_npboot),na.rm=TRUE)) %>%
  group_by(effect,ntrt,nctrl,sim) %>%
  summarise(secs=secs[1],
            # overhead: whatever the rows do not account for (capped rows of older pilots included)
            overhead=pmax(secs-sum(used),0),
            m=sum(match[!capped],na.rm=TRUE),a=sum(secs_analysis[!capped],na.rm=TRUE),
            b=sum(secs_boot[!capped],na.rm=TRUE),np=sum(secs_npboot[!capped],na.rm=TRUE),
            .groups="drop") %>%
  mutate(`main sweep`      =overhead+m+a,
         `+ weighted`      =overhead+m+a+b*boot_scale,
         `+ non-parametric`=overhead+m+a+np*boot_scale,
         full              =overhead+m+a+(b+np)*boot_scale)
versions=c("main sweep","+ weighted","+ non-parametric","full")
if (!has_np) versions=setdiff(versions,c("+ non-parametric","full"))
if (B_pilot==0) versions="main sweep"

# mean seconds per repetition, by effect and cell
cell_means=per_rep %>% group_by(effect,ntrt,nctrl) %>% summarise(reps=n(),across(all_of(versions),mean),.groups="drop")
cat(sprintf("pilot: %d repetitions, %d effect size(s) (%s), %d cells, B = %d\n",nrow(per_rep),n_distinct(per_rep$effect),
            paste(unique(per_rep$effect),collapse=", "),n_distinct(paste(per_rep$ntrt,per_rep$nctrl)),B_pilot))
cat("\nmean seconds per repetition (pilot machine), by cell:\n")
print(as.data.frame(cell_means %>% group_by(ntrt,nctrl) %>% summarise(reps=sum(reps),across(all_of(versions),~round(mean(.x))),.groups="drop")))
if (n_distinct(paste(per_rep$ntrt,per_rep$nctrl))<n_cells) cat("NOTE: not all 9 cells in the pilot; missing cells get the average of the others\n")

# prediction: every effect x cell x n_target repetitions; missing combinations get the average
per_cell=cell_means %>% group_by(ntrt,nctrl) %>% summarise(across(all_of(versions),mean),.groups="drop")
core_h=sapply(versions,function(v) mean(per_cell[[v]])*n_cells*n_effects*n_target/3600)
# the longest job: the slowest cell, one chunk of repetitions on the cores of one job
job_h=sapply(versions,function(v) max(per_cell[[v]])*chunk/cpus/3600)
n_jobs=n_effects*n_cells*ceiling(n_target/chunk)
cat(sprintf("\nprediction for %d effects x %d cells x %d repetitions, B = %d (%d array jobs of %d repetitions, %d cores each, %d at once):\n",
            n_effects,n_cells,n_target,B_target,n_jobs,chunk,cpus,at_once))
out=data.frame(version=versions,
               `core-hours`=round(core_h),
               `HELIOS days`=round(core_h/(cpus*at_once)/24,1),
               `laptop days (7 cores)`=round(core_h/7/24,1),
               `longest job (h)`=round(job_h,1),
               check.names=FALSE)
print(out,row.names=FALSE)
cat("\nThe times are those of the pilot machine: a pilot on HELIOS predicts HELIOS, a pilot on the laptop predicts the laptop.\n",
    "Set --time of the array jobs above the longest job, with some margin.\n",sep="")
