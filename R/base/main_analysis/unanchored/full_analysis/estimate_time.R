## =============================================================================================
## Predict the cost of the full run from a pilot (laptop or HELIOS)
##
## Every row of the pilot has secs_match, secs_analysis (point estimate + jackknife a, b, c) and
## secs_boot (weighted bootstrap); every repetition has its total time (secs). The rest of a
## repetition (sampling, bookkeeping) is counted as overhead and added to every version.
## The bootstrap time grows linearly with B, so it is rescaled from the pilot's B to the target B.
##
## Versions predicted (so that we can drop the caps or the bootstrap if they are too expensive):
##   main sweep        : no cap, no bootstrap
##   + caps            : all caps, no bootstrap
##   + bootstrap       : no cap, bootstrap
##   full              : all caps, bootstrap
##
## Usage: Rscript estimate_time.R <pilot folder> [n_reps=2000] [B=200] [cpus per job=16] [jobs at once=10] [chunk size=50]
##   <pilot folder>: the folder with the job files (results_rr_*.rds), e.g. $REPL_OUT/full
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
per_rep=pilot %>%
  mutate(match=ifelse(weighted==w1,secs_match,0),capped=!is.infinite(maxuse)) %>%
  group_by(effect,ntrt,nctrl,sim) %>%
  summarise(secs=secs[1],
            m0=sum(match[!capped],na.rm=TRUE),a0=sum(secs_analysis[!capped],na.rm=TRUE),b0=sum(secs_boot[!capped],na.rm=TRUE),
            m1=sum(match[capped],na.rm=TRUE),  a1=sum(secs_analysis[capped],na.rm=TRUE),  b1=sum(secs_boot[capped],na.rm=TRUE),
            .groups="drop") %>%
  mutate(overhead=pmax(secs-(m0+a0+b0+m1+a1+b1),0),
         `main sweep` =overhead+m0+a0,
         `+ caps`     =overhead+m0+a0+m1+a1,
         `+ bootstrap`=overhead+m0+a0+b0*boot_scale,
         full         =overhead+m0+a0+m1+a1+(b0+b1)*boot_scale)
versions=c("main sweep","+ caps","+ bootstrap","full")
if (!any(!is.infinite(pilot$maxuse))) versions=setdiff(versions,c("+ caps","full"))
if (B_pilot==0) versions=setdiff(versions,c("+ bootstrap","full"))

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
