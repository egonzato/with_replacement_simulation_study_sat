#!/bin/bash
## =============================================================================================
## Slurm job array for run.R on HELIOS (matching with replacement, FULL ANALYSIS, ANCHORED)
## Same container and R library as the main study (Bioconductor 3.20, R 4.4.2)
##
## Settings come from the sbatch command, so this file never needs editing.
## Submit from the project folder, so the logs go to /home/P095206/sim_project/logs:
##   cd /home/P095206/sim_project && mkdir -p logs
##
##   test  (2 repetitions, B = 10, one effect: 9 jobs; the defaults below):
##     sbatch --array=1-9 --export=ALL,N_REPS=2,B_REPS=10,CHUNK_SIZE=2,EFFECTS=0.5 \
##       /home/P095206/with_replacement_simulation_study_sat/R/base/main_analysis/anchored/full_analysis/run.slurm
##   pilot (R = 16, B = 50, all four effects, one job per cell: 4 x 9 = 36 jobs of 16 repetitions on 16 cores):
##     sbatch --array=1-36%10 --cpus-per-task=16 --mem=16G --time=06:00:00 \
##       --export=ALL,N_REPS=16,B_REPS=50,CHUNK_SIZE=16 \
##       /home/P095206/with_replacement_simulation_study_sat/R/base/main_analysis/anchored/full_analysis/run.slurm
##     then: Rscript .../estimate_time.R /home/P095206/sim_project/replacement/full_anchored_base 2000 200 16 10 50
##   full  (R = 2000, B = 200, chunks of 50 as the main study, so the samples are the same:
##          4 x 9 x 40 = 1440 jobs): --array=1-1440%10, N_REPS=2000, B_REPS=200, CHUNK_SIZE=50,
##          --time from estimate_time.R
##          HELIOS takes at most ~1000 jobs per array: submit one array per effect (--array=1-360%10, EFFECTS=1, then
##          0.5, 0.75, 0.25), chained with --dependency=afterany:<previous job id>, as in README.md
##
##   number of jobs (--array) = n_effects x 9 cells x ceiling(N_REPS / CHUNK_SIZE); %10 = at most 10 at once
##   EFFECTS: empty = all four (1, 0.5, 0.75, 0.25); a subset with colons, e.g. EFFECTS=1:0.5
##   NOTE: the pilot (chunk 16) does not reproduce the main study's samples; only chunks of 50 do
##
## Follow:   squeue --me      progress: /home/P095206/sim_project/replacement/full_anchored_base/progress/
## Usage:    sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS      seff <jobid>_<task>
## Combine / estimate (seconds; fine on the login node):
##   R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2 REPL_OUT=/home/P095206/sim_project/replacement \
##     apptainer exec --bind /appdata/users/P095206 /trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif \
##     Rscript /home/P095206/with_replacement_simulation_study_sat/R/base/main_analysis/anchored/full_analysis/combine.R <N_REPS> "" /home/P095206/sim_project/replacement/full_anchored_base
## =============================================================================================
## defaults: the quick test; the sbatch command line overrides them
#SBATCH --job-name=repl_fanch_base
#SBATCH --partition=defq
#SBATCH --array=1-9
#SBATCH --cpus-per-task=4
## billing is the larger of CPU and memory: keep memory at or below ~2.9 GB per core
#SBATCH --mem=8G
#SBATCH --time=01:00:00
## relative to the folder you submit from (create it first: mkdir -p logs)
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

## ---- run settings: from sbatch --export=ALL,NAME=value,..., otherwise these defaults ----------
N_REPS=${N_REPS:-2}
B_REPS=${B_REPS:-10}
CHUNK_SIZE=${CHUNK_SIZE:-$N_REPS}
## unset: 0.5 (the quick test); set but empty (EFFECTS=): all four
EFFECTS=${EFFECTS-0.5}

## ---- environment ------------------------------------------------------------------------------
export REPL_CODE=/home/P095206/with_replacement_simulation_study_sat/R/base
export SIM_PROJECT=/home/P095206/sim_project
export REPL_OUT=/home/P095206/sim_project/replacement
export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2

module load apptainer
CONTAINER=/trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif
BINDPATHS="/appdata/users/P095206,/home/P095206,/trinity/shared/apps/ood_rstudio/Renviron:/usr/local/lib/R/etc/Renviron.site"

apptainer exec --bind "$BINDPATHS" "$CONTAINER" \
  Rscript "$REPL_CODE/main_analysis/anchored/full_analysis/run.R" "$N_REPS" "$B_REPS" "$CHUNK_SIZE" "$EFFECTS"
