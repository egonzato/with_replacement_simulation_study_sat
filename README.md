# with_replacement_simulation_study_sat

when few patients are available in the historical control pool some treated participants may not find a match. throwing away patients translates to throwing away important information and possibly making the wrong decision in terms of testing. can we fix this problem if performing matching with replacement?

# status: frozen until 2027 (december 2026)

the project is paused while the main study runs; everything below is ready to run.

- **code**: ready and tested (laptop-sized tests on fake data, R/base == R/dplyr everywhere): matching with replacement synced with the main study's PSM (MatchIt defaults, `simulation_study_sat` 7869d3a); five variance methods (a, b, c, weighted bootstrap, non-parametric bootstrap), explained in [`docs/variance_estimator.md`](docs/variance_estimator.md); `full_analysis` folders for both timelines; report handles both timelines and all five SE versions
- **pilot on HELIOS** (R/base, effect 0.5, 16 repetitions per cell, B = 50, no errors), predicted cost of the full run (4 effects x 9 cells x 2000 repetitions, B = 200, 25 cores per job, 10 jobs at once):

| version | unanchored (core-hours) | anchored (core-hours) |
|---|---|---|
| main sweep | 1,096 | 1,450 |
| + weighted bootstrap | 2,762 | 3,167 |
| + non-parametric bootstrap | 6,492 | 6,928 |
| full (both bootstraps) | 8,158 | 8,645 |

  full run, both timelines: about 16,800 core-hours, about 3 days of computing at 250 cores (about a week with queueing); longest job about 0.4 h, so `--time=02:00:00`. decision: both bootstraps on all scenarios (affordable, no subset needed).
- **the main sweeps already run (R = 2000) are superseded**: they used the old PSM (logit scale); the full run produces the main-sweep results again with the current code

## on restart
1. pull this repository and the main study on the laptop and on HELIOS; check that the main study's `psm_matching()` has not changed since 7869d3a (otherwise port the change to both R/dplyr and R/base here, as in the to-do "sync `psm_matching()`")
2. full run on HELIOS, both timelines (commands under "running the analysis": full run), then `combine.R` for each timeline
3. report: `report_analysis="full"; report_version="base"`, with `report_timeline="unanchored"` and `"anchored"`; with the main study's R = 2000 results in place (`include_main_study`)
4. open items: shuffling (`order` argument in `psm_matching()`, first in the main study; design), explain the negative bias in the unanchored setting, warnings gap with and without replacement, version c (keep as diagnostic or drop), paper

# done

- dgm is based on previous simulation study, see `simulation_study_sat`
- adapted matching functions to allow for `replacement=TRUE`
- add weights
    - number of controls in cluster should sum to one (`cweight`)
    - number of times a unique control is used should sum to one (`iweight`)

# decisions

- focus on survival only, dgm unchanged from `simulation_study_sat`
- estimand: marginal risk ratio at 2 years in the treated (ATT), same as the main study
- point estimator: cox model `trt + calendar` + standardisation over treated (`risk_ratio()`), same as the main study
    - calendar must stay in the outcome model: treated (onset >= 2021-05-31) and controls (2005-2021) do not overlap in calendar time, so matching cannot balance it
- variance: infinitesimal jackknife (per-row contributions to the log rr) combined with the Miglioretti & Heagerty decomposition `V1 + V2 - V3` (matched set, patient, row)
- standard bootstrap is not valid with replacement (Abadie & Imbens 2008), kept at most as a reference (superseded below: included as a comparator)

## supervisor meeting (december 2026)
- estimand: fine as is
- main question, given Austin & Cafri (2020): is variance estimation with replacement always "off", and is that why matching with replacement is rarely used?
- variance estimation, all compared on the same samples:
    - non-parametric bootstrap (resample, re-match with replacement, refit), as in the main study: the default in practice, included as a comparator although theory says it can be off with replacement (Abadie & Imbens 2008)
    - weighted bootstrap (matching held fixed)
    - versions a, b and c of the Miglioretti & Heagerty estimator
- shuffling of the order of trial participants: included, with a few hundred runs rather than thousands (to clarify: shuffles per dataset or simulation replicates)
- compare with the results of the main study (without replacement)
- no cap on control re-use (`maxuse`): dropped from the analysis (the code stays, with `maxuse = Inf` as default)
- agreed that this is enough for a paper, a natural follow-up of the main study

# novelty compared to Austin & Cafri (2020)

- estimand: standardised risk ratio at 2 years instead of the log hazard ratio
- single-arm trial setting: small treated sample, small control pool, few matched sets (< 50), no calendar overlap
- direct comparison with matching without replacement (bias due to dropped treated patients)
- variance: infinitesimal jackknife + two-way clustering for an estimator without closed-form variance
- matching variants: 1:k, all eligible controls, weights
- time alignment: anchored and unanchored timelines (main sweep run for both)
- first findings (main sweep, R = 2000): replacement roughly halves the bias when the eligibility criteria leave few comparable controls (unanchored, duration filter) and adds variance without reducing bias when matching without replacement already keeps most treated (anchored); at this sample size the Austin & Cafri estimator (version b) is about unbiased (median se/sd 0.99), not conservative as in their larger samples

# repository layout

same as `simulation_study_sat`: development happens in `R/dplyr`; everything is duplicated into a faster base-R version in `R/base` (as in the main study, with `base_helpers.R`), checked to give identical matched datasets. only the three matching functions differ between the two folders; any change in `R/dplyr` must be copied to `R/base`, and the matched datasets compared again.

# running the analysis (laptop and HELIOS)

two folders in `main_analysis/unanchored` and in `main_analysis/anchored`, the same in `R/dplyr` and `R/base` (base is faster for matching, about 2.7x for the non-parametric bootstrap; results identical):
- `full_analysis`: main sweep + weighted and non-parametric bootstrap on every analysis (same B for both; no caps since december 2026)
- `main_sweep`: no caps, no bootstrap (what is left if the side study turns out too expensive)

each has `run.R` (laptop and Slurm), `run.slurm` (HELIOS), `combine.R` (job files into one file per effect size) and `estimate_time.R` (prediction from a pilot). without replacement is not rerun: it comes from the main study, on the same samples (same seeds, chunks of 50).

environment variables (laptop: `~/.Renviron`; HELIOS: set in `run.slurm`):
- `REPL_CODE`: the `R/dplyr` or `R/base` folder of this repository (not `SIM_CODE`, which points to the main study)
- `SIM_PROJECT`: the project folder with `Data/paper` (populations, as in the main study)
- `REPL_OUT`: where the results go (a subfolder per analysis: `full`, `main_sweep`, `full_anchored`, `main_sweep_anchored`, each with `_base` for R/base)

laptop pilot, in RStudio (2 repetitions per cell, B = 20, effect 0.5, whole grid):
```r
args_override=c("2","20","","0.5")
source(file.path(Sys.getenv("REPL_CODE"),"main_analysis/unanchored/full_analysis/run.R"))
args_override=c(file.path(Sys.getenv("REPL_OUT"),"full_base"))   # or "full" for R/dplyr
source(file.path(Sys.getenv("REPL_CODE"),"main_analysis/unanchored/full_analysis/estimate_time.R"))
```

report: `main_analysis/unanchored/reporting/report.qmd`, adapted from the main study's report (Morris et al. measures with MCSE). Choose the analysis (`main_sweep` or `full`), the code version (`base` or `dplyr`) and a run label in the settings chunk, or in the console before running the chunks:
```r
report_timeline="unanchored"; report_analysis="full"; report_version="base"; report_run="pilot"
```
it reads the combined files, or the job files directly (pilot), and adds the main study's results without replacement when they are found (`include_main_study`). SE-based measures (model SE, SE ratio, coverage, rejection, share without SE) are given per SE version (a, b, c, weighted bootstrap, non-parametric bootstrap). figures and tables go to `REPL_OUT/report/<analysis>/<run>/`.

HELIOS: the commands (test, pilot, full) are in the header of `run.slurm`. HELIOS takes at most about 1000 jobs per array, so the full run (1440 jobs) goes in one array per effect, chained so that at most 10 jobs run at once:
```bash
cd /home/P095206/sim_project
S=/home/P095206/with_replacement_simulation_study_sat/R/base/main_analysis/unanchored/main_sweep/run.slurm   # anchored: .../anchored/main_sweep/run.slurm
OPT="--array=1-360%10 --cpus-per-task=25 --mem=25G --time=01:00:00"
j1=$(sbatch --parsable $OPT --export=ALL,N_REPS=2000,CHUNK_SIZE=50,EFFECTS=1 $S)
j2=$(sbatch --parsable $OPT --dependency=afterany:$j1 --export=ALL,N_REPS=2000,CHUNK_SIZE=50,EFFECTS=0.5 $S)
j3=$(sbatch --parsable $OPT --dependency=afterany:$j2 --export=ALL,N_REPS=2000,CHUNK_SIZE=50,EFFECTS=0.75 $S)
j4=$(sbatch --parsable $OPT --dependency=afterany:$j3 --export=ALL,N_REPS=2000,CHUNK_SIZE=50,EFFECTS=0.25 $S)
```

full run (both timelines, B = 200, R/base): 8 arrays of 360 jobs, chained so that at most 10 jobs run at once:
```bash
cd /home/P095206/sim_project && mkdir -p logs
R=/home/P095206/with_replacement_simulation_study_sat/R/base/main_analysis
OPT="--array=1-360%10 --cpus-per-task=25 --mem=25G --time=02:00:00"
prev=""
for T in unanchored anchored; do
  for E in 1 0.5 0.75 0.25; do
    j=$(sbatch --parsable $OPT ${prev:+--dependency=afterany:$prev} --export=ALL,N_REPS=2000,B_REPS=200,CHUNK_SIZE=50,EFFECTS=$E $R/$T/full_analysis/run.slurm)
    echo "$T $E: $j"; prev=$j
  done
done
```
then combine (the command is in the header of each `run.slurm`).

anchored: `main_analysis/anchored/main_sweep` is the same main sweep on the anchored populations (`without duration/time_to_event`, follow-up `timetotal`, no alignment), with the main study's anchored seeds; results in `REPL_OUT/main_sweep_anchored[_base]`; report with `report_timeline="anchored"`. a test task here (30 x 100, B = 10) took about 6 minutes for the full analysis and 1.5 minutes for the main sweep, mostly the jackknife (version c refits).

# methods at a glance

the maths of the variance estimator (versions a, b, c and the weighted bootstrap) is in [`docs/variance_estimator.md`](docs/variance_estimator.md).

| component | status |
|---|---|
| matching without replacement, ratio 1-3 (all methods) | done (main study code) |
| matching with replacement, ratio 1-3 (greedy methods) | done |
| matching with replacement, 1 to all available (`ratio = Inf`, caliper methods: exact, psm_p 0.1 / 0.05) | done |
| cap on control re-use (`maxuse`) | implemented, not used (decision december 2026) |
| cox model with and without `cweight` (same matched data) | done |
| ridge cox fallback (decided once on full data, used in all refits) | done |
| variance a: infinitesimal jackknife, `V1 + V2 - V3` | done |
| variance b: degrees-of-freedom correction `K/(K-1)` | done |
| variance c: delete-one-group jackknife | done |
| run scripts (`main_sweep`, `full_analysis`) and report (`reporting/report.qmd`) | done |
| t-distribution for ci | to decide |
| comparators: V1 only, naive model-based, bootstrap without replacement | to do |
| weighted bootstrap with replacement (matching held fixed) | done; in `full_analysis`; targets V2 only, see `docs/variance_estimator.md` |
| non-parametric bootstrap with replacement (resample, re-match, refit) | done; in `full_analysis`; pilot pending |
| base-R version (`R/base`) | done; identical matched datasets to `R/dplyr`, matching about 4x faster |
| main sweep, R = 2000 | done, unanchored and anchored |
| full run (bootstraps, shuffling) | not started |

# to do

## 0. carried over
- [x] write shuffling function (`functions/matching/shuffling.R`, `R/dplyr` only so far): greedy matching without replacement depends on the order of trial participants; shuffle the order and see how results change. matching with replacement and no cap is order-free (each treated picks its nearest control whatever the others did, apart from ties), which is one more argument for it; a cap brings the order dependence back
- [x] discuss shuffling with the supervisor: included, a few hundred runs
- first check (20 treated / 50 controls, 1:1, S = 10): psm gives the same log rr for every shuffle, because `psm_matching()` sorts the treated by descending ps before matching; exact greedy gives two values 0.01 apart (order only matters when treated compete for the same control)
- [ ] `order` argument in `psm_matching()` (`"largest"` = current default, `"data"`, `"random"`, as MatchIt's `m.order`), passed through `matching_call()`; check that the default gives identical matched datasets; copy to `R/base`
- [ ] shuffling: also return the number of treated matched and the number of distinct matched datasets; copy to `R/base`; add to the run scripts and the report

## 1. reproducibility (also in `simulation_study_sat`)
- [x] same samples as the main study: same grid, `n_reps`, task order and `registerDoRNG(181299)`, `trial_sampler` first draw in each task
- [x] HPC scripts (`full_analysis`, `main_sweep`) use the main study's HPC seeds (`hpc/run_branch.R`, unanchored survival): same seed per effect, cell and chunk; samples are the same with chunks of 50 (checked on one task)
- [x] check that samples match the main study (one task: same seed gives the same treated events, another seed does not)

## 2. bias check
- [x] run with vs without replacement on the same samples (without from the main study's results, in the report)
- [x] compare against the true rr in all treated
- [x] report bias, rmse, number of treated retained
- [x] reuse point estimates and bootstrap ses of the main study (report, `include_main_study`)
- [ ] repeat with the main study at R = 2000 (the current files are 100-repetition pilots); main study runs over christmas (up to a month, because of the bootstrap)
- [ ] explain the negative bias in the unanchored setting (with and without replacement, median bias negative too, so not skewness; absent anchored). first check: are the dropped treated patients systematically different (duration, calendar time)?
- [ ] warnings up to 10% at rr 0.25 with replacement, 0 without: real difference or recorded differently in the main study?
- [x] sync matching functions with the main study (`simulation_study_sat` 8705a28, `R/dplyr`): exact and psm taken over (logit ps for glm, descending-ps order, optimal branches), weights block kept from this repo; duration matching kept from this repo (main study's with-replacement branch is broken); without replacement the matched datasets are identical to the main study's
- [x] sync `psm_matching()` with the main study (`simulation_study_sat` 7869d3a, MatchIt defaults): distance on the propensity score itself (was its logit), caliper in SD of the propensity score, Mahalanobis with the pooled within-group covariance; R/dplyr and R/base. checks: without replacement identical matched datasets to the main study's new code (144 of 144, dplyr and base); with replacement base == dplyr (176 of 176, weights included); one use per control == without replacement (48 of 48); one full-analysis task runs, base == dplyr
- [ ] consequence: the main sweeps (unanchored and anchored, R = 2000) used the old PSM (logit scale), so their PSM rows no longer match the current code or the main study's new run; rerun the main sweeps (or run them as part of the full run) before comparing; exact matching is unchanged

## 3. weights
- [x] run the cox model both with and without `cweight` on the same matched data (`weighted = c(TRUE, FALSE)`), decide from results
- note: the two coincide when all `cweight` are 1 (ratio 1, complete sets); they differ most with `ratio = Inf`

## 4. variance estimator
- [x] infinitesimal jackknife function (`inf_jack`): perturb each row weight, refit cox, recompute log rr with `risk_ratio()`
- [x] check contributions on coefficients against weighted dfbeta (= coxph robust variance)
- [x] perturbed weights also in the averaging over treated in `risk_ratio()`
- [x] combine `V1 + V2 - V3`
- [x] try on a single real dataset (rr 0.36, se a/b/c 0.41/0.42/0.45)
- [x] ridge fallback (`analyse_call_replacement`)

## 4b. small-sample corrections (motivated by Williamson, Cro & Morris, ISCB 2026)
each correction is applied to V1, V2 and V3 separately, before combining; each total is compared with the empirical sd
- [x] version a: uncorrected (infinitesimal jackknife)
- [x] version b: degrees of freedom, Vk * Kk/(Kk-1), Kk = number of clusters at level k
- [x] version c: delete-one-cluster jackknife at each level (`theta_minus`), approximates the leverage-based corrections (1/(1-h_i)) of Williamson et al.
- [x] negative totals: flagged (`negative_*`), se set to NA
- [x] report how often negative totals happen: versions a and b 0% anchored, 0.55% unanchored; a and b cannot be negative anchored (copies of a control are identical rows), see `docs/variance_estimator.md`
- [ ] decide fallback for negative totals (e.g. V1)
- [ ] version c: unstable (median se/sd 1.19 anchored, 2.84 unanchored; Inf at 20/50, caliper 0.05, 1:1, leverage near 1); keep as a diagnostic or drop
- [ ] optional: K/(K-p) and CR1 versions, computable afterwards from the stored V1-V3, K1-K3 (deferred)
- [ ] t-distribution vs normal for ci and p-values (df: number of matched sets - 1?, to be decided)

## 5. bridge with the main study
- [ ] apply the infinitesimal jackknife also without replacement (reduces to V1) and compare with bootstrap
- [ ] extra comparators with replacement: V1 only, naive model-based variance

## 5a. non-parametric bootstrap with replacement (comparator, agreed with the supervisor)
- [x] function (`nonparametric_bootstrap.R`, with `point_replacement()`): resample treated and controls as in the main study (`bootstrap_sampler`, new ids), re-match with replacement, refit (same cox model and ridge fallback, decided per bootstrap sample), se = sd of the B log rr; one bootstrap sample per b shared by every method and ratio, as in the main study; failed matching or fits and infinite estimates count as failed (`npboot_failed`)
- [x] checks: point estimate equals the main analysis' log rr; identical to an independent loop with the same seed; dplyr and base give identical results
- [x] in `full_analysis/run.R` (same B as the weighted bootstrap; columns `se_npboot`, `npboot_failed`, `lower_npboot`, `upper_npboot`, `secs_npboot`), `estimate_time.R` (versions: main sweep, + weighted, + non-parametric, full) and the report (SE version "non-parametric bootstrap"); copied to `R/base`
- first timing (laptop-sized container, fake data, smallest cell 20/50 only, so indicative): the non-parametric bootstrap is dominated by the re-matching; base-R about 2.7x faster than dplyr for it
- [x] pilot on HELIOS to estimate the cost before the full run (december 2026, see "status")
- [x] anchored `full_analysis` folder (`main_analysis/anchored/full_analysis`, R/dplyr and R/base): same as the unanchored one, with the anchored populations (`without duration`, `timetotal`) and `events_ctrl_2y`; output `$REPL_OUT/full_anchored[_base]`, job name `repl_fanch[_base]`; tested on one task (base == dplyr) and with the report (`report_timeline="anchored"; report_analysis="full"`)

## 5b. weighted bootstrap with replacement (comparator, agreed with the supervisor)
why: the naive bootstrap (resample, re-match) is invalid with replacement (Abadie & Imbens 2008); the weighted bootstrap keeps the matching fixed and only perturbs patients' weights (Otsu & Rai 2017, JASA; bias correction caveat in Walsh, Jentsch & Hossain 2021). it is the resampling counterpart of the infinitesimal jackknife; it answers the supervisor's question on bootstrap with weights.
- [x] function (`weighted_bootstrap`): B refits; one random weight per patient (`rexp(1)`, mean 1, variance 1) on all of that patient's rows, times `cweight` when weighted; refit cox and recompute log rr with `risk_ratio()` (perturbed weights also in the averaging over treated); se = sd of the B log rr
- [x] `tryCatch` per refit: failed fits stored as NA and counted
- [x] same model as the main analysis (ridge formula if the main fit fell back to ridge)
- [ ] optional: matched-set level too, weight = patient weight x set weight (Owen's pigeonhole bootstrap, mildly conservative). now more relevant: with one weight per patient the bootstrap targets V2 only, missing the within-set term V1 - V3 (usually negative), so it tends to be conservative; decide before running it at scale
- [ ] choose B (200 as the main study's bootstrap; monte carlo error of the se about se/sqrt(2B), 5%) and whether to run it on all scenarios: decide from the pilot
- [x] in `analyse_call_replacement` (`B = 0` skips it); columns `B`, `se_boot`, `boot_failed`, `lower_boot`, `upper_boot`; copied to `R/base`
- [x] checks: clean session, stale globals, one draw per patient, error without `patientid`, ridge formula, no RNG reset
- first checks on synthetic data (8 matched datasets, B=200): bootstrap se between version a (9-15% lower) and version c (4-12% higher); se almost unchanged with or without `cweight`, the point estimate moves (log rr by 0.05 at ratio 2-3, 0.10 at ratio Inf)

## 5c. notes for the supervisor
- `cweight` is the usual matching weight (as in MatchIt): it defines the estimand (ATT) and changes the point estimate, not the bootstrap's validity; re-matching is what breaks the bootstrap
- `iweight` is not an analysis weight: it makes each unique control count once, undoing the balance that re-use provides; re-use is handled in the variance (patient-level clustering V2, one bootstrap weight per patient); keep `1/iweight` as the number of uses
- propensity score uncertainty: ignored, as in Austin & Cafri (variance conditional on the estimated score and matched sets); the simulation's coverage shows whether it matters (exact matching, without a score, as a control); Abadie & Imbens (2016) for the analytic correction in simpler estimators

## 6. matching variants
- [x] 1 to all available controls (`ratio = Inf`): caliper methods only
    - no-caliper psm: all controls with longer duration are eligible (same as duration matching)
    - duration matching: reference for confounding bias only, and too slow (refits grow with the square of the rows)
    - psm_m: same matched data as psm_p (caliper on logit ps, distance only sets the order)
- [x] fix control selection in `duration_matching` with replacement (random draw)
- duration matching is not run with replacement (for now): it is only the reference for confounding bias, and has no cap
- cap on control re-use (`maxuse`): implemented and checked, not used in the analysis (decision december 2026)

### 6b. cap on control re-use (`maxuse`)
definition: `maxuse` is a share of all treated patients (trial participants), turned once into a whole number of uses, `floor(maxuse * ntrt)`; a control can be picked while its uses are below that number. the cap cannot be defined on the matched sets actually formed, since how many treated go unmatched is only known after the loop. `maxuse = Inf` means no cap.
reported per control: `usage` = uses / matched sets actually formed (describes the analysed data; can be above `maxuse` when treated go unmatched); the plain number of uses is `1 / iweight`.
- [x] `psm_matching`: use counter per control, filter `uses < maxuses`, add one after each pick
- [x] `exact_matching`: same; the cap filter sits inside the caliper-widening loop (no widening with the settings in `matching_call`)
- [x] same ordering of treated as the main study (descending ps), so the hardest to match pick first
- [x] check: `maxuse = Inf` identical to the previous version with replacement (psm 128 of 128, exact 48 of 48 matched datasets, weights included)
- [x] check: one use per control (`maxuse = 1/ntrt`) identical to without replacement at ratio 1 (psm 48 of 48, exact 16 of 16)
- [x] check: cap never exceeded, also when `maxuse * ntrt` is not whole (30 treated, 0.25: at most 7 uses), psm and exact
- [x] pass `maxuse` through `matching_call`, `run_matching_methods`, `run_all_matching`; results columns `maxuse`, `max_uses`, `max_usage` (share of matched sets formed), `prop_reused` (share of unique controls used more than once)
- [x] decision: no caps in the analysis (`full_analysis` still runs 0.5, 0.25, 0.1; to be removed or set to `Inf` when the bootstraps are added)

## 7. simulation and evaluation
- [x] run scripts for the laptop and HELIOS: `main_analysis/unanchored/full_analysis` (main sweep + caps + bootstrap) and `main_analysis/unanchored/main_sweep`, in `R/dplyr` and `R/base`; `estimate_time.R` predicts the cost of every version from a pilot
- [x] pilot on HELIOS (`full_analysis`, effect 0.5): main sweep ~1150 core-hours, + caps ~4250, + bootstrap ~2800, full ~10600 (unanchored only; superseded)
- [x] pilot on HELIOS, december 2026 (R/base, both timelines, both bootstraps, no caps): full run ~8,200 core-hours unanchored, ~8,600 anchored (table under "status")
- [x] main sweep, unanchored, R = 2000 (HELIOS, 1440 jobs, no errors)
- [x] main sweep, anchored, R = 2000 (`main_analysis/anchored/main_sweep`)
- [ ] main study without replacement at R = 2000, both timelines (over christmas; the files found so far have 100 repetitions)
- [x] caps: dropped
- [x] bootstraps (weighted and non-parametric): all scenarios (affordable, from the pilot)
- [x] shuffling runs in this study (decision december 2026): with replacement and no cap the matching does not depend on the order (apart from ties), so it is applied to matching without replacement on the same samples, to show the order dependence that replacement removes (with replacement as a check: one value per dataset)
- [ ] shuffling design: methods and ratios, number of shuffles per dataset, number of replicates (a few hundred)
- [x] report (`reporting/report.qmd`): measures per variant (weighted, unweighted, without replacement from the main study), ratio (incl. 1:all), cap and SE version; tested on a small fake pilot
- [ ] full run, both timelines (after the freeze; commands under "running the analysis")
- [x] performance measures in the report: bias, rmse, se/sd ratio, coverage, type I error, treated retained, proportion of re-used controls, controls used (rows and unique)
- [ ] optional comparators: full matching, iptw (ATT)

## 8. paper
- [ ] framing: sensitivity analysis next to strict matching (the "dialogue" paper)
- [ ] motivating example: CLN2 (6 of 23 treated unmatched)
- [ ] literature: Li, Schaubel & He (2014), Wang et al. (2024), Bodory et al. (2020), Austin & Cafri (2020)
- [ ] methods note: with `ratio = Inf` the methods differ only in how eligibility is defined
- [ ] second paper: cite the main study for the dgm and methods; new parts are replacement, the variance estimator and the anchored/unanchored contrast
- [ ] message: replacement is an alternative when the eligibility criteria leave few comparable controls; the number of confounders stays low (matching on more variables is not feasible with these sample sizes), so more covariates is a discussion point only (Abadie & Imbens 2006)
