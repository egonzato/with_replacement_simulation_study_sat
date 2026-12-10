# with_replacement_simulation_study_sat

when few patients are available in the historical control pool some treated participants may not find a match. throwing away patients translates to throwing away important information and possibly making the wrong decision in terms of testing. can we fix this problem if performing matching with replacement?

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
- standard bootstrap is not valid with replacement (Abadie & Imbens 2008), kept at most as a reference

# novelty compared to Austin & Cafri (2020)

- estimand: standardised risk ratio at 2 years instead of the log hazard ratio
- single-arm trial setting: small treated sample, small control pool, few matched sets (< 50), no calendar overlap
- direct comparison with matching without replacement (bias due to dropped treated patients)
- variance: infinitesimal jackknife + two-way clustering for an estimator without closed-form variance
- matching variants: 1:k, all eligible controls, cap on control re-use, weights
- time alignment (unanchored case), if included

# repository layout

same as `simulation_study_sat`: development happens in `R/dplyr`; everything is duplicated into a faster base-R version in `R/base` (as in the main study, with `base_helpers.R`), checked to give identical matched datasets. only the three matching functions differ between the two folders; any change in `R/dplyr` must be copied to `R/base`, and the matched datasets compared again.

# methods at a glance

| component | status |
|---|---|
| matching without replacement, ratio 1-3 (all methods) | done (main study code) |
| matching with replacement, ratio 1-3 (greedy methods) | done |
| matching with replacement, 1 to all available (`ratio = Inf`, caliper methods: exact, psm_p 0.1 / 0.05) | done |
| cap on control re-use (`maxuse`) | implemented (exact, psm, wrappers); not in the analysis script yet |
| cox model with and without `cweight` (same matched data) | done |
| ridge cox fallback (decided once on full data, used in all refits) | done |
| variance a: infinitesimal jackknife, `V1 + V2 - V3` | done |
| variance b: degrees-of-freedom correction `K/(K-1)` | done |
| variance c: delete-one-group jackknife | done |
| analysis script `analysis_replacement_rr_0.5.qmd` | done, tested on synthetic data |
| t-distribution for ci | to decide |
| comparators: V1 only, naive model-based, bootstrap without replacement | to do |
| weighted bootstrap with replacement (matching held fixed) | to do (Elia drafting); may be dropped later |
| base-R version (`R/base`) | done; identical matched datasets to `R/dplyr`, matching about 4x faster |
| full run | not started |

# to do

## 0. carried over
- [ ] write shuffling function (both for RR and HR)

## 1. reproducibility (also in `simulation_study_sat`)
- [x] same samples as the main study: same grid, `n_reps`, task order and `registerDoRNG(181299)`, `trial_sampler` first draw in each task
- [ ] check on a few tasks that sampled ids match the main study
- [ ] alternatively, save sampled ids from the main runs

## 2. bias check
- [ ] run with vs without replacement on the same samples
- [ ] compare against the true rr in all treated
- [ ] report bias, rmse, number of treated retained
- [ ] reuse point estimates and bootstrap ses of the main study (only if produced with the current code version)
- [x] sync matching functions with the main study (`simulation_study_sat` 8705a28, `R/dplyr`): exact and psm taken over (logit ps for glm, descending-ps order, optimal branches), weights block kept from this repo; duration matching kept from this repo (main study's with-replacement branch is broken); without replacement the matched datasets are identical to the main study's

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
- [ ] decide fallback for negative totals (e.g. V1), report how often it happens
- [ ] t-distribution vs normal for ci and p-values (df: number of matched sets - 1?, to be decided)

## 5. bridge with the main study
- [ ] apply the infinitesimal jackknife also without replacement (reduces to V1) and compare with bootstrap
- [ ] extra comparators with replacement: V1 only, naive model-based variance

## 5b. weighted bootstrap with replacement (comparator, may be dropped later)
why: the naive bootstrap (resample, re-match) is invalid with replacement (Abadie & Imbens 2008); the weighted bootstrap keeps the matching fixed and only perturbs patients' weights (Otsu & Rai 2017, JASA; bias correction caveat in Walsh, Jentsch & Hossain 2021). it is the resampling counterpart of the infinitesimal jackknife; it answers the supervisor's question on bootstrap with weights.
- [ ] function: B refits; one random weight per patient (`rexp(1)`, mean 1, variance 1) on all of that patient's rows, times `cweight` when weighted; refit cox and recompute log rr with `risk_ratio()` (perturbed weights also in the averaging over treated); se = sd of the B log rr
- [ ] `tryCatch` per refit: failed fits stored as NA and counted
- [ ] same model as the main analysis (ridge formula if the main fit fell back to ridge)
- [ ] optional: matched-set level too, weight = patient weight x set weight (Owen's pigeonhole bootstrap, mildly conservative)
- [ ] choose B (>= 500: monte carlo error of the se about se/sqrt(2B), ~3%) and whether to run it on all scenarios or a subset (B refits per dataset, the most expensive part)
- [ ] add to `analyse_call_replacement` / results columns (`se_boot`, `boot_failed`), copy to `R/base`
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
- [ ] cap on control re-use (`maxuse`), see below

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
- [ ] decide whether and which cap values go into the analysis (e.g. 0.5, 0.25, 0.1); each value adds a full set of analyses (about 4x the run time with three values plus no cap)
- [ ] if added: optional speed-up, when a cap does not bind (most-used control without cap within the cap) the matched data are identical to no cap, so the analysis could be copied instead of rerun
- [ ] paper: define `maxuse` relative to trial participants, report usage relative to matched sets

## 7. simulation and evaluation
- [ ] pilot run on a subset of the grid, check timing on the real population (~30 s per task on one core in the container)
- [ ] full run
- [ ] performance measures: bias, rmse, se/sd ratio, coverage, type I error, treated retained, proportion of re-used controls, controls gained (`nctrl_post`, `nctrl_unique_post`)
- [ ] optional comparators: full matching, iptw (ATT)

## 8. paper
- [ ] framing: sensitivity analysis next to strict matching (the "dialogue" paper)
- [ ] motivating example: CLN2 (6 of 23 treated unmatched)
- [ ] literature: Li, Schaubel & He (2014), Wang et al. (2024), Bodory et al. (2020), Austin & Cafri (2020)
- [ ] methods note: with `ratio = Inf` the methods differ only in how eligibility is defined
