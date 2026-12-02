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

# to do

## 0. carried over
- [ ] write shuffling function (both for RR and HR)

## 1. reproducibility (also in `simulation_study_sat`)
- [ ] set the seed per repetition (e.g. `seed + rep`) right before drawing the sample, so with and without replacement use identical samples
- [ ] alternatively, save sampled ids from the main runs

## 2. bias check (can be done now)
- [ ] run with vs without replacement on the same samples, point estimates only
- [ ] compare against the true rr in all treated
- [ ] report bias, rmse, number of treated retained
- [ ] reuse point estimates and bootstrap ses of the main study (only if produced with the current code version)

## 3. weights
- [ ] decide whether the cox model with replacement uses `cweight` (non-iptw branch currently unweighted)

## 4. variance estimator
- [ ] write infinitesimal jackknife function: perturb each row weight, refit cox, recompute log rr with `risk_ratio()`
- [ ] check contributions on coefficients against `residuals(model, type = "dfbeta")`
- [ ] use perturbed weights also in the averaging over treated in `risk_ratio()` (weighted mean instead of `mean()`)
- [ ] combine `V1 + V2 - V3`
- [ ] try on a single simulated dataset

## 4b. small-sample corrections (motivated by Williamson, Cro & Morris, ISCB 2026)
each correction is applied to V1, V2 and V3 separately, before combining; each total is compared with the empirical sd
- [ ] version a: uncorrected (infinitesimal jackknife)
- [ ] version b: degrees of freedom, Vk * Kk/(Kk-1), Kk = number of clusters at level k
- [ ] t-distribution vs normal for ci and p-values (df: number of matched sets - p, to be decided)
- [ ] rule for negative totals (e.g. fall back to V1), report how often it happens
- [ ] version c: delete-one-cluster jackknife at each level, approximates the leverage-based corrections (1/(1-h_i)) of Williamson et al.
    - V1: delete one matched set at a time, V2: one patient (all rows) at a time, V3: one row at a time; refit cox and recompute log rr each time
    - Vk = (Kk-1)/Kk * sum (theta_(-j) - mean theta_(-j))^2 over the Kk deletions at level k
    - note: deleting a matched set leaves its re-used controls in other sets (crossed structure, Miglioretti & Heagerty)
- note: version b (K/(K-1)) is a degrees-of-freedom correction, one factor for all clusters; version c targets the leverage family, unit-specific

## 5. bridge with the main study
- [ ] apply the infinitesimal jackknife also without replacement (reduces to V1) and compare with bootstrap

## 6. matching variants
- [ ] cap on control re-use (max z% of matched sets or m times)
- [ ] 1:k vs all eligible controls (`ratio = NULL`)
- [ ] fix control selection in `duration_matching` with replacement (first rows in data order, without replacement it is random)

## 7. simulation and evaluation
- [ ] performance measures: bias, rmse, se/sd ratio, coverage, type I error, treated retained, proportion of re-used controls
- [ ] optional comparators: full matching, iptw (ATT)

## 8. paper
- [ ] framing: sensitivity analysis next to strict matching (the "dialogue" paper)
- [ ] motivating example: CLN2 (6 of 23 treated unmatched)
