# variance estimator: the maths

All three variance versions (a, b, c) come from the same first-order expansion of the estimate; they differ only in how the per-row contributions ("influences") are estimated. The weighted bootstrap is a separate method (section 6).

Code: `R/dplyr/functions/matching/` (`inf_jack.R`, `theta_minus.R`, `variance_estimator.R`, `weighted_bootstrap.R`) and `R/dplyr/functions/wrapper/time_to_event/` (`risk_ratio.R`, `analyse_call_replacement.R`).

## 1. notation

The matched sample has rows $r = 1,\dots,n$. A control matched to three treated patients appears as three rows. Each row has:

- $j(r)$: its matched set; there are $K_1$ sets, one per treated patient kept (column `cluster`)
- $i(r)$: its patient; there are $K_2$ distinct patients (column `id`)
- $(T_r,\delta_r,A_r,Z_r)$: time (`time_trial`), event, treatment and calendar time
- $w_r$: its analysis weight. Treated rows have $w_r = 1$; a control row has $w_r = 1/m_{j(r)}$, where $m_j$ is the number of controls in set $j$ (`cweight`). In the unweighted version, $w_r = 1$ for every row.

There are $K_3 = n$ rows in total. One fact is used throughout: **no patient appears twice in the same matched set**, so two rows that share both the set and the patient are the same row.

## 2. the estimator

Weighted Cox model: $\hat\beta$ maximises the weighted partial likelihood

```math
\ell(\beta;w)=\sum_r w_r\delta_r\Big[X_r^\top\beta-\log\sum_{s:\,T_s\ge T_r} w_s e^{X_s^\top\beta}\Big],\qquad X_r=(A_r,Z_r).
```

In the ridge fallback (`ridge(trt, theta = 1)`, decided once on the full matched data and used in every refit), a fixed quadratic penalty on $\beta_A$ is subtracted from $\ell$.

Breslow baseline survival at $\tau = 730$ days:

```math
\hat S_0(\tau)=\exp\Big(-\sum_{r:\,T_r\le\tau}\frac{w_r\delta_r}{\sum_{s:T_s\ge T_r}w_s e^{X_s^\top\hat\beta}}\Big).
```

Standardisation over the treated (ATT), for $a \in \{0,1\}$:

```math
\hat F_a=1-\frac{\sum_{r:A_r=1}w_r\,\hat S_0(\tau)^{\exp(\hat\beta_A a+\hat\beta_Z Z_r)}}{\sum_{r:A_r=1}w_r},
\qquad
\hat\theta=\log\frac{\hat F_1}{\hat F_0}.
```

Everything below is about $\mathrm{Var}(\hat\theta)$. The confidence interval is $\exp(\hat\theta\pm1.96\,\widehat{SE})$.

## 3. the core idea: linearisation plus two-way clustering

To first order the estimate is a sum of row contributions (influences):

```math
\hat\theta-\theta\approx\sum_{r=1}^n D_r
\qquad\Rightarrow\qquad
\mathrm{Var}(\hat\theta)\approx\sum_r\sum_s\mathrm{Cov}(D_r,D_s).
```

**Assumption.** Two rows are correlated only if they share a matched set (similar covariates, so similar outcomes) or a patient (they are literally the same outcome); otherwise they are independent. Sets and patients are crossed, not nested: one control can sit in several sets.

Counting the pairs $(r,s)$ that share a set or a patient by inclusion–exclusion (same set, plus same patient, minus same set and same patient, which is just $r = s$), and plugging in the estimated influences $\hat D_r$:

```math
\boxed{\hat V = V_1+V_2-V_3},\qquad
V_1=\sum_{j=1}^{K_1}\Big(\sum_{r\in j}\hat D_r\Big)^2,\quad
V_2=\sum_{i=1}^{K_2}\Big(\sum_{r\in i}\hat D_r\Big)^2,\quad
V_3=\sum_{r=1}^{n}\hat D_r^2 .
```

This is the two-way cluster estimator of Miglioretti & Heagerty (2007) and Cameron, Gelbach & Miller (2011), used by Austin & Cafri (2020).

Writing out the squares shows what each part does:

```math
\hat V = V_3
+\underbrace{2\sum_{\text{same set},\,r<s}\hat D_r\hat D_s}_{V_1-V_3}
+\underbrace{2\sum_{\text{same patient},\,r<s}\hat D_r\hat D_s}_{V_2-V_3}.
```

- $V_1 - V_3$, **within-set covariance**: usually negative. A treated patient and its controls have similar outcomes but push $\hat\theta$ in opposite directions; this is the variance reduction a paired design gives.
- $V_2 - V_3$, **duplication penalty**: comes from the copies of reused controls.
- **Without replacement**, every patient has one row, so $V_2 = V_3$ and $\hat V = V_1$: the usual Lin–Wei robust variance clustered on the matched set.

## 4. how $\hat D_r$ is computed (versions a and b): infinitesimal jackknife

Perturb one row's weight and differentiate:

```math
\hat D_r = w_r\,\frac{\partial\hat\theta(w)}{\partial w_r}\approx w_r\,\frac{\hat\theta(w+e\,\mathbf 1_r)-\hat\theta(w)}{e},\qquad e=10^{-5}.
```

- **Why the factor $w_r$:** deleting row $r$ changes its weight by $w_r$, not by 1, so $-\hat D_r$ is approximately the change in $\hat\theta$ when row $r$ is deleted.
- **Check:** for $\beta$ the same derivative is exactly the weighted `dfbeta`; `inf_jack()` returns the difference as `check_dfbeta`.
- **Why refit:** each perturbed refit recomputes $\hat\beta$, $\hat S_0$ and the treated average, so $\hat D_r$ includes the uncertainty from the baseline hazard and from the standardisation (the delta method, done numerically).

**Version a:**

```math
\hat V_a = V_1+V_2-V_3 .
```

**Version b** (Austin & Cafri) adds a small-sample correction to each term:

```math
\hat V_b=\frac{K_1}{K_1-1}V_1+\frac{K_2}{K_2-1}V_2-\frac{K_3}{K_3-1}V_3 .
```

A sum of squared estimated influences underestimates the variance by about a factor $(K-1)/K$ (the same issue as dividing by $n$ instead of $n-1$). The $K/(K-p)$ and CR1 variants discussed but not yet added would replace these factors; both can be computed afterwards from the stored $V_1, V_2, V_3, K_1, K_2, K_3$ of version a.

### versions a and b cannot be negative in the anchored setting

In the anchored setting the copies of a control are identical rows except for their weight: same $T$, $\delta$ and $Z$. The derivative $\partial\hat\theta/\partial w_r$ depends only on the row's data, so it is the same for every copy: $\hat D_r = w_r\,g_{i(r)}$. Then

```math
V_2-V_3=\sum_i g_i^2\Big[\Big(\sum_{r\in i}w_r\Big)^2-\sum_{r\in i}w_r^2\Big]\ge0 ,
```

so $\hat V_a\ge V_1\ge0$. Similarly $\hat V_b\ge0$, because $K/(K-1)$ decreases in $K$ and $K_3\ge K_2$.

In the unanchored setting the copies have different `time_trial` (control duration minus each treated patient's entry time), so they are not identical and $V_2 - V_3$ can be negative. This matches the main sweep: 0% negative variances anchored, 0.55% unanchored (versions a and b).

It also shows what $V_2$ means: a reused control behaves like one patient whose weight is the sum of its `cweight`s.

## 5. version c: delete-one-group jackknife

At each level $k$ (sets, patients, rows) delete one group $g$ at a time, refit, and take the jackknife variance:

```math
V_k^{c}=\frac{K_k-1}{K_k}\sum_{g=1}^{K_k}\big(\hat\theta_{(-g)}-\bar\theta_{(\cdot)}\big)^2,
\qquad
\hat V_c=V_1^c+V_2^c-V_3^c .
```

- Weights are not recomputed after a deletion: if a treated patient is deleted, its controls keep their `cweight`. Failed refits are dropped (`failed_c`).
- **Link to a and b:**

```math
\hat\theta_{(-g)}-\hat\theta\approx-\frac{\sum_{r\in g}\hat D_r}{1-h_g},
\qquad\text{so}\qquad
V_k^c\approx\sum_g\Big(\frac{D_g}{1-h_g}\Big)^2 ,
```

  where $h_g$ is the group's leverage and $D_g=\sum_{r\in g}\hat D_r$: a CR3-type estimator.
- **Why it blows up:** when one group carries most of the information, $h_g\to1$ (a matched set holding a large share of the treated events, or a deletion that leaves no events in one arm). Then $\hat\theta_{(-g)}$ is huge or $\pm\infty$, giving the extreme and `Inf` values; in the main sweep they concentrate at 20 treated / 50 controls, caliper 0.05, 1:1.
- Version c can also be negative, because $V_2^c$ and $V_3^c$ come from different sets of refits; the argument in section 4 does not apply.

## 6. weighted bootstrap (as implemented in `weighted_bootstrap()`)

Draw one weight per patient, $\xi_i\sim\mathrm{Exp}(1)$ independently, so that $E\xi=\mathrm{Var}\,\xi=1$. Set $w_r^{*}=w_r\,\xi_{i(r)}$, refit, and repeat $B$ times:

```math
\widehat{SE}_{\text{boot}}=\mathrm{sd}\big(\hat\theta^{*}_1,\dots,\hat\theta^{*}_B\big).
```

All copies of a control share the same $\xi_i$, so the duplication is captured. To first order, however,

```math
\mathrm{Var}^{*}\Big(\sum_i \xi_i D_i\Big)=\sum_i D_i^2 = V_2 ,
\qquad D_i=\sum_{r\in i}\hat D_r ,
```

so **this bootstrap targets $V_2$, not $V_1+V_2-V_3$.** It leaves out the within-set term $V_1 - V_3$, which is usually negative, so it tends to be conservative. This fits the single-dataset check (B = 500): a 0.39, b 0.41, bootstrap 0.52. Perturbing by matched set as well would bring the within-set term back in.

## 7. the assumption shared by all versions

Every version treats the matched sets as fixed: which controls were chosen and the estimated propensity score. The extra variability from the matching step itself (Abadie & Imbens 2006, 2016) is not included. Austin & Cafri's estimator has the same limitation, and it should be stated in the paper; exact matching, which has no estimated score, works as a partial check in the simulation.

## references

- Austin PC, Cafri G (2020). Variance estimation when using propensity-score matching with replacement with survival or time-to-event outcomes. *Statistics in Medicine* 39:1623–1640.
- Miglioretti DL, Heagerty PJ (2007). Marginal modeling of nonnested multilevel data using standard software. *American Journal of Epidemiology* 165:453–463.
- Cameron AC, Gelbach JB, Miller DL (2011). Robust inference with multiway clustering. *Journal of Business & Economic Statistics* 29:238–249.
- Abadie A, Imbens GW (2006). Large sample properties of matching estimators for average treatment effects. *Econometrica* 74:235–267.
- Abadie A, Imbens GW (2016). Matching on the estimated propensity score. *Econometrica* 84:781–807.
- Otsu T, Rai Y (2017). Bootstrap inference of matching estimators for average treatment effects. *Journal of the American Statistical Association* 112:1720–1732.
