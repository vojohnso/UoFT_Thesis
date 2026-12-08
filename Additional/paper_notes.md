# Notes on the two reference papers (for the prior / bias-parameter plan)

Note (2026-12-04): debugging, one-off, superseded and cluster scripts named in older sections were deleted (`checks/`, `diagnostics/`, `cluster/`, both archive folders, `pilot`, `run_all_c812`, `check_outcome_info`, `diagnose_scenario_B`, `iteration_check`, `josey_oracle_df`, `trial_reliability`, `test_latent_spline`, `sensitivity_v3_*`, `sensitivity_zscale`, `rc_simex_scen`, `summary_scen`, `spline_rc_josey*`). Their saved outputs remain; a backup zip is at `~/Documents/School/thesis_scripts_backup_2026-12-04.zip`.

Sources: McCandless & Somers (2019), *Stat Methods Med Res* 28(2):515-531 (PMID 28882092), and Zou, Hu, Ricciuto, Deneau & Liu (2026), *Stat Med* 45:e70481.
Main text of both papers; the Zou main text and supplement were re-read against the published PDF on 2026-12-01 (see `paper_summaries.md`). The McCandless & Somers PDF is not available locally.

## What the two papers do that we have not done

| Idea | McCandless & Somers | Zou et al. |
|---|---|---|
| Bias parameters on an interpretable scale | hazard, rate and odds ratios; Delta = 1 gives ratios between 0.37 and 2.71 | log odds ratios; Unif(-2, 2) gives odds ratios 0.14 to 7.39 |
| Where priors come from | a plausible range chosen by the analyst, symmetric about 0 | application: a measured variable (Metavir stage) is a template; Unif(estimate -/+ kappa * se), kappa = 2 by default, repeated over kappa |
| Role of the true value in the simulation | one row where the prior matches the true parameter distribution, other rows where it does not (too wide, none) | sensitivity function first set to the true value, then widened to +/- h * sigma_Y (h = 2); latent-variable priors are diffuse uniforms, with the outcome-model range scaled to the simulated truth |
| Partial identification stated openly | non-identified model, ridges, plain MCMC fails (ESS 2, R-hat 38 in their full Stan fit) | identified vs non-identified parameters (Gustafson); prior influence does not vanish as n grows; "folk theorem": when computation struggles, revisit the parameterisation instead of running longer |
| Computation | Monte Carlo sensitivity analysis: sample bias parameters from the prior, fit the rest conditional on them, no Markov chain | full Bayes in JAGS (25,000 burn-in + 25,000, thin 5); convergence checked on the causal estimand with Geweke and traces |
| Reporting | coverage and interval length, matched vs wrong prior | mean, relative bias, empirical SD, average posterior SD, 95% coverage, 1,000 replicates, n = 500 and 1,000 |

## Cautions from the papers

- Zou's latent-variable method is conservative (average posterior SD about twice the empirical SD, coverage 97-100%).
- It fails when the latent structure is wrong (time-invariant U with two time-varying confounders: relative bias 88%, coverage 40%).
- Zou did not test a misspecified outcome model or a skewed latent variable. Both are gaps we could cover.

## Zou's bias parameters and priors

- Latent confounder U with bias parameters {alpha_U, gamma_U, tau_U, beta_U}: association of U with treatment, with measured confounders, with U's own model, and with the outcome. Priors independent a priori.
- Simulation: treatment-model bias parameters Unif(-2, 2); outcome-model ones Unif(-10, 10) (scaled to the simulated truth).
- Application, no information: Unif(-5, 5) for intercepts and Unif(-2, 2) for coefficients, diffuse normals elsewhere.
- Application, informative: Unif(lambda_hat -/+ kappa * se_hat) from the template variable; sensitivity function c ~ Unif(c_hat -/+ h * sigma_Y), h in {1, 2}, centred at 0 when uninformative.

## Mapping to our model (my reading, not from the papers)

- Our unidentified parameters are in the measurement model Z = beta_Z0 + beta_Z1 * A + beta_Z2 * D + noise: reliability lambda (share of Var(Z | X, D) that is signal), calibration slope beta_Z1, offset beta_Z0.
- The identified quantity is tau^2 = Var(Z | X, D). Approximately beta_A = beta_Z1 * beta_naive / lambda.

## Our bias parameters vs before vs Zou

| | Before | Now | Zou |
|---|---|---|---|
| Unidentified parameters | sigma_Z only (slope fixed at 1) | reliability lambda and calibration slope beta_Z1 (offset beta_Z0 not yet) | alpha_U, gamma_U, tau_U, beta_U: how the unmeasured confounder relates to treatment, to measured covariates, to its own model, and to the outcome |
| Scale | raw units of Z | proportion of signal, and a ratio | log odds ratios (interpretable effect sizes) |
| Prior form | normal or cauchy | Beta for lambda, lognormal for beta_Z1 | uniform ranges |
| Typical prior | centred on the truth or a wild guess | stated ranges, plus centred-off versions | Unif(-2, 2) for treatment, Unif(-10, 10) for outcome in simulations; Unif(estimate +/- 2 se) in the application |
| Everything else | vague or tight | weak, scaled to the data | diffuse normals, independent of the bias parameters |

Structural difference: Zou's bias parameters describe something added to the model (an unmeasured confounder). Ours describe the measurement link between the surrogate and the true exposure; the outcome link beta_A is our target, not a bias parameter.

## Definition of the reliability lambda (our model)

Model: A | X ~ N(gamma0 + X gamma_A, sigma_A^2);  Z | A, D ~ N(beta_Z1 A + beta_Z2 D, sigma_Z^2).

- tau^2 = Var(Z | X, D) = beta_Z1^2 sigma_A^2 + sigma_Z^2 (identified from the data)
- lambda = beta_Z1^2 sigma_A^2 / tau^2 = Corr(Z, A | X, D)^2 (share of the surrogate's variation, given X and D, that is true exposure variation)
- sigma_A = sqrt(lambda) tau / beta_Z1;  sigma_Z = sqrt(1 - lambda) tau
- With beta_Z1 = 1: lambda = 1 - sigma_Z^2 / tau^2. Simulation truth: 2.25 / 3.25 = 0.69
- Approximately beta_A = beta_Z1 beta_naive / lambda (checked by simulation, naive fit adjusting for X and D)
- lambda is conditional on X and D. A reliability reported from a validation study without conditioning on X is larger and needs converting.

## Interpreting and choosing the reliability range (2026-12-01)

Zou et al. put their bias parameters on an interpretable scale and centre them on outside information. Our lambda can be put on such a scale; the slope and offset cannot yet. (Same content as section 6 of `meeting_summary.md`.)

- **Meaning.** Of the differences in the surrogate between areas (after covariates), the share that is real. Question to ask a clinician or exposure scientist: "Take two areas whose satellite PM2.5 differs. How much of that gap is a real difference in what people breathe?" lambda = 0.7: about 70% real, 30% noise.
- **Correlation form.** lambda = (corr(surrogate, truth))^2; a correlation of 0.83 gives lambda about 0.69 (our simulations). Innes et al. eq. 2: the naive slope is lambda times the true slope.
- **Effect on the answer.** The naive effect is about lambda times the truth (30% too small at lambda = 0.7); RC divides by lambda.
- **Sources, best first.** (1) validation data (surrogate vs monitors; R^2); (2) replicate measures (Josey et al.: grid cells within a ZIP code give the classical variance); (3) published validation studies of the same product (our route; Josey et al. cite a pooled analysis of personal-exposure validation studies for PM2.5); (4) elicited low and high values.
- **Cautions.** Depends on the population's exposure spread (transportability cannot be tested without internal validation data, Innes et al.); depends on adjustment (reliability after covariates is lower than the raw correlation); random error only: a consistent or regional bias is slope and offset, not lambda (reliability is not validity).
- **Against Zou.** Our ranges (U(0.4, 0.95), [0.6, 0.8], wrong-low, wrong-high) are our own choices, not calibrated from external data; Zou calibrate from a measured template (kappa = 2). Slope: fixed at 1 in the RC grid, stress-tested at 0.7 and 1.4, not a prior; a symmetric range on the log scale (exp(+-0.35) is about 0.7 to 1.4) would match Zou's style. The earlier slope prior Uniform(0.5, 2) is not symmetric on the log scale (mean 1.25 built in +25% on beta_A). Offset (ug/m3): no natural scale; a fraction of the exposure SD would give one.
- **Proposed step.** Take one published surrogate-vs-monitor validation result for wildfire-season PM2.5, turn its R^2 into the lambda range, keep the wrong ranges as stress tests. Source not yet chosen.

## How Zou represents bias parameters, submodel by submodel (main text; supplement since read, see paper_summaries)

Zou adds a binary unmeasured confounder U to every submodel. Each bias parameter is the coefficient on U in that submodel.

| Submodel | Role of U | Bias parameter | Scale |
|---|---|---|---|
| Treatment (logit of P(A_j = 1 given history, X, U)) | alpha_U * U added to the linear predictor | alpha_U | log odds ratio |
| Outcome | beta_U * U added to the mean | beta_U | outcome units |
| Measured confounders | U enters their model | gamma_U | association of U with X |
| U itself | prevalence and dependence on past U, A, X | tau_U | log odds |

- The observed-data likelihood sums over U in {0, 1} and multiplies the four submodels.
- Priors are independent uniform ranges (simulation: treatment Unif(-2, 2), outcome Unif(-10, 10); application: Unif(-5, 5) intercepts, Unif(-2, 2) coefficients, or Unif(estimate -/+ kappa * se) from a template variable).
- Estimand: Bayesian g-computation, integrating over the modelled distribution of U.
- Alternative: the sensitivity function c(.) with prior Unif(c_hat -/+ h * sigma_Y); no model for U.

### Mapping to ours (my reading)

| | Zou | Ours |
|---|---|---|
| Unobserved thing | extra variable U | the exposure A itself |
| Its coefficient in the outcome model | beta_U, a nuisance bias parameter | beta_A, the target |
| Bias parameters | extra coefficients in each submodel | constraints on the measurement link: lambda, beta_Z1 (beta_Z0 fixed at 0) |
| Setting them to "no bias" | extra parameters set to 0 recovers the naive analysis | lambda = 1, beta_Z1 = 1 is a special case of the measurement model |

Our (tau, lambda, beta_Z1) is the analogue of Gustafson's transparent parameterisation: tau, the regression of Z on X, and beta_Z2 identified; lambda, beta_Z1 not (gamma is identified only when slope and offset are fixed).

## Trial of the reliability model (uniform priors, classical error, n = 100 areas, true beta_A = 0.1, true lambda = 0.69)

Posterior mean of beta_A (replicates 1 / 2), 8,000 iterations, no divergences, Rhat <= 1.02:

| rel prior | beta_A rep 1 | beta_A rep 2 | lambda posterior mean |
|---|---|---|---|
| U(0.3, 1.0) wide, covers truth | 0.119 | 0.104 | 0.64 |
| U(0.5, 0.9) narrower, covers truth | 0.102 | 0.092 | 0.69 |
| U(0.4, 0.6) wrong, low | 0.134 | 0.121 | 0.50 |
| U(0.8, 1.0) wrong, high | 0.079 | 0.072 | 0.89 |
| U(0.5, 0.9) + beta_Z1 ~ lognormal(0, 0.15) | 0.094 | 0.087 | 0.69 |

Wrong ranges push beta_A in the direction the formula beta_A = beta_Z1 * beta_naive / lambda predicts; the posterior for lambda just returns the prior (not identified).

## Draft: Berkson bias-parameter design (not yet implemented)

### Model and what is unidentified
Berkson: A = Z + N, N ~ N(0, sigma_N^2) independent of Z. There is no exposure model and no surrogate regression to identify anything about N, so sigma_N is the only error parameter and it is not identified from (Z, Y) except weakly through curvature of the exposure-response. Assumptions built in: Z is unbiased for A (calibration slope 1, offset 0, the Berkson analogues of beta_Z1 = 1, beta_Z0 = 0) and the noise is normal, homoscedastic, independent of Z.

Effect on estimands (from the earlier check, log link, normal N): the slope on Z is not attenuated (0.1011 vs truth 0.1 at 2,500 areas, sigma_N = 1). So for a linear effect the prior on sigma_N matters little for beta_A. It matters for curvature, theta(a) levels and theta(15)/theta(5) when the true effect is nonlinear, and for the spread of the posterior.

### Bias parameter (reliability analogue)
omega = sigma_N^2 / (sigma_N^2 + s_Z^2), where s_Z^2 = Var(Z | X), computed from the data (known). So sigma_N = s_Z * sqrt(omega / (1 - omega)).
- omega = share of the true exposure's variance (given X) that the surrogate does not capture = 1 - R^2 of A regressed on Z.
- Interpretable and bounded in (0, 1): "how well does the surrogate (smoke model, satellite) predict the true exposure". Practical anchor: R^2 of the surrogate against monitor data, a validation-style figure. Caveat: published R^2 is usually marginal, ours is conditional on X.
- Simulation truth: sigma_N = 1, sigma_A = 1.5, Var(Z | X) = 1.5^2 - 1 = 1.25, so omega = 1 / 2.25 = 0.44.
- Prior: omega ~ Uniform(a, b), as for classical reliability.
- Fixed assumptions (stated, not priored): calibration slope 1 and offset 0. Possible later extension: a prior on a Berkson calibration slope, analogue of beta_Z1 (not identified either).

### Stan changes (new model file, existing Berkson file untouched)
- Data: s_Z (sd of Z residual on X, or sd(Z)), omega_lo, omega_hi, beta_A_mean, beta_A_sd.
- Parameters: omega in (omega_lo, omega_hi); transformed: sigma_N = s_Z * sqrt(omega / (1 - omega)); A = Z + sigma_N * A_raw as now.
- Replace beta_A ~ normal(0, 10) and beta_X ~ normal(0, 10) by the weakly informative scales used in the classical model (beta_A ~ normal(beta_A_mean, beta_A_sd), beta_X ~ normal(0, 1)); keep sigma_phi ~ cauchy(0, 1), rho ~ beta(2, 1).
- Comments with simulation truth next to each prior, as in the classical model.

### Scenario grid (same logic as classical)
| Scenario | omega prior | beta_A prior |
|---|---|---|
| A good information | U(0.3, 0.6) | N(0, 0.5) |
| B plausible, wide | U(0.1, 0.8) | N(0, 0.5) |
| C wrong low | U(0.05, 0.25) | N(0, 0.5) |
| D wrong high | U(0.65, 0.9) | N(0, 0.5) |
| E vague | U(0.01, 0.95) | N(0, 0.5) |
| F informative beta_A | U(0.1, 0.8) | N(0.1, 0.1) |

Crossed with the true exposure-response: linear (primary) and a curved form (existing out_form options), sigma_N = 1 (and optionally 0.5 and 1.25 to vary the true omega).

### Metrics and checks
- beta_A and theta(15)/theta(5) (plus theta(a) curve for the curved truth): bias, empirical SD, average posterior SD, 95% coverage, width, R-hat, divergences, over the same replicate seeds as the classical study.
- Is omega identified? Compare posterior to prior for omega in each scenario (expected: close to the prior, i.e. weakly identified).
- Expected pattern: linear truth, beta_A insensitive to the omega prior; curved truth, sensitivity grows with omega.
- Misspecification checks afterwards: Z biased for A (slope not 1), skewed N.

### Open questions for supervisor
- Is omega (1 - R^2) the right scale to present, or sigma_N in exposure units?
- Berkson with a spline effect: report prior dependence of the curve alongside the convergence problem.
- Should the Berkson study use the same replicate seeds and 100 areas as classical, for a paired comparison?

## Sensitivity study 1: prior on reliability (classical error, 10 replicates, 100 areas)

Script `stan/scripts/sensitivity_priors.R`, results `output/stan/sensitivity/`. 8,000 iterations per chain (4,000 warm-up), 4 chains, adapt_delta 0.9, same seeds as the main study. Truth: beta_A = 0.1, theta(15)/theta(5) = exp(10 * 0.1) = 2.72, reliability 0.69, beta_Z1 = 1. beta_Z1 prior sd 0.2 unless noted, beta_A ~ N(0, 0.5).

| Scenario | Bias beta_A (relative) | Emp. SD / avg post. SD | Coverage | Width | Ratio mean | Rel. post. | Divergences |
|---|---|---|---|---|---|---|---|
| A good info U(0.6, 0.8) (beta_Z1 sd 0.1) | -0.006 (-6%) | 0.020 / 0.026 | 10/10 | 0.10 | 2.71 | 0.70 | 0 |
| B plausible wide U(0.4, 0.95) | -0.003 (-3%) | 0.023 / 0.038 | 10/10 | 0.15 | 2.97 | 0.65 | 0 |
| C wrong low U(0.3, 0.55) | +0.036 (+36%) | 0.028 / 0.047 | 9/10 | 0.18 | 4.62 | 0.43 | 0 |
| D wrong high U(0.85, 1.0) | -0.034 (-34%) | 0.013 / 0.020 | 7/10 | 0.08 | 1.99 | 0.92 | 899 |
| E vague U(0.05, 1) (beta_Z1 sd 0.5) | +0.016 (+16%) | 0.035 / 0.069 | 10/10 | 0.26 | 7.58 | 0.53 | 49 |
| F informative beta_A N(0.1, 0.1), U(0.4, 0.95) | -0.004 (-4%) | 0.020 / 0.034 | 10/10 | 0.13 | 2.85 | 0.66 | 0 |

Read: a plausible range containing the truth gives little bias even when wide (interval about 40% wider); a wrong range shifts beta_A by about a third and the ratio a lot, with too-narrow intervals when too high; vague priors are honest but wide with poor sampling. Posterior of the reliability returns its prior.

## Sensitivity study 2: calibration slope beta_Z1 (reliability prior U(0.4, 0.95), 10 replicates)

Script `stan/scripts/sensitivity_beta_Z1.R`, results `output/stan/sensitivity_alpha1/`. Data generated with true beta_Z1 in {0.7, 1.4}, sigma_Z = beta_Z1 (keeps true reliability 0.69 and true theta(a) unchanged). Prior beta_Z1 ~ lognormal(0, sd).

| True beta_Z1 | Prior sd | Bias beta_A (relative) | Coverage | Ratio mean (truth 2.72) | beta_Z1 posterior mean | Divergences |
|---|---|---|---|---|---|---|
| 0.7 | 0.01 (about fixed) | +0.053 (+53%) | 9/10 | 5.80 | 1.00 | 0 |
| 0.7 | 0.2 | +0.037 (+37%) | 10/10 | 5.09 | 0.90 | 0 |
| 0.7 | 0.5 | +0.017 (+17%) | 10/10 | 4.18 | 0.77 | 22 |
| 1.4 | 0.01 | -0.023 (-23%) | 10/10 | 2.29 | 1.00 | 0 |
| 1.4 | 0.2 | -0.031 (-31%) | 10/10 | 2.11 | 0.90 | 0 |
| 1.4 | 0.5 | -0.039 (-39%) | 9/10 | 1.97 | 0.79 | 19 |

Read: with beta_Z1 about fixed, bias is about 1/beta_Z1 as the formula predicts; a wider prior does not fix it (beta_Z1 is not identified; its posterior drifts below 1 whatever the truth, a prior and parameterisation effect). Coverage looks fine even when the point estimate is off by 30-50%, so report relative bias and the ratio. beta_Z1 is a units assumption (is the surrogate on the exposure's scale) that needs outside information, like the reliability range.

Caveats for both studies: 10 replicates, coverage coarse; only beta_A and the ratio theta(15)/theta(5) were saved (not the whole theta curve); effect size beta_A = 0.1 per unit (2.7-fold over the exposure range, 26% per SD) is large compared with real PM2.5 effects.

## Attenuation formulas and how they map to our bias parameters

Innes et al. (2021), eqs 2-4, univariate, no covariates, error independent of the outcome residual (rho = 0):
- Classical, A* = A + U: slope on A* = beta * sigma_a^2 / (sigma_a^2 + sigma_u^2) = lambda * beta ("bias factor", marginal reliability).
- With a bias coefficient, A* = gamma * A + U: slope on A* = beta * gamma * sigma_a^2 / (gamma^2 * sigma_a^2 + sigma_u^2).

Ours: Z = beta_Z1 * A + beta_Z2 * D + e, e ~ N(0, sigma_Z^2), A | X ~ N(., sigma_A^2). Condition on (X, D) (partial them out):
- gamma = beta_Z1, sigma_u^2 = sigma_Z^2, sigma_a^2 = sigma_A^2 (conditional on X). tau^2 = Var(Z | X, D) = beta_Z1^2 sigma_A^2 + sigma_Z^2; lambda = beta_Z1^2 sigma_A^2 / tau^2.
- Naive slope on Z: beta * beta_Z1 * sigma_A^2 / tau^2 = beta * lambda / beta_Z1. So beta = beta_Z1 * beta_naive / lambda. Same as Innes eq 4 with rho = 0.
- Regression calibration step 2 slope (true exposure on surrogate given X, D) = Cov(A, Z | .) / Var(Z | .) = beta_Z1 sigma_A^2 / tau^2 = lambda / beta_Z1. Step 3: beta_naive / (lambda / beta_Z1) = beta_Z1 beta_naive / lambda. Same correction.
- Log link: for normal A given Z, E[exp(beta A) | Z] = exp(beta E[A | Z] + beta^2 Var(A | Z) / 2) and Var(A | Z) does not depend on Z, so log E[Y | Z] has slope beta * lambda / beta_Z1 exactly (ignoring the CAR term); not only an approximation.
- Numbers: beta_Z1 = 1, sigma_A = 1.5, sigma_Z = 1: lambda = 0.692, naive slope 0.0692, corrected 0.100. Truth beta_Z1 = 0.7 (sigma_Z = 0.7) but analysed with beta_Z1 = 1: 0.0989 / 0.692 = 0.143 (+43%). Truth beta_Z1 = 1.4: 0.0494 / 0.692 = 0.071 (-29%). Study 2 gave +53% and -23% (fixed beta_Z1 prior); the formula ignores X, D, CAR and the prior's spread.
- Innes rho term: correlation between the exposure error and the outcome residual (differential/dependent error). Zero in our simulation by construction.

## Evaluation conventions for the sensitivity studies (agreed 2026-11-29)

- Truth: the population truth (mean over 2 million simulated areas, same in every replicate) is the headline, as in Zou et al. (the supplement reports a fixed "True ATE" per setting, 1,000 replications). The dataset's own truth (mean over that dataset's 100 areas) is a secondary column used as a variance-reduction diagnostic with few replicates.
- Why they differ: counts scale with area population (log-normal, CV about 1.8) and the realised CAR effect; own/population truth has a spread of about 30% for the count estimand (about 12% for a per-person rate, 22% for a population-weighted rate), mean 1.0. Averaging over replicates removes it from bias (standard error about 30%/sqrt(R): 9.5% at R = 10, 3% at R = 100); it stays in RMSE and coverage for every method, including the oracle.
- Benchmarks fitted on the same datasets: oracle (true A known), naive (Z used as the exposure). Report each method next to the oracle; the oracle's coverage and RMSE are the ceiling.
- Curve metrics: bias, RMSE, coverage averaged over a = 7..12 (trimmed, as in Wu et al. 2024); beta_A bias and coverage as a secondary summary.
- Monte Carlo error, two kinds, both reported by `stan/scripts/summarise_sensitivity.R`:
  - within a fit (MCMC): MCSE of beta_A as a % of its posterior SD (`beta_A_mcse_pct`), the largest MCSE % over theta(a), minimum ESS, R-hat, Geweke;
  - across replicates: standard errors of the relative bias (`se_rel_bias_pct`), RMSE (delta method, `se_rmse`) and coverage (`se_coverage`, binomial, using one value per replicate).
  With 10 replicates the standard error of the relative curve bias is about 6 percentage points, so differences smaller than that should not be read.
- Iterations: 8,000 per chain, warm-up half, 4 chains, adapt_delta 0.9, for every fit (as in the main study); convergence is reported, not used to drop fits (the wild-guess settings are not expected to converge).
- Quick check: the naive fit on one dataset gave beta_A = 0.069 against truth 0.10, matching the attenuation formula (lambda = 0.69 gives 0.069); the oracle gave 0.088 (SD 0.02).

## Update 2026-11-30: data generating process changes

- Populations: log-normal with log-scale mean 6.5 and SD 0.6 (median about 665, CV about 0.65), replacing mean 8.5 / SD 1.2 (CV about 1.8). Josey et al. 2023 (supplement S3.1) draw offsets from Uniform(10, 1000) (mean about 505, CV 0.57, largest area at most 100 times the smallest). The Ontario anchor is no longer claimed.
- Estimand: the rate estimand is now the default, theta(a) = (1/I) sum_i r_i(a) (average rate per area, no population weight). `options(theta_rate = FALSE)` restores the average count per area. `avg_count` in `gen_data.R` and every Stan model (data field `rate_est`, if/else block in generated quantities) follow the switch. The outcome model is unchanged (Poisson, log N offset). Josey et al. generate counts with an offset but model the rate Y/N.
- Own-truth / population-truth ratio (SD over 200 datasets, 100 areas): rate 11.5%, count with the new populations 14.9%, count with the old populations about 30%. This supersedes the 30% figure in the evaluation conventions above; the remaining 11.5% is the realised CAR effect and confounders.
- Old outputs under `output/stan/` before this date used the old populations and the count estimand and are not comparable. Archived: `sensitivity_v3_lognormal_slope`, `sensitivity_v3_slope_lognormal`.
- Effect size beta_A = 0.1 is kept (2.2-fold rate increase over a = 6..14). Josey et al.'s exposure effect is larger: log-rate 0.25 (A - 8) - 0.75 cos[pi (A - 6) / 4] - 0.25 (A - 10) X1, a rise of about 2.0 on the log scale (7-fold) over a = 6..14 at X = 0, with cosine wiggles. Their A is N(10 + 0.5 X..., 4) (SD 2); n = 400 or 800, 500 replications. Our `nonlinear` form (linear trend plus a sine wave of period 9, bounded tanh x X1 interaction) is already sinusoidal; the supervisor says sinusoids are typical, so Josey's exact form can be added later.

## Josey et al. 2023: where the spatial effect sits

In the method, the spatial CAR/Leroux effect phi is in the exposure model, A_i | X_i, phi_i ~ N(mu_A(X_i, phi_i), sigma^2); the outcome model has no spatial term. In their simulation phi_i = 0 (independent exposures) in both data generation and fitting; in the real-data analysis they sample phi. They report means: the pointwise estimate is the average of the curve estimates over the L imputations, and relative bias, RMSE and coverage are averaged over 500 replicates and the grid. Our simulation puts the CAR effect in the outcome (`spatial_in = "outcome"`).

## Zou et al. (Stat Med 2026): what the authors do with non-identified bias parameters

(Paper is about unmeasured confounding, not measurement error; the framework is the one we borrow. Main text only.)
- Bias parameters are not point identified; partial identification (Gustafson): posterior uncertainty does not collapse as n grows, and the prior's influence does not vanish.
- Computation: partially identified models mix poorly; "folk theorem": when computation struggles, revisit the parameterisation, scale or prior regularisation, not only run longer. Convergence is judged on the causal estimands (APO, ATE), not the bias parameters. Priors from subject-matter or external data when feasible; weakly informative priors when not.
- Two approaches: (1) Bayesian latent variable (bias parameters in each submodel); (2) sensitivity function (no latent variable; a bias function c(.) on the outcome scale corrects the outcome, then standard estimation with the Bayesian bootstrap). Recommends running both and discussing with collaborators. Their simulations: sensitivity function relative bias about -0.5 to -1.7%, coverage 97-100%; latent variable 2-6% bias, and with a misspecified latent structure (time-invariant U, two time-varying confounders) +88% bias, coverage 40%.
- Limitations the authors state: the latent approach needs the parametric model to be right; the sensitivity function needs the right "guess"; misspecified outcome models were not studied (future work with BART). No validation data are used.

## Sensitivity studies v3 (new data generating process, surrogate-scale model, 10 replicates)

Surrogate-scale model (`gcomp_latent_exposure_D_reliab_zscale.stan`): latent A' = beta_Z1 A on the surrogate's scale, reliability is the only fitted bias parameter, beta_Z1 drawn from its prior after the fit (never updated), beta_A = beta_A' beta_Z1. With a near-fixed slope it reproduces the beta_Z1-fixed fit and samples much better (ESS 650-890 versus 58-280 with beta_Z1 fitted; R-hat at most 1.01; no divergences). ATE = theta(14) - theta(6), truth 0.0583 (rate), % error against the population truth, medians unless stated; ESS of the ATE at least 279 (vague) and mostly above 1,600.

Slope prior lognormal(0, sd): the posterior mean of theta is not defined (the slope sits inside an exponential; E[exp(c e^{sz})] diverges), so means explode (B with sd 0.5: mean error 2e11 %); medians are stable.

| Method | median bias | median RMSE |
|---|---|---|
| oracle | +5 | 29 |
| naive | -35 | 40 |
| A informative U(0.6, 0.8), lognormal sd 0.2 | -1 | 30 |
| B U(0.4, 0.95) | +9 | 35 |
| B, slope sd 0.5 | +6 | 35 |
| B, slope near fixed | +14 | 37 |
| C wrong low U(0.3, 0.55) | +62 | 83 |
| D wrong high U(0.85, 1) | -25 | 33 |
| E vague U(0.05, 1) | +50 | 71 |

Slope study (true beta_Z1 0.7 / 1.4, prior centred on 1): median ATE error +177% / -46% (sd 0.2) and +167% / -47% (sd 0.5); naive +18% / -61%. A wider prior does not help; the slope needs outside information or a grid.

Slope prior Uniform(0.5, 2) (bounded; mean and median 1.25, so a built-in +25% on beta_A that the ATE amplifies): B +333% mean / +79% median (RMSE 110); A +166 / +55; with U(0.7, 1.4) B +59 / +19 (RMSE 44); near 1: +22 / +15 (RMSE 40). Slope study with U(0.5, 2): true 0.7 +4066 / +413; true 1.4 +23 / -20 (RMSE 31); narrow U(0.8, 1.25): true 0.7 +351 / +198, true 1.4 -39 / -44. Conclusion: the ATE is dominated by the slope; tuning priors is circular, so the plan is to report a grid.

## Identification experiments (what does and does not pin down the reliability)

- Spatial smoothness in the exposure (CAR on A, A = X gamma + s with no independent part; model `gcomp_latent_exposure_spatialA_zscale.stan`; script `test_spatial_exposure.R`, 5 replicates): the model failed to sample in 7 of 10 fits (R-hat 1.5-1.75, ESS about 6, negative beta_A mode). The 3 converged fits had sigma_Z 0.92-1.06 (truth 1). Not pursued (scrapped for now); the idea is not ruled out, the sampling needs fixing first. If A has independent variation it is counted as noise (reliability underestimated, beta_A overcorrected).
- Outcome carries the information (script `check_outcome_info.R`, vague reliability prior U(0.05, 1), prior SD 0.27, 5 replicates): with a CAR effect in the exposure and none in the outcome, the posterior with Y is narrow (reliability 0.775, SD 0.12; truth 0.77); without Y it equals the prior (0.51, SD 0.27). With the CAR effect in the outcome (original design), even with Y the posterior is 0.47 (SD 0.24; truth 0.69), barely narrower than the prior. So the outcome identifies the reliability only when the outcome model is almost exact, which is fragile; with the vague prior the non-spatial latent model gave ATE bias about -0.3 to -3% (RMSE 8) on the exposure-spatial data but +162% (median) on the original data.
- Validation subsets and second surrogates are deliberately left as later extensions ("with validation data it becomes much better").

## New methods without a latent exposure (written 2026-11-30)

Both start from Zt = Z - beta_Z2_hat D (OLS of Z on X and D), so Zt = A' + noise. Identified from the same OLS: the regression of Zt on X and tau^2 (the regression equals gamma only under slope 1 and offset 0). Unidentified: the reliability lambda (and the slope, a grid). Code: `stan/R/rc_simex_helpers.R`, `stan/scripts/rc_simex.R`, `rc_simex_scen.R`, `robust_misspec.R`.

- RC (Bayesian regression calibration): fit the naive Bayesian outcome model on Zt (with CAR), then correct each posterior draw with lambda drawn from its range: b' = b_naive / lambda; beta_X = beta_X,naive - b'(1 - lambda) gamma; intercept c0 = beta0 - b' lambda Zbar - b'(1 - lambda) gamma0 - b'^2 lambda tau^2 (1 - lambda) / 2. Exact for log link and normal A. The reliability range only enters after the fit, so one naive fit serves every range.
- SIMEX: add noise zeta (1 - lambda) tau^2 (zeta = 0.5, 1, 1.5, 2; 30 noise draws), refit a Poisson GLM, extrapolate every coefficient to zeta = -1 (quadratic), average over lambda. Point estimate only. Dropped as a main method (decision 2026-11-30): under-corrects (about half of the naive attenuation) and the spline version is noisy.
- Linear fit, original design, ATE, median bias / median RMSE (slope 1; truth 0.0583):

| Range | RC | SIMEX |
|---|---|---|
| A U(0.6, 0.8) | +3 / 29 | -20 / 36 |
| B U(0.4, 0.95) | +7 / 31 | -19 / 36 |
| C wrong low U(0.3, 0.55) | +73 / 89 | -5 / 39 |
| D wrong high U(0.85, 1) | -22 / 31 | -34 / 42 |
| E vague U(0.05, 1) | +39 / 56 (mean unusable) | -10 / 37 |

Benchmarks: oracle +5 / 29, naive -35 / 40, latent model B (slope near 1) +15 / 40. RC with a decent range is close to the oracle. Errors are asymmetric: a range that is too high is bounded by the naive error, too low overshoots without limit (relative error in beta equals relative error in lambda).
- Misspecification (10 replicates): overdispersed counts (negative binomial, size 20): oracle -14 / 24, naive -44 / 48, latent B -1 / 35, RC B -8 / 35, SIMEX B -31 / 43. Nonlinear curve fitted with a straight line: every method including the oracle is off by more than 100% (a limit of the linear exposure form, not of the correction), so it says nothing about the correction.
- Spline versions (`stan/R/spline_rc_simex.R`, `spline_rc_simex.R`; df = 5): RC fits the spline outcome model with the calibrated exposure Ahat = (1 - lambda)(gamma0 + X gamma) + lambda Zt for each lambda on a grid and pools the draws within a range (approximate: ignores Var(A | Z, X)). Nonlinear truth, curve RMSE over a = 7..12 (relative, %): oracle 16.5, naive 24.4, RC A 17.9, RC B 19.0, RC wrong low 23.9, RC wrong high 21.2, SIMEX B 19.5; ATE error (median bias): naive -80, oracle -40, RC A -19, RC B -20. The ATE of the sinusoidal curve is a weak target (small difference; the oracle itself has bias -40%).

## RC sensitivity grid and regions (slope assumed; 10 replicates)

Files: `stan/scripts/rc_grid.R`, `rc_grid_summary.R`, `spline_rc_grid.R`, `spline_rc_grid_summary.R`; figures `output/figures/rc_grid_heatmap.png`, `rc_region.png`, `spline_rc_region.png`.
- Grid (linear RC, mean % ATE error by assumed reliability, columns slope 0.7 / 1 / 1.4): lambda 0.3: -21 / +163 / +1181; 0.5: -38 / +45 / +308; 0.7: -49 / +3 / +132; 0.9: -59 / -24 / +50; 1.0: -60 / -28 / +40. At slope 1 the error crosses zero at about 0.7 (truth 0.69); the slope had the larger impact over these ranges (per log unit the two matter equally; a wrong slope cannot be fixed by the reliability).
- Region = union of the 95% credible intervals over the reliability range, slope fixed. Point-estimate intervals alone under-cover (range [0.6, 0.8] contains the truth in 10% of replicates) because sampling noise is left out.
- Linear RC, slope 1: truth inside the region in 100% (A [0.6, 0.8], width 161% of truth), 100% (B [0.4, 0.95], width 295%), 90% (wrong low, 450%), 80% (wrong high, 107%); effect positive in all. Wrong slope: assumed 0.7 covers only 0-60% (narrow); assumed 1.4 covers 80-90% but is 6-50 times the truth in width.
- Spline RC (slope 1), curve over a = 7..12: pointwise coverage 95-100% for A and B, whole trimmed curve inside 80-100% (linear truth) and 90% (nonlinear truth); wrong high 88% / 85% pointwise, whole curve 70% / 50%. Naive's own band: whole curve inside 70% (linear) and 20% (nonlinear). ATE region (nonlinear truth) contains the truth in 100% for A and B but excludes zero in only 40% / 10%. Bands are tight for a about 7-13 and fan out at the ends (extrapolation of the spline from the calibrated exposure).
- Spline RC slope grid (`stan/scripts/spline_rc_slope.R`, `spline_rc_slope_summary.R`; output `output/stan/spline_rc_slope_c`; 10 replicates, true slope 1, assumed slopes 0.7 and 1.4, slope 1 from `spline_rc_grid`). The calibrated exposure is rescaled as mean + (calibrated - mean)/slope: only the spread changes and the location is kept (offset beta_Z0 assumed 0). A first version that simply divided by the slope shifted the exposure location (mean about 10 to about 7), so the evaluation grid a = 5..15 was extrapolated by the spline and the ATE exploded (7 to 60 times the truth); that run is superseded (`output/stan/spline_rc_slope`).
  - Linear truth, reliability range B [0.4, 0.95]: slope 0.7: median ATE 0.72 of truth, region contains truth 100%, width 200% of truth, pointwise curve coverage 97%; slope 1: 1.03, 100%, 372%, 100%; slope 1.4: 1.66, 100%, 1521%, 97%. Containment at the wrong slopes is mostly due to wide bands; the median is biased in the expected direction.
  - Nonlinear truth, range B: slope 0.7: median ATE about -0.12 of truth (near zero or negative), region contains truth 70% (range A: 10%), width 268%, curve coverage 85%; slope 1: 0.98, 100%, 529%, 98%; slope 1.4: 3.2 times truth, 80% (range A: 60%), width 3914%, curve coverage 93%.
  - Reading: the whole curve is more robust to a wrong slope than the ATE (a difference of two points on a sinusoid, whose shape is distorted by stretching or compressing the exposure). With the wrong slope the ATE region either fails (nonlinear, slope 0.7) or is too wide to be informative (slope 1.4). Re-centring assumes the location is right; a wrong offset was not tested.
- Sign of the effect is the one robust conclusion; the size depends on the reliability and slope assumptions.

## Recomputed with ATE = theta(12) - theta(8), curve first (2026-11-30)

Why: theta(6) and theta(14) are about 2 SD from the mean of A, where only 5-15 of 100 areas lie. The Josey-shape oracle (true A known) overestimated theta(6) by 1.7-1.9 times at every df (5-10) and knot placement (quantile or equally spaced), so its ATE(14 - 6) was 0.4 of the truth (`stan/scripts/josey_oracle_df.R`). Correction (2026-12-05): this was first read as a data limit; the main cause is that the data include an exposure x x1 interaction which the additive spline outcome model omits. The sinusoidal scenario is set aside for now, and its results in these notes are affected by this misspecification. The two-point ATE is a convention (a continuous exposure has no single ATE), so the contrast now sits inside the data (a = 8 and 12, about +-1 SD) and the curve over a = 7..13 is the headline. The curve metrics are trimmed to 7..13 (before: 7..12). Everything below the SIMEX decision was rerun with 10 replicates (same seeds); the old 6-14 outputs are in `output/stan/archive_ate6_14/`, the numbers in earlier sections of these notes use the 6-14 contrast and are superseded by this section. Driver: `stan/scripts/run_all_c812.sh`; summaries in `output/summaries_c812/`. Not rerun: latent-model sensitivity v3 (still 6-14), `rc_simex.R`, `spline_rc_simex.R` (superseded by the grids), SIMEX.

Caution for the nonlinear (linear + sine) truth: theta(12) - theta(8) = -0.020 (small, negative), so "% of truth" metrics are not meaningful there; read that truth by its curve.

**Linear RC (linear truth, ATE truth 0.0286; `rc_grid.R`, now also saves the curve band).**
- Mean % ATE error by assumed reliability (slope 0.7 / 1 / 1.4): lambda 0.3: -25 / +134 / +885; 0.5: -38 / +41 / +274; 0.7: -47 / +9 to +2 / +125 to +150; 0.9: -55 / -15 / +72; 1.0: -60 / -28 / +39. The error crosses zero at about lambda = 0.7 for slope 1 (true 0.69). The slope matters at least as much as the reliability over the ranges tried: moving the slope 0.7 to 1.4 at reliability 0.7 swings the error by about 190 points, the reliability 0.5 to 0.9 at slope 1 by about 56; the effect scales as slope / reliability, so per log unit they are comparable, and the slope looks larger because it was stressed over a wide range with no information to bound it. A wrong slope cannot be repaired by any reliability value (the error keeps one sign for every reliability in the grid). The spline version, which re-centres the exposure, is milder (ATE over truth 0.76 / 1.07 / 1.51 for slope 0.7 / 1 / 1.4).
- Region (union of 95% bands, slope 1): contains the truth in 100% for [0.6, 0.8] (width 150% of truth), [0.5, 0.9] (192%), [0.4, 0.95] (252%); 90% wrong low [0.3, 0.55] (337%); 80% wrong high [0.85, 1] (104%). Zero is excluded in 100% (it was 40-70% with the 6-14 contrast). Wrong slope: assumed 0.7 contains the truth in 0-10%; assumed 1.4 in 70-90% but with width 5-13 times the truth.
- Point-only interval over [0.6, 0.8] contains the truth in 10% (sampling noise omitted), over [0.4, 0.95] in 90%.

**RC ranges against benchmarks (linear truth, `rc_simex_scen.R`, `linear_benchmarks.R`; median-based % error / RMSE / band contains truth / band width).**
A [0.6, 0.8]: +2 / 28 / 100% / 124. B [0.4, 0.95]: +6 / 30 / 100% / 172. C wrong low: +65 / 79 / 80% / 240. D wrong high: -22 / 31 / 80% / 93. E vague [0.05, 1]: +36 / 51 / 100% / 3458 (uninformative). Oracle +4 / 28 / 90% / 98. Naive -34 / 39 / 50% / 79. RC with a plausible range matches the oracle; a wrong-low range overshoots without limit, wrong-high is bounded by the naive error.
- Overdispersed counts (NB size 20): RC A -12 / 34, B -8 / 34, C +44 / 68, D -33 / 41, E +18 / 46; latent model B -2 / 33; oracle -13 / 24; naive -44 / 48.

**Spline RC grid (`spline_rc_grid.R`, slope 1, df 5; curve over a = 7..13).**
- Linear truth: ATE band contains truth 100% (A, B), 80% (C, D); excludes zero 70% (A, B). Pointwise curve coverage: A 0.96, B 1.00, C 0.91, D 0.87, wide 1.00; whole curve inside 80% / 100% / 70% / 60% / 100%. Oracle: pointwise 0.93, whole curve 80%; naive: 0.87 and 70%.
- Nonlinear truth: pointwise coverage A 0.96, B 0.97, C 0.94, D 0.86, wide 1.00; whole curve 80% / 80% / 70% / 50% / 100%. Oracle 0.90 / 50%; naive 0.80 / 20%.
- Median ATE over truth (linear): oracle 1.16, naive 0.57, RC at lambda 0.5 / 0.7 / 0.9 / 1.0: 1.40 / 0.99 / 0.74 / 0.66.

**Spline slope grid (`spline_rc_slope.R`, re-centred as mean + (calibrated - mean) / slope; `spline_rc_slope_summary.R`).**
- Linear truth, range B: median ATE over truth 0.76 (slope 0.7), 1.07 (slope 1), 1.51 (slope 1.4); region contains truth 100% in all (bands widen with the slope: 214%, 291%, 397%); pointwise curve coverage 0.97 / 1.00 / 0.97.
- Nonlinear truth, range B: curve coverage 0.87 (slope 0.7), 0.97 (slope 1), 0.90 (slope 1.4); median ATE ratio 0.89 / 0.96 / 0.33 (not meaningful: truth near zero).
- A first version that divided by the slope without re-centring shifted the exposure location and the spline extrapolated (ATE 7-60 times the truth): superseded.

**Offset check (`offset_check.R`; Z = delta + A + ..., methods assume beta_Z0 = 0; delta = -1, 0, +1; range B).**
- Linear RC (linear truth): median ATE over truth 1.30 / 1.15 / 1.03; spline RC (linear truth) 1.12 / 1.07 / 0.96 with curve coverage 0.94 / 1.00 / 0.93.
- Spline RC (nonlinear truth): curve coverage 0.80 / 0.97 / 0.84. A wrong offset shifts where the curve is evaluated, which moves the peaks of a sinusoid; it matters for the shape and little for the linear ATE. Nothing in the data identifies the offset.

**Naming (2026-12-01):** this curve form is now called "sinusoidal" (shape adapted from Josey et al. 2023, effect scaled by 0.4). Code key `out_form = "sinusoidal"`; `"josey"` is kept as an identical alias so older scripts and result files (dgp column "josey") still work. Not the same as `out_form = "nonlinear"` (linear trend plus one sine wave).

**sinusoidal shape (`out_form = "sinusoidal"/"josey"`: 0.10(a - 8) - 0.30 cos[pi(a - 6)/4] - 0.5 - 0.10(a - 10) x1, i.e. Josey's effect scaled by 0.4; spline df = 6; ATE truth 0.0327).**
- Oracle median ATE / truth 0.92 (band contains truth 90%, pointwise 0.86, whole curve inside 40%); naive 0.48 (70%, 0.76, 10%). RC at lambda 0.3 / 0.5 / 0.7 / 0.9 / 1.0: 1.46 / 0.96 / 0.71 / 0.62 / 0.58.
- Regions: A [0.6, 0.8] contains truth 100%, width 151%, excludes zero 70%, pointwise 0.86, whole curve 30%; B [0.4, 0.95] 100%, 227%, 50%, 0.94, 60%; C wrong low 100%, 308%, 60%, 0.94, 60%; D wrong high 70%, 118%, 50%, 0.81, 20%; wide 100%, 319%, 40%, 0.97, 80%.
- With 10 replicates coverage moves in steps of 10 points; the oracle's whole-curve rate of 40-50% shows that the 95% band is anti-conservative for the whole curve. Wrong-high ranges under-cover consistently.

## Spline comparison: plug-in RC, imputation RC and the latent spline model (2026-12-01)

Files: `stan/scripts/spline_compare.R`, `spline_compare_summary.R`, `stan/models/gcomp_latent_exposure_D_reliab_spline.stan` (latent natural-spline model, slope 1, offset 0, rel ~ U(0.4, 0.95)), `out_form = "null"` (no effect) and `"josey"` in `gen_data.R`; output `output/stan/spline_compare`, summary `output/summaries_c812/spline_compare_summary.txt`. 10 replicates, 100 areas, df = 5, ATE = theta(12) - theta(8), curve over a = 7..13, RC lambda grid 0.4-0.9 (step 0.1); imputation RC: 4 draws of A ~ N(Ahat, lambda(1 - lambda) tau^2) per lambda, outcome model refitted on each, draws pooled.

Linear truth (ATE error % / band contains truth / excludes zero / pointwise curve coverage / whole curve inside / curve RMSE %):
- oracle +16 / 70% / 90% / 0.91 / 70% / 12; naive -36 / 70% / 70% / 0.87 / 70% / 14; latent +13 / 100% / 70% / 0.96 / 80% / 15.
- plug-in RC A [0.6, 0.8] +2 / 100% / 70% / 0.96 / 80% / 14; B [0.4, 0.9] +10 / 100% / 70% / 1.00 / 100% / 14; wrong low +60 / 80% / 100% / 0.91 / 70% / 19; wrong high -23 / 80% / 70% / 0.87 / 60% / 14.
- imputation RC A -27 / 100% / 40% / 0.94 / 80% / 13; B -26 / 100% / 10% / 0.97 / 90% / 13; wrong low -25; wrong high -30.

sinusoidal shape: oracle -17 / 80% / 90% / 0.81 / 20% / 21; naive -50 / 50% / 60% / 0.79 / 10% / 34; latent -25 / 100% / 60% / 0.83 / 30% / 27; plug-in A -32 / 100% / 70% / 0.86 / 30% / 28; B -27 / 100% / 40% / 0.93 / 60% / 28 (band width 98% vs 60% for the oracle); wrong low +1 / 100% / 60% / 0.89 / 50% / 29; wrong high -44 / 70% / 50% / 0.79 / 20% / 30; imputation RC A -47, B -51, wrong low -55, wrong high -47 (excludes zero 10-40%; curve RMSE 31-40).

Null truth (beta_A = 0, flat curve; absolute): every method's ATE band contains 0 in 90-100% of replicates and excludes it in 0-10% (naive 10%, plug-in wrong high 10%); pointwise curve coverage 0.93-1.00 (whole curve inside 80-100%). No false signal.

Findings:
- The imputation RC as built does not help; it is attenuated (ATE -26% on the linear truth whatever the range, -47% to -55% on the sinusoidal shape) and loses power (excludes zero in 10-40%). Reason: the imputations are drawn from p(A | Z, X) without the outcome. For an outcome-blind draw A* = Ahat + e (e independent of Y), the slope of Y on A* is beta * Cov(A, Ahat) / Var(A*) = beta * lambda, the same attenuation as the naive fit on Zt, while the plug-in Ahat alone gives beta exactly. So the imputation must condition on Y to be proper (as the latent model does through the outcome likelihood); my earlier expectation that outcome-blind imputation would repair the tails was wrong. Not a verdict on imputation methods in general.
- Plug-in spline RC is the usable RC version: close to the oracle and the latent model on bias and curve error, with higher coverage mostly because its region (union over lambda) is wider.
- The latent spline model is similar to plug-in RC in accuracy (Josey curve RMSE 27 vs 28; ATE -25 vs -27/-32) and slightly better calibrated than the oracle; but 3 of 10 fits per non-null DGP had R-hat > 1.05 (one > 1.1; worst 1.41, minimum ESS 7) and each fit takes about 4 minutes versus seconds for RC. Among converged fits only (n = 7): linear +3%, Josey -17%.
- (Set aside 2026-12-05: omitted exposure x x1 interaction.) Neither method fixes the bias on the sinusoidal shape: even the oracle underestimates the ATE (-17%) and covers the whole curve in only 20% of replicates (10 replicates).
- Cost: plug-in RC is cheapest; the latent model is 20-50 times slower.

### Outcome-conditioned imputation RC ("RC_impute2", 2026-12-01)

Files: `stan/R/spline_rc_impute.R`, `stan/scripts/spline_impute_compare.R` (output `output/stan/spline_impute`), merged into `spline_compare_summary.R`; one-replicate checks `test_impute*.R`. Method: data augmentation without a new Stan model. Per lambda and chain: start at Ahat; 4 rounds of (fit the outcome model on the current imputed A, take one posterior draw of beta0, beta_A, beta_X, phi, redraw every A_i by sampling-importance-resampling from N(Ahat_i, lambda(1 - lambda) tau^2) with weights from the Poisson likelihood of Y_i); a final fit on the last imputation gives the theta draws; 3 independent chains pooled per lambda. Same replicates, DGPs, lambda grid and ranges as the comparison above. Burn-in refits use 2 chains x 600 iterations (their low-ESS warnings are harmless: each supplies one parameter draw); the final fit is what is judged: max R-hat 1.016, min ESS 411, no fit with R-hat > 1.05 (the latent model: max 1.41, min ESS 7).

ATE error % / band contains truth / excludes zero / pointwise curve coverage / whole curve inside / curve RMSE % (plug-in RC in brackets):
- Linear truth: A [0.6, 0.8] -1 / 100% / 40% / 0.93 / 60% / 13.5 (+2 / 100% / 70% / 0.96 / 80% / 13.6); B [0.4, 0.9] +2 / 100% / 40% / 1.00 / 100% / 13.6 (+10 / 100% / 70% / 1.00 / 100% / 13.9); wrong low +31 / 100% / 80% / 0.96 / 80% / 15.7 (+60 / 80% / 100% / 0.91 / 70% / 18.6); wrong high -25 / 90% / 70% / 0.90 / 60% / 14.6 (-23 / 80% / 70% / 0.87 / 60% / 13.5).
- sinusoidal shape: A -34 / 90% / 50% / 0.87 / 40% / 26.7 (-32 / 100% / 70% / 0.86 / 30% / 27.7); B -30 / 90% / 30% / 0.91 / 60% / 27.1 (-27 / 100% / 40% / 0.93 / 60% / 27.8); wrong low -12 / 90% / 40% / 0.89 / 40% / 29.3 (+1 / 100% / 60% / 0.89 / 50% / 28.8); wrong high -43 / 70% / 50% / 0.81 / 20% / 29.0 (-44 / 70% / 50% / 0.79 / 20% / 29.6). Oracle -17, latent -25, naive -50.
- Null truth: no false signal (excludes zero 0-10%; pointwise coverage 0.94-1.00), same as every other method.

Findings:
- The attenuation is fixed. Outcome-blind imputation gave -26% (linear) and -47 to -55% (Josey) whatever the range; conditioning on Y gives about 0% (A, B) on the linear truth and -30 to -34% on the sinusoidal shape, in line with the plug-in and the latent model. This confirms the explanation (slope beta * lambda without Y).
- It does not beat the plug-in RC in accuracy: the ATE errors and curve RMSEs differ by about 1-3 points, which is within the noise of 10 replicates. On the sinusoidal shape the curve RMSE is the same as the latent model (27 vs 26.5). The plug-in approximation (ignoring Var(A | Z, X)) is adequate at these reliabilities.
- Two differences worth watching, not yet established: the wrong-low range overshoots less (+31 vs +60 on the linear truth, -12 vs +1 on Josey), and the effect is called significant less often (linear A: 40% vs 70%; B: 40% vs 70%). Both are the sort of shift one expects from drawing A given the outcome (the imputed A absorbs part of the over-correction), but with 10 replicates a 30-point gap in "excludes zero" is 3 replicates.
- Sampler: clean (R-hat 1.016), unlike the latent model, and it is the cheaper way to get joint-model-like behaviour: about 4-6 minutes per dataset for the whole lambda grid (6 lambdas x 3 chains x 5 fits), against about 4 minutes for one latent fit (the latent model needs no grid), so it is not cheaper than the latent model. The practical case for it is robustness of the sampler, not speed.
- Conclusion for the thesis: the plug-in RC is the method to present; the imputation version shows that the plug-in is not losing anything important (and corrects the earlier failed attempt).

## Decisions and open items (2026-11-30)

- Decided (later 2026-11-30): ATE = theta(12) - theta(8) and the curve over a = 7..13 are the headline; the 6-14 contrast was dropped (data-sparse tails); all RC-era studies recomputed (section above). Earlier: keep the A scale (no surrogate-unit ATE); keep beta_A = 0.1; milder populations and the rate estimand; no validation subsets for now; drop SIMEX; focus on RC with a reliability grid and regions; ATE reported as mean and median (median where the slope prior has a heavy tail).
- Open: ATE for sinusoidal truths is a weak target (use the curve); the offset-and-slope sensitivity of the spline RC is shown only at 10 replicates; latent spline comparator; Josey's exact sinusoidal exposure-response; second surrogate or validation data as later extensions; more replicates (50-100) and the cluster before claiming coverage; whether the supervisor prefers the region, the grid, or both as the main display; spatial-exposure model sampling.
