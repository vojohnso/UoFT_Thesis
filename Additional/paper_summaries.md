# Paper summaries (one document, 2026-12-02)

Each section: what the paper does, what is in it that matters to us, and a clearly labelled "my reading" for how it maps to our work. Text was extracted from the PDFs in `sources_raw/` (section 5 from PubMed Central); where a table or figure could not be read from the text it is said so.

Contents: 1. Zou et al. 2026 (Stat Med). 2. Josey et al. 2023 (JABES). 3. McCandless & Somers 2019 (SMMR). 4. Innes et al. 2021 (Epidemiol Rev). 5. Nab & Groenwold 2021 (Global Epidemiology). 6. Agogo et al. 2016 (BMC Med Res Methodol). 7. Dellaporta & Damoulas 2026 (arXiv 2306.01468v3).

---

# 1. Zou, Hu, Ricciuto, Deneau & Liu (2026), Bayesian sensitivity analysis for causal estimation with time-varying unmeasured confounding

*Statistics in Medicine* 2026 (received 12 Jun 2025, revised 13 Jan 2026, accepted 26 Feb 2026), 14 pages, plus the supplementary materials (8 pages). Kuan Liu is the corresponding and last author. This is the published version; I first read arXiv v1 (2506.11322), and the two agree on the methods and on the main simulation numbers. The published version adds the material listed in section 1.7.

## 1.1 What the paper is about

Unmeasured confounding of a time-varying binary treatment (J visits, continuous or binary end-of-study outcome Y). It is not about measurement error. The estimand is the contrast between two treatment histories (always vs never treated, E[Y(1,1,1)] - E[Y(0,0,0)]). Two Bayesian sensitivity analyses are developed and compared:

1. **Bayesian latent-variable approach (BSA).** A latent confounder U_ij enters every submodel (treatment, measured confounders, U's own model, outcome). The coefficients on U are the **bias parameters** {alpha_U, gamma_U, tau_U, beta_U}, given independent priors. U is imputed at each MCMC iteration, but the g-computation integrates U out using its posterior given its past, past treatment and the measured variables (not the imputed values), then averages over subjects (Bayesian g-formula, eq. 3, Keil et al. 2018).
2. **Bayesian sensitivity-function approach.** No latent variable. The sensitivity function c(j, a, x) is the net difference in the potential outcome between those who received a_j at visit j and those who received 1 - a_j, with the same history (eq. 4). It is zero under sequential ignorability. The bias in the average potential outcome is a known functional of c (eq. 5-7), so replacing Y with Y_SF = Y - sum_j c(j, ...) P(1 - a_j | ...) (eq. 8) removes it (Appendix). Y_SF goes into a **Bayesian marginal structural model** (importance weights for treatment assignment) with the **Bayesian bootstrap** (Dirichlet(1, ..., 1) weights) for uncertainty (eq. 9-11, Saarela et al.). The authors say this is a loss-based, semi-parametric Bayesian procedure, not a fully generative one (Robins, Hernan and Wasserman's commentary).

Both are plug-in estimation over a researcher-specified range for the unidentified confounding.

## 1.2 Identification and computation (Section 3.1.1-3.1.2, new relative to v1)

- The bias parameters are **not point identified**; the identification region of the causal estimand is not a singleton and the posterior does not collapse to a point as n grows. In Gustafson's transparent parameterisation, the parameters split into an identified part (phi_I) and a non-identified part (phi_NI, the bias parameters). The limiting posterior is the prior on phi_NI given phi_I pushed through the estimand, so **the influence of the prior does not vanish with n**.
- Computation: partially identified models can mix poorly (Gustafson calls computation the "bottleneck"). The authors therefore check convergence on the causal estimands (APO, ATE) rather than on every parameter, and recommend extra care and informative priors when more visits are involved.
- Discussion: the "folk theorem" of Bayesian computation (when computation struggles, revisit the model, i.e. the parameterisation, scale or prior regularisation, instead of running longer chains).

## 1.3 How the bias parameters get their values

- **Latent approach:** independent uniform priors. Simulation: Unif(-2, 2) on the log-odds scale for the treatment-model bias parameters (odds ratios 0.14 to 7.39); the outcome-model bias parameters get Unif(-10, 10), "scaled to match the simulated true value" (details in the supplement); intercepts Unif(-5, 5) in the application. If expertise or external data exist, centre and scale the priors on interpretable quantities; otherwise weakly informative priors (Cauchy, t).
- **Sensitivity function:** (i) subject-matter knowledge, as a scalar or a function of covariates; (ii) natural bounds (range of the outcome; [-1, 1] for a binary outcome); (iii) residual confounding left in the outcome model (an R^2 in Hu et al.). Simulation: first the **true** c is plugged in, then c is drawn from Unif(true c +/- h * sigma_hat), h = 2, sigma_hat the residual SD of the outcome model. Application: c ~ Unif(c_hat -/+ h * sigma_Y), h in {1, 2}; noninformative version centred at 0 with h = 2.
- **Calibration from a measured template variable (Section 5.1.1):** use a variable that is measured (Metavir fibrosis stage) as a stand-in for the unmeasured confounder; fit the treatment and outcome models with it; set each bias parameter ~ Unif(lambda_hat - kappa * se, lambda_hat + kappa * se), **kappa = 2** by default (about a 95% Wald interval), and repeat over other kappa to show stronger or weaker informativeness. The sensitivity-function centres come from parametric g-computation with the template treated as observed (supplement Tables S3 and S4: for example alpha_1U = 0.133 (SD 0.426), beta_U1 = 0.135 (SD 0.167); centres c_hat between -0.022 and 0.029 with sigma_Y = 0.93).

## 1.4 Simulation design (supplement, section 1)

Three visits, n = 500 or 1000, 1000 replications. Outcome Y | A3, X3, U ~ Normal(10 - 4A3 - 3A2 - 2A1 - X1 - 2X2 - 3X3 + U-terms, SD 2); treatments logistic in measured and unmeasured confounders; U and X evolve with the previous treatment. Settings: one time-varying binary U; one time-varying continuous U (Normal(0.5, 2)); two U (one binary, one continuous with weak coefficients 0.1); one time-invariant binary U; no U. Estimators: MSM with U (best case), MSM without U (worst case), sensitivity function with frequentist MSM and with Bayesian MSM (true c, and the h = 2 version), BSA with a time-invariant U, BSA with a time-varying U. Metrics: mean, relative bias (RB), empirical SD (ESD), average SE (ASD), 95% coverage (CP). JAGS (25,000 burn-in + 25,000 iterations, thin 5).

## 1.5 Results (n = 500 unless stated; RB in %, CP in %)

| Setting (true ATE) | MSM, U omitted | SF, Bayes MSM (true c) | BSA time-invariant U | BSA time-varying U |
|---|---|---|---|---|
| Time-varying binary U (-10.27) | -11.76 / 43.7 | -0.64 / 97.6 | -3.06 / 97.1 | +4.90 / 99.1 |
| Time-varying normal U (-9.74) | -7.35 / 60.6 | +0.52 / 98.1 | -3.49 / 98.1 | +1.55 / 99.9 |
| Two U, binary + normal (-10.40) | -13.88 / 30.8 | -1.70 / 97.1 | **+88.17 / 40.0** | +1.87 / 99.3 |
| Binary U, n = 1000 (-10.27) | -11.72 / 18.4 | -0.56 / 99.3 | -1.99 / 93.1 | +5.88 / 96.8 |
| Time-invariant binary U (-9.62; supplement S1) | -10.56 / 38.2 | -3.65 / 89.4 | -3.88 / 97.2 | +3.54 / 99.4 |
| No U (-9.30; supplement S1) | (MSM -0.07 / 94.5) | +1.84 / 95.1 | +2.85 / 98.8 | +6.08 / 99.2 |

- Average SE over empirical SD for the time-varying BSA is about 1.7-2.3 (for example SD 0.91 vs SE 1.58; 0.48 vs 1.11): the vague-prior BSA is conservative. With the h = 2 sensitivity function the SE rises from 0.57 to 1.15 and coverage goes to 100%.
- Going from n = 500 to n = 1000 does **not** shrink ESD or ASD much, as expected under partial identification.
- The sensitivity function is the most efficient because the true c is supplied: its good performance is a best case.
- The time-invariant BSA fails (+88%, CP 40%) when two time-varying confounders generate the data: a wrong latent structure, not a wrong prior.

## 1.6 Application and conclusions

Pediatric PSC registry, n = 377 (322 never on oral vancomycin, 19 only in year 1-2, 36 throughout), outcome ln(GGT) at 2 years, always vs never treated (Table 2): MSM -0.20 (SD 0.22), sensitivity function -0.18 to -0.21, BSA -0.23 to -0.24, MSM including the template -0.22. The estimate is robust to the plausible residual confounding by fibrosis stage (illustration only, no clinical claims).

Conclusions: the latent approach gives interpretability and can use external data but needs correct parametric models; the sensitivity function is efficient but needs the right guess and is harder to explain; **run both** and discuss with clinical collaborators. Stated gaps: no misspecified outcome model (nonlinear terms), no skewed latent confounder; BART is future work.

## 1.7 Published version vs arXiv v1, and `paper_notes.md`

Every item in `paper_notes.md` is now verified against the published text: the folk theorem, partial identification and prior influence not vanishing, kappa = 2 with a measured template, h in {1, 2}, Unif(-5, 5)/Unif(-2, 2) in the noninformative application, Unif(-10, 10) for the outcome-model bias parameters scaled to the simulated truth, convergence judged on the causal estimand, the 88% / 40% failure, conservativeness, JAGS settings. arXiv v1 lacks several of these (it had h = 1, Uniform(-10, 10) as the application prior, n = 401 in the application), so **cite the published version**. The supplement exists and was read (data-generating process, Tables S1-S4).

## 1.8 My reading: how it maps to our work (not the paper's claims)

- **Two approaches, two of our methods.** Our joint latent-exposure model plays the latent-variable role (a model for the unobserved quantity, priors on the unidentified parameters, integrate it out). Our regression calibration is the plug-in role: correct the estimate using a bias parameter (the reliability) from a stated range, no latent variable. The advice to run both is what our spline comparison did.
- **Their identification statement is ours.** Our reliability, slope and offset are the non-identified part; tau^2, gamma and beta_Z2 are the identified part. Their result that prior influence does not vanish with n matches the reliability prior in our latent model.
- **Their folk theorem matches our computation finding.** The latent spline model had 3 of 10 fits with R-hat > 1.05 (worst 1.41, ESS 7) because of the ridge in the unidentified direction; the RC grid avoids it by fixing the parameter. Their advice (check convergence on the estimand) is the one to adopt: we report R-hat on theta.
- **Their kappa / template idea is a possible source for our reliability range.** They calibrate the range from a measured stand-in. For us the analogue would be a validation study of satellite or model PM2.5 vs monitors, which is the open question 2 in `meeting_summary.md`.
- **Best case vs our wrong-range runs.** They give the sensitivity function its true value (then h = 2 widening); we also ran wrong-low and wrong-high ranges, which they do not.
- **Vague priors buy coverage with width**, as our wide regions do (coverage up as width grows). The no-U row (RB 6%, CP 99%) is the same kind of check as our null scenario.
- **Differences:** their bias parameters describe something added to the model (a confounder); ours describe the measurement link. Their treatment is binary and the outcome Normal; ours is continuous exposure and Poisson.

---

# 2. Josey, deSouza, Wu, Braun & Nethery (2023), Estimating a causal exposure response function with a continuous error-prone exposure: a study of fine particulate matter and all-cause mortality

*J Agric Biol Environ Stat* 28(1):20-41 (author manuscript, 23 pages). Code: github.com/kevjosey/causal-me. The supplement (S1 sampler, S2 smoothing, S3 data generation, S4 extra simulation) was **not** supplied; statements about it below come from the main text only.

## 2.1 What the paper does

Estimates a causal exposure-response function (ERF) theta(a) = E[Y(a)] when the exposure is a continuous, error-prone, model-predicted PM2.5. Method: a multiple-imputation framework that samples the true area-level exposure A_i jointly with the exposure, outcome and spatial models by MCMC, then smooths the resulting outcome-model output into an ERF.

- **Data structure.** Cells (1 km grids) nested in clusters (ZIP codes). Outcome Y_i (death counts) with offset N_i (person-years), the rate Y_i / N_i; covariates X_i. True cluster exposure A_i is latent for all clusters; true cell exposures S_ij are observed only at monitor cells; error-prone predictions S~_ij exist everywhere; the observed cluster exposure is Z_i = mean_j S~_ij; land-use features W_ij help calibration.
- **Error model.** Composite error U_ij = (S~_ij - S_ij) [prediction error, Berkson] + (S_ij - A_i) [aggregation error, classical] (eq. 1). Assumptions: conditionally independent across cells given A_i, W_ij; homoscedastic with variance omega^2. Bayesian model: A_i | X_i, phi_i ~ N(mu_A(X_i, phi_i), sigma^2); S_ij | A_i ~ N(A_i, omega^2) (the cells are **replicates** of A_i); phi has a Leroux CAR prior on the exposure model (so the spatial effect sits in the exposure model, not the outcome); optionally a calibration model S_ij | S~_ij, W_ij ~ N(mu_S, tau^2) using the validation monitors.
- **Joint likelihood (eq. 2):** outcome model x GPS (exposure) model x EPE (error) model. Inverse-gamma(0.001, 0.001) variances, rho ~ U(0, 1), N(0, 10^6) coefficients.
- **Outcome model:** BART for mu_Y(A, X) (Gaussian, error psi^2 / N_i); a parametric log-linear Poisson model is used in the simulation for comparison.
- **ERF estimate:** the pseudo-outcome (eq. 4) xi = Y - mu_Y(A, X) + integral of mu_Y(A, x) dP(x) is smoothed by kernel-weighted local regression on a grid of a; L << K thinned imputations are combined by Rubin's rules, with the Kennedy et al. 2017 asymptotic standard error. The final estimator is a multiple-imputation estimator, not a formal posterior.
- **Congeniality (Section 3.3, the most relevant part for us).** The imputation of A must **condition on the outcome**; otherwise the imputation and analysis models are uncongenial and the ERF is biased (Meng 1994). So the joint model feeds Y into the draw of A. This conflicts with the "cutting feedback" advice for propensity scores (Zigler et al.), so they drop the GPS adjustment from the doubly robust pseudo-outcome and show in a small simulation (S4) that it makes almost no difference.

## 2.2 Simulation (Section 4)

Four methods: naive (Z as truth), single-imputation regression calibration (corrects prediction error only), and two multiple-imputation versions (BART outcome; correctly specified log-linear Poisson). 500 replications; n in {400, 800}, m in {5n, 10n} cells, tau^2 (prediction error) and omega^2 (classical error) in {0, 1, 2}; component-model misspecification following Kang & Schafer; pointwise estimates at 201 values of a in [6, 14]; relative bias, RMSE, coverage averaged over the curve and at a = 11. The simulation sets phi = 0 (no spatial exposure effect) both in the data and the fitted model. Bandwidth h = 0.2 (n = 800), 0.4 (n = 400). Tables and figures could not be read from the extracted text, so the numbers below are the authors' text claims.

Results (text): (i) regression calibration and multiple imputation agree when there is no classical error; RC deteriorates when classical (aggregation) error is present, multiple imputation stays accurate. (ii) Prediction error is Berkson, so correcting it has a negligible effect unless E[S~ | A] != A, where the naive approach is the most biased. (iii) The correct log-linear outcome model with multiple imputation attains nominal 95% coverage; BART under-covers (known BART variance under-reporting) and is biased at some points, but it is robust to outcome-model misspecification as long as the GPS is right. (iv) A misspecified GPS raises bias in all methods; the GPS appears more important than the outcome model. (v) Some bias remains at the ends of the exposure range (a = 6 and 14) for every method, typical of local regression. (vi) Accuracy improves with n and m.

## 2.3 Application and discussion

n = 28,626 ZIP-code-years in New England, m = 2,395,588 grid-years, 83 monitor cells in 75 ZIP codes as validation; Medicare 2000-2012 (as in Wu et al. 2019). Fit with the spatial term sampled; 5,000 draws thinned by 50 after 5,000 burn-in, L = 100. The corrected ERF is steeper at low PM2.5 (mortality rate about 4.7% at 5 ug/m3 to 5.0% at 15 ug/m3, steepest from 5 to 10). The three curves are close because the estimated classical variance is tiny (omega^2 about 0.0187) compared with the prediction-error variance (tau^2 about 1.34): little classical error, little attenuation. Limits stated: non-differential error, homoscedastic and independent errors, interference between ZIP codes ignored, no flexible GPS or EPE models, Gaussian BART.

## 2.4 My reading: how it maps to our work (not the paper's claims)

- **Their error is identified; ours is not.** The cells give replicates of A_i (hence omega^2) and the monitors give validation data (hence E[S | A] = A is checked). We have one surrogate per area, so the reliability, slope and offset are not identified: this is why we need a range. Their assumption E[S_ij | A_i] = A_i is our slope = 1, offset = 0 assumption, which for us is untestable. This is the single largest difference and a useful sentence for the thesis ("their design provides the information our design lacks").
- **Congeniality explains our imputation result.** We found outcome-blind imputation gives slope beta * lambda (the naive attenuation), and the outcome-conditioned version removes it. That is exactly their congeniality requirement, reached independently; cite it as the reason our RC_impute2 conditions on Y.
- **What they do and we do not:** BART outcome model and kernel smoothing (ours: natural splines); a joint model that fits the error parameters; a spatial term in the exposure model. What we do that they do not: classical error with unidentified parameters handled by a range, regions over the range, wrong-range runs, a null scenario.
- **Their curve metrics match our headline.** Relative bias, RMSE and coverage over a grid of a, plus a single point; ends of the support are biased for every method (our Josey-shape finding: even the oracle shrinks the curve at the ends and the whole curve stays inside in only 20% of replicates).
- **DGP source.** `paper_notes.md` borrows their exposure N(10 + ..., 4), the cosine exposure-response shape, n = 400/800, 500 replications and offsets Uniform(10, 1000) (S3.1). The offset detail is in the supplement, which I could not check here.
- **Their application warns about the thesis.** With little classical error the corrected and uncorrected curves are close; a correction matters only if the error is large relative to the signal, which is also what our reliability range says (reliability near 1 means little correction).

---

# 3. McCandless & Somers (2019), Bayesian sensitivity analysis for unmeasured confounding in causal mediation analysis

*Statistical Methods in Medical Research* 28(2):515-531 (online 2017, DOI 10.1177/0962280217729844). Supplementary Tables A1-A2 (n = 1000 and 5000) are not in the PDF. Tables 5 and 6 below are read from the text and are reliable; figures are not.

## 3.1 What the paper does

Sensitivity analysis for unmeasured confounding in a mediation analysis with a survival outcome (natural direct and indirect effects on the log hazard ratio scale, VanderWeele's product-of-coefficients formulas). It is a Bayesian extension of VanderWeele's sensitivity analysis, indexed by **four bias parameters** for one latent binary confounder U that confounds the exposure-outcome, mediator-outcome and exposure-mediator relationships at once:

- Outcome T | X, M, C, U ~ Weibull with log-hazard linear in (X, M, C) plus **delta_U** U (log hazard ratio of U);
- Mediator M | X, C, U ~ Normal with mean linear plus **gamma_U** U (log rate ratio);
- U | X, C ~ Bernoulli(expit(**alpha_0** + **alpha_X** X)): prevalence and the log odds ratio of X with U (U independent of C given X).

Priors on the four bias parameters: independent Uniform(mean -/+ width), eq. 9. In the application the means are 0 and the common half-width is Delta in [0, 1]: Delta = 0 is the naive analysis; Delta = 1 means every ratio is between exp(-1) = 0.37 and exp(1) = 2.71 and the prevalence of U between 27% and 73%. Symmetric about zero, so no direction is presumed; the prior width is the only knob. All other parameters get flat priors (posterior propriety argued via log-concavity, Chen et al.).

## 3.2 Computation (the part that matters most for us)

- The model is **non-identifiable**: when the bias parameters are 0 the likelihood does not depend on alpha_0 and alpha_X, giving **ridges with extreme correlations**. In their data (n = 66,358) a four-chain Stan run took 66 min, **ESS 2, R-hat (SRF) 38**.
- Instead they use **Monte Carlo sensitivity analysis (MCSA)**: (a) draw the bias parameters from their prior; (b) maximise the joint log posterior for the remaining parameters conditional on those draws (`optimizing()` in Stan); (c) draw the remaining parameters from a multivariate normal at the mode (inverse Hessian). Summaries are taken over all draws. It is a "perfect sampler" (no Markov chain, no convergence to check), 10 draws in about 8 min.
- Results (criminal-offender cohort, DDx, mortality): BSA intervals are much wider than naive ones, point estimates nearly equal (priors symmetric). Natural indirect effect log HR 0.32 (naive 0.29-0.35; BSA 0.18, 0.47); natural direct 0.70 (0.48, 0.92); the conclusion that sentencing mediates the effect holds for Delta up to 1. The indirect effect is the most sensitive because it is a product of two biased coefficients. Posterior densities flatten as Delta rises (Fig. 2): the posterior depends strongly on the prior even at n = 66,358.

## 3.3 Simulation (Tables 5-6; 100 datasets per row, n = 10,000 and 50,000)

True bias parameters are drawn from Uniform(-q, q), data are simulated (U discarded) and BSA always uses Delta = 1. Coverage of 95% intervals (natural direct / indirect / total / proportion mediated):

| True bias parameters | n | NAIVE | BSA (Delta = 1) |
|---|---|---|---|
| U(-1, 1) (prior matches) | 10,000 | 83 / 62 / 81 / 73 | 99 / 97 / 98 / 97 |
| U(-1, 1) | 50,000 | 56 / 38 / 60 / 44 | 100 / 91 / 97 / 96 |
| U(-0.5, 0.5) (prior too wide) | 50,000 | 89 / 78 / 89 / 86 | 100 / 100 / 100 / 100 |
| all zero (no confounding) | 50,000 | 93 / 96 / 94 / 91 | 100 / 100 / 100 / 100 |

BSA interval length is about 2-5 times the naive one (n = 10,000: direct 0.57-0.58 vs 0.31; proportion mediated 31.8 vs 13.6 points). Findings: naive and VanderWeele intervals shrink with n and increasingly miss the truth (coverage falls from 83% to 56%); BSA covers about 95% **when the prior matches the distribution of the true bias parameters** and is far too wide (always about 100%) when the bias is smaller than assumed; Lange's marginal-structural-model estimator covers worst (non-collapsibility). Small-sample results (n = 1000, 5000) are in the supplement tables.

## 3.4 Limits stated

One binary U only, parametric models, no exposure-mediator interaction, U independent of C given X (arguably violated if C confounds X-M or X-T), the posterior is sensitive to the prior at any sample size, and the authors urge a multiple-bias modelling approach.

## 3.5 My reading: how it maps to our work (not the paper's claims)

- **Our RC grid is an MCSA.** Fix the unidentified bias parameter (reliability lambda), fit the remaining model conditional on it, repeat over a range and pool: that is steps (a)-(c) with a Uniform prior on lambda, using Stan posterior draws in place of the normal approximation. It also explains our computational finding: the joint latent model with lambda ~ U(0.4, 0.95) hit R-hat up to 1.41 and ESS 7 on the ridge, the same failure as their SRF 38 and ESS 2, while the grid is "perfect" and takes seconds.
- **Their simulation design is the template for our wrong-range runs.** Matched prior covers at about nominal, too-wide covers at 100% with wide intervals, no-bias is over-conservative: our matched, wide, wrong-low and wrong-high reliability ranges are the same experiment, run on a continuous exposure. Their point that the naive intervals get worse as n grows (56% at n = 50,000) is the argument for a sensitivity analysis at all.
- **Prior width is the knob, as the range is for us.** Their Delta is a symmetric half-width around zero; ours is an interval for lambda (asymmetric: lambda lies in (0, 1], with 1 meaning no error). The paper's lesson that the posterior depends on this choice at any n is our "the range matters" finding.
- **Difference:** their bias parameters describe a confounder, and with Delta = 0 they recover the naive analysis (the true answer under no bias); our lambda = 1 does the same, but lambda < 1 always biases the naive fit in one direction (attenuation), so priors symmetric about zero have no counterpart.
- **Union vs average.** They average over the prior (a single mixture posterior); I took the union of bands over the range. The union is more conservative and prior-free, the mixture gives a calibrated interval only if the prior is right. Worth a sentence in the methods.

---

# 4. Innes, Bhondoekhan, Lau, Gross, Ng & Abraham (2021), The measurement error elephant in the room: challenges and solutions to measurement error in epidemiology

*Epidemiologic Reviews* 43:94-105 (12 pages). A tutorial review, with no new method or simulation. Aimed at epidemiologists; focus on classical error and on accessible corrections.

## 4.1 Content

- **Why measurement error is neglected;** reliability vs validity: a measure can be reliable (repeatable) without being valid; high reliability does not imply validity; researchers "fall back on reliability" when there is no gold standard.
- **Models.** Classical: A* = A + U_A, error independent of the truth, so Var(A*) > Var(A). Berkson: A = A* + U_A (the truth varies around the measured value); an exposure with pure Berkson error gives **no bias, only imprecision**. Misclassification for discrete variables. Differential and dependent error (DAGs in Fig. 2).
- **Bias from classical error (eq. 1-2).** The univariate slope is attenuated by the factor **lambda = sigma_a^2 / (sigma_a^2 + sigma_u^2)** (between 0 and 1): beta* = lambda beta. For systematic error A* = gamma A + U_A (eq. 3-4) the slope is beta* = (beta gamma sigma_a^2 + rho sigma_eps sigma_u) / (gamma^2 sigma_a^2 + sigma_u^2), which can lie either side of beta depending on gamma and the correlation rho between the error and the outcome residual. Error in several correlated covariates biases in unpredictable directions. Error in the outcome (classical) does not bias. Mismeasurement also inflates residual variance and costs power (Devine: correlation 0.8 with the truth needs 2.5 times the sample size).
- **Correction methods (Table 1).** Algebraic correction of misclassification (needs sensitivity and specificity); **regression calibration** (RC: regress Y on A* and Z; regress the gold standard A' on A* and Z; divide: beta = beta* / gamma-hat; best for small to moderate error, generalised linear models, approximate for nonlinear models; an alternative version imputes A' from the calibration model, which is a form of imputation); **SIMEX** (add error in steps, extrapolate back to zero error; needs the error variance from external data, the literature or expert opinion; depends heavily on the extrapolation function); **multiple imputation for measurement error (MIME)** (treat A' as missing outside a validation subset; the imputation model must include every variable in the analysis including the outcome, for **congeniality**; handles differential error; more reliable than RC in small validation sets or large error). Full-likelihood and Bayesian methods are mentioned but not covered.
- **Validation data.** Ideally an internal random validation subset (10-20%). External validation data need the transportability assumption between A* and the gold standard, which **cannot be tested** without internal validation data. A gold standard is not the truth (A' is a better proxy).
- **Sensitivity analysis when no validation data exist (section "Sensitivity analyses for measurement error").** Use a range of plausible error mechanisms and magnitudes to show when measurement error would explain the observed association; mathematical bias formulas, Bayesian approaches with priors that bound the error, Monte Carlo misclassification tools; "the most useful tools in the toolbox" when validation data are absent; worst-case and best-case bounds. Closing: sensitivity analyses should be standard; "it depends" on when to worry; randomisation does not protect against measurement error.

## 4.2 My reading: how it maps to our work (not the paper's claims)

- **Our reliability is their lambda.** Our attenuation factor (naive slope = lambda * beta) is eq. 2, and our slope beta_Z1 (calibration slope; unidentified) is their gamma in eq. 3-4. This is the cleanest citation for the definitions in `paper_notes.md` ("Definition of the reliability lambda"), and for the point that a slope not equal to 1 changes the direction of the bias, which explains why our slope dominates the answer.
- **Their RC is our linear closed-form correction.** beta = beta* / gamma-hat with a validation-based calibration slope; ours divides by the assumed lambda because there is no validation data. The authors note that for nonlinear models RC is only approximate: that is the caveat on our plug-in spline RC (it ignores Var(A | Z, X)) and the reason for the imputation check.
- **Congeniality again.** MIME must include the outcome in the imputation model: the same requirement as Josey et al., and the reason outcome-blind imputation attenuated in our run.
- **SIMEX.** Their description (needs a known error variance, extrapolation-dependent) matches why we dropped SIMEX: the error variance is the quantity we cannot identify.
- **Sensitivity analysis is the recommended route without validation data**, which is the position of the thesis; they also say external validation transportability cannot be tested, supporting our wish to report a range and not a point.
- **Reliability is not validity.** A reliability range tells us about random error only. If the surrogate is also biased or has an unmodelled systematic part (their gamma, offset, differential or dependent error), the range does not cover it. State this as a limitation.
- **Berkson note.** Pure Berkson error causes no bias in the exposure coefficient, only imprecision, so the Berkson extension is the less biased case; Josey's prediction error is of that type and had little effect.
- Not covered by the paper and not used here: nonlinear outcome models with a continuous causal curve, spatial structure, Bayesian g-computation.

---

# 5. Nab & Groenwold (2021), Sensitivity analysis for random measurement error using regression calibration and simulation-extrapolation

*Global Epidemiology* 3:100067; listed as Chapter 7 of L. Nab's thesis (Leiden, 2023). Read: the published article on PubMed Central (PMC10446124). Not read: the supplement (mmc1.pdf) and the thesis version.

## 5.1 Question and methods

- Without validation data, how do **regression calibration** (RC) and **simulation-extrapolation** (SIMEX) compare, when the measurement error variance is known from literature or experts?
- RC: estimate the uncorrected effect, then multiply by Var(surrogate | covariates) / (Var(surrogate | covariates) - error variance).
- SIMEX: add extra error (0.5 to 2 times the error variance, 100 times each), then extrapolate (quadratic) back to zero error.
- Intervals by bootstrap.

## 5.2 Simulation (5,000 datasets per scenario; one factor changed at a time)

- **Linear** (blood pressure and creatinine, adjusted for age). Base: n = 500, error variance 30, 3 replicates, reliability 0.625. Varied: reliability (error variance 200 to 5), n (125 to 10,000), replicates (2, 5, 10), R-squared, dependence of exposure on age.
- **Logistic** (sodium and hypertension). Base: n = 4,000, error variance 2, reliability 0.33. Same factors.
- The error variance used for correction is estimated from replicates, standing in for unbiased outside information.

## 5.3 Results

- Median bias: RC 0.8% (IQR -0.6 to 1.7), SIMEX -19.0% (-46.4 to -12.4). Median coverage: RC 95%, SIMEX 85%.
- Linear: RC unbiased for reliability >= 0.33; SIMEX biased below 0.8. Logistic: RC bias near zero for reliability >= 0.2.
- Uncorrected bias equals (1 - reliability) x 100%, **for the reliability conditional on the covariates**. Raising exposure-covariate dependence raised the marginal reliability up to 0.98 while the bias stayed at 37.5% (the paper prints 62.5%, which is the attenuation factor).
- SIMEX and uncorrected coverage get worse as n or R-squared grows (SIMEX 53% at n = 10,000, linear).
- Replicates and R-squared do not change bias.
- Bias-variance: at reliability 0.2 or n = 125 the uncorrected estimator has lower MSE than the corrected ones (n = 125: 0.015 vs RC 0.026, SIMEX 0.019). SIMEX is slightly more efficient than RC there.

## 5.4 Their framework (five steps) and example

1. Quantify the error variance and its uncertainty. 2. Give it a distribution (uniform, triangular, trapezoidal). 3. Correct at each sampled value (RC or SIMEX). 4. Plot. 5. Conclude.

- Example: only the first blood pressure reading is used. Error variance 48, range 37 to 59, triangular. Uncorrected 1.18 per 10 mmHg (95% CI 0.14 to 2.23). RC 1.75 to 2.38 (median 2.03); SIMEX 1.43 to 1.88 (median 1.70), with more scatter from simulation noise than from the assumed variance. Replicate-based RC: 2.04 (0.22 to 4.23), reliability 0.6.
- No single summary is given. A probabilistic bias analysis is offered as an option (draw the corrected estimate from its sampling distribution), described as close to a Bayesian analysis with an uninformative prior on the effect.
- Their recommendation: RC. They say interval width may matter less than the point estimate in a sensitivity analysis.

## 5.5 Limits they state

- Correct error variance assumed; biased outside information and a misspecified error model are left to future work.
- Random error only (no systematic or differential error). SIMEX cannot handle other types; RC needs the full calibration model.
- One covariate, normal error, continuous exposure; no survival or Poisson models. For Poisson they cite that RC is only approximate and works well for small effects or small error variance, and that Fung et al. found RC best.

## 5.6 Comparison with our work (my reading)

| Aspect | Nab & Groenwold | Ours |
|---|---|---|
| Outcome | linear, logistic | Poisson counts, population offset, CAR effect |
| Target | one coefficient | causal curve theta(a) and ATE by g-computation |
| Sensitivity parameter | error variance (surrogate units squared) | reliability lambda; slope stress-tested |
| Outside information | distribution on the error variance | ranges for lambda, chosen by us |
| Correction | RC (frequentist), bootstrap | RC on Bayesian fits; latent model as cross-check |
| Display | estimate and CI per sampled value | grid, and union of 95% bands over a range |
| Wrong inputs | not studied | wrong-low and wrong-high ranges |
| Replications | 5,000 | 10 |

**The two sensitivity parameters.** lambda = 1 - (error variance) / tau^2, with tau^2 = Var(Z | X, D) identified. With true error variance 1 and lambda 0.69, tau^2 is about 3.2, so lambda in [0.6, 0.8] corresponds to an error variance of about 0.64 to 1.29. Error variance is easier to carry over from a study with a different exposure spread; lambda is easier to explain. An outside error variance at or above tau^2 would be inconsistent with the data. Eliciting an error SD in ug/m3 and converting it is a usable route for us.

**Their main check on our grid** (`rc_grid`, linear truth, slope 1, 10 replicates, true lambda 0.69; ATE posterior median):

| Assumed lambda | Mean error (%) | RMSE (%) | 95% interval covers truth |
|---|---|---|---|
| 0.5 | +41 | 56 | 9/10 |
| 0.6 | +18 | 37 | 9/10 |
| 0.7 | +2 | 28 | 10/10 |
| 0.8 | -10 | 27 | 9/10 |
| 0.9 | -20 | 30 | 8/10 |
| 1.0 (no correction) | -28 | 34 | 7/10 |

At about the true reliability RC is close to unbiased and covers, which agrees with their result in a count model with a spatial effect. The uncorrected error (-28%) is near 1 - lambda = 31%. With 10 replicates this is consistent with their finding but is far weaker evidence. Unlike the sharp coverage failure of their uncorrected analysis, ours covers 7/10 because the intervals are wide (n = 100). At 0.8 the RMSE is no worse than at 0.7: the same bias-variance trade-off they report.

**Where our method goes further.**
- Poisson correction includes the variance term beta^2 lambda (1 - lambda) tau^2 / 2 in the intercept, not only division by lambda.
- Calibration uses D, a variable entering Z only.
- Wrong ranges, the slope, a nonlinear curve and a null scenario.

**Where theirs shows a gap in ours.**
- Their bootstrap can carry uncertainty in the calibration step. Our grid plugs in the least-squares estimates of gamma, beta_Z2 and tau^2, so that uncertainty is left out of our intervals.
- 5,000 replicates and Monte Carlo standard errors against our 10.
- Low reliability: they find instability and higher MSE. Our grid goes down to 0.3, where the error is +134% (that is also a wrong value here, so it does not isolate instability). A scenario with a low **true** reliability would test it.
- We union bands over a range; they weight by a distribution. Adding a triangular or uniform mixture over lambda would give a directly comparable display.

**What to borrow:** the five steps as the structure of our application section; the statement that reliability must be elicited **conditional on covariates**; reporting MSE and Monte Carlo standard errors.

---

# 6. Agogo et al. (2016), A method for sensitivity analysis to assess the effects of measurement error in multiple exposure variables using external validation data

*BMC Medical Research Methodology* 16:139. Read: main text (methods, discussion, start of results). Not read: supplement and implementation details (SAS 9.3).

## 6.1 What the paper does

Adjusts a diet-disease association (Cox model, EPIC cohort, fruit and vegetable intake with mortality) for measurement error in the exposure and in a confounder (cigarette smoking) when **there is no internal validation data**. Prior information on the validity of the questionnaire comes from the literature (external validation studies) and is combined with the observed data.

- **Error model:** Q_i = alpha_0i + alpha_1i T_i + e_i for each variable (T true, Q reported). They set alpha_0 = 0 and alpha_1 = 1 (no systematic bias) because no study gave values for them, and say the method can include them when available.
- **Correction:** the unadjusted log hazard ratios are linked to the true ones through the attenuation-contamination matrix Lambda: beta_Q = Lambda beta_T. With no systematic bias, Lambda = Sigma_T Sigma_Q^{-1}. The univariate version divides by the attenuation factor lambda = var(T) / var(Q), which is our reliability.
- **Where the unknowns come from:** Sigma_Q is estimated from the observed data. The variance of the true intake follows from a **validity coefficient** (correlation between true and measured intake) taken from the literature, sigma_T^2 = (rho_QT sigma_Q / alpha_1)^2. The covariance between the true intakes needs an **assumed correlation** (either between the true intakes or between the errors), for which there is no data. The minimum and maximum validity coefficients from the literature are equated to quantiles of an uncertainty distribution.
- **Bayesian step:** fit a Bayesian Cox model to the observed data (weakly informative priors on the unadjusted log HRs), then transform each posterior draw with the inverse attenuation-contamination matrix, using draws of the validity coefficients and correlations. The uncertainty in the literature values therefore carries into the adjusted estimate.
- **Sensitivity analysis:** vary the size of the error and the error correlation. Result in the example: the adjusted association for fruit and vegetable intake is about four times stronger than the unadjusted one, and with a strong error correlation the multivariate and univariate corrections differ strongly, so the confounder's error can move the exposure effect either way.

## 6.2 My reading: how it maps to our work (not the paper's claims)

- **Same idea as ours:** no validation data, a plausible range from outside information, a Bayesian draw over that range, and the correction applied to each draw. Their validity-coefficient range plays the role of our Uniform range on reliability. Their attenuation factor is our reliability.
- **What they do that we do not:** a confounder measured with error, and error correlation between variables. What we do that they do not: a causal estimand through g-computation, a dose-response curve, a count outcome with a spatial effect, and a latent-exposure joint model.
- **Correction is on the effect, not the exposure.** They divide (a matrix version of) the unadjusted coefficient by the attenuation factor. This is valid for a linear predictor and approximate otherwise, the same limit as our linear shortcut.
- **As a benchmark:** a re-implementation of their idea (assumed validity range, correct the posterior of the naive coefficient) is the same as our linear calibrate-then-g-compute and would not be an independent method for a curve.
- **Their weakest point is ours too:** the answer depends on the assumed range, and they present it as a sensitivity analysis and not as an estimate.

---

# 7. Dellaporta and Damoulas (2026), Robust Bayesian Inference for Measurement Error Misspecification: The Berkson and Classical Cases

arXiv 2306.01468v3 (15 January 2026), 73 pages. Code: github.com/haritadell/me-models. Read: abstract, introduction, framework (Section 3) and conclusion. Not read: proofs, the generalisation bounds, most of the appendices and the simulation tables.

## 7.1 What the paper does

A Bayesian nonparametric learning (NPL) method for regression with a covariate measured with error. It is built to not need replicate measurements and to be robust when the assumed error distribution or variance is wrong.

- **Setting:** observed w_i and y_i, with classical error (w = x + noise) or Berkson error (x = w + noise), zero-mean constant-variance errors. Only one observation per covariate value.
- **Method:** put a Dirichlet process prior on the distribution of the true X given the observed w_i, DP(c, F_wi). The centring measure F_wi encodes the prior belief about the error (for example x | w ~ N(w, 0.35) in their mental health example). The posterior is a mix of a point mass at w_i and F_wi. Draw from it, minimise a loss on each draw (total least squares for linear regression, or a maximum mean discrepancy loss for nonlinear and non-Gaussian models) and collect the minimisers, a "posterior bootstrap".
- **Robustness knob:** the concentration c sets how much the prior belief about the error is trusted. c = 0 assumes no error, c = 100 trusts a possibly wrong prior, and c = 1 weighs prior and data equally when there is no strong belief. Overlapping standard deviations across values of c indicate robustness.
- **Claims:** accuracy improves over prior art in their experiments (including a clinical trial example with an ATE), generalisation-error bounds for the MMD version, and replicate measurements can be added if available.

## 7.2 My reading: how it maps to our work (not the paper's claims)

- **It still needs a belief about the error.** It does not need validation or replicate data, but the centring measure encodes an assumed error, which is our assumed reliability range under another name. Its contribution is robustness to getting that guess wrong, which is our wrong-range problem.
- **Not a direct competitor:** it is an individual-level regression method. It does not cover Poisson counts with an offset, a CAR effect, a spline in the exposure, g-computation, or a population-averaged dose-response. Adapting it would be a research project.
- **Useful as related work and a possible comparison on a simplified problem:** a linear, Gaussian version of our data would let us run their code and see how a robust-to-misspecification method behaves compared with our wrong-range rows. I have not checked whether the code runs on our data.
- **A different robustness idea to ours:** they keep the assumed error and downweight it through c, we show the effect of the range directly. A wide range or a mixture of ranges is our analogue of a small c.
