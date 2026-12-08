# Meeting summary for Kuan Liu (draft, 2026-12-01)

Full detail: `paper_notes.md` (same folder, `Additional/`) (sections dated 2026-11-30 and 2026-12-01). All numbers: 10 replicates, 100 areas, classical error, true reliability 0.69, slope 1, offset 0, counts with a log-population offset and CAR effect. Headline figure: `Simulation/output/figures/headline_josey.png` (sinusoidal shape, now set aside, see section 4).

## 1. Where the project is

The causal curve theta(a), a = 5..15, is the main target. The ATE is only a convention, now theta(12) - theta(8) (about +-1 SD of the exposure, inside the data). Curve metrics are trimmed to a = 7..13. Reason: only 5-15 of 100 areas lie below 7 or above 13. (An earlier draft blamed the oracle's overestimate of theta(6) on these sparse tails; the main cause is the omitted interaction, see section 4.)

Classical error only. Identified from the data: tau^2 = Var(Z | X, D), gamma, beta_Z2. Not identified: the reliability lambda, the slope beta_Z1, the offset beta_Z0. So the method does not remove the non-identification. It shows how the answer moves with the unidentified quantities.

## 2. The method

Regression calibration (RC) with a reliability range, no priors tuned to the data-generating process:
- Linear: fit the naive Bayesian outcome model on the calibrated surrogate, correct each posterior draw by lambda (closed form, exact for log link and normal A). One naive fit serves every range.
- Spline (curve): refit the spline outcome model on the calibrated exposure Ahat = (1 - lambda)(gamma0 + X gamma) + lambda Zt, once per lambda, and pool. Approximate (ignores Var(A | Z, X)).
- Region = union of the 95% credible bands over a reliability range. Point-only intervals under-cover (truth inside in 10% for [0.6, 0.8]) because sampling noise is left out.
- Reference: joint latent-exposure model (Stan, spline in latent A, reliability ~ U(0.4, 0.95)).

## 3. What it does well

- With a plausible range, RC matches the oracle (linear truth, ATE error / RMSE: RC [0.6, 0.8] +2 / 28; oracle +4 / 28; naive -34 / 39).
- Regions contain the truth: ATE 100% (linear, ranges [0.6, 0.8] and [0.4, 0.9]); curve pointwise coverage 0.96-1.00 (linear).
- No false signal: with a null truth (flat curve) no method's ATE band excludes zero in more than 10% of replicates.
- Cheap: seconds per fit against about 4 minutes for the latent model, which also had 3 of 10 fits with R-hat > 1.05.

## 4. What it does poorly (state these openly)

- The range matters: wrong-low range overshoots (+60-65%), wrong-high under-covers (80% ATE, 60-70% curve) and stays biased low, a vague range is uninformative (width over 3000% of truth).
- The slope is the largest unknown with nothing to bound it: assumed slope 0.7 or 1.4 breaks the linear-RC ATE (error -47% to +140% at reliability 0.7, against +41% to -15% over reliabilities 0.5 to 0.9 at slope 1), and no reliability value repairs a wrong slope. The effect scales as slope / reliability, so per log unit the two matter equally; the slope looks larger because we stressed it over 0.7 to 1.4 with no information. The spline curve is more robust than the ATE (ATE over truth 0.76 / 1.07 / 1.51 for slope 0.7 / 1 / 1.4; curve coverage 0.97 to 1.00).
- Region widths are 125-250% of the truth: the size of the effect is known only within a factor of 2-3. The sign is the robust conclusion ("excludes zero" is mostly a sign check; it says nothing about magnitude and needs the null scenario to mean anything).
- Only 10 replicates (coverage moves in steps of 10 points); n = 100 areas.

### Sinusoidal scenario (set aside for now)

The sinusoidal scenario includes an exposure-confounder interaction (with x1) that our additive spline outcome model omits, so even the oracle (true exposure known) is biased. A large-sample check without the spatial effect showed that adding the interaction removes most of the bias; this has not been confirmed in the Bayesian CAR model. Adding the term is not a general fix, because with real data we would not know which interactions are present; ways to handle that are left for later. The sinusoidal results below are affected by this misspecification and should not be used to compare methods: curve RMSE oracle 21%, latent 27%, plug-in RC 28%, naive 34%; oracle ATE -17%, whole curve inside in 20% of replicates.

## 5. Imputation RC

First attempt (draw A from p(A | Z, X), no outcome) was attenuated: ATE -26% (linear), -47 to -55% (Josey). Reason: an outcome-blind draw A* = Ahat + e gives slope beta * lambda, the same as the naive fit. Fixed version: draw A from p(A | Z, X, Y, theta) by data augmentation (importance weights from the Poisson likelihood, alternating with refits). Full comparison (10 replicates, range [0.6, 0.8]; ATE error, plug-in in brackets): linear -1% (+2%), sinusoidal (set aside) -34% (-32%); curve RMSE 13.5 / 26.7 (13.6 / 27.7), equal to the latent model on the sinusoidal shape (26.5). The attenuation is gone, the sampler is clean (final-fit max R-hat 1.016, none above 1.05; the latent model reached 1.41), and the null shows no false signal. It does not beat the plug-in: differences are 1-3 points, within the noise of 10 replicates. Two shifts to mention as unconfirmed: the wrong-low range overshoots less (+31% vs +60%), and the effect is called significant less often (40% vs 70% on the linear truth). Reading: the plug-in approximation is adequate at these reliabilities, so present the plug-in RC; the imputation is a check that it loses little.

## 6. Interpreting and choosing the reliability range

Zou et al. encode their bias parameters on an interpretable scale (log odds ratios, centred and scaled from outside knowledge). Our reliability lambda can be put on a scale a clinician or exposure scientist can judge; the slope and offset cannot yet.

- **Meaning.** Of the differences in the surrogate between areas (after adjusting for covariates), the share that is real and not noise. Question to ask: "Take two areas whose satellite PM2.5 differs. How much of that gap is a real difference in what people breathe?" lambda = 0.7 means about 70% real, 30% noise.
- **Correlation form.** lambda = (correlation between surrogate and true exposure)^2. A correlation of 0.83 gives lambda about 0.69, the value in our simulations.
- **Effect on the answer.** The naive effect is about lambda times the true one, so at lambda = 0.7 it looks 30% too small; the correction divides by lambda. "What is lambda?" becomes "how much larger is the effect than it looks?"
- **How to determine it, best source first.** (1) Validation data: surrogate vs a better measurement at the same places (monitors vs satellite); the R^2 or squared correlation is lambda. (2) Replicate measures: agreement between several independent surrogates per area (Josey et al. use grid cells within a ZIP code). (3) Published validation studies of the same product (our realistic route, since we have no validation data). (4) Elicited low and high values from experts, as a range, not a point.
- **Cautions.** It depends on the population (more spread in true exposure gives higher reliability, and transporting a validation result cannot be tested). It depends on adjustment (reliability after covariates is lower than the raw correlation). It covers random error only: a consistent bias or a regional bias is the slope and offset, outside what lambda measures (Innes et al.: reliability is not validity).
- **Where we stand against Zou.** Our lambda ranges (U(0.4, 0.95), [0.6, 0.8], the wrong-low and wrong-high ones) are chosen by us, not centred on external information; Zou calibrate from a measured stand-in variable (kappa = 2). The slope is fixed at 1 in the RC grid (stress-tested at 0.7 and 1.4, not a prior); a symmetric range on the log scale (exp(+-0.35) is about 0.7 to 1.4) would match Zou's style. The offset (in ug/m3) has no natural scale yet; a fraction of the exposure SD would.
- **Proposed step.** Take one published surrogate-vs-monitor validation result for wildfire-season PM2.5, turn its R^2 into the lambda range, and keep the wrong-low and wrong-high ranges as stress tests. The source is still to be chosen.

## 7. What is identified, what is guessed, and what outside knowledge of beta_A would do

Concern raised in the meeting: the sensitivity analysis should not reduce to the variability sigma_Z. The model has an exposure model, a measurement model and an outcome model, and the effect parameter beta_A (the mean side) is the other half of the story. Reply, in four points.

- **What the data identify.** Z given X and D has mean (beta_Z0 + beta_Z1 gamma_0) + beta_Z1 gamma_A X + beta_Z2 D and variance tau^2 = beta_Z1^2 sigma_A^2 + sigma_Z^2. So the data fix: the intercept and covariate slopes of Z, beta_Z2 (D enters Z only, an assumption), tau^2, and the spatial parameters (weakly). Y adds one more combination, the naive slope b*, but brings beta_A as a new unknown, so nothing is gained for the reliability.
- **What is not identified (the bias parameters):** the reliability lambda (the split of tau^2), the slope beta_Z1 and the offset beta_Z0. gamma_0, gamma_A and sigma_A are not separate parameters: they are functions of the identified combinations and these three (they look identified in the Stan model only because slope = 1 and offset = 0 are fixed). beta_0, beta_A and beta_X also depend on lambda, slope and offset, because A is correlated with X and shifts with the offset. The earlier notes calling gamma identified were only true under slope 1 and offset 0.
- **Everything is tied through one relation.** The naive slope b* is approximately beta_A * lambda / beta_Z1, so lambda / beta_Z1 = b* / beta_A. The data fix b*; information on beta_A, lambda or the slope tells you about the other two. Looking at sigma_Z alone misses the slope and the effect. Per log unit the slope and lambda matter equally; the slope had the larger impact over the ranges we tried, with no information to bound it.
- **Method.** The RC grid never models A's distribution: it needs only the identified regression of Z on X and D and the three bias parameters. The latent model adds an A-model (a normal assumption on an unobserved variable, untested; Zou et al. also did not test a skewed latent variable) and adds no information on the bias parameters. So the RC grid is the main result and the latent model a cross-check.

**What a good prior for beta_A means.** An outside estimate of the true-exposure effect: same scale (per ug/m3 of true exposure, same outcome scale), relevant population and window, not itself attenuated (not based on a surrogate with the same error, otherwise circular), and narrow. Illustration with our simulation numbers (beta_A = 0.1, lambda = 0.69, slope 1, naive slope about 0.069): an outside estimate 0.1 +- 0.02 implies lambda / beta_Z1 about 0.69 +- 0.15. With slope 1 that is lambda about 0.55 to 0.85. If the slope is not 1 only the ratio is known (lambda = 0.83 with slope 1.2 fits equally well), and lambda <= 1 caps the slope at about 1.45.

**How it would be used.**
- As a check, not an estimate: if the effect prior is used to fix lambda and that lambda is then used to estimate the effect, the estimate is just the prior returned. Use it to ask which (lambda, slope) pairs are consistent with the outside effect, and whether they match what validation studies say about the surrogate.
- In the latent model an informative beta_A prior should make the reliability posterior concentrate near b* / beta_A instead of returning its own U(0.4, 0.95) prior. Not yet run; planned.
- For a nonlinear curve it constrains the scale (a summary such as the ATE), the shape still comes from the data.
- Possible region: the intersection of the reliability-range region and the region consistent with the outside effect.

**Planned.** (1) A two-way grid, reliability x slope, with the slope a full axis and not a stress test. (2) The reverse display: the (lambda, slope) pairs consistent with an assumed outside beta_A (for example a simulated external estimate with relative SD 10%, 25%, 50% to see how much it narrows the region). (3) The latent model with an informative beta_A prior, to see whether the reliability posterior moves.

## 8. Questions for the supervisor

1. Which display should be primary: the grid, the region, or both?
2. Should the reliability range be justified from the literature (PM2.5 satellite vs monitor validation studies, as in section 6) rather than left open? Which source would you accept?
3. How to handle the slope? It is the largest unknown and nothing in the data pins it down (a wrong slope cannot be repaired by any reliability value). Report only a sensitivity table, or add an external-information route?
4. Validation data or a second surrogate as the next extension (it would identify lambda)?
5. Cluster run with 50-100 replicates before any coverage claim: agree on the scenarios?
6. Real-data illustration (wildfire PM2.5): scope for the thesis?
7. If a good outside estimate of beta_A exists, should it enter as a prior on beta_A, as a calibration of the (reliability, slope) region, or only as a consistency check?
8. Should the slope and offset be full sensitivity axes next to the reliability, so the analysis is not driven by sigma_Z alone?
