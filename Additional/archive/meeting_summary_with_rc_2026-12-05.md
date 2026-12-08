# Thesis update (2026-12-05)

Recall that we never observe the true exposure A (PM2.5), only a surrogate Z, for areas i = 1, ..., n. The setup has three models. The measurement (classical error) model, where D is a calibration variable that explains some of the error:

$$Z_i = \beta_{Z0} + \beta_{Z1} A_i + \beta_{Z2} D_i + \epsilon_i, \qquad \epsilon_i \sim N(0, \sigma_Z^2)$$

The exposure model, where true exposure depends on the measured covariates X:

$$A_i = \gamma_0 + X_i^\top \gamma + \delta_i, \qquad \delta_i \sim N(0, \sigma_A^2)$$

And the outcome model for counts, with a log-population offset and a spatial (CAR) effect phi:

$$Y_i \sim \mathrm{Poisson}(\mu_i), \qquad \log \mu_i = \log \mathrm{Pop}_i + \beta_0 + \beta_A A_i + X_i^\top \beta_X + \phi_i$$

## Going back to what the sensitivity parameters should be

My earlier work centred on sigma_Z, but it did not seem satisfactory enough and was difficult to specify properly. I went back to the two unmeasured confounding papers, Zou et al. and McCandless and Somers (2017), to see how they decide on bias parameters, priors and so on. What I took from them is that their bias parameters each describe a relationship between the unmeasured confounder U and the rest of the model, in a simple form such as a log odds or log rate ratio. A clinician or other non-statistician can understand what is being assumed and say what range seems believable. Both put Uniform priors on these and change the width or centre, which seems to be the easiest route to go.

Inherently, our methods are a bit different in practice, so the challenge was understanding what the analogue is for our method. Our unobserved (latent) variable is A, so the counterparts are the quantities linking A to what we do see. The main difference is that in those papers the effect of U on the outcome is a bias parameter, while the effect of A on the outcome (beta_A) is what we are after. The links to Z are the unknown ones. The exposure-model coefficients (gamma) also involve A, but they follow from the regression of Z on X, which the data identify, once the three quantities below are set.

## Reliability, slope and offset

Reliability is a standard quantity in the measurement error literature (for example Innes et al. 2021 and Bartlett and Keogh 2018). In its simplest form, with a classical error Z = A + U, it is the share of the variance of the measured value that comes from the true value:

$$\lambda = \frac{\mathrm{Var}(A)}{\mathrm{Var}(Z)} = \frac{\sigma_A^2}{\sigma_A^2 + \sigma_U^2}$$

In our notation, sigma_A is the standard deviation of true exposure that is not explained by the covariates X (from the exposure model), sigma_Z is the standard deviation of the error in Z that is not explained by A or D (from the measurement model), and beta_Z1 is the surrogate slope. Based on our model specification, exposure enters Z as beta_Z1 A, so it contributes variance beta_Z1^2 sigma_A^2, and the reliability (conditional on X and D) is:

$$\lambda = \frac{\beta_{Z1}^2\,\sigma_A^2}{\beta_{Z1}^2\,\sigma_A^2 + \sigma_Z^2}$$

The denominator is Var(Z | X, D), which the data identify. How it splits is what they cannot tell us. A way to understand reliability or to ask about it is: "An area's satellite PM2.5 reads 10 micrograms per cubic metre above what is typical for areas with the same X and D. How far above typical do we expect its true exposure to be?" With a slope of 1, a reliability of 0.7 means about 7, and the other 3 is expected to be error. A reliability of 1 would mean all 10 is real, and 0 would mean none of it is. Innes et al. (2021) note that "researchers often fall back on reliability when validation evidence was not collected", which is our situation. The other two are the **slope** beta_Z1 (how much Z changes per unit of true exposure, so far fixed at 1) and the **offset** beta_Z0 (a constant over- or under-reading, so far fixed at 0).

## Priors

For reliability I use Uniform ranges, and what changes between analyses is the interval. For everything the data can inform, I use priors meant to be non-informative or weak:

- Outcome model used for the oracle, naive and RC fits: $N(0, 10^2)$ on the intercept, exposure and covariate coefficients, half-Cauchy(0, 1) on the spatial SD and Beta(2, 1) on the CAR correlation.
- Joint model: $N(0, 10^2)$ on the intercept, $N(0, 0.5^2)$ on the exposure effect and N(0, 1) on the covariate coefficients, with the same spatial priors. Normal priors scaled to the spread of Z (SD twice that of Z) go on gamma and beta_Z2, with the intercept of gamma centred at the mean of Z, and a half-normal with that scale goes on the total SD, sqrt(Var(Z | X, D)). The slope is held at about 1, with a lognormal(0, 0.01) prior.

The code is on GitHub in [Simulation/stan](https://github.com/vojohnso/UoFT_Thesis/tree/main/Simulation/stan): [models/gcomp_known_exposure_car.stan](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_known_exposure_car.stan) (outcome model), [models/gcomp_latent_exposure_D_reliab.stan](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_latent_exposure_D_reliab.stan) (joint model) and [R/rc_simex_helpers.R](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/R/rc_simex_helpers.R) (RC correction).

## Regression calibration without validation data

Using Z in place of A is biased. The **joint Bayesian latent-exposure model** (my original idea) deals with this by estimating a latent A for every area along with everything else. **Regression calibration (RC)** is a standard and simpler correction: replace A with our best prediction of it, E[A | Z, X, D], and fit the outcome model with that. It separates the problem into a calibration step and an outcome step.

RC usually learns the calibration from areas where A is measured, or from repeated measurements. We have neither, so I split it into what the data can tell us and what we assume. Regressing Z on X and D gives the effect of D, the mean predicted by X and the leftover variance. After removing the effect of D (call the result Z*), and assuming a reliability with slope 1 and offset 0:

$$\hat{A}_i = (1 - \lambda)(\hat\gamma_0 + X_i^\top \hat\gamma) + \lambda Z^*_i$$

This is a weighted average of the satellite value and what the covariates alone predict, with more weight on the covariates when Z is less reliable. For a linear effect it amounts to fitting the Bayesian outcome model once on Z* and correcting each posterior draw, roughly dividing the exposure effect by lambda, with lambda drawn from its Uniform range. The first-stage estimates are treated as known, and lambda is assumed rather than learned.

## Results so far

Linear effect, 100 areas, only 10 replicates, true lambda = 0.69 and true slope 1. The target is the difference in average rate between exposure 12 and 8. Error uses the posterior median, and error and interval width are relative to the truth.

$$\mathrm{ATE} = \theta(12) - \theta(8)$$

| Assumed lambda | RC error | RC contains truth | RC width | Joint error | Joint contains truth | Joint width |
|:----------------|----:|----:|----:|----:|----:|----:|
| Informative [0.6, 0.8] | +2% | 100% | 124% | +2% | 100% | 126% |
| Wide [0.4, 0.95] | +6% | 100% | 172% | +13% | 100% | 172% |
| Vague [0.05, 1] | +36% | 100% | 3458% | +56% | 100% | 413% |
| Wrong low [0.3, 0.55] | +65% | 80% | 240% | +61% | 70% | 218% |
| Wrong high [0.85, 1] | -22% | 80% | 93% | -22% | 80% | 93% |

For reference, the oracle (A known) has error +4%, contains the truth 90% of the time and has width 98%. The naive fit (Z as A) has -34%, 50% and 79%.

With an informative or plausibly wide range, both methods remove most of the naive bias, and they look very similar when the range is informative or wrong. A wrong range gives a biased answer for both. A vague range is not useful for either, with a far wider interval for RC because very small reliabilities blow up the correction. The joint model also sampled poorly there (worst R-hat 1.30). The slope is a particular worry: with RC at assumed lambda = 0.7, assuming a slope of 0.7 or 1.4 when it is really 1 gave errors of -49% and +124%.

I am leaning towards RC as the main analysis with the joint model as a comparison, which differs from my March proposal. It is cheaper and easier to explain, though I have not shown it is more accurate.

## What I am thinking of next

For the next simulation (not yet run), I would vary one thing at a time from lambda = 0.7, slope 1, offset 0: true lambda 0.4 or 0.9, slope 0.8 or 1.25, offset -1 or +1 micrograms per cubic metre (placeholder values), plus a null and a 400-area case. I would keep the analysis ranges for lambda above, with a reliability-by-slope grid. I would keep these weak priors, add a bootstrap for the first stage of RC and use at least 100 replicates.

For real values, I read the CanOSSEM validation (Paul et al. 2022). It reports daily accuracy, which gets worse when whole regions or years are held out, and extreme smoke is under-predicted. It does not give our area-level seasonal reliability, slope or offset. Station-level observed and held-out predictions might, and I could ask the authors.

## Things I would like your view on

- Is it reasonable to make RC the main method?
- Are reliability, slope and offset the right parameters, with Uniform ranges?
- Should the informative range come from CanOSSEM data, expert judgement, or stay hypothetical?
- D does not identify reliability and has to be unrelated to true exposure and outcome given X. I would keep it as a small feature with one stress test. Does that sound right?
