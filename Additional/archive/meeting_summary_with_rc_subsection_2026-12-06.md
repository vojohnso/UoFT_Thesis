# Thesis update

Recall that we never observe the true exposure A (PM2.5), only a surrogate Z, for areas i = 1, ..., n. The setup has three models. The measurement (classical error) model, where D is a calibration variable that explains some of the error:

$$Z_i = \beta_{Z0} + \beta_{Z1} A_i + \beta_{Z2} D_i + \epsilon_i, \qquad \epsilon_i \sim N(0, \sigma_Z^2)$$

The exposure model, where true exposure depends on the measured covariates X:

$$A_i = \gamma_0 + X_i^\top \gamma + \delta_i, \qquad \delta_i \sim N(0, \sigma_A^2)$$

And the outcome model for counts, with a log-population offset and a spatial (CAR) effect phi:

$$Y_i \sim \mathrm{Poisson}(\mu_i), \qquad \log \mu_i = \log \mathrm{Pop}_i + \beta_0 + \beta_A A_i + X_i^\top \beta_X + \phi_i$$

## Going back to what the sensitivity parameters should be

My earlier work centred on sigma_Z, but it did not seem satisfactory enough and was difficult to specify properly. I went back to the two unmeasured confounding papers, Zou et al. and McCandless and Somers (2017), to see how they decide on bias parameters, priors and so on. What I took from them is that their bias parameters each describe a relationship between the unmeasured confounder U and the rest of the model, in a simple form such as a log odds or log rate ratio. A clinician or other non-statistician can understand what is being assumed and say what range seems believable. Both put Uniform priors on these and change the width or centre, which seems to be the easiest route to go.

Inherently, our methods are a bit different in practice, so the challenge was understanding what the analogue is for our method. Our unobserved (latent) variable is A, so the counterparts are the quantities linking A to what we do see. The main difference is that in those papers the effect of U on the outcome is a bias parameter, while the effect of A on the outcome (beta_A) is what we are after. The links to Z are the unknown ones. The exposure-model coefficients (gamma) also involve A, but they follow from the regression of Z on X, which the data identify, once the three quantities below are set.

## Reliability, slope and shift (candidate bias parameters)

Reliability is a standard quantity (for example Innes et al. 2021). With a classical error Z = A + U, it is the share of the variance of the measured value that comes from the true value:

$$\lambda = \frac{\mathrm{Var}(A)}{\mathrm{Var}(Z)} = \frac{\sigma_A^2}{\sigma_A^2 + \sigma_U^2}$$

In our notation, sigma_A is the standard deviation of true exposure that is not explained by the covariates X (from the exposure model), sigma_Z is the standard deviation of the error in Z that is not explained by A or D (from the measurement model), and beta_Z1 is the surrogate slope. Exposure enters Z as beta_Z1 A, contributing variance beta_Z1^2 sigma_A^2, so the reliability (conditional on X and D) is:

$$\lambda = \frac{\beta_{Z1}^2\,\sigma_A^2}{\beta_{Z1}^2\,\sigma_A^2 + \sigma_Z^2}$$

The denominator, Var(Z | X, D), is identified, but how it splits is not. A way to understand reliability or to ask about it is: "An area's satellite PM2.5 reads 10 micrograms per cubic metre above what is typical for areas with the same X and D. How far above typical do we expect its true exposure to be?" With a slope of 1, a reliability of 0.7 means about 7, and the rest is expected to be error. Innes et al. (2021) note that researchers often fall back on reliability when validation evidence was not collected, which is our situation. The other two candidates are the slope beta_Z1 (how much Z changes per unit of true exposure, so far fixed at 1) and the shift beta_Z0 (a constant over- or under-reading, so far fixed at 0). I am still working out whether these should be the bias parameters at all. (Shift, not offset, to avoid confusion with the population offset.)

## Priors

Reliability is the only bias parameter I vary, with a Uniform prior over a range, and only the interval changes between analyses. The other priors are non-informative or weak, because the data can inform them.

- Outcome model (oracle and naive fits): $N(0, 10^2)$ on the intercept and coefficients, half-Cauchy(0, 1) on the spatial SD, Beta(2, 1) on the CAR correlation.
- Joint model, parameters the data can inform: $N(0, 10^2)$ on the intercept, $N(0, 0.5^2)$ on the exposure effect and N(0, 1) on the covariate coefficients, with the same spatial priors. The coefficients gamma and beta_Z2 get normal priors with SD twice that of Z, and the total SD, sqrt(Var(Z | X, D)), gets a half-normal on the same scale.
- Joint model, slope beta_Z1: fixed for now at 1, and the shift beta_Z0 is fixed at 0. The results below assume both are known.

Code: [outcome model](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_known_exposure_car.stan) (gcomp_known_exposure_car.stan) and [joint model](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_latent_exposure_D_reliab.stan) (gcomp_latent_exposure_D_reliab.stan).

## Results so far

The method is the joint Bayesian latent-exposure model, which estimates a latent A for every area along with everything else, with a prior on reliability. The only thing that differs between the joint rows is the Uniform range for reliability. The slope is fixed at 1 and everything else is identical. Linear effect, 100 areas, only 10 replicates, true lambda = 0.69. The target is the difference in average rate between exposure 12 and 8, with error (posterior median) and width relative to the truth.

$$\mathrm{ATE} = \theta(12) - \theta(8)$$

| Method (assumed lambda) | ATE error | Interval contains truth | Interval width |
|:--------------|-----:|-----:|-----:|
| Oracle (A known) | +4% | 90% | 98% |
| Naive (Z as A) | -34% | 50% | 79% |
| Joint, informative [0.6, 0.8] | +2% | 100% | 126% |
| Joint, wide [0.4, 0.95] | +13% | 100% | 172% |
| Joint, vague [0.05, 1] | +56% | 100% | 413% |
| Joint, wrong low [0.3, 0.55] | +61% | 70% | 218% |
| Joint, wrong high [0.85, 1] | -22% | 80% | 93% |

An informative or plausibly wide range removes most of the naive bias, a wrong range gives a biased answer, and a vague range gives a very wide interval and poor sampling (worst R-hat 1.30).

## Spline results (nonlinear effect)

The joint model with a natural cubic spline in the latent exposure, a linear true effect fitted flexibly and only the wide range [0.4, 0.95]. The curve is judged over exposure 7 to 13.

| Method | ATE error | Interval contains truth | Curve coverage (pointwise) | Whole curve inside |
|:--------------|-----:|-----:|-----:|-----:|
| Oracle (A known) | +16% | 70% | 0.91 | 70% |
| Naive (Z as A) | -36% | 70% | 0.87 | 70% |
| Joint, wide [0.4, 0.95] | +13% | 100% | 0.96 | 80% |



## What I am thinking of next

A second approach: calibrate, then g-compute. Zou et al. develop two approaches and suggest running both. The joint model is the first. The second has no latent variable: replace A with its best prediction given what we observe, E[A | Z, X, D], then run the same Bayesian g-computation (regression calibration, RC). Nab and Groenwold (2021) show that without validation data, RC with an assumed error variance drawn from a plausible range is a recommended sensitivity analysis, the same idea as my Uniform range on reliability. The data identify the effect of D, the mean of Z given X and the leftover variance, and I assume the rest. Removing the effect of D from Z (call the result Z*), for an assumed reliability with slope 1 and shift 0:

$$\hat{A}_i = (1 - \lambda)(\hat\gamma_0 + X_i^\top \hat\gamma) + \lambda Z^*_i$$

This weights the covariates more when Z is less reliable. I would draw lambda from the same Uniform range as the joint model, calibrate, run the g-computation and pool, so the two methods compare directly. The limits are that lambda is assumed and the calibrated value is treated as if it were A.

Benchmarks. Josey et al. (2023) is not usable as published, since their error variance comes from replicate grid cells and monitors. Without validation data the candidates are the naive and oracle fits, the approach above and a simplified Agogo et al. (2016).

Improving the nonlinear fit (main next step). This is the least developed part. The spline joint model has only been run with one reliability range, a fit takes about 10 minutes and some do not converge. I would fix the sampling, run it over the same ranges as the linear case and add an exposure by covariate interaction, since leaving it out biases even the oracle.

Next simulation (not yet run). With the truth fixed (true lambda 0.69, slope 1, shift 0), vary the prior on reliability: its centre (below, at and above the truth), its width and its shape (Uniform against triangular). Then let the slope vary under a prior range, with at least 100 replicates.

## Things I would like your view on

- Are reliability, slope and shift the right bias parameters, with Uniform ranges? I am still deciding this myself.
- Should the informative range come from CanOSSEM (Paul et al. 2022) data, expert judgement, or stay hypothetical?
- Is calibrate-then-g-compute worth including as the second approach, and what is a fair benchmark without validation data?
- Nonlinear effects: if the effect of exposure differs by a covariate (an A by X1 term), an additive spline model omits it and even the oracle is biased (about 17% low in a sinusoidal scenario). With a latent A the interaction involves an unobserved variable. How would you handle interactions when the exposure is latent, and can the data identify them?
