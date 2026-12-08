# Thesis update: priors on reliability

Recall that we never observe the true exposure A (PM2.5), only a surrogate Z, for areas i = 1, ..., n. The setup has three models. The measurement (classical error) model, where D is a calibration variable that explains some of the error:

$$Z_i = \beta_{Z0} + \beta_{Z1} A_i + \beta_{Z2} D_i + \epsilon_i, \qquad \epsilon_i \sim $N(0, \sigma_Z^2)$$$

The exposure model, where true exposure depends on the measured covariates X:

$$A_i = \gamma_0 + X_i^\top \gamma + \delta_i, \qquad \delta_i \sim $N(0, \sigma_A^2)$$$

And the outcome model for counts, with a log-population offset and a spatial (CAR) effect phi:

$$Y_i \sim \mathrm{Poisson}(\mu_i), \qquad \log \mu_i = \log \mathrm{Pop}_i + \beta_0 + \beta_A A_i + X_i^\top \beta_X + \phi_i$$

## Going back to what the sensitivity parameters should be

My earlier work centred on sigma_Z, but it did not seem satisfactory enough and was difficult to specify properly. I went back to the two unmeasured confounding papers, Zou et al. and McCandless and Somers (2017), to see how they decide on bias parameters, priors and so on. What I took from them is that their bias parameters each describe a relationship between the unmeasured confounder U and the rest of the model, in a simple form such as a log odds or log rate ratio. A clinician or other non-statistician can understand what is being assumed and say what range seems believable. Both put Uniform priors on these and change the width or centre, which seems to be the easiest route to go.

Inherently, our methods are a bit different in practice, so the challenge was understanding what the analogue is for our method. Our unobserved (latent) variable is A, so the counterparts are the quantities linking A to what we do see. The main difference is that in those papers the effect of U on the outcome is a bias parameter, while the effect of A on the outcome (beta_A) is what we are after. The links to Z are the unknown ones. The exposure-model coefficients (gamma) also involve A, but they follow from the regression of Z on X, which the data identify, once the three quantities below are set.

## Reliability, slope and shift (candidate bias parameters)

Reliability is a standard quantity (for example Innes et al. 2021). With a classical error Z = A + U, it is the share of the variance of the measured value that comes from the true value:

$$\lambda = \frac{\mathrm{Var}(A)}{\mathrm{Var}(Z)} = \frac{\sigma_A^2}{\sigma_A^2 + \sigma_U^2}$$

In our notation, sigma_A is the standard deviation of true exposure that is not explained by the covariates X (from the exposure model), sigma_Z is the standard deviation of the error in Z that is not explained by A or D (from the measurement model), and beta_Z1 is the surrogate slope. Exposure enters Z as beta_Z1 A, contributing variance $\beta_{Z1}^2 \sigma_A^2$, so the reliability (conditional on X and D) is:

$$\lambda = \frac{\beta_{Z1}^2\,\sigma_A^2}{\beta_{Z1}^2\,\sigma_A^2 + \sigma_Z^2}$$

The denominator, Var(Z | X, D), is identified, but how it splits is not. A way to understand reliability or to ask about it is: "An area's satellite PM2.5 reads 10 micrograms per cubic metre above what is typical for areas with the same X and D. How far above typical do we expect its true exposure to be?" With a slope of 1, a reliability of 0.7 means about 7, and the rest is expected to be error. Innes et al. (2021) note that researchers often fall back on reliability when validation evidence was not collected, which is our situation. The other two candidates are the slope beta_Z1 (how much Z changes per unit of true exposure, so far fixed at 1) and the shift beta_Z0 (a constant over- or under-reading, so far fixed at 0). I am still working out whether these should be the bias parameters at all. (Shift, not offset, to avoid confusion with the population offset.)

## Priors

The priors fall into three groups. Reliability is the bias parameter, which the data cannot identify, so its prior carries outside information and is the only one I vary. The slope and shift are fixed for now. Everything else the data can inform, so those priors are weak and meant to stay out of the way.

The data identify the total variation of Z given X and D, which I call tau. Reliability decides how that splits. With the slope at 1, the real exposure part is sigma_A = sqrt(reliability) x tau and the error part is sigma_Z = sqrt(1 - reliability) x tau. So a prior on reliability is a prior on how much of tau is signal.

| Parameter | What it is | Prior in the joint model (SD of Z is about 2.4 in the simulations) |
|:----------------|:--------------------------|:--------------------------|
| Reliability | share of the variation in Z (given X and D) that is real exposure | Uniform(low, high), range varies |
| Slope beta_Z1 | change in Z per unit of true exposure | fixed at 1 |
| Shift beta_Z0 | constant over- or under-reading | fixed at 0 |
| tau | how much Z still varies between areas with the same X and D (a standard deviation) | $N(0, 4.8^2)$ truncated to positive values (true value 1.8) |
| gamma intercept | average true exposure when X is at its mean | $N(\bar{Z}, 4.8^2)$ with $\bar{Z}$ the mean of Z (true value 10) |
| gamma | how the covariates X relate to true exposure | $N(0, 4.8^2)$ each |
| beta_Z2 | how much Z changes with D | $N(0, 4.8^2)$ (true value 0.5) |
| beta_A | log rate ratio per unit of exposure | $N(0, 0.5^2)$ (true value 0.1) |
| beta_0, beta_X | outcome intercept and covariate effects | $N(0, 10^2)$ and $N(0, 1^2)$ each (true intercept -4) |
| sigma_phi, rho | spatial SD and spatial correlation (CAR) | half-Cauchy(0, 1) and Beta(2, 1) |

The reliability ranges in the results are informative [0.6, 0.8], wide [0.4, 0.95], vague [0.05, 1], wrong low [0.3, 0.55] and wrong high [0.85, 1], against a true value of 0.69. Because the slope and shift are fixed, the results assume both are known. The oracle and naive fits use the outcome model alone, with $N(0, 10^2)$ on the intercept, exposure effect and covariate effects and the same spatial priors.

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

## Slope sensitivity (linear case)

Same datasets and the informative and wide reliability ranges, now with a Uniform range for the slope centred at the true value 1. This tests how much we lose when the slope is not known exactly, not what happens if the guess is wrong. The fits use a version of the model written on the scale of Z (gcomp_latent_exposure_D_reliab_zscale.stan), where the slope is drawn only from its prior.

| Reliability range, slope range | ATE error | Interval contains truth | Interval width |
|:--------------|-----:|-----:|-----:|
| Informative, fixed at 1 | +2% | 100% | 124% |
| Informative, [0.8, 1.2] | -2% | 100% | 173% |
| Informative, [0.6, 1.4] | -5% | 100% | 274% |
| Wide, fixed at 1 | +13% | 100% | 173% |
| Wide, [0.8, 1.2] | +9% | 100% | 245% |
| Wide, [0.6, 1.4] | +4% | 100% | 405% |

Not knowing the slope mostly costs width. The ATE changes much less than the interval does, and the fits converge (worst R-hat 1.02). My first version put the weak priors on the true exposure scale, which quietly favoured small slopes and made the ATE look about 25 to 30% low.

## Spline results (nonlinear effect)

The joint model with a natural cubic spline in the latent exposure, a linear true effect fitted flexibly and only the wide range [0.4, 0.95]. The curve is judged over exposure 7 to 13.

| Method | ATE error | Interval contains truth | Curve coverage (pointwise) | Whole curve inside |
|:--------------|-----:|-----:|-----:|-----:|
| Oracle (A known) | +16% | 70% | 0.91 | 70% |
| Naive (Z as A) | -36% | 70% | 0.87 | 70% |
| Joint, wide [0.4, 0.95] | +13% | 100% | 0.96 | 80% |



## What I am thinking of next

Improving the nonlinear fit (main next step). This is the least developed part. The spline joint model has only been run with one reliability range, a fit takes about 10 minutes and some do not converge. I would fix the sampling, run it over the same ranges as the linear case and add an exposure by covariate interaction, since leaving it out biases even the oracle.

Next simulation (not yet run). With the truth fixed (true lambda 0.69, slope 1, shift 0), vary the prior on reliability: its centre (below, at and above the truth), its width and its shape (Uniform against triangular). Then add a wrong centre for the slope, with at least 100 replicates.

## Things I would like your view on

- Are reliability, slope and shift the right bias parameters, with Uniform ranges? I am still deciding this myself.
- Should the informative range come from CanOSSEM (Paul et al. 2022) data, expert judgement, or stay hypothetical?
- Zou et al. suggest running two approaches. Would a second approach with no latent variable, such as regression calibration with an assumed reliability range (as in Nab and Groenwold 2021), be worth adding, and what would be a fair benchmark without validation data?
- Nonlinear effects: if the effect of exposure differs by a covariate (an A by X1 term), an additive spline model omits it and even the oracle is biased (about 17% low in a sinusoidal scenario). With a latent A the interaction involves an unobserved variable. How would you handle interactions when the exposure is latent, and can the data identify them?
