# Thesis update: priors on reliability

Recall that we never observe the true exposure A (PM2.5), only a surrogate Z, for areas i = 1, ..., n. The setup has three models. The measurement (classical error) model, where D is a calibration variable that explains some of the error:

$$Z_i = \beta_{Z0} + \beta_{Z1} A_i + \beta_{Z2} D_i + \epsilon_i, \qquad \epsilon_i \sim N(0, \sigma_Z^2)$$

The exposure model, where true exposure depends on the measured covariates X:

$$A_i = \gamma_0 + X_i^\top \gamma + \delta_i, \qquad \delta_i \sim N(0, \sigma_A^2)$$

And the outcome model for counts, with a log-population offset and a spatial (CAR) effect phi:

$$Y_i \sim \mathrm{Poisson}(\mu_i), \qquad \log \mu_i = \log \mathrm{Pop}_i + \beta_0 + \beta_A A_i + X_i^\top \beta_X + \phi_i$$

## Going back to what the sensitivity parameters should be

My earlier work centred on sigma_Z, but it was difficult to specify properly. I went back to the two unmeasured confounding papers, Zou et al. and McCandless and Somers (2017), to see how they choose bias parameters and priors. Their bias parameters each describe a relationship between the unmeasured confounder U and the rest of the model, in a simple form such as a log rate ratio, so a non-statistician can say what range seems believable. Both put Uniform priors on these and change the width or centre.

Our latent variable is A, so the analogues are the quantities linking A to what we see. In those papers the effect of U on the outcome is a bias parameter, while the effect of A on the outcome (beta_A) is what we are after. The links to Z are the unknown ones.

## Reliability, slope and shift (candidate bias parameters)

Reliability is a standard quantity (for example Innes et al. 2021). With a classical error Z = A + U, it is the share of the variance of the measured value that comes from the true value:

$$\lambda = \frac{\mathrm{Var}(A)}{\mathrm{Var}(Z)} = \frac{\sigma_A^2}{\sigma_A^2 + \sigma_U^2}$$

In our notation, sigma_A is the SD of true exposure not explained by X (exposure model), sigma_Z is the SD of the error in Z not explained by A or D (measurement model), and beta_Z1 is the surrogate slope. Exposure enters Z as beta_Z1 A, contributing variance beta_Z1 squared times sigma_A squared, so the reliability (conditional on X and D) is:

$$\lambda = \frac{\beta_{Z1}^2\,\sigma_A^2}{\beta_{Z1}^2\,\sigma_A^2 + \sigma_Z^2}$$

The denominator, Var(Z | X, D), is identified, but how it splits is not. One way to ask about reliability: "An area's satellite PM2.5 reads 10 micrograms per cubic metre above what is typical for areas with the same X and D. How far above typical do we expect its true exposure to be?" With a slope of 1, a reliability of 0.7 means about 7. Innes et al. (2021) note that researchers often use reliability when validation data were not collected, as here. The other two candidates are the slope beta_Z1 (change in Z per unit of true exposure, fixed at 1) and the shift beta_Z0 (a constant over- or under-reading, fixed at 0).

## Priors

Reliability is the bias parameter, which the data cannot identify, so its prior carries outside information and is the only one I vary. The shift is fixed, and the slope is fixed at 1 except in the slope sensitivity. Everything else the data can inform, so those priors are weak.

The model is written on the scale of Z, with A' = slope x A. The data identify the total variation of Z given X and D, which I call tau, and reliability splits it into a real exposure part (sqrt(reliability) x tau) and an error part (sqrt(1 - reliability) x tau). The slope is only used after fitting, to turn the effect per unit of A' into the effect per unit of true exposure.

| Parameter | What it is | Prior in the joint model (SD of Z is about 2.4 in the simulations) |
|:----------------|:--------------------------|:--------------------------|
| Reliability | share of the variation in Z (given X and D) that is real exposure | Uniform(low, high), range varies |
| Slope beta_Z1 | change in Z per unit of true exposure | fixed at 1, or Uniform in the slope sensitivity |
| Shift beta_Z0 | constant over- or under-reading | fixed at 0 |
| tau | how much Z still varies between areas with the same X and D (a standard deviation) | $N(0, 4.8^2)$ truncated to positive values (true value 1.8) |
| gamma intercept | average A' when X is at its mean | $N(\bar{Z}, 4.8^2)$ with $\bar{Z}$ the mean of Z (true value 10) |
| gamma | how the covariates X relate to A' | $N(0, 4.8^2)$ each |
| beta_Z2 | how much Z changes with D | $N(0, 4.8^2)$ (true value 0.5) |
| beta_A / slope | log rate ratio per unit of A' | $N(0, 0.5^2)$ (true value 0.1) |
| beta_0, beta_X | outcome intercept and covariate effects | $N(0, 10^2)$ and $N(0, 1^2)$ each (true intercept -4) |
| sigma_phi, rho | spatial SD and spatial correlation (CAR) | half-Cauchy(0, 1) and Beta(2, 1) |

The reliability ranges in the results are informative [0.6, 0.8], wide [0.4, 0.95], vague [0.05, 1], wrong low [0.3, 0.55] and wrong high [0.85, 1], against a true value of 0.69. The oracle and naive fits use the outcome model alone, with the same priors as the joint model on the intercept, exposure effect, covariate effects and spatial terms. In the spline study the spline coefficients get $N(0, 5^2)$ in every model.

Code: [outcome model](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_known_exposure_car_matched.stan) (gcomp_known_exposure_car_matched.stan) and [joint model](https://github.com/vojohnso/UoFT_Thesis/blob/main/Simulation/stan/models/gcomp_latent_exposure_D_reliab_zscale.stan) (gcomp_latent_exposure_D_reliab_zscale.stan).

## Results so far

The method is the joint Bayesian latent-exposure model, which estimates a latent A for every area with a prior on reliability. The joint rows differ only in the Uniform range for reliability. Linear effect, 100 areas, only 10 replicates, true lambda = 0.69. The target is the difference in average rate between exposure 12 and 8, with error (posterior median) and width relative to the truth.

$$\mathrm{ATE} = \theta(12) - \theta(8)$$

| Method (assumed lambda) | Slope fixed: error | contains | width | Slope in [0.8, 1.2]: error | width | Slope in [0.6, 1.4]: error | width |
|:--------------|-----:|-----:|-----:|-----:|-----:|-----:|-----:|
| Oracle (A known) | +4% | 80% | 96% | | | | |
| Naive (Z as A) | -34% | 50% | 80% | | | | |
| Joint, informative [0.6, 0.8] | +1% | 100% | 125% | -2% | 174% | -6% | 274% |
| Joint, wide [0.4, 0.95] | +13% | 100% | 172% | +8% | 247% | +4% | 408% |
| Joint, vague [0.05, 1] | +53% | 100% | 387% | +42% | 606% | +32% | 1192% |
| Joint, wrong low [0.3, 0.55] | +62% | 70% | 217% | +53% | 361% | +48% | 685% |
| Joint, wrong high [0.85, 1] | -22% | 80% | 92% | -25% | 122% | -27% | 179% |

An informative or plausibly wide range removes most of the naive bias, a wrong range gives a biased answer, and a vague range gives a very wide interval and poor sampling (ATE effective sample size as low as 126, worst R-hat 1.17). In the last four columns the slope is unknown, with a Uniform range centred at the true value 1 (not a wrong guess). The ATE changes little but the interval widens a lot, and coverage stays at 90 to 100%.

## Spline results (nonlinear effect)

The joint model with a natural cubic spline in the latent exposure (5 columns, $N(0, 5^2)$ on the coefficients), slope fixed at 1, 10 replicates per true curve.

| Method | Linear truth: error | contains | width | Quadratic truth: error | contains | width |
|:----------------|----:|----:|----:|----:|----:|----:|
| Oracle (A known) | +14% | 70% | 128% | +8% | 90% | 63% |
| Naive (Z as A) | -37% | 70% | 116% | -32% | 40% | 63% |
| Joint, informative [0.6, 0.8] | 0% | 100% | 166% | 0% | 100% | 83% |
| Joint, wide [0.4, 0.95] | +13% | 100% | 200% | +1% | 100% | 94% |
| Joint, vague [0.05, 1] | +75% | 90% | 546% | +1% | 100% | 94% |
| Joint, wrong low [0.3, 0.55] | +59% | 80% | 252% | +26% | 100% | 105% |
| Joint, wrong high [0.85, 1] | -25% | 90% | 128% | -18% | 90% | 69% |

A sensible range removes the naive attenuation for both curves, and a wrong range biases the answer as before. The spline fits sample much worse than the linear ones (worst R-hat 2.13, up to 254 divergences), and even the oracle has R-hat 1.26, so part of this is the flexible curve itself. A wrong slope matters more for a curved truth: with the informative range the quadratic error goes from 0% to -13% (slope in [0.8, 1.2]) and -36% (slope in [0.6, 1.4]).

## What I am thinking of next

Improving the nonlinear fit (main next step). The spline model does not sample well, so I would try a shrinkage prior on its coefficients (which also makes more knots safe), then add an exposure by covariate interaction, since leaving it out biases even the oracle.

Next simulation (not yet run). Vary the reliability prior (centre below, at and above the truth, width, and shape: Uniform against triangular), then a wrong slope centre, with at least 100 replicates.

## Things I would like your view on

- Are reliability, slope and shift the right bias parameters, with Uniform ranges? I am still deciding.
- Should the informative range come from CanOSSEM (Paul et al. 2022) data, expert judgement, or stay hypothetical?
- Zou et al. suggest running two approaches. Would regression calibration with an assumed reliability range (Nab and Groenwold 2021) be worth adding as a second approach, and what is a fair benchmark without validation data?
- Nonlinear effects: if the effect of exposure differs by a covariate (an A by X1 term), an additive spline omits it and even the oracle is biased. How should interactions be handled when the exposure is latent?
