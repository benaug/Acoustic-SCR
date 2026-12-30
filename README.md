# Acoustic-SCR

We would like to estimate animal density from acoustic surveys. However, several recorders can detect the same call and an individual can call several times. Therefore, even if we know which recordings were of the same call, we may have little information about how many individuals we detected. For a given number of detected calls, assigning more calls to the same individuals generally increases the estimated call rate and reduces the estimated density.

In all six examples, we use a **signal strength model** with linear attenuation and a recording threshold. We assume that mean received signal strength declines linearly with distance from the call location to the recorder. A recorder detects a call if the received signal strength reaches the threshold.

Suppose an individual calls three times while two recorders are operating, each with a recording threshold of 60 dB. We might observe `(65, NA)` for the first call and `(63, 61)` for the second, with both recorders missing the third. Thus, we have three recorded signal strengths from two calls made by one individual. If individual identities are unknown, the signal strengths help us estimate where the two calls originated and therefore how likely they are to have come from the same individual.

If we knew only which recorders detected each call, the corresponding capture histories would be `(1, 0)` and `(1, 1)`. We could then use a half-normal or hazard-rate detection function to model the probability of detecting a call as a function of distance ([Borchers and Efford 2008, Section 3.3](https://doi.org/10.1111/j.1541-0420.2007.00927.x)). The models for animal density, call counts and call locations could stay the same. We would need to change the observation likelihood and the custom samplers that use signal strength.

Here, we fit spatial capture–recapture (SCR) models for stationary and mobile callers with known or unknown individual identities using Markov chain Monte Carlo (MCMC) in NIMBLE ([de Valpine et al. 2017](https://doi.org/10.1080/10618600.2016.1172487)). **In all six examples, recordings of the same call have already been matched across recorders.** The unknown identity is that of the individual that made the call. The examples assume that all calls are from the species of interest and that either all or none of the detected calls have known individual identities.

[Example scripts](#example-scripts) · [Observation model](#from-simulation-to-the-fitted-model) · [Choosing a buffer](#choosing-a-buffer) · [Custom updates](#custom-updates-by-model) · [Stationary unknown IDs](#stationary-callers-with-unknown-individual-ids) · [Mobile unknown IDs](#mobile-callers-with-unknown-individual-ids) · [Checking a fit](#checking-a-fit)

## Example scripts

| Example script | Call locations | Individual IDs | Calls per individual |
|---|---|---|---|
| [`testscript stationary knownID.R`](testscript%20stationary%20knownID.R) | Stationary | Known | Poisson |
| [`testscript stationary unknownID.R`](testscript%20stationary%20unknownID.R) | Stationary | Unknown | Poisson |
| [`testscript stationary knownID ztNB.R`](testscript%20stationary%20knownID%20ztNB.R) | Stationary | Known | Zero-truncated negative binomial (ztNB) |
| [`testscript stationary unknownID ztNB.R`](testscript%20stationary%20unknownID%20ztNB.R) | Stationary | Unknown | Zero-truncated negative binomial (ztNB) |
| [`testscript mobile knownID.R`](testscript%20mobile%20knownID.R) | Mobile | Known | Poisson |
| [`testscript mobile unknownID.R`](testscript%20mobile%20unknownID.R) | Mobile | Unknown | Poisson |

We suggest starting with the stationary Poisson model with known IDs. Open the script in R and run it by section from the repository root. The examples use `nimble`, `coda`, `fields` and `RColorBrewer` and require a C++ compiler configured for R. Each script simulates a data set, plots the observations, initializes and compiles a model, runs the MCMC and compares the estimates with the values used to simulate the data. The [EURING slides](Acoustic%20SPIM%20Euring.pdf) describe earlier work.

In the [interactive animation of mobile callers with unknown IDs](Animations/Mobile-callers.html), you can follow a detected call across MCMC iterations and see how a split or merge changes the estimated number of detected individuals. On GitHub, download the HTML file and open it in a browser, or [watch the shorter GIF](Animations/Mobile-callers-thin.gif). The [animation guide](Animations/README.md) describes how we recorded the draws and made the animation.

### Which population are we estimating?

An individual can go undetected because it did not call or because the recorders missed all of its calls. Under the Poisson model, abundance $N$ (`N.ind`) includes both types of undetected individuals. The probability of making no calls is determined by the expected number of calls per individual during the survey, $\lambda_C$ (`lambda.C`). For example, if $\lambda_C=10$, this probability is $\exp(-10)$, or about 0.000045.

Suppose instead that individuals have a 0.5 probability of belonging to the calling population during the survey. If the probability of belonging to the calling population is constant across space and membership is independent among individuals, the density of callers is half the population density. Doubling population density and halving this probability would produce the same distribution of callers under the Poisson point process below. Thus, the recordings from a single survey cannot distinguish these populations without additional information or assumptions about calling.

When the population of interest is the individuals that called at least once, we can model their abundance directly with the stationary ztNB models. Here, $N$ includes callers whose calls were all missed. Alternatively, for each posterior draw from a Poisson model we can count the individuals with at least one call, including missed calls. This estimate still depends on the Poisson assumption. Both mobile examples assume Poisson call counts.

## From simulation to the fitted model

We use the same notation throughout, translating the notation in the papers cited below. The [Poisson simulator](sim.Acoustic.ss.R) and [ztNB simulator](sim.Acoustic.ss.ztNB.R) return the survey design in `data$constants`, the observations in `data$capture` and the simulated population and calls in `data$truth`. The initializers use the design and observations. For field data the simulation and comparisons with known values can be omitted.

### Inhomogeneous density

Following [Borchers and Efford (2008, Section 3.1)](https://doi.org/10.1111/j.1541-0420.2007.00927.x), we model activity centers as an inhomogeneous Poisson point process. In the examples, we divide the state space $\mathcal S$ into $C$ equal-area cells (`n.cells`) of area $A$ (`cellArea`). For cell $c$, let $I_c$ indicate habitat (`InSS`) and $x_c$ be the density covariate (`D.cov`). With density $D_0$ (`D0`) where the covariate is zero and slope $\beta_D$ (`D.beta1`), the relative density $w_c$ and density $D_c$ are

$$
w_c=I_c\exp(\beta_D x_c),\qquad D_c=D_0 w_c.
$$

The expected abundance in cell $c$ is $A D_c$. Expected abundance in the state space, $\Lambda$ (`lambda.ind`), and realized abundance are related by

$$
\Lambda=D_0 A\sum_{c=1}^C w_c,\qquad N\sim\mathrm{Poisson}(\Lambda).
$$

Conditional on $N$, the $N$ activity centers $\mathbf s_i$ (`s[i,1:2]`) are independent with density $f(\mathbf s)=D(\mathbf s)/\Lambda$, where $D(\mathbf s)=D_c$ in cell $c$. Thus we select a cell with probability proportional to $w_c$ (`pi.cell` after normalization) and draw a uniform location within the cell. The density covariate is constant within a cell, but the locations are continuous.

The examples use 121 recorders on a unit grid from 0 to 10 on each axis, a buffer of 3 and cell width 0.25. The cells start at the lower left with the first coordinate varying fastest. We standardize the covariate over habitat and choose the log density intercept `D.beta0` so that $\Lambda=50$. The corresponding parameter in the fitted model is `D0 = exp(D.beta0)`. In the example scripts `lambda.cell` contains expected abundance per cell. In `data$truth` and inside `nimbleCode` the same name refers to $w_c$ because the common factor $D_0 A$ cancels from the cell probabilities.

### Calls and received signal levels

Let $T_i$ (`calls[i]`) be the number of calls made by individual $i$ during the survey. In the Poisson models $T_i\sim\mathrm{Poisson}(\lambda_C)$. In the ztNB models we condition a negative binomial count on being positive. Its mean **before truncation** is $\lambda_C$ and its size is $\theta_C$ (`theta.C`). The variance before truncation is

$$
\lambda_C+\frac{\lambda_C^2}{\theta_C}.
$$

Let $a_r$ identify the individual that made call $r$ and $\mathbf u_r$ be the call location (`callID` and `u` in the mobile models). A stationary caller makes all its calls at $\mathbf s_{a_r}$. For a mobile caller the two coordinates of each call are independent normal draws centered on the corresponding activity center coordinates with spatial scale parameter $\sigma_u$ (`sigma.u`). Locations are independent among calls conditional on the activity center. A call can fall outside the state space even though its activity center must be in habitat.

For recorder $j=1,\ldots,J$ at $\mathbf x_j$ (`X[j,1:2]`), let $d_j(\mathbf u)=\Vert\mathbf u-\mathbf x_j\Vert$ (`D` in the full distance calculation). The signal level $E_{rj}$ in dB (`dB` in the mobile likelihood) has mean $\mu_j(\mathbf u_r)$ (`mu`) and residual standard deviation $\sigma_d$ (`sigma.d`),

$$
\mu_j(\mathbf u)=\beta_0+\beta_1 d_j(\mathbf u),\qquad
E_{rj}\mid\mathbf u_r\sim\mathrm{Normal}(\mu_j(\mathbf u_r),\mathrm{SD}=\sigma_d).
$$

Here $\beta_0$ (`beta0`) is the mean level at the source and $\beta_1$ (`beta1`) is the change in mean level per unit distance. We use the linear signal model described by [Efford, Dawson and Borchers (2009)](https://doi.org/10.1890/08-1735.1). [Dawson and Efford (2009)](https://doi.org/10.1111/j.1365-2664.2009.01731.x) also considered attenuation with a spherical spreading term. The linear model above omits that term.

We assume independent errors among recorders and calls conditional on the call locations and parameters. Recorder $j$ records the level $e_{rj}$ if it reaches the threshold $b$ (`mindB`). Otherwise, we only know that $E_{rj}<b$. Consequently, an `NA` in `data$capture$dB.obs` means the recorder was operating and missed the call. An inoperative recorder would require a change to the likelihood.

Let $\Phi$ be the standard normal distribution function and $\varphi$ the normal density parameterized by mean and standard deviation. The probability $q_j(\mathbf u)$ that recorder $j$ misses a call and the probability $q_{\mathrm{call}}(\mathbf u)$ that all recorders miss it are

$$
q_j(\mathbf u)=\Phi\left(\frac{b-\mu_j(\mathbf u)}{\sigma_d}\right),\qquad
q_{\mathrm{call}}(\mathbf u)=\prod_{j=1}^J q_j(\mathbf u).
$$

For a call detected by the set of recorders $\mathcal J_r$, the contribution of the observed signal levels and nondetections is

$$
h_r(\mathbf u)=
\prod_{j\in\mathcal J_r}\varphi(e_{rj}\mid\mu_j(\mathbf u),\mathrm{SD}=\sigma_d)
\prod_{j\notin\mathcal J_r}q_j(\mathbf u).
$$

The density for a recorded level is unconditional on exceeding the threshold because the observation includes the fact that the call was detected. For the example above, the first call contributes a normal density at 65 dB and a miss probability at the second recorder. The second call contributes two normal densities. The third call contributes $q_{\mathrm{call}}$ if we include its location and count in the model.

### What goes into the data set

Let $Y_i$ be the number of detected calls by individual $i$ and $y_i$ its observed or currently assigned value (`calls.detected[i]`). The number of detected calls $y$ (`data$capture$n.obs`) is the number of rows in `dB.obs`. The number of detected individuals $n$ (`n.ind.obs`) is the number of individuals with $y_i>0$.

* With known IDs, `clusterID.obs` gives the individual for each row, numbered consecutively starting at 1. For stationary callers we can summarize the observations by individual and recorder using the number of detections and the sum and sum of squares of the recorded levels above threshold (`n.detect`, `sum.excess` and `ss.excess`).
* With unknown IDs, the simulator shuffles the rows and withholds the individual labels. The MCMC assigns each detected call to an individual. Thus $n$ can change from one draw to the next.
* Calls missed by the entire array have no row in `dB.obs`. To count recorders per detected call, use `rowSums(!is.na(data$capture$dB.obs))`. The simulator's `data$truth$n.loc.obs` also includes missed calls.

## Choosing a buffer

We choose the buffer based on the probability of detecting an individual at least once during the survey. An individual whose activity center is outside the recorder array may call closer to the array. Further, even if the probability of detecting any one call is low, the probability of detecting at least one of many calls can be appreciable.

Let $p(\mathbf s)$ be the probability of detecting a single call from an individual with activity center $\mathbf s$. For stationary callers $p(\mathbf s)=1-q_{\mathrm{call}}(\mathbf s)$. For mobile callers we average over the movement density $f_u(\mathbf u\mid\mathbf s)$,

$$
p(\mathbf s)=\int_{\mathbb R^2}
\left(1-q_{\mathrm{call}}(\mathbf u)\right)f_u(\mathbf u\mid\mathbf s)\thinspace d\mathbf u.
$$

With Poisson calls, the probability of missing the individual is $q(\mathbf s)=\exp(-\lambda_C p(\mathbf s))$. We give the corresponding ztNB probability [below](#stationary-likelihood-and-call-counts).

For a starting buffer we add the distance at which the mean signal reaches the threshold to the 99th percentile of the distance from the activity center to a call. The latter is zero for stationary callers and `sigma.u*sqrt(qchisq(0.99,2))` for mobile callers. With the mobile example parameters the two distances are 0.67 and 0.76. For an activity center opposite the middle recorder on the left edge of the array, the probability of at least one detection is about 99.97% at half the 99% movement radius, 2.8% at the starting buffer of 1.43 and 0.00088% at 2 units.

<details>
<summary>Calculate these probabilities in R</summary>

We integrate over the two standardized call coordinates on a grid extending eight standard deviations from the activity center in each direction. Here $\lambda_C=10$, $\sigma_u=0.25$, $\beta_0=70$, $\beta_1=-15$, $\sigma_d=2$ and $b=60$.

```r
X <- as.matrix(expand.grid(0:10, 0:10))
h <- 0.1
v <- seq(-8, 8, by=h)
offset <- expand.grid(x=v, y=v)
weight <- with(offset, dnorm(x)*dnorm(y)*h^2)
p.detect <- function(buffer) {
  u <- -buffer + 0.25*offset$x
  v <- 5 + 0.25*offset$y
  log.q <- numeric(length(u))
  for(j in seq_len(nrow(X))) {
    d <- sqrt((u-X[j,1])^2 + (v-X[j,2])^2)
    log.q <- log.q + pnorm(60, 70-15*d, 2, log.p=TRUE)
  }
  p <- sum(weight*(-expm1(log.q)))
  -expm1(-10*p)
}
r99 <- 0.25*sqrt(qchisq(0.99, 2))
sapply(c(r99/2, r99+10/15, 2, 3), p.detect)
```

</details>

We recommend checking several locations around the boundary, including those facing edge recorders, with plausible parameter values that give a long detection range. Increase the buffer until the probability of detecting individuals along the boundary is negligible. Then check that the density estimates are insensitive to a further increase. A larger state space generally requires more rows for individuals and calls.

## Initializing a model

The examples follow the fitting workflow in `SCR-Estimation-Methods`. Under **Fit model in NIMBLE**, choose the number of rows for individuals, $M$ (`M` or `M.s`), and for mobile callers the number of rows for calls, $M_{\mathrm{call}}$ (`M.u`). Leave room for undetected individuals and missed calls.

Supply starting values for `beta0`, `beta1` and `sigma.d` in `inits`. Include `theta.C` for ztNB and supply `sigma.u` for mobile callers. The examples use the simulation settings to choose some of these values. Replace them with plausible values for field data. For example, after simulating stationary Poisson data with known IDs and setting `M`, we can use

```r
inits <- list(beta0=70, beta1=-15, sigma.d=2)
nimbuild <- init.data.stationary.knownID(data=data, M=M, inits=inits,
                                        trim="adaptive", radius.ref=NULL,
                                        tile.width=NULL, radius.cap=NULL)
Niminits <- nimbuild$Niminits
constants <- nimbuild$constants
Nimdata <- nimbuild$Nimdata
nimbuild$trimming
```

The other initializers are [stationary unknown ID](init.data.stationary.unknownID.R), [mobile known ID](init.data.mobile.knownID.R) and [mobile unknown ID](init.data.mobile.unknownID.R). Each returns starting activity centers and membership indicators for plotting. In the mobile models the observed individual labels go in `Nimdata` and provisional labels for unknown IDs go in `Niminits`.

### Centering the observation model

We sample the expected signal level above threshold, $\alpha$ (`alpha`), at a fixed distance $\rho$ (`pivot`), so the mean at distance $d$ is

$$
\mu(d)=b+\alpha+\beta_1(d-\rho),\qquad \beta_0=b+\alpha-\beta_1\rho.
$$

The initializer sets $\rho$ to two thirds of the distance at which the starting mean reaches the threshold, or zero if the starting mean at the source is below threshold. This is the mean radius for uniformly distributed points in a disk of that size. It is a convenient reference distance. When comparing chains with different pivots, compare $\beta_0$ or calculate $\alpha$ at a common distance.

The conditional bounds for $\alpha$ shift with $\beta_1$, preserving independent uniform priors on $(50,100)$ for $\beta_0$ and $(-100,0)$ for $\beta_1$. The examples use independent uniform priors on $(0,10)$ for $\sigma_d$ and, where applicable, $\sigma_u$, and on $(0,100)$ for $D_0$, $\lambda_C$ and, where applicable, $\theta_C$. The prior for $\beta_D$ is $\mathrm{Normal}(0,\mathrm{SD}=10)$. Check these bounds against the units of the coordinates, the recorded levels and the survey duration.

In the ztNB models, the negative binomial size parameter $\theta_C$ (`theta.C`) can be weakly identified, especially when we detect few individuals. We use a uniform prior on $(0,100)$ here. If you have prior information about variation in call counts among individuals, a moderately informative prior on $\theta_C$ may be useful.

### Recorder indexing for all six models

Nearby recorders contribute most of the information about nondetection. For local evaluation, [Turek et al. (2021)](https://doi.org/10.1002/ecs2.3385) used a fixed distance to identify nearby detectors for each habitat cell in advance (see also [Bischof et al., `nimbleSCR` version 0.2.1](https://doi.org/10.32614/CRAN.package.nimbleSCR)). Here we index recorders by tile and let the search distance vary with the signal parameters. **We evaluate every recorded signal, regardless of distance.** For nondetections we approximate $\log q_j$ by zero when the threshold exceeds the mean by more than 8.3 signal standard deviations. The absolute error per omitted log probability is less than `-pnorm(8.3, log.p=TRUE)`, approximately $5.21\thinspace 10^{-17}$. This is a bound for one term.

For $\beta_1<0$ the search radius $R$ (`signal.radius`) is

$$
R=\max\left(0,\frac{\beta_0-b+8.3\sigma_d}{|\beta_1|}\right).
$$

The [tile index](trap-index.R) lists recorders in order of their minimum distance from each tile. With `trim <- "adaptive"` we use the current or proposed parameters to select candidate recorders and then check distances from the activity center or call location. The index is built once. The radius continues to change with the signal parameters after burn-in.

| Setting | Default with starting values supplied | Example above with a 60 dB threshold |
|---|---|---:|
| `radius.ref` | Search radius at the starting values | 1.773 |
| `tile.width` | One fifth of `radius.ref` | 0.355 |
| `radius.cap` | Three times `radius.ref` | 5.320 |

These settings play the same role as a tile width of `sigma.ref` and a cap of `3*sigma.ref` with a search extending to five times the spatial scale parameter in regular SCR. All three distances here are in recorder coordinate units. We can supply a common positive `radius.ref` across chains and override either of the other two settings. Without starting values or a reference radius, the [index settings](init.data.common.R) default to a width of 0.5 and a cap of 3. A zero initial radius gives a warning and uses these defaults for unspecified settings.

The code scans all recorders when the radius exceeds the cap, the slope is nonnegative or the location is outside the tile grid. It also uses a full scan if the proposed index exceeds one million tiles or 20 million tile–recorder pairs. Thus a poor reference radius can increase computation time or memory use. The cap imposes no restriction on the attenuation parameters. With `trim <- "all"` the code visits every recorder and uses the same 8.3 standard deviation approximation.

The stationary known-ID models keep a separate list of detecting recorders for each individual. The stationary unknown-ID and mobile models store the tile information together in `aruIndex`. If the mobile search omits a recorder that detected the call, the observation likelihood is recalculated using all recorders. The indexed mobile model stores neither the distance nor the mean matrix. To obtain distances for active call `r` use `GetD(Cmodel$u[r, ], constants$X, 1)`. For mobile callers, `fast.obs <- FALSE` selects the all-recorder calculation and stores both distances and means. With `fast.obs <- TRUE` and `trim <- "all"` the model stores distances and calculates means as needed.

### Running the MCMC

Set the monitors and samplers before building the MCMC. Keep `nt2 <- nt` so that counts, identities and locations correspond to the same parameter draws. All six examples save every iteration. Set `adapt.until` before compilation. The examples use 500 iterations and discard them with `burnin <- adapt.until`.

After compilation, run `Cmcmc$run(0)` once, then set the number of iterations in the run line, for example `Cmcmc$run(2000, reset=FALSE)`. Repeat the latter line to extend the chain and rerun **Check the fit**. Continuing a chain preserves tuning and counters. A fresh run with `reset=TRUE` resets custom tuning. To change the adaptation period, rebuild the MCMC.

All custom proposal scales and learned pair weights stop changing at the end of burn-in. Set `adapt.until <- 0` to skip custom adaptation. Built-in NIMBLE samplers, including `AF_slice`, have their own adaptation rules.

## Custom updates by model

In their ovenbird study, [Dawson and Efford (2009)](https://doi.org/10.1111/j.1365-2664.2009.01731.x) selected one song burst per detected individual for measurement. As in [Stevenson et al. (2021)](https://doi.org/10.1111/2041-210X.13522), our stationary known-ID models use all detected calls to estimate call rate and density. We therefore distinguish the probability of detecting a call from the probability of detecting an individual during the survey. Here we use the received signal levels and estimate the parameters by MCMC.

For a stationary caller, all calls have the same probability of detection given its activity center. Consequently, we can sum over the missed calls and still update the center using the detected calls. For mobile callers we retain the locations of missed calls in the MCMC. These locations then contribute to the updates of the activity centers and $\sigma_u$.

| Model | Abundance and missed calls | Locations and attenuation | Individual identities |
|---|---|---|---|
| Stationary Poisson, known | Direct thinning, marginal Poisson rate update | Center random walks, rotations or reflections, joint slope and center move | Fixed |
| Stationary Poisson, unknown | Same | Same, with current groups | Single-call Gibbs and split–merge |
| Stationary ztNB, known | Direct thinning with ztNB miss probabilities | As for stationary Poisson | Fixed |
| Stationary ztNB, unknown | Same as ztNB known | As for stationary Poisson with current groups | Single-call Gibbs and split–merge with count weights |
| Mobile Poisson, known | Thinning of calls and individuals, conditional Poisson rate update | Call location moves, conditional center and spatial scale draws | Fixed |
| Mobile Poisson, unknown | Same, with rate integrated out during split–merge by default | As for mobile known, with location proposals averaged over individuals | Conditional ID draws and split–merge |

The table shows the default custom updates. Each test script specifies the additional NIMBLE samplers. The [common functions](Nimble%20Functions%20common.R) define the activity center distribution and the corrections for assigning individuals to rows. Changes to the model may require corresponding changes in the custom likelihoods, proposal probabilities and stored summaries.

## Stationary likelihood and call counts

Let $q_i=q_{\mathrm{call}}(\mathbf s_i)$, stored as `log.q[i]` on the log scale. For an individual with $y_i$ detected calls, the likelihood $L_i$ with known ID is

$$
L_i=F_i(y_i)\prod_{r:\thinspace a_r=i} h_r(\mathbf s_i),\qquad
F_i(k)=\sum_{m=k}^{\infty}\binom{m}{k}P(T_i=m)q_i^{m-k}.
$$

Here $k$ denotes a possible detected count and $m$ a total count. The binomial coefficient counts the ways to detect $k$ of the $m$ calls. We have already included the recorded levels and nondetections in $h_r$, so multiplying by a further $(1-q_i)^k$ would count detection twice. The probability of missing the individual is $F_i(0)$.

For [Poisson calls](Nimble%20Functions%20stationary%20knownID.R), `dPoisMarginal` uses

$$
F_i(k)=\frac{\lambda_C^k}{k!}\exp\left(-\lambda_C(1-q_i)\right).
$$

For [ztNB calls](Nimble%20Functions%20stationary%20knownID%20ztNB.R), let $G(t)$ denote the probability generating function of the negative binomial count before truncation. Removing the probability of making zero calls gives

$$
G(t)=\left(1+\frac{\lambda_C(1-t)}{\theta_C}\right)^{-\theta_C},\qquad
F_i(0)=\frac{G(q_i)-G(0)}{1-G(0)}.
$$

For $k>0$ the individual must have called, so `dZtMarginal` only needs the truncation adjustment in the denominator. With $\Gamma$ denoting the gamma function,

$$
F_i(k)=
\frac{\Gamma(\theta_C+k)}{\Gamma(\theta_C)k!}
\frac{(\lambda_C/\theta_C)^k}{1-G(0)}
\left(1+\frac{\lambda_C(1-q_i)}{\theta_C}\right)^{-(\theta_C+k)}.
$$

As $\lambda_C$ approaches zero, a ztNB individual makes one call with probability approaching one. Thus its probability of going undetected approaches $q_i$.

### Reconstructing posterior call counts

The stationary scripts reconstruct total counts after fitting. Conditional on a draw of the parameters, membership and centers, an active Poisson individual's missed count has a Poisson distribution with mean $\lambda_C q_i$. For ztNB calls the missed count has a negative binomial distribution with size $\theta_C+y_i$ and probability parameter

$$
\frac{\theta_C+\lambda_C(1-q_i)}{\theta_C+\lambda_C}.
$$

Condition this missed count on being positive only if $y_i=0$ in the ztNB model. Add $y_i$ to obtain the total. Unused rows always have zero calls. The sum over individuals is the total number of calls $T$ (`N.call`).

The following code produces another conditional draw for known IDs. The raw stationary monitors omit `calls` and `N.call`.

```r
primary <- as.matrix(Cmcmc$mvSamples)
secondary <- as.matrix(Cmcmc$mvSamples2)
samples <- reconstructCalls(primary, secondary, Nimdata$calls.detected)
mvSamples <- samples$primary
mvSamples2 <- samples$secondary
```

For unknown IDs use the detected counts from the same iteration as the corresponding parameters, membership indicators and miss probabilities.

```r
k <- secondary[,paste0("calls.detected[",seq_len(M),"]"),drop=FALSE]
samples <- reconstructCalls(primary, secondary, k)
```

## N-prior data augmentation

In the data augmentation model of [Royle, Dorazio and Link (2007)](https://doi.org/10.1198/106186007X181425), independent Bernoulli membership indicators induce a binomial distribution for abundance conditional on the membership probability. [Schofield and Barker (2014)](https://doi.org/10.1007/s10651-013-0262-3) ([open manuscript](https://arxiv.org/abs/1009.3507)) discuss how to model abundance directly. Here we specify its distribution through the point process and use [N-prior data augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation) to store a varying number of individuals in a fixed number of rows.

For $i=1,\ldots,M$, the indicator $z_i$ (`z[i]` or `z.s[i]`) is one if row $i$ represents an individual. Only those $N$ individuals have activity centers. The other rows have zero capture histories, zero calls and a placeholder at `(0,0)`. Use the indicators to identify individuals because the origin can be in habitat and a Poisson individual can make no calls.

In the mobile models `z.u` identifies the active call rows. The first $y$ rows hold the detected calls. The remaining rows allow for missed calls. Each active call has a location and a parent. We use the term parent for the individual that made a call.

### Direct Gibbs update by Poisson thinning

Conditional on the parameters, individuals have independent capture histories given their centers. Consequently, the detected and undetected individuals form independent Poisson processes ([Last and Penrose 2017, Corollary 5.9](https://doi.org/10.1017/9781316104477)). The intensity of undetected individuals at $\mathbf s$ is $D(\mathbf s)q(\mathbf s)$. Let $\bar q$ be the probability of missing an individual averaged over the distribution of activity centers. Before imposing the row limits, the number $U$ of undetected individuals satisfies

$$
\bar q=\int_{\mathcal S} f(\mathbf s)q(\mathbf s)\thinspace d\mathbf s,\qquad
U\sim\mathrm{Poisson}(\Lambda\bar q),\qquad N=n+U.
$$

With `N.sampler <- "gibbs"` we hold the currently detected individuals fixed and redraw all the undetected individuals. We simulate a Poisson number of candidates with mean $\Lambda$ and draw their centers with `rAC`. Thinning these candidates ([Lewis and Shedler 1979](https://doi.org/10.1002/nav.3800260304)) avoids numerical integration over the state space.

**Stationary callers.** The [direct sampler](Nimble%20Functions%20stationary.R) retains each candidate with probability $F_i(0)$, calculated on the log scale by `logNoCalls`. As we include more recorders the probability of missing all calls can only decrease. Therefore, we can reject a candidate once this probability falls below a single uniform draw, even if we have only evaluated a subset of recorders. We finish the calculation for every candidate we retain.

**Mobile callers.** We use thinning twice in the [mobile sampler](Nimble%20Functions%20mobile%20knownID.R).

1. For each detected individual, `callSampler` generates a Poisson number of candidate calls with mean $\lambda_C$ and draws locations from the movement distribution. It retains each call at $\mathbf u$ with probability $q_{\mathrm{call}}(\mathbf u)$. These are the missed calls for that individual. The detected calls stay in place.
2. For each candidate undetected individual, `drawUndetectedMobile` simulates a Poisson count and locations in the same way. This time it retains the individual **and all its calls together** with probability equal to the product of the single-call miss probabilities. The product is one for an individual that made no calls. One uniform draw for the individual permits early rejection as we consider successive calls.

Averaging the product in step 2 over the call count and locations gives $q(\mathbf s)$. Retaining missed calls separately in this step would allow an individual with a detected call to enter the undetected population. The first step relies on Poisson calls and conditionally independent locations. The individual-level draw works with other count distributions, as the stationary ztNB example illustrates.

### Augmentation limits and the alternative update

The direct samplers assign retained individuals uniformly without replacement to rows with no detected calls. If a draw exceeds the available space, the sampler retries the draw, including the missed calls of detected mobile individuals. It stops after 100 unsuccessful attempts. This procedure conditions the draw on the available rows. Too few rows can truncate the posterior for abundance or call counts. Increase the corresponding limit and refit if there are capacity warnings or substantial posterior mass near a limit.

With `N.sampler <- "birth.death"`, `zSampler` proposes births and deaths individually. A birth draws a center and, for mobile callers, a count and call locations from their prior distributions. The acceptance probability accounts for holding detected individuals fixed. A death clears the center and any associated calls. The stationary center sampler also proposes new locations for undetected individuals. Both abundance updates use the current assignments to determine which individuals were detected.

### Connection to earlier work

[George and Robert (1992)](https://doi.org/10.1093/biomet/79.4.677) used Gibbs sampling to estimate abundance in nonspatial capture–recapture. In the semi-complete likelihood of [King et al. (2016)](https://doi.org/10.1214/15-AOAS890), individual heterogeneity is integrated out for undetected individuals. Applied to activity centers, this integration gives $\bar q$. Here we draw the undetected individuals and their locations jointly so they can contribute to subsequent parameter updates.

A related application is the SCR goodness-of-fit procedure of [Choo et al. (2024)](https://doi.org/10.1111/2041-210X.14386). The [`secr` implementation](https://rdrr.io/cran/secr/src/R/MCgof.R) weights locations of undetected individuals by density times the probability of nondetection and generates their number separately.

The conditional Poisson assumption matters. [Gonçalves and Gamerman (2018)](https://doi.org/10.1111/rssb.12237) simulate thinned events conditional on a latent Gaussian field (see [corrected Algorithm 3](https://doi.org/10.1093/jrsssb/qkac008)). For a Matérn type III process, [Rao, Adams and Dunson (2017, Corollary 1 and Section 5.1)](https://doi.org/10.1111/rssb.12198) redraw rejected proposals conditional on the retained points, their birth times and the thinning parameters. If the activity centers followed a Matérn type III process, undetected individuals would be among the retained points and could inhibit one another. Independently retaining candidates with probability $q(\mathbf s)$ would then give the wrong joint distribution.

## Density and call-rate updates

The default `D.sampler <- "AF_slice"` updates $D_0$ and $\beta_D$ jointly. With `D.sampler <- "separate"` we use a random walk for $\beta_D$ and a Gibbs update for $D_0$. Under the example priors, the following gamma distributions use shape and rate and are truncated to $(0,100)$.

| Parameter | Shape | Rate |
|---|---|---|
| $D_0$ in the separate update | $N+1$ | Cell area times the sum of the relative densities (`cellArea*pi.denom`) |
| $\lambda_C$ for stationary Poisson callers | $y+1$ | Sum of $1-q_i$ over the $N$ individuals |
| $\lambda_C$ for mobile Poisson callers | $T+1$ | $N$ |

The two Poisson updates differ because we have integrated out the missed calls for stationary callers, whereas for mobile callers we condition on all $T$ calls. For stationary ztNB callers we use a slice sampler for $\lambda_C$ and a random walk for $\theta_C$ with the marginal likelihood above.

## Updating stationary activity centers

A call detected at a single recorder can provide considerable information about distance to the recorder and little information about direction. Similarly, reflection across the line through two detecting recorders preserves both distances. These observations motivate two proposals following the center random walk in the [stationary samplers](Nimble%20Functions%20stationary.R).

* With `rotate.s <- TRUE` and one distinct detecting recorder across all of an individual's calls, `centerGeometrySampler` draws a uniform bearing at the current distance from that recorder.
* With `reflect.s <- TRUE` and two distinct detecting recorder locations, the sampler reflects the center across the line through them.

These proposals preserve all the recorded signal densities. However, the density of activity centers, the nondetection probabilities and the marginal count factor can change, so the sampler evaluates the full change in the individual's log probability. With unknown IDs, eligibility depends on the current assignments.

We use the initial values of $\sigma_d$ and $\beta_1$ to set the starting standard deviation of the random walk in each coordinate to $\sigma_d/(2|\beta_1|)$. We tune it separately for each individual during burn-in, targeting an acceptance rate of 0.44 in batches of 200 proposals. With unknown IDs, an individual first assigned calls after burn-in uses the starting standard deviation.

### Joint stationary slope and center proposal

Changing the attenuation slope alone can give a poor fit to many recorded levels at once. With `use.joint.slope <- TRUE`, `slopeCenterSampler` proposes a new slope $\beta_1'$ by a symmetric normal random walk and moves each detected center along its bearing from the recorder with the highest mean recorded level for that individual. For known IDs, `stationaryAnchors` selects these recorders at setup. For unknown IDs they depend on the current groups.

Let $d_i$ and $d_i'$ be the current and proposed distances to this recorder and $\gamma$ the ratio of slopes. Holding $\alpha$ fixed, set

$$
\gamma=\frac{\beta_1}{\beta_1'},\qquad d_i'=\rho+\gamma(d_i-\rho).
$$

This preserves the expected signal at the selected recorder. At fixed bearing the radial derivative is $\gamma$ and the circumference changes in proportion to the radius. Thus the log Metropolis–Hastings ratio includes the change in model log probability plus

$$
\sum_{i:\thinspace y_i>0}\log\left(\gamma\frac{d_i'}{d_i}\right).
$$

The general idea of updating along a transformation is related to [Liu and Sabatti (2000)](https://doi.org/10.1093/biomet/87.2.353). The recorder choice and radial adjustment here are specific to this model. We reject invalid distances, centers outside habitat and proposals outside the prior support. Undetected centers remain in place, but their miss probabilities change. Individual center updates are still needed to change bearings.

The proposal standard deviation starts at 2. With `slope.adaptive <- TRUE` the sampler adjusts it every 50 iterations during burn-in, targeting 0.44 acceptance. Use `slope.sampler$getScale()` and `slope.sampler$getAcceptance()` to assess the joint proposal separately from other center moves. Setting `use.joint.slope <- FALSE` restores the scalar slope update used in the mobile examples.

## Stationary callers with unknown individual IDs

[Chandler and Royle (2013)](https://doi.org/10.1214/12-AOAS610) modeled counts of unmarked individuals at each trap by summing individual encounter counts. In our examples, we know which recorders detected the same call, so we can assign the entire capture history of a call to one individual. [van Dam-Bates et al. (2024)](https://doi.org/10.1093/biomtc/ujad019) sum over possible individuals for each event in their Equation 9 and sample identities explicitly in Equations 11–12. Here, the observation for an event includes its received signal levels. Further, for ztNB callers the other calls assigned to each individual affect the assignment probability.

The initializer considers calls in decreasing order of the number of detecting recorders, breaking ties at random. It averages each call's likelihood over the current spatial weights of each group and over uniform habitat weights for a new group. It selects the group with the highest score and updates its weights. The starting centers are drawn from cell centers using these weights. Subsequent MCMC updates use continuous locations.

### Assigning one call at a time

When identities are unknown we retain the indices of the calls in each group. Thus the count factor for $k$ indexed calls is $F_{\mathrm{ID},i}(k)=k!F_i(k)$, including the factorial from the history likelihood once. Remove call $r$ from its current group and let $k_i$ be the remaining detected count for individual $i$. The Gibbs weight for any active individual, including one with no remaining detections, is

$$
h_r(\mathbf s_i)\frac{F_{\mathrm{ID},i}(k_i+1)}{F_{\mathrm{ID},i}(k_i)}.
$$

For Poisson calls the ratio is $\lambda_C$ for every individual and cancels on normalization. For ztNB calls with $k_i>0$, the ratio is

$$
\frac{(\theta_C+k_i)\lambda_C}{\theta_C+\lambda_C(1-q_i)}.
$$

At $k_i=0$ the [ztNB sampler](Nimble%20Functions%20stationary%20unknownID%20ztNB.R) uses the ratio of $F_i(1)$ to $F_i(0)$ because the probability of zero total calls was removed. With `fast.ID <- TRUE`, [`IDSamplerFast`](Nimble%20Functions%20stationary%20unknownID%20common.R) reuses recorder and individual calculations across calls. Set it to `FALSE` for `IDSampler`. The model uses `groupCalls` to obtain the current counts and signal summaries from `ID`.

### Selecting anchors for split and merge proposals

If several calls support a second individual, moving just one of them to a different center may have low probability. A split proposes the new group and its center together. Both stationary unknown-ID scripts use `use.split.merge <- TRUE` with `cluster.ups <- 10` attempts per iteration when there is more than one detected call.

During burn-in the proposal adapted from [Group-SCR](https://github.com/benaug/Group-SCR) selects a focal call at random and retains the first call in its group as an anchor. It proposes a split with probability `p.split` (0.5) or a merge favoring nearby centers. Set `adaptive.anchors <- FALSE` to keep this proposal throughout.

With adaptive anchors, we estimate how often each pair of calls shares an ID at the end of a sweep, following [SCR-Classify-Pairwise](https://github.com/benaug/SCR-Classify-Pairwise). We omit the first quarter of burn-in and fix the weights before the first retained draw. If burn-in is shorter than two iterations, the original proposal is used throughout.

* With probability `p.uncertain` (0.8), select a pair with weight $\eta(1-\eta)$, where $\eta$ is that pair's estimated probability of sharing an ID.
* Otherwise, use a Gaussian kernel with scale `anchor.sd` on the distance between the two calls' mean detecting recorder locations. A small positive constant gives every pair positive weight. This proposal is also used if no pair changed match status during adaptation.

As in the split–merge sampler of [Jain and Neal (2004)](https://doi.org/10.1198/1061860043001), the current assignments of the two selected observations determine which move to propose. We randomly order the two calls. If they share an ID, we propose a split using an unused label drawn uniformly. Otherwise, we propose a merge retaining the first ID. The fixed pair selection probabilities cancel between the forward and reverse proposals.

The two arrays of pair weights require storage proportional to $y^2$. The method `getAnchorMoves()` reports accepted splits, accepted merges and attempts for each rule, including burn-in.

### Proposing activity centers in a split or merge

To split a group with center $\mathbf s_0$ into groups $g$ and $h$, draw a displacement $\boldsymbol\delta$ and a fraction $\xi$ equal to 0, 0.5 or 1 with probabilities 0.25, 0.50 and 0.25. Set

$$
\mathbf s_g=\mathbf s_0-\xi\boldsymbol\delta,\qquad
\mathbf s_h=\mathbf s_0+(1-\xi)\boldsymbol\delta.
$$

The inverse map uses $\boldsymbol\delta=\mathbf s_h-\mathbf s_g$ and $\mathbf s_0=\mathbf s_g+\xi\boldsymbol\delta$. The absolute Jacobian is one. The bivariate normal displacement is centered on the difference between the anchors' mean detecting recorder locations. Its coordinate standard deviation is half of `prop.multiplier` times the distance at which the current mean signal reaches threshold, with that distance bounded below by the cell width.

The acceptance probability accounts for the change in abundance, label probabilities, center densities, observed histories, count factors and forward and reverse proposals. To score the reverse split on a merge, the sampler uses the same anchors and processes the other calls in the same row order. Missed calls remain integrated out.

### Allocating the remaining calls

The two anchors ensure that each group has a positive count. Let $m$ be the number of other calls and $\mathcal B$ the subset allocated to $h$. Conditional on the anchors and proposed centers, the weight of this allocation is

$$
F_{\mathrm{ID},g}(1+m-|\mathcal B|)F_{\mathrm{ID},h}(1+|\mathcal B|)
\prod_{r\notin\mathcal B}h_r(\mathbf s_g)
\prod_{r\in\mathcal B}h_r(\mathbf s_h),
$$

where both products are over the non-anchor calls. For Poisson calls the product of the count factors is constant across allocations. For ztNB calls, `count.split <- TRUE` includes the count factors. The function `splitOdds` works backwards over possible running counts, then uses the stored odds to draw an allocation or evaluate the reverse proposal. This takes quadratic time and storage in $m$ and avoids enumerating $2^m$ allocations. With `count.split <- FALSE` the proposal uses the acoustic histories alone and the acceptance ratio still includes the count factors.

## Mobile locations and missed calls

### Detected call locations

For each detected call, `uSampler` proposes both coordinates together. A random walk with a large displacement can often be rejected using only the movement density and the recorders that detected the call. Each additional log miss probability is nonpositive, so omitting these terms from the proposed log likelihood gives an upper bound. The denominator uses the complete current likelihood under the selected recorder search. If the bound permits acceptance, we evaluate the remaining terms and reuse the same uniform draw.

Both scripts start with `u.passes <- 1` and a proposal standard deviation of 0.2 per coordinate for each detected call. Additional passes repeat the location updates within an iteration. With `u.adaptive <- TRUE` each call's scale is adjusted every 50 iterations during burn-in, targeting 0.35 acceptance. Only random-walk proposals contribute to adaptation. For both the mobile walks and the stationary joint slope move, the adjustment to the log scale is twice the difference between observed and target acceptance divided by the square root of the batch number.

* For a single detecting recorder, `rotate.calls <- TRUE` proposes a uniform bearing around the recorder in the known-ID and joint unknown-ID updates. With known IDs, `reflect.single <- TRUE` also reflects the call across the line through the recorder and the activity center when these locations differ. This preserves the distance to the parent as well as the recorder.
* With two detecting recorders at different locations, `reflect.calls <- TRUE` reflects the call across the line through them. The movement density and probabilities of missing the call elsewhere can change.

Use `u.sampler$getScales()` and `u.sampler$getAcceptance()` for call-specific diagnostics. After burn-in, `u.sampler$getEarlyRejection()` reports the fraction of random-walk proposals rejected using the upper bound. Rotations and reflections have separate counters. The `fast.miss` option concerns screening candidate missed calls before filling the stored observation rows.

### Activity centers and movement

For an individual with $m>0$ active calls, let $\bar{\mathbf u}$ denote their mean location. Conditional on those locations, the movement likelihood for the center is proportional to a bivariate normal density centered at $\bar{\mathbf u}$ with coordinate standard deviation

$$
\frac{\sigma_u}{\sqrt m}.
$$

We multiply each cell's prior density by the normal probability of falling in the cell. The function `rCenterDcovRows` samples a row and then a column with these weights. It draws the two coordinates from the normal distributions truncated to that cell. For an individual with no calls the center is drawn from its prior.

With known IDs the direct abundance update has already drawn centers of undetected individuals and their calls together, so `sSampler` only updates detected centers in that case. It updates all active centers with unknown IDs or with the birth and death sampler. The default `fast.grid <- TRUE` limits the normal mass calculations to relevant rows and columns and falls back to log probabilities for very small totals. Set it to `FALSE` to evaluate the full axes.

Let $V$ be the sum of squared distances from all $T$ active call locations to their assigned centers (`sse`). Under the uniform prior on $\sigma_u$, the conditional distribution of the precision is

$$
\frac{1}{\sigma_u^2}
\sim\mathrm{Gamma}\left(\mathrm{shape}=T-\frac{1}{2},\mathrm{rate}=\frac{V}{2}\right)
$$

restricted to values above the reciprocal of the squared upper prior bound (`sigma.u.max` is 10). Both detected and missed calls contribute to this draw.

## Mobile callers with unknown individual IDs

The [initializer](init.data.mobile.unknownID.R) estimates each call location by averaging the detecting recorder coordinates with weights equal to one plus the signal level above threshold. It considers the calls heard by the most recorders first. A call starts a new group if its estimated location is farther from every current group center than the larger of two cell widths and 2.5 times the starting $\sigma_u$. This distance is used only for initialization.

### Updating the mobile assignments

Conditional on a call location, the signal levels provide no further information about the individual that made the call. Each active individual has the same Poisson call rate. Thus, given the active centers and $\sigma_u$, the probability of assigning call $r$ to individual $i$ is proportional to

$$
f_u(\mathbf u_r\mid\mathbf s_i)\propto
\exp\left(-\frac{\Vert\mathbf u_r-\mathbf s_i\Vert^2}{2\sigma_u^2}\right).
$$

With `use.joint.ID <- TRUE` we sum the movement densities over all active individuals when proposing a detected call location. The resulting likelihood for that call is proportional to

$$
h_r(\mathbf u_r)\sum_{i:\thinspace z_i=1} f_u(\mathbf u_r\mid\mathbf s_i).
$$

After the location moves we draw the ID conditional on the retained location, even when all proposals were rejected. Thus a call can change ID without changing location. With `fast.ID <- TRUE` the sampler reuses the active centers across proposals. Set `use.joint.ID <- FALSE` for a separate Gibbs update of the IDs and a location update conditional on the current ID.

### Splitting and merging mobile groups

Before detection, the mobile Poisson model is an inhomogeneous version of the cluster process described by [Neyman and Scott (1952)](https://doi.org/10.1086/145599). Activity centers are the parents and the call locations are their offspring. [Wang et al. (2024)](https://doi.org/10.1080/01621459.2023.2257896) ([open manuscript](https://arxiv.org/abs/2201.05044)) describe related split and merge proposals that integrate over parent locations. Here the [mobile split–merge sampler](Nimble%20Functions%20mobile%20unknownID.R) conditions on the current locations of both detected and missed calls.

With `use.split.merge <- TRUE` and at least two detected calls, we make 30 split–merge attempts per iteration (`cluster.ups <- 30`) regardless of `M.s`. We select one detected call uniformly and a second favoring nearby call locations. The selection probabilities cancel because locations and $\sigma_u$ stay fixed during the move. As in the [stationary pair proposal](#selecting-anchors-for-split-and-merge-proposals), calls with the same ID initiate a split and those with different IDs initiate a merge.

The sampler randomly orders the other calls of the affected individuals, including missed calls. In a split, it assigns each call to a group using normal predictive densities centered at the current group means. The coordinate variance for a group of size $m$ is

$$
\sigma_u^2\left(1+\frac{1}{m}\right).
$$

These densities are used to propose the allocation. The acceptance probability accounts for the habitat mask and density covariate. For a merge, the sampler evaluates the probability of recreating the current allocation in the same order.

For a group $\mathcal G$ of $m$ calls, let $V_{\mathcal G}$ be the sum of squared distances to their mean. Let $H_{\mathcal G}$ be the sum over cells of the prior density of a center (`pi.cell/cellArea`) times the normal cell probability used in the center update above. Completing the square gives the integrated movement likelihood

$$
L_{\mathcal G}=\frac{(2\pi\sigma_u^2)^{1-m}}{m}
\exp\left(-\frac{V_{\mathcal G}}{2\sigma_u^2}\right)H_{\mathcal G}.
$$

For a proposed split into groups $\mathcal G$ and $\mathcal H$, let $\pi_{\mathrm{part}}$ be the probability of the proposed allocation given the anchors and order (`log.q.part` on the log scale). At a fixed call rate, the Metropolis–Hastings ratio is

$$
\mathcal R_{\mathrm{split}}=
\frac{\Lambda\exp(-\lambda_C)L_{\mathcal G} L_{\mathcal H}}
{L_{\mathcal G\cup\mathcal H}\pi_{\mathrm{part}}}.
$$

The uniform selection of an unused label cancels the label ordering term. The number of active calls stays fixed, but adding one individual introduces the factor $\exp(-\lambda_C)$. The merge uses the reciprocal ratio.

With `collapse.rate <- TRUE`, let $N$ be the smaller abundance in the comparison and $B$ the upper prior bound for $\lambda_C$ (`upper`). We integrate out the common call rate for the sweep and replace $\exp(-\lambda_C)$ by

$$
\frac{\int_0^B t^T\exp(-(N+1)t)\thinspace dt}
     {\int_0^B t^T\exp(-Nt)\thinspace dt}
=\left(\frac{N}{N+1}\right)^{T+1}
\frac{F_{\Gamma}(B\mid T+1,N+1)}
{F_{\Gamma}(B\mid T+1,N)},
$$

where $F_{\Gamma}$ is the gamma distribution function with shape and rate as its last two arguments. The sampler reuses group integrals and rate ratios within the sweep and redraws the affected centers conditional on the final groups.

The order of updates matters when parameters are integrated out of only some steps of a sampler ([van Dyk and Park 2008](https://doi.org/10.1198/016214508000000409)). Here we draw $\lambda_C$ conditional on the final abundance and $T$ before redrawing missed calls, even if every split and merge was rejected. With `collapse.rate <- FALSE`, split–merge disabled or only one detection, the script uses a separate rate update. The call sampler recounts the detected individuals from the current IDs before updating missed calls and undetected individuals.

## Checking a fit

We recommend running several chains from different starting values. Compare trace plots, effective sample sizes and between-chain agreement for $N$, $\Lambda$, the density and call parameters and, for mobile callers, $\sigma_u$. Check the number of occupied individual and call rows against the limits. The density plots in the examples average the expected abundance in each cell over retained draws.

With unknown IDs, labels are exchangeable. As in [Augustine et al. (2019)](https://doi.org/10.1002/ecs2.2627), we summarize the assignments using the number of detected individuals $n$ and the posterior probabilities that pairs of samples came from the same individual. Here each sample is a detected call. After the mobile unknown-ID script, `mean(ID.samples[keep,1] == ID.samples[keep,2])` estimates this probability for the first two detected calls. Good mixing of the signal parameters alone gives little information about mixing of the assignments.

Use `check.radius.cap(mvSamples, nimbuild$trimming, burnin.draws)` to compare the reference radius with the posterior median and check the fraction of saved draws above the cap. The function does not measure how often rejected proposals required a full scan. If the reference radius is far from the posterior median, use that median as `radius.ref` when rebuilding the index.

After fitting, run `source("check-DA.R")` in the same session to check the stored state and likelihood. The [testing instructions](Testing/README.md) describe the reproducible checks. From the repository root, run

```sh
Rscript --vanilla Testing/run.R quick
Rscript --vanilla Testing/run.R exact
Rscript --vanilla Testing/run.R smoke
```

The quick checks compare calculations with independent references. The exact checks use small problems with fixed settings. The smoke tests compile and run all six examples for short chains. For the stationary known-ID recorder comparison use `Rscript --vanilla benchmark-stationary-knownID.R both --check`. Omit `--check` for the longer benchmark. The [benchmark script](benchmark-stationary-knownID.R) also accepts `--legacy` and `--2x2` for the earlier recorder searches.

For individual components, [check-stationary-index.R](check-stationary-index.R) compares recorder searches, [check-ID.R](check-ID.R) enumerates small stationary allocations and [check-mobile-ID.R](check-mobile-ID.R) checks mobile assignments and split probabilities. For example, use `Rscript check-ID.R ztNB --tiles` for the stationary ztNB model and `Rscript check-mobile-ID.R --tiles --compiled --collapsed` to test mobile partitions with the call rate integrated out. The [mobile known-ID checks](check-mobile-knownID.R) also support `--tiles`.

The [test report](Testing/REPORT.md) summarizes earlier fits using R 4.4.0 and NIMBLE 1.3.0, before we standardized the end of custom sampler adaptation. Of the 76 [comparisons of adaptive and all-recorder fits](Testing/REPORT.md#all-six-examples), 12 were initially inconclusive. All 12 met the comparison criteria in [longer runs of the three affected models](Testing/REPORT.md#longer-trimming-comparison). The stationary follow-up also increased the number of individual rows. In the separate split–merge comparisons, changing one ID at a time sometimes gave poor mixing for the number of detected individuals. We therefore leave split–merge enabled in the unknown-ID examples. These checks concern the simulated data sets and settings in the report. They do not establish bias, interval coverage or adequate mixing for other survey designs.
