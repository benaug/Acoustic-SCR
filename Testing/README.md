# Acoustic SCR correctness tests

For the 100-replicate simulation study see [Simulation study](Simulation%20study.md).

Run from the repository root with Rscript. The runner also accepts the Testing directory as the starting directory and resolves output paths from the repository root. Use R with nimble, coda, fields, RColorBrewer and a working C++ toolchain for NIMBLE. The example runs used R 4.4.0 and nimble 1.3.0 on Windows.

```sh
Rscript --vanilla Testing/run.R quick
Rscript --vanilla Testing/run.R exact
Rscript --vanilla Testing/run.R smoke
Rscript --vanilla Testing/run.R posterior
Rscript --vanilla Testing/run.R calibration 2 Testing/results/pilot 1000 1 500
```

To run from an R console at the repository root, for example, use

```r
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "Testing/run.R", "quick"))
stopifnot(status == 0)
```

The positional arguments are mode, parallel workers, output directory, total iterations per chain, chains and discarded warmup iterations. **For calibration the fifth argument is surveys per model**, each with one chain. The default is two workers and a fresh timestamped directory under Testing/results. Choose fewer workers to reduce memory and compiler load. Each job runs in a fresh process. Existing nonempty directories are protected.

| Mode | Checks |
| --- | --- |
| quick | Six jobs covering likelihoods, recorder searches and fallback, allocations, proposals, cached values and call counts. No C++ compilation required. |
| exact | Six compiled small-data tests with fixed settings and independently calculated reference distributions. |
| groups | Only the two stationary unknown-ID partition tests from exact. |
| trimming | Adaptive versus all recorders for stationary unknown ID with zero-truncated negative binomial calls and both mobile models. |
| split | The four stationary unknown-ID fits comparing split–merge on and off. Supply longer chains to investigate mixing. |
| smoke | The six default fits with 40 iterations, one chain and 10 warmup draws. Checks execution and state only. |
| posterior | 31 fits on the six example datasets, each with three chains of 2,000 draws including 500 warmup by default. |
| all | quick, exact and posterior together. |
| calibration | Prior-predictive surveys for each model, one per model by default. Each fit compiles separately. |

## Independent checks

- The existing check scripts compare indexed and full recorder calculations, enumerate small ID assignments, and test sampler state, geometry, reset and cache behavior.
- [counts.R](counts.R) compares 432 marginal call likelihood evaluations with direct sums over total calls. It checks inactive slots and boundary miss probabilities, tests reconstructed counts against eight conditional CDFs with 30,000 draws each, verifies detailed balance for 18 finite birth/death matrices and replays bounded rate draws.
- [membership.R](membership.R) fixes the continuous parameters and one known caller. It computes the mean number of unseen individuals by integrating over the masked habitat and summing the call distribution. It checks quadrature resolution and compares the resulting truncated Poisson law with 50,000 retained draws for each compiled membership sampler under each call model. The nine bins include an 8+ tail. Tolerance is five batch standard errors plus 0.0002.
- [partitions.R](partitions.R) integrates over centers on a masked grid and sums over missed calls. It compares all five partitions of three calls with 100,000 retained draws from each stationary unknown-ID sampler, with and without split–merge. Parameters are fixed. The test checks the two integration resolutions, batch errors, cached likelihoods and acceptance of both split and merge moves.
- The compiled mobile checks compare split–merge draws with all ten possible partitions of four calls, with the call rate fixed and integrated out. Each uses 100,000 retained draws and a tolerance of five batch standard errors plus 0.0001.

## Posterior comparisons

[design.R](design.R) reuses the example scripts through model compilation. The runner overrides the adaptation period to match warmup. [fit.R](fit.R) checks that samples append on continuation, checks cached probabilities at two points and runs [check-DA.R](../check-DA.R) on the aligned monitors. This includes checking membership, observed IDs, density and call counts, and recomputing final observation probabilities from raw histories. Summaries include the detection radius and, for unknown IDs, the fraction of observed call pairs assigned to the same individual.

The fit worker checks the compiled custom sampler scales and stationary anchor weights at burn-in and after continuation. It also checks that a fresh chain restores the initial settings. To exercise all six models with two chains, a burn-in longer than 1,000 sweeps and 300 retained draws, run

```sh
Rscript --vanilla Testing/run.R smoke 6 Testing/results/check-adaptation 1400 2 1100
```

The job logs report how many tuning values changed during warmup. The quick stationary ID tests cover slots that gain detections late, zero and one iteration of burn-in, and reset.

| Code | Caller | ID | Call model |
| --- | --- | --- | --- |
| sp | Stationary | Known | Poisson |
| sz | Stationary | Known | Zero-truncated negative binomial |
| up | Stationary | Unknown | Poisson |
| uz | Stationary | Unknown | Zero-truncated negative binomial |
| mk | Mobile | Known | Poisson |
| mu | Mobile | Unknown | Poisson |

Each reference uses adaptive trimming, Gibbs abundance updates and AF_slice for density. The alternatives switch to all recorders (dense), birth/death abundance updates (birth), separate density updates (separate), a scalar slope update for stationary callers (scalar), or disable split–merge for unknown IDs (no.split). For mobile unknown ID the last change also moves the call rate draw out of the collapsed sweep.

The example scripts seed survey generation. All alternatives for a model must have identical captures, design, starting values and monitor names, with initial log probabilities agreeing within 1e-7. Chains start from those same values with separate seeds given by 127000 + 1000 times the plan ID + chain number. These comparisons check implementations on one survey per model. They do not measure frequentist coverage or rule out shared initialization bias.

[summary code](summarize.R) reports posterior means, SDs and quantiles. The Monte Carlo standard error (MCSE) is the larger of the autocorrelation-based estimate and the standard error across chain means. The difference in means is divided by the square root of the sum of the two MCSEs squared.

| Result | Interpretation, in priority order |
| --- | --- |
| capacity | A slot limit was reached or a capacity warning appeared. Check augmentation before interpreting the comparison. |
| inconclusive | Either fit has rank-normalized split or folded R-hat above 1.05, summed effective sample size below 100, or an unusable standardized difference. Check mixing and rerun longer. |
| review | The absolute difference exceeds four combined MCSEs after those checks. Inspect the parameter and samplers. |
| no flag | No discrepancy detected by this screen. This does not establish equivalence. |

These flags are diagnostics. The runner exits with an error on failed assertions or failed jobs. A successful exit can still include inconclusive comparisons or capacity warnings.

## Saved outputs and reruns

Every run records settings.csv, session.txt, sources.csv with R source checksums, status.csv and per-job logs, stderr and status. Look in both .log and .err for a failure. The results directory is ignored by Git. Posterior runs also save plan.csv, inputs and primary draws in RDS files, chains.csv, estimates.csv, comparisons.csv and overview.csv. The posterior RDS files include warmup. The full secondary monitors are checked in memory and discarded.

To regenerate posterior tables from saved draws without compiling, supply the actual run directory.

```sh
Rscript --vanilla Testing/summarize.R Testing/results/posterior
```

To repeat the longer adaptive versus all-recorder comparison, use the commands below. The second command needs the original posterior directory or a rerun of that screen. It verifies the surveys match and writes before-after.csv for every parameter and follow-up.csv for the previously inconclusive subset. The seventh argument sets M for stationary callers only.

```sh
Rscript --vanilla Testing/run.R trimming 6 Testing/results/repeat-trimming 16000 3 3000 125
Rscript --vanilla Testing/compare-trimming.R Testing/results/posterior Testing/results/repeat-trimming
```

For a focused check of stationary ID mixing, use the following commands. The same simulation and plan seeds as the posterior run are used. The longer runs are a follow-up on the same data. In split mode, the optional seventh argument overrides the number of individual slots M in both examples. Omitting it preserves the current example setting. The plot shows the number of detected and total callers by chain. The CSV contains block means including warmup.

```sh
Rscript --vanilla Testing/run.R split 4 Testing/results/longer 16000 3 3000 125
Rscript --vanilla Testing/plot-split.R Testing/results/longer
```

## Calibration pilot

[calibrate.R](calibrate.R) draws from the model priors on a small 3 by 3 recorder survey with a 10 by 10 habitat grid and a covariate from -0.025 to 0.025. It redraws the parameters and survey together until the observed number of calls is 2 through 160. The target is conditional on this observed-data filter. The fitter uses fixed interior starts and has no access to simulated truth. Survey seeds are 710000 + 100000 times the model index + replicate number. Initialization, MCMC and randomized ranks use offsets of one, two and three million.

The input files retain the simulated truth and captures. The calibration draw files exclude warmup. See ranks.csv for each truth, posterior mean, 90% interval, ESS and randomized rank among 20 spaced draws. See recovery.csv for average signed error, absolute error, coverage, mean rank and fractions with low ESS or capacity warnings. Ranks can still be autocorrelated. Inspect mixing, truncation and rank histograms before drawing conclusions. A single replicate only tests the workflow.

For a larger study, choose a fresh output directory and increase the fifth argument. For example, this runs 100 surveys for each model and requires 600 compilations.

```sh
Rscript --vanilla Testing/run.R calibration 2 Testing/results/study 10000 100 2000
```
