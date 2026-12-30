# Acoustic SCR test results

**I would keep split–merge enabled for unknown IDs.** The largest discrepancies appeared when each call could only change ID one at a time. The small conditional tests support both implementations. The full-data chains show that changing the number of detected individuals can be very slow with single-call updates. The tests cannot rule out another cause.

## Recorder search

The [quick checks](results/quick/status.csv) passed. Stationary tests covered 6,400 search configurations and 1,600 additional known-ID dense comparisons. The mobile tests included 1,600 indexed versus full likelihood comparisons. No posterior comparison between adaptive and all-recorder fits exceeded the review threshold.

In the first screen of 76 adaptive versus all-recorder comparisons, **64 showed no discrepancy and 12 were inconclusive**. The latter were alpha in stationary unknown ID with zero-truncated negative binomial calls, radius and sigma.d in mobile known ID, and nine quantities in mobile unknown ID. No sampled radius exceeded the cap in the indexed fits. The quick tests separately exercise fallback behavior.

### Longer trimming comparison

**All 12 previously inconclusive comparisons cleared the original thresholds.** The other 28 comparisons for these three models also cleared them. See the [12 before-and-after comparisons](results/trimming/follow-up.csv) and [all 40 comparisons](results/trimming/before-after.csv).

Each fit used three chains of 16,000 draws including 3,000 warmup, giving 39,000 retained draws per fit. The captures and survey designs matched the original runs. I raised the stationary individual slots from 75 to 125 in both fits after a capacity warning in the earlier split–merge study. The mobile slot counts were unchanged. All 18 chains passed the cache and likelihood checks with no capacity warnings.

The table covers only the 12 parameters originally flagged. Each row shows the worst diagnostics across both recorder methods for that model. The last column gives the largest absolute mean difference in units of the combined Monte Carlo standard error.

| Model | Resolved | Maximum R-hat | Minimum ESS | Largest absolute z |
| --- | ---: | ---: | ---: | ---: |
| Stationary unknown ID, zero-truncated negative binomial | 1 of 1 | 1.0021 | 1,642 | 0.12 |
| Mobile known ID | 2 of 2 | 1.0034 | 717 | 0.37 |
| Mobile unknown ID | 9 of 9 | 1.0103 | 435 | 0.99 |

The largest difference among the 12 was for mobile unknown-ID alpha, with posterior means of 2.1767 using adaptive trimming and 2.1664 using all recorders. The review threshold was four combined standard errors. The results support agreement on these surveys. They do not establish equivalence for every survey or parameter regime.

## Count and sampler checks

The six [short example fits](results/smoke/status.csv) and all [six compiled tests](results/exact/status.csv) passed. The maximum absolute differences in estimated probability were

| Comparison | Largest absolute error |
| --- | ---: |
| Stationary known ID, direct and birth/death draws versus integrated unseen abundance probabilities | 0.00318 |
| Stationary unknown ID, five partitions, split–merge on and off | 0.00346 |
| Mobile unknown ID, ten partitions, fixed and collapsed call rates | 0.00197 |

Each bin passed its sampler-specific batch error check. These tests fix parameters and use small datasets. They do not guarantee good mixing in the full examples.

The separate [call count tests](results/quick/counts.log) passed 432 marginal likelihood checks, eight conditional CDF checks, 18 birth/death balance tests and four bounded rate cases. The largest empirical CDF difference was 0.00486 or less, below the 0.01663 limit.

## All six examples

The [first posterior screen](results/posterior/overview.csv) used 31 configurations with three chains each. Every chain completed 2,000 draws including 500 warmup. All 93 passed continuation, bookkeeping, raw likelihood and cache checks. The largest reported stationary absolute log likelihood error was 1.43e-12 or less. Initial log probabilities within a model agreed to within 2.28e-13. There were no capacity warnings in this screen.

| Alternative relative to example | No flag | Inconclusive | Review |
| --- | ---: | ---: | ---: |
| All recorders | 64 | 12 | 0 |
| Birth/death abundance | 61 | 15 | 0 |
| Separate density updates | 63 | 13 | 0 |
| Scalar slope | 40 | 10 | 0 |
| Single-call ID updates only | 17 | 18 | 6 |
| **Total** | **245** | **68** | **6** |

All six [review flags](results/posterior/comparisons.csv) involved stationary unknown ID. They were D.beta1, N.ind, lambda.ind and radius for Poisson calls and N.ind and lambda.ind for zero-truncated negative binomial calls. A difference above four combined Monte Carlo standard errors earns a review flag only if the parameter passes the mixing checks. Poor mixing elsewhere in the same fit can make even these standard errors too small.

Mobile unknown ID accounted for 40 of the 68 inconclusive comparisons. For example, without split–merge the mean N.ind was 59.75 compared with 38.24 by default. R-hat was 1.18 for the single-call version. The difference is too uncertain to interpret as evidence of a likelihood error.

## Longer stationary unknown-ID runs

The [2,000-iteration traces](results/posterior/split-traces.png) show how slowly the single-call Poisson sampler changes the number of detected individuals. I repeated the four fits with 16,000 iterations per chain and 3,000 warmup on the same surveys. In the [75-slot runs](results/split/overview.csv), the zero-truncated negative binomial reference proposed more unseen individuals than the available slots. The runner flagged all 14 comparisons for that model, even though no saved draw had 75 individuals. I repeated the comparison with 125 slots for both call models.

The [125-slot comparison](results/large/comparisons.csv) finished with no capacity warnings. The largest saved abundance was 76.

| Call model | ID updates | Mean N.ind | Mean detected callers | R-hat for detected callers |
| --- | --- | ---: | ---: | ---: |
| Poisson | With split–merge | 38.52 | 20.44 | 1.001 |
| Poisson | Single-call only | 36.50 | 19.36 | 1.218 |
| Zero-truncated negative binomial | With split–merge | 37.49 | 19.78 | 1.002 |
| Zero-truncated negative binomial | Single-call only | 37.43 | 19.78 | 1.078 |

In the Poisson comparison, five differences still exceeded four combined standard errors (D.beta1, N.ind, lambda.ind, radius and sigma.d). The single-call chains disagreed about which calls shared an ID, with R-hat of 1.375 for pair.share. That finding makes the apparent precision of those five differences suspect. In the zero-truncated negative binomial comparison, 13 quantities showed no discrepancy and the number detected was inconclusive.

![Block means for each of the three chains per sampler over 16,000 iterations](results/large/split-traces.png)

## Calibration and reproducibility

One prior-predictive survey per model completed with 1,000 draws including 500 warmup. This checks the simulation, fitting and rank calculations. Only 16 of 61 [parameter summaries](results/calibration/ranks.csv) reached an ESS of 100. These runs cannot estimate coverage or establish calibration.

The first pilot exposed a rounding issue in [check-DA.R](../check-DA.R). A decimal survey boundary was just inside the computational grid. I changed the test to check agreement with the encoded grid and probe both sides of each edge. The same six input files were reproduced byte for byte. The production likelihood and samplers were unchanged.

Two early coordinator processes encountered a parse error when the runner file changed during development. Their individual fit jobs had already finished. I regenerated the initial posterior and 75-slot comparison tables from the saved chains and verified both tables byte for byte. The source inventories capture the files at job launch, including development versions of the runner and, in some directories, an unused preview script. The original posterior screen used the earlier grid check on its integer boundaries.

See the [run guide](README.md) for dependencies, thresholds and output files. These commands use fresh directories. Fewer workers reduce memory use without changing the recorded seeds.

```sh
Rscript --vanilla Testing/run.R quick 3 Testing/results/repeat-quick
Rscript --vanilla Testing/run.R exact 5 Testing/results/repeat-exact
Rscript --vanilla Testing/run.R smoke 6 Testing/results/repeat-smoke
Rscript --vanilla Testing/run.R posterior 10 Testing/results/repeat-posterior 2000 3 500
Rscript --vanilla Testing/run.R split 4 Testing/results/repeat-split 16000 3 3000 75
Rscript --vanilla Testing/run.R split 4 Testing/results/repeat-large 16000 3 3000 125
Rscript --vanilla Testing/run.R calibration 6 Testing/results/repeat-calibration 1000 1 500
Rscript --vanilla Testing/plot-split.R Testing/results/repeat-posterior
Rscript --vanilla Testing/plot-split.R Testing/results/repeat-split
Rscript --vanilla Testing/plot-split.R Testing/results/repeat-large
```
