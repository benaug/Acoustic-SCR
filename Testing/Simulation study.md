# Acoustic SCR simulation study

Open the Acoustic-SCR project and run [Fit_all.R](Fit_all.R) from R. The three switches at the top control simulation, fitting and processing. To fit saved datasets only, leave `fit` on and turn off `simulate` and `process`. The default is 10 concurrent fits, with a separate R session for each dataset. Reduce `n.cores` if memory is limited. The study uses fields, nimble, coda, MCMCglmm and a C++ compiler for NIMBLE.

Each row has a simulation script, a script that fits one saved dataset and a processing script. Each script also works from the Testing directory. To inspect one fit, set `d` in its single-fit script. The default is dataset 1.

| Callers | IDs | Simulate | Fit one | Process |
|---|---|---|---|---|
| Stationary Poisson | Known | [Simulate](Simulate%20Datasets%20S1_stationary_knownID.R) | [Fit_S1_stationary_knownID_single.R](Fit_S1_stationary_knownID_single.R) | [Process](Process%20Fits%20S1_stationary_knownID.R) |
| Stationary Poisson | Unknown | [Simulate](Simulate%20Datasets%20S1_stationary_unknownID.R) | [Fit_S1_stationary_unknownID_single.R](Fit_S1_stationary_unknownID_single.R) | [Process](Process%20Fits%20S1_stationary_unknownID.R) |
| Stationary ztNB | Known | [Simulate](Simulate%20Datasets%20S2_stationary_knownID_ztNB.R) | [Fit_S2_stationary_knownID_ztNB_single.R](Fit_S2_stationary_knownID_ztNB_single.R) | [Process](Process%20Fits%20S2_stationary_knownID_ztNB.R) |
| Stationary ztNB | Unknown | [Simulate](Simulate%20Datasets%20S2_stationary_unknownID_ztNB.R) | [Fit_S2_stationary_unknownID_ztNB_single.R](Fit_S2_stationary_unknownID_ztNB_single.R) | [Process](Process%20Fits%20S2_stationary_unknownID_ztNB.R) |
| Mobile Poisson | Known | [Simulate](Simulate%20Datasets%20S3_mobile_knownID.R) | [Fit_S3_mobile_knownID_single.R](Fit_S3_mobile_knownID_single.R) | [Process](Process%20Fits%20S3_mobile_knownID.R) |
| Mobile Poisson | Unknown | [Simulate](Simulate%20Datasets%20S3_mobile_unknownID.R) | [Fit_S3_mobile_unknownID_single.R](Fit_S3_mobile_unknownID_single.R) | [Process](Process%20Fits%20S3_mobile_unknownID.R) |

## What varies among replicates

We simulate 100 datasets per row on the same landscape with expected abundance 50. The realized population varies. Replicate `d` uses seed `32347+d` so that the first survey matches the corresponding example. The ID models in each pair use the same simulated calls. For unknown IDs we shuffle the detected calls and withhold the caller labels from the model.

## Chain lengths and burn-in

Each fit uses seed `50300+d` and one chain. In the single-fit scripts, `n.iters` sets the total number of iterations and `adapt.until` sets the last iteration of custom sampler tuning. We save every iteration. Each processing script has its own `burnin` setting in iterations. To change how many draws we discard, edit that setting and rerun just the processing script.

| Callers | IDs | `n.iters` | `adapt.until` | `burnin` | Retained draws |
|---|---|---:|---:|---:|---:|
| Stationary Poisson | Known | 15,000 | 2,000 | 2,000 | 13,000 |
| Stationary Poisson | Unknown | 20,000 | 3,000 | 3,000 | 17,000 |
| Stationary ztNB | Known | 15,000 | 2,000 | 2,000 | 13,000 |
| Stationary ztNB | Unknown | 25,000 | 3,000 | 3,000 | 22,000 |
| Mobile Poisson | Known | 25,000 | 3,000 | 3,000 | 22,000 |
| Mobile Poisson | Unknown | 40,000 | 5,000 | 5,000 | 35,000 |

The unknown-ID models attempt 10 stationary or 30 mobile split–merge moves per iteration. We save scalar draws, including total calls reconstructed for the stationary models. The ESS estimates describe mixing within each chain. One chain cannot establish agreement across chains.

## Check augmentation and rerun a fit

The study uses 200 individual slots for every model and 2,000 call slots for mobile models. Stationary models integrate over missed calls during fitting.

The runner reuses saved datasets and completed fits. Each scenario has a `_datasets` folder and a `_fits` folder. Check `status.csv` and the replicate logs in the fit folder for failed jobs. The processing script writes `_limits.csv` with the maximum sampled number of individuals and calls across all iterations, the number of unused slots at each maximum, and capacity warnings. An overflow can trigger a redraw even if no saved draw reaches the limit. Processing stops before reporting a summary if a replicate requires review.

To rerun a flagged replicate, open its single-fit file, set `d`, increase the affected limit and set `refit <- TRUE`. Run that file with the original saved data. The previous fit is archived when the new fit is saved. Restore the defaults before the next batch. Rerun the processing file after checking all flagged replicates.

Each `Process Fits` script runs on its own. Open the file for the model of interest and run it from the top. The `summary` matrix reports the five RoyleYoung rows (`true`, `est`, `rel.bias`, `cover` and `CV`). The `diagnostics` matrix holds the average posterior mean, RMSE and median ESS. Both matrices are saved in the same file.

The `_summary.RData` file contains the generating values, posterior modes and means, posterior SDs, 95% highest posterior density intervals, coverage, effective sample sizes, timing and augmentation diagnostics. As in RoyleYoung, relative bias and CV use the posterior mode and are reported in percent. RMSE also uses the mode.
