# analysis/spike_analysis/ — Spike-Level Analysis

Functions for raster plots, spike-density functions, spike-triggered averages, and firing-rate comparisons across conditions.

## File reference

### Rasters & spike matrices
| File | Description |
|------|-------------|
| `createRaster.m` | Builds a binary spike-raster matrix (trials × time-bins) aligned to event times. |
| `meanMatrix.m` | Creates a time-aligned spike-count matrix around events (variant of `createRaster`). |
| `splitEvents.m` | Filters an event list to only those falling within specific condition time windows. |

### Spike-density functions
| File | Description |
|------|-------------|
| `getSDF.m` | Spike-density function via Gaussian kernel convolution. |
| `getSDFBinned.m` | Binned SDF using `histcounts` — faster for large datasets. |

### Spike-triggered averages
| File | Description |
|------|-------------|
| `getSTA.m` | Computes spike-triggered averages separately for aluminium, muted, and non-muted conditions. |

### Firing-rate analysis
| File | Description |
|------|-------------|
| `unitTimesCondition.m` | Segregates spike times by experimental condition; computes per-condition firing rates. |
| `getFRchange.m` | Compares firing rates between conditions using two-tailed and one-tailed Wilcoxon rank-sum tests. Returns p-values and effect sizes. |
| `getConVector.m` | Builds a condition time-vector for all defined conditions; adjusts for artefact windows. |
| `get_evoked.m` | Detects evoked-response onset from speaker signals using threshold crossing; filters artefact windows. |

### Condition-level behavioural analysis
| File | Description |
|------|-------------|
| `perExp.m` | Permutation test comparing behavioural outcomes across aluminium / attenuated / no-object conditions. |
| `getWhiskingEnergy.m` | Bins whisking energy into 1-second windows by condition; returns mean ± std per condition. |
