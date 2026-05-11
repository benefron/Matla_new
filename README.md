# Matla_new — Auditory-Tactile Electrophysiology Analysis

MATLAB codebase developed during a PhD for analysing auditory-driven neural responses in mice, with concurrent video-based motion tracking (whisking, facial movement) and behavioural detection tasks. Data are collected with **Open Ephys**, spike-sorted with **Kilosort2 / Phy**, and synchronised with **Avisoft** acoustic recordings and USB cameras.

---

## Repository layout

```
Matla_new/
├── core/               Experiment-object class definitions (start here)
├── preprocessing/      Data loading, camera sync, event detection, Avisoft alignment
├── analysis/
│   ├── psth/           PSTH functions (basic → improved → CI version)
│   ├── spike_analysis/ Rasters, SDF, STA, firing-rate comparisons
│   └── statistics/     Permutation tests, d′, mutual information
├── visualization/      Plotting utilities (violin, shaded error bars, colormaps, Venn)
├── modeling/           Feature-table creation and gradient-boosting model training
├── behavior/           Detection-task analysis and imports
├── publication/        Final analysis scripts used in publications/grant figures
├── notebooks/          MATLAB Live Scripts (.mlx) — exploratory analyses and figures
└── sketches/           Incomplete or experimental code fragments
```

---

## Quick-start

```matlab
% 1. Add all folders to MATLAB path (run from repo root)
addpath(genpath('.'))

% 2. Load an experiment object
exp = loadExp();           % file-picker dialog → returns auditory_ephys_exp object

% 3. Load spike-sorting results (Kilosort2 / Phy output)
[good, mua] = sorted_from_phy('/path/to/phy/output/');

% 4. Synchronise cameras
exp = syncCamera(exp, '/path/to/camera/timestamps/');

% 5. Compute PSTHs
[psth_out, edges] = improvedPSTH_CI(spike_times, event_times, -0.5, 1.0, 0.02);
```

---

## Folder descriptions

### `core/`
The two main experiment-class definitions. Everything else operates on instances of these classes.

| File | Description |
|------|-------------|
| `auditory_ephys_exp.m` | Primary class — stores units, conditions, PSTHs, sound events, camera data, SDF |
| `expWhisk.m` | Whisking-focused variant with properties for whisking/touch/sound times and cluster spikes |

### `preprocessing/`
Functions for getting raw data into a usable state.

| File | Description |
|------|-------------|
| `sorted_from_phy.m` | Load Kilosort2/Phy output → MATLAB struct (good units + MUA) |
| `getConditions.m` | Extract condition labels from Open Ephys TTL events |
| `syncCamera.m` | Align whisker/face camera frame times to Open Ephys TTL strobes |
| `readFacemap.m` | Read facial-keypoint positions from FaceMap h5 output |
| `importalignedFrames.m` | Import frame-alignment text files (auto-generated) |
| `avisoft_analysis.m` | Wavelet denoising and artefact removal on Avisoft .wav files |
| `avisoftSync.m` | Synchronise Avisoft acoustic recording to Open Ephys ephys data |
| `openAVisoftLabels.m` | Parse Avisoft label files → aluminium and silence event times |
| `lag_corr.m` | Correct timing lag between Avisoft and Open Ephys (`finddelay`) |
| `event_detection.m` | Interactive threshold-based event detection in continuous traces |
| `event_end_detection.m` | Detect event offsets (complement of `event_detection`) |
| `getEventsSubfunction.m` | Batch event detection with shuffled controls (envelope-based) |
| `encoder2speed.m` | Convert analogue wheel-encoder signal to running speed |
| `loadExp.m` | File-picker wrapper for loading saved experiment objects |
| `loadMat.m` | Generic .mat file loader with UI dialog |

### `analysis/psth/`
Four PSTH implementations in order of sophistication — use `improvedPSTH_CI` for new work.

| File | Description |
|------|-------------|
| `psth.m` | Basic fixed-bin PSTH |
| `improvedPSTH.m` | Variable bin size, optional Gaussian smoothing |
| `improvedPSTH_CI.m` | **Recommended** — adds bootstrapped 95 % confidence intervals |
| `mean_psth.m` | Mean PSTH across trials with Wilcoxon signed-rank significance |

### `analysis/spike_analysis/`

| File | Description |
|------|-------------|
| `createRaster.m` | Binary spike-raster matrix aligned to event times |
| `getSDF.m` | Spike-density function via Gaussian kernel convolution |
| `getSDFBinned.m` | Binned SDF using `histcounts` |
| `getSTA.m` | Spike-triggered averages split by sound condition |
| `unitTimesCondition.m` | Segregate spike times by experimental condition |
| `getFRchange.m` | Firing-rate comparison across conditions (Wilcoxon rank-sum) |
| `getConVector.m` | Build condition time-vectors for all conditions |
| `get_evoked.m` | Detect evoked-response onset from speaker signals |
| `splitEvents.m` | Filter events within specific condition time windows |
| `meanMatrix.m` | Time-aligned spike-count matrix around events |
| `perExp.m` | Permutation test for behavioural condition comparisons |
| `getWhiskingEnergy.m` | Bin whisking energy by condition with summary statistics |

### `analysis/statistics/`

| File | Description |
|------|-------------|
| `d_prime.m` | Signal detection theory d′ from hit/FA rates |
| `MutualInfo.m` | Mutual information via kernel density estimation (Moon et al. 1995) |
| `permuted_rm_anova.m` | Permutation-based repeated-measures ANOVA |
| `updatedPer.m` | Parallel permutation test for group mean differences |

### `visualization/`

| File | Description |
|------|-------------|
| `plot_areaerrorbar.m` | Mean ± shaded std/SEM/CI — highly configurable |
| `violin.m` | Kernel-density violin plots with customisable bandwidth and colours |
| `customcolormap.m` | Build custom colormaps from position/colour specs (RGB or hex) |
| `customcolormap_preset.m` | Nine ready-made colourmap presets (pasteljet, red-yellow-blue …) |
| `colorPallete.m` | Named RGB palette used across all figures (aluminium, muted, non …) |
| `lightenColor.m` | Interpolate a colour toward white |
| `darkenColor.m` | Interpolate a colour toward black |
| `vennX.m` | Area-proportional 2- and 3-set Venn diagrams |
| `venn/` | Full class-based `vennEulerDiagram` implementation with unit tests |
| `heatMap.mat` | Colourmap data loaded by `colorPallete.m` |

### `modeling/`

| File | Description |
|------|-------------|
| `createTableForModel.m` | Extract aligned facial-motion features → 27-field feature table |
| `createTableForPrediction.m` | Feature table for model prediction (different time windows) |
| `runModelOpt.m` | Bayesian hyperparameter optimisation for LSBoost gradient-boosting ensembles |

### `behavior/`

| File | Description |
|------|-------------|
| `analyzeDetection.m` | Full analysis pipeline for detection-task data (hits, FAs, d′, psychometrics) |
| `detection_task/importDate.m` | Import CSV trial data by date |
| `detection_task/importEvents.m` | Import trial event CSV files |
| `detection_task/customcolormap_preset.m` | Colourmap presets (local copy for standalone use) |

### `publication/`
Final, publication-quality scripts. The audiogram functions build on each other in order.

| File | Description |
|------|-------------|
| `compute_audiogram.m` | FFT-based audiogram from audio files (dB SPL) |
| `compute_corrected_audiogram.m` | Microphone-response-corrected audiogram (uses `curve.csv`) |
| `compute_normalized_audiogram.m` | Noise-floor-normalised audiogram |
| `plotLickrates.m` | Lick-rate plots per condition (individual mice + population mean) |
| `mixed model detection task.m` | GLME logistic regression for detection task (binomial, log-link, random intercept) |
| `getStatsIC.m` | Kruskal-Wallis + pairwise `multcompare` across conditions |
| `curve.csv` | Microphone calibration curve used by `compute_corrected_audiogram.m` |

### `notebooks/`
MATLAB Live Scripts (`.mlx`) for interactive exploratory analysis and figure generation. These are working documents — code may be tightly coupled to specific data paths.

Notable notebooks:

| File | Topic |
|------|-------|
| `Experiment_object_processing.mlx` | End-to-end experiment-object creation walkthrough |
| `Objected_initial_creation.mlx` | Initial experiment object setup |
| `SDF.mlx` | Spike-density function exploration |
| `STA.mlx` | Spike-triggered average analysis |
| `Firing_rate.mlx` / `FiringRate_between_conditions.mlx` | Firing-rate analyses |
| `AUditoryUnitsCombined.mlx` | Combined auditory unit analysis |
| `sound_triggered_response.mlx` | Sound-triggered neural response |
| `alignAvisoft2Ephys.mlx` | Avisoft–Open Ephys alignment walkthrough |
| `binWhisking.mlx` | Whisking energy binning |
| `comparingModels.mlx` | Model comparison |
| `prepereDataForModel.mlx` | Data preparation for ML models |
| `createModel.mlx` / `optimaizng_model.mlx` | Model building and optimisation |
| `featurePrediction.mlx` | Feature-based neural response prediction |
| `audiograms.mlx` | Audiogram computation notebook |
| `IC_galvo_analysis.mlx` | Inferior-colliculus galvo recording analysis |
| `figure_for_grant.mlx` / `SFN_poster.mlx` | Grant/conference figures |

### `sketches/`
Incomplete fragments and placeholder scripts — kept for reference only.

| File | Notes |
|------|-------|
| `expObjectPipeline.m` | Stub pipeline — only comments, not implemented |
| `for_creating_silence_instances.m` | Short code snippet for random silence sampling |
| `plot a sinusoid.m` | Four-line demo plot |

---

## Dependencies

- MATLAB R2020b or later
- Signal Processing Toolbox (wavelet denoising, `finddelay`)
- Statistics and Machine Learning Toolbox (rank-sum tests, GLME, `fitcensemble`)
- [FaceMap](https://github.com/MouseLand/FaceMap) output (h5 format) for motion features
- [Kilosort2](https://github.com/MouseLand/Kilosort) + [Phy](https://github.com/cortex-lab/phy) for spike sorting

---

## Data pipeline overview

```
Raw recording (Open Ephys .dat)
        │
        ▼
Kilosort2 spike sorting
        │
        ▼
sorted_from_phy()  ──►  auditory_ephys_exp object (core/)
        │
        ├── syncCamera()          camera timestamps → exp.Cams
        ├── avisoftSync()         Avisoft sync → sound event times
        ├── getConditions()       TTL → condition labels
        │
        ▼
analysis/psth/         PSTHs per condition
analysis/spike_analysis/  rasters, SDFs, FR comparisons
        │
        ├── modeling/             feature tables → gradient boosting
        └── publication/          final figure scripts
```

---

## Notes

- Many functions contain hard-coded paths (e.g. `/home/ben/Z/`, `/media/ben/`) that must be updated for a different machine.
- `colorPallete.m` loads `visualization/heatMap.mat` — keep both files together or update the path.
- The `sketches/` folder exists for historical reference; do not depend on those functions.
