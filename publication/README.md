# publication/ — Publication & Grant Figures

Final analysis scripts used to produce figures for publications and grant applications. These are the most polished scripts in the repository.

## File reference

### Audiogram pipeline
Run in order — each script builds on the previous one.

| File | Description |
|------|-------------|
| `compute_audiogram.m` | FFT-based audiogram from `.wav` files. Converts to dB SPL with smoothing. |
| `compute_corrected_audiogram.m` | Applies microphone-response correction using `curve.csv`. |
| `compute_normalized_audiogram.m` | Noise-floor-normalised version. _Implementation incomplete beyond line 50._ |
| `curve.csv` | Microphone calibration curve data. Required by `compute_corrected_audiogram.m`. |

### Behavioural figures
| File | Description |
|------|-------------|
| `plotLickrates.m` | Lick rates per condition — individual mice overlaid on population mean ± SEM. |

### Statistical models
| File | Description |
|------|-------------|
| `mixed model detection task.m` | Generalised linear mixed-effects model (GLME) for detection task. Binomial family, log-link, random intercept by mouse. |
| `getStatsIC.m` | Kruskal-Wallis test with pairwise `multcompare` across firing-rate conditions. |

## Notes
- `compute_normalized_audiogram.m` is partially implemented — the last section needs completion before use.
- Hard-coded data paths will need updating for a different machine.
- The audiogram notebook (`audiograms.mlx`) in `notebooks/` provides an interactive companion to these scripts.
