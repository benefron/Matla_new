# analysis/psth/ — Peri-Stimulus Time Histograms

Four PSTH implementations developed iteratively. **Use `improvedPSTH_CI` for any new analysis.**

## Recommended function

```matlab
[rate, edges, ci_low, ci_high] = improvedPSTH_CI(spike_times, event_times, t_pre, t_post, bin_width);
% spike_times  — vector of all spike times (seconds)
% event_times  — vector of event onset times (seconds)
% t_pre        — pre-event window (negative, e.g. -0.5)
% t_post       — post-event window (e.g. 1.0)
% bin_width    — bin size in seconds (e.g. 0.02)
```

## All functions

| File | Status | Description |
|------|--------|-------------|
| `psth.m` | Legacy | Basic fixed-bin PSTH. Some edge-indexing issues; kept for reference. |
| `improvedPSTH.m` | Stable | Variable bin size, optional Gaussian smoothing over the histogram. |
| `improvedPSTH_CI.m` | **Current** | Extends `improvedPSTH` with bootstrapped 95 % confidence intervals. |
| `mean_psth.m` | Stable | Averages PSTHs across a population of units; includes Wilcoxon signed-rank significance test against baseline. |
