# behavior/ — Behavioural Analysis

Analysis of the auditory detection task: hit rates, false-alarm rates, d′, and psychometric performance.

## File reference

| File | Description |
|------|-------------|
| `analyzeDetection.m` | Full detection-task analysis pipeline. Parses trial structures, computes hits, false alarms, d′, and psychometric curves. Produces summary figures. |
| `detection_task/importDate.m` | Imports trial CSV files by date (auto-generated MATLAB import function). |
| `detection_task/importEvents.m` | Imports trial-event CSV files (auto-generated MATLAB import function). |
| `detection_task/customcolormap_preset.m` | Local copy of colourmap presets for standalone use. |

## Live-script notebooks (in `notebooks/`)
The following `.mlx` notebooks belong to this analysis but live in `notebooks/` with all other live scripts:
- `getPrefromance.mlx` — performance metrics computation
- `perANOVA.mlx` — permutation ANOVA across sessions

## Usage

```matlab
% Import a session's trial data
trials = importDate('/path/to/session_folder/', '2023-04-15');
events = importEvents('/path/to/session_folder/');

% Run full analysis
results = analyzeDetection(trials, events);
```
