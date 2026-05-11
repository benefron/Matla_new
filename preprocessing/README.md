# preprocessing/ — Data Loading, Synchronisation & Event Detection

Functions for converting raw experimental data into clean, time-aligned structures ready for analysis. Run these in sequence at the start of a new session.

## Recommended workflow

```matlab
% 1. Load spike-sorting results
[good, mua] = sorted_from_phy('/path/to/phy/output/');

% 2. Load Avisoft sound labels
events = openAVisoftLabels('/path/to/labels.txt');

% 3. Synchronise cameras to Open Ephys
exp = syncCamera(exp, '/path/to/timestamps_folder/');

% 4. Align Avisoft recording to ephys clock
avisoftSync(...)    % corrects timing drift

% 5. Extract experimental conditions from TTL
getConditions(...)  % saves condition_extract.mat
```

## File reference

### Spike data
| File | Description |
|------|-------------|
| `sorted_from_phy.m` | Reads `spike_times.npy`, `spike_clusters.npy`, `cluster_info.tsv` from Kilosort2/Phy output. Returns separate structs for `good` and `mua` clusters. |

### Condition labelling
| File | Description |
|------|-------------|
| `getConditions.m` | Loads TTL events from Open Ephys, classifies into conditions, saves `condition_extract.mat`. |

### Camera synchronisation
| File | Description |
|------|-------------|
| `syncCamera.m` | Aligns whisker and face camera frame times to Open Ephys TTL strobes. Reads CSV timestamp files. |
| `readFacemap.m` | Extracts x/y keypoint positions from FaceMap h5 output for a specified keypoint. |
| `importalignedFrames.m` | MATLAB auto-generated importer for frame-alignment text files. |

### Audio / Avisoft
| File | Description |
|------|-------------|
| `avisoft_analysis.m` | Loads a `.wav` file, applies wavelet denoising, removes aluminium-tapping artefacts. |
| `avisoftSync.m` | Synchronises Avisoft acoustic recording to Open Ephys by cross-correlating a shared reference signal. Contains hard-coded debug indices — review before using on a new dataset. |
| `openAVisoftLabels.m` | Parses Avisoft label `.txt` files; returns matrices of `Aluminum` and `Silence` event start/end times. |
| `lag_corr.m` | Estimates and corrects the time lag between Avisoft and Open Ephys clocks using `finddelay`. |

### Event detection
| File | Description |
|------|-------------|
| `event_detection.m` | Interactive threshold-based event detector — plots the trace and lets you set the threshold manually. |
| `event_end_detection.m` | Finds the offset of each detected event (complement of `event_detection`). |
| `getEventsSubfunction.m` | Envelope-based batch event detection with shuffled-control comparison. _Partially implemented — check for undefined variable `eventsEP` before use._ |

### Motion / running
| File | Description |
|------|-------------|
| `encoder2speed.m` | Converts analogue wheel-encoder signal to running speed. Visualisation code is commented out. |

### Utilities
| File | Description |
|------|-------------|
| `loadExp.m` | File-picker dialog → loads a saved experiment object. |
| `loadMat.m` | Generic file-picker → loads any `.mat` file. |
