# core/ — Experiment Class Definitions

This folder contains the two MATLAB class definitions that act as the central data container for the entire analysis pipeline. All downstream analysis functions operate on instances of these classes.

## Classes

### `auditory_ephys_exp`
**Primary experiment class.** Stores all data and metadata for an auditory-tactile electrophysiology session.

Key properties:
- `Units` — spike times and cluster labels per unit
- `Conditions` — experimental condition labels and time windows
- `Cams` — synchronised camera frame data (whisker + face cameras)
- `sound_events` — event times for each stimulus category
- `SDF` — spike-density functions
- `PSTHs` — peri-stimulus time histograms
- `SF` — sampling rate
- Artefact parameters for filtering spurious events

### `expWhisk`
**Whisking-focused variant** of the experiment class. Extends the base structure with properties specific to whisking and tactile analysis:
- Whisking event times, touch times, sound times
- `clusterSpikes` — spike clusters indexed for fast lookup
- Hidden channel/data-type properties for internal bookkeeping

## Usage

```matlab
% Create a new experiment object
exp = auditory_ephys_exp();

% Or load an existing saved object
exp = loadExp();   % file-picker dialog

% Populate from Phy spike-sorting output
[good, mua] = sorted_from_phy('/path/to/phy/');
exp.Units = good;
```

## Dependencies
These classes are used by virtually every function in `preprocessing/`, `analysis/`, `modeling/`, and `behavior/`.
