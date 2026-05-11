# notebooks/ — MATLAB Live Scripts

Exploratory analysis notebooks (`.mlx` files). These are working documents — they are often tightly coupled to specific data paths on the original development machine and may require path updates to run elsewhere.

Notebooks are grouped thematically below for navigation.

## Experiment setup & object creation
| File | Description |
|------|-------------|
| `Experiment_object_processing.mlx` | End-to-end walkthrough of experiment-object creation |
| `Objected_initial_creation.mlx` | Initial setup of a new experiment object |
| `Objectsanalysis.mlx` | Analysis across multiple experiment objects |

## Spike analysis
| File | Description |
|------|-------------|
| `Firing_rate.mlx` | Per-unit firing rate exploration |
| `FiringRate_between_conditions.mlx` | Condition-wise firing rate comparison |
| `SDF.mlx` | Spike-density function visualisation |
| `STA.mlx` | Spike-triggered average exploration |
| `AUditoryUnitsCombined.mlx` | Combined auditory-unit population analysis |
| `allFRCombined.mlx` | Firing-rate summary across all units |
| `createPsth.mlx` | PSTH generation and plotting |
| `getFR.mlx` | Firing rate extraction helpers |
| `sound_triggered_response.mlx` | Sound-triggered neural response |
| `perConditionFR.mlx` | Per-condition firing rate summary |
| `eventsID_figure.mlx` | Event identification figure |
| `multicomparisonConditions.mlx` | Multi-condition statistical comparison |

## Preprocessing & synchronisation
| File | Description |
|------|-------------|
| `alignAvisoft2Ephys.mlx` | Avisoft-to-Open Ephys alignment walkthrough |
| `binWhisking.mlx` | Whisking energy binning |
| `extractNowhiskConditions.mlx` | Isolating no-whisking condition epochs |
| `soundAlignement.mlx` | Sound event alignment |
| `soundAnalysis.mlx` | Acoustic signal analysis |
| `Condition_analysis.mlx` | Condition-labelling verification |

## Modeling & prediction
| File | Description |
|------|-------------|
| `prepereDataForModel.mlx` | Feature extraction and data preparation for ML |
| `createModel.mlx` | Model construction |
| `optimaizng_model.mlx` | Hyperparameter optimisation |
| `comparingModels.mlx` | Model comparison and evaluation |
| `featurePrediction.mlx` | Feature-based neural response prediction |
| `psthFromModel.mlx` | PSTH reconstruction from model output |
| `forClassifiar.mlx` | Data preparation for classifier |

## Figures & visualisation
| File | Description |
|------|-------------|
| `figure_for_grant.mlx` | Grant-application figures |
| `SFN_poster.mlx` | SfN conference poster figures |
| `figs.mlx` | General figure generation |
| `pretty_examples.mlx` | Example figure formatting |
| `create_units_fig.mlx` | Unit-summary figures |
| `Retreat.mlx` | Lab retreat presentation figures |
| `video4presentation.mlx` | Video export for presentations |

## Specialised analyses
| File | Description |
|------|-------------|
| `IC_galvo_analysis.mlx` | Inferior-colliculus galvo-scan recording analysis (from `ICGalvo/`) |
| `IC_galvo_analysis_root.mlx` | Second version of the IC galvo analysis (from repo root) |
| `ICGalvoSoundComparison.mlx` | IC galvo vs sound response comparison |
| `ION_COntrol.mlx` | ION control condition analysis |
| `histology_probe.mlx` | Probe histology and tract reconstruction |
| `audiograms.mlx` | Audiogram computation notebook |
| `convert2numpy.mlx` | Export MATLAB data to NumPy format |
| `example.mlx` | Example/demo notebook |

## Detection task
| File | Description |
|------|-------------|
| `getPrefromance.mlx` | Detection task performance metrics (from `Detection task/`) |
| `perANOVA.mlx` | Permutation ANOVA on detection task data (from `Detection task/`) |

## Data / results
| File | Description |
|------|-------------|
| `results.mat` | Saved analysis results (from `Functions for exp object/`) |
