# modeling/ — Machine Learning & Feature Modeling

Functions for building feature tables from neural and behavioural data, and for training and optimising gradient-boosting classifiers.

## File reference

| File | Description |
|------|-------------|
| `createTableForModel.m` | Extracts aligned facial-motion features (FaceMap SVD components, motion energy) around sound events and assembles a 27-field MATLAB table for model training. |
| `createTableForPrediction.m` | Similar to `createTableForModel` but with different time windows and whisking-specific features — used for model prediction rather than training. |
| `runModelOpt.m` | Bayesian hyperparameter optimisation for LSBoost gradient-boosting ensembles. Uses stratified cross-validation and `fitcensemble` with `OptimizeHyperparameters`. |

## Workflow

```matlab
% 1. Build training feature table
T = createTableForModel(exp, sound_events, facemap_data);

% 2. Optimise and train gradient-boosting model
[model, results] = runModelOpt(T, label_column);

% 3. Build prediction table (different time window)
T_pred = createTableForPrediction(exp, new_events, facemap_data);

% 4. Predict
predictions = predict(model, T_pred);
```

## Notes
- Feature tables include motion SVD components, motion energy, and whisking statistics.
- `runModelOpt` uses parallel computation — ensure the Parallel Computing Toolbox is available.
- Labels for classification should be categorical arrays encoding the condition (aluminium / muted / none).
