# visualization/ — Plotting Utilities

A self-contained set of plotting and colour utilities. All functions work independently of the experiment objects and can be used in any MATLAB project.

## File reference

### Error-bar and distribution plots
| File | Description |
|------|-------------|
| `plot_areaerrorbar.m` | Plots a mean trace with a shaded error region. Supports std, SEM, and CI modes. Fully documented with configurable colour and alpha. |
| `violin.m` | Kernel-density violin plots. Configurable bandwidth, colours, and overlay of individual data points. Well-documented. |

### Colour management
| File | Description |
|------|-------------|
| `colorPallete.m` | Named RGB colour palette for all figures (aluminium, muted, non, baseline …). Loads `heatMap.mat`. Keep both files together. |
| `customcolormap.m` | Build a custom continuous colormap from a list of position/colour pairs (RGB or hex). |
| `customcolormap_preset.m` | Nine ready-made colormap presets: `pasteljet`, `red-yellow-blue`, and others. |
| `lightenColor.m` | Interpolates a colour toward white by a given factor. |
| `darkenColor.m` | Interpolates a colour toward black by a given factor. |
| `heatMap.mat` | Colour data loaded by `colorPallete.m`. |

### Venn / Euler diagrams
| File | Description |
|------|-------------|
| `vennX.m` | Area-proportional 2- and 3-set Venn diagrams using geometric optimisation. |
| `venn/vennEulerDiagram.m` | Full MATLAB class-based Venn/Euler diagram renderer. Production quality with extensive properties and customisation. |
| `venn/tVennEulerDiagram.m` | Unit tests for `vennEulerDiagram`. |
| `venn/hTestVennEulerDiagram.m` | Test harness for `vennEulerDiagram`. |

## Usage examples

```matlab
% Shaded error-bar plot
plot_areaerrorbar(time_vec, data_matrix, 'Color', [0.2 0.4 0.8], 'Transparent', true);

% Violin plot
violin(data_by_group, 'xlabel', condition_names);

% Load colour palette
colors = colorPallete();
plot(x, y, 'Color', colors.aluminum);

% Custom colormap
cmap = customcolormap([0 0.5 1], {'#2c7bb6','#ffffbf','#d7191c'});
colormap(cmap);
```
