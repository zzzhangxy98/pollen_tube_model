# Pollen tube growth and guidance in Arabidopsis

MATLAB code for **A ligand-triggered receptor competition mechanism balances pollen tube growth and guidance in Arabidopsis**.

The model follows a single pollen tube as it grows toward a linear array of ovules. Seven coupled differential equations describe tip position, heading and four receptor-complex levels. This repository reproduces the simulated panels in Figures 5, 6, S12 and S14, Movie S2 and two additional analyses. Experimental panels and final figure assembly are outside its scope.

## Reproduce all figures

Open MATLAB in the folder containing [run_all.m](run_all.m). Run

```matlab
run_all
```

The code was tested with MATLAB R2022b on 64-bit Windows. Figure S12 requires Statistics and Machine Learning Toolbox for Spearman correlations. The full run computes the simulations sequentially, including both additional grids. The only data files supplied are [two sampling designs](data/README.md) for Figure S12.

Each run writes to `outputs/` and replaces earlier exports with the same names. Main figures are in `outputs/figures/`, Movie S2 is in `outputs/movies/`, and supplementary figures are in `outputs/supplementary/figures/`. The reachability scan and steady-state grid are in `outputs/additional/`. Git ignores these generated files.

## Run individual analyses

Run `setup_paths` once per MATLAB session before using these commands. Each command below works from the supplied code and designs.

| Figure or analysis | MATLAB command |
|---|---|
| Figure 5B and 5E–G | `run_figure5` |
| Figure 6B and Movie S2 | `run_figure6` |
| Figure S12 | `run_supplementary_analyses('s12')` |
| Figure S14 | `run_supplementary_analyses('s14')` |
| Both supplementary figures, additional panels and grids | `run_supplementary_analyses` |
| Fixed-input steady-state grid | `run_steady_states` |
| Reachability grid and map | `run_reachability_scan` |
| Model parameter tables | `write_parameter_tables` |

After a full run, `plot_supplementary_figures` redraws the supplementary panels from local outputs. Use `plot_supplementary_figures('s12')` or `plot_supplementary_figures('s14')` to redraw one completed analysis.

## Model settings

Figures 5, 6 and S12 and Movie S2 use [main_figure_config](01_model/main_figure_config.m) and [ode15s_tight](01_model/ode15s_tight.m). Figure 5E displays the 24, 36 and 42 HAE conditions. The 36 HAE WT trajectory also appears in Figure 6B. The two pistils in Figure 6B use the same ovular field, which provides the WT baseline for Figure S12.

Figure S14 uses 20 paired transverse starting positions from 0 to 20 μm and an initial heading of 0°. Both groups use a field range of 100 μm, a 2 h apical activation time and the default `ode15s` tolerances. Panel B reports longitudinal velocity along the transmitting tract.

The [model guide](docs/MODEL_GUIDE.md) explains how to run a single trajectory, adjust parameters and extract the signals. The [analysis guide](docs/ANALYSES.md) describes the designs, metrics, sampling rules and additional grids.

## License

This project is licensed under the [MIT License](LICENSE).
