# Pollen tube growth and guidance in Arabidopsis

MATLAB code for **A ligand-triggered receptor competition mechanism balances pollen tube growth and guidance in Arabidopsis**.

The model follows a single pollen tube as it grows toward a linear array of ovules. Seven coupled differential equations describe tip position, heading and four receptor-complex levels. The code reproduces the simulated panels in Figures 5, 6, S12 and S14, Movie S2 and two additional analyses.

## Reproduce all figures

Open MATLAB in the folder containing [run_all.m](run_all.m). Run

```matlab
run_all
```

The code was tested with MATLAB R2022b on 64-bit Windows. Figure S12 requires Statistics and Machine Learning Toolbox for Spearman correlations. The only data files supplied are [two sampling designs](data/README.md) for Figure S12.

By default the simulations run sequentially. With Parallel Computing Toolbox, you can open a pool before calling `run_all` (for example, `parpool('threads',6)`) to parallelize the global sensitivity and reachability scans.

Each run writes to `outputs/` and replaces earlier exports with the same names. Git ignores these generated files.

| Directory under `outputs/` | Contents |
|---|---|
| `figures/` | Figures 5B, 5E–G and 6B in FIG, PDF, PNG and SVG formats |
| `movies/` | `MovieS2.gif` and, when MATLAB's MPEG-4 profile is available, `MovieS2.mp4` (119 frames, 9.52 s) |
| `data/` and `tables/` | Main-figure trajectories, parameter tables, scenario summaries and movie frame times |
| `supplementary/figures/` and `supplementary/data/` | Figures S12 and S14, additional plots and their numerical results |
| `additional/` | Reachability scan and steady-state grid |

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

## Manuscript layouts for Figures 5 and 6 (optional)

MATLAB produces all simulations, editable figures, supplementary panels and Movie S2. For the exact panel sizes, typography and transparent backgrounds used in the manuscript, run the following commands from the repository root after `run_all` or after running both `run_figure5` and `run_figure6`.

```sh
python -m pip install -r assembly/requirements.txt
python assembly/export_panels.py
```

The layout script reads the trajectories and color map in `outputs/data/`. It writes PDF, SVG and transparent PNG files to `outputs/assembly/` for panels 5B, 5E–G and 6B, a curves-only version of 5B and two full-size layouts with space for the experimental panels. The MATLAB and manuscript exports share the same data and axis limits. Their margins and rendering differ.

The script uses the local Arial fonts. On systems without the Windows font directory, pass `--fonts "/path/to/fonts"` with a folder containing `arial.ttf` and `ariali.ttf`.

The manuscript layouts were rendered with Python 3.13, NumPy 2.4.4, SciPy 1.17.1, Pillow 12.2.0, ReportLab 4.4.9 and PyMuPDF 1.27.2.2.

## Model settings

Figures 5, 6, S12 and S14 and Movie S2 use [main_figure_config](01_model/main_figure_config.m) and [ode15s_tight](01_model/ode15s_tight.m). All ten ovules contribute to the guidance field at pollination. Figure 5 varies the initial source amplitude of ovules 1–4 while keeping that of ovules 5–10 fixed. The three representative conditions in Figure 5E correspond to 24, 36 and 42 hours after emasculation (HAE).

The 24 HAE WT trajectory also appears in Figure 5B, Figure 6B and Movie S2. In Figure 6B, WT pollen tubes grow in WT or *sth4* pistils under the same ovular guidance field.

Figure S12 uses the Figure 6B WT parameter set as its baseline. Figure S14 repeats the comparison in Figure 6B at the same 20 transverse starting positions in each group, from 0 to 20 μm with an initial heading of 0°. Panel A shows the guidance-complex level against time normalized from pollination (0%) to capture (100%) for each trajectory. Panel B reports longitudinal velocity along the transmitting tract against hours after pollination.

The [model guide](docs/MODEL_GUIDE.md) explains how to run a single trajectory, adjust parameters and extract the signals. The [analysis guide](docs/ANALYSES.md) describes the designs, metrics, sampling rules and additional grids.

## License

This project is licensed under the [MIT License](LICENSE).
