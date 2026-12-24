# Figure S12 sampling designs

These inputs define the perturbations applied to the Figure 6B WT baseline at 24 HAE. The simulations and all plotted values are computed locally.

| File | Contents |
|---|---|
| [local_design.mat](inputs/local_design.mat) | The 24 parameter names, six perturbation fractions and output names. Figure S12A uses the ±10% pair. |
| [global_design.mat](inputs/global_design.mat) | The 500 × 22 matrix of parameter values (`P`) and ordered parameter names (`sweep_params`). Each row specifies one simulation. |

The local analysis computes absolute parameter values from the baseline at run time. The global matrix already contains absolute values, including the columns sampled around `v_add_STH = 750`, `diffusion_tau = 13` and `sigma = 99`. Use its entries directly. If you change the baseline for a sampled parameter, scale that column by the ratio of the new baseline to the original baseline to preserve the relative perturbations.

Both analyses hold the 24 HAE source time offsets fixed, including when varying `diffusion_tau`.

The [analysis guide](../docs/ANALYSES.md) gives the sampling seed and transformation. [main_figure_config.m](../01_model/main_figure_config.m) and [setup_parameters.m](../01_model/setup_parameters.m) define the baseline. All generated data are written under `outputs/`.
