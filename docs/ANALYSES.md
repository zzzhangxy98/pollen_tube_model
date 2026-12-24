# Analysis guide

## Compute the supplementary figures

From the repository root, run

```matlab
setup_paths
run_supplementary_analyses
```

This runs the sensitivity analyses, simulates both groups of starting positions and computes the full steady-state and reachability grids. It exports Figures S12 and S14, the fixed-input stability panels, separate sensitivity heat maps and a reachability summary to `outputs/supplementary/figures/`. The reachability map with contours is in `outputs/additional/reachability/`.

Use `run_supplementary_analyses('s12')` or `run_supplementary_analyses('s14')` to simulate and export only one figure. Both write numerical results to `outputs/supplementary/data/`.

## Figure S12A · Local sensitivity

Both sensitivity analyses use the [Figure 6B WT baseline](MODEL_GUIDE.md#figure-settings) at 24 HAE. The maximum additional STH4-associated speed contribution is 750 μm/h. The field range is 99 μm and the field build-up time constant is 13 h. At baseline, initial source amplitudes are 1.5 for ovules 1–4 and 8.6 for ovules 5–10. Both analyses hold the source time offsets fixed. Changing the field time constant therefore also changes the source amplitudes at pollination. The simulations use the Figure 6B solver settings and an 8 h cutoff.

Each of 24 parameters is varied individually by −50%, −25%, −10%, +10%, +25% and +50%. Figure S12A uses the signed elasticity `(Q_plus10 - Q_minus10) / (0.2 * Q_baseline)`. For the positive baseline outputs in this figure, a positive elasticity means that the output at +10% exceeds that at −10%. A perturbation can change which ovule captures the tube. Undefined values and elasticities with a zero baseline are recorded as missing.

| Plotted output | Definition |
|---|---|
| Capture time | Time of the capture event in hours. Missing if capture does not occur. |
| Position at y = 100 μm | Longitudinal position at the first recorded solver point with y ≥ 100 μm. This crossing uses the recorded point without interpolation. |
| Peak turning rate | Maximum absolute change in direction divided by the interval between successive solver times, in degrees/h. |
| Peak flank difference | Maximum absolute difference between inner and outer guidance-complex levels. |
| Mean CSTH | Arithmetic mean over solver output points with x > 450 μm. Each recorded point carries equal weight. |

The output files also include the captured ovule index and final longitudinal position.

## Figure S12B · Global sensitivity

The 500 rows of [global_design.mat](../data/inputs/global_design.mat) specify 22 parameters sampled jointly. Tip width and the Hill exponent remain fixed. For each parameter, the sampled multiplier ranges from 0.5 to 1.5 on a logarithmic scale.

The design was generated with `rng(20260420,'twister')` followed by `U = lhsdesign(500,22,'iterations',20)`. Each entry of `exp(log(0.5) + U * (log(1.5) - log(0.5)))` was multiplied by the corresponding WT baseline value. The analyses read the stored matrix `P` to preserve the exact design and column order.

| Columns | Runs in the reference analysis | Outputs used for Spearman correlations |
|---|---|---|
| 1–2 | All 500 completed simulations | Final longitudinal position and binary capture outcome |
| 3–5 | The 297 simulations with capture | Capture position, ovule index and guidance onset |

Guidance onset is the first time the mean guidance-complex level reaches 5% of its own maximum. [extract_onset.m](../utilities/extract_onset.m) uses linear interpolation between adjacent solver points. The 203 simulations without capture reached the 8 h cutoff and contribute to columns 1–2. The file `global_effective_counts.csv` records the number of observations for each column.

## Figure S14 · Transverse starting positions

WT and *sth4* simulations use the same 24 HAE field and solver settings as Figure 6B. Both groups use the same 20 transverse starting positions, `ys = linspace(0,20,20)'` in μm. All tubes start at x = 0 with a heading of 0° and zero initial complex levels. The pair starting at y = 0 reproduces the two Figure 6B trajectories.

Panel A uses the mean guidance-complex level across the two tip flanks. Each trajectory has its own time scale, 100 × t/T, where T is the time from pollination to ovule capture. The plotter linearly interpolates the level at 0.1 percentage point intervals from 0% to 100% before computing the mean and sample SD across all 20 trajectories in each group. Only time is normalized. Every trajectory must reach capture.

Panel B shows longitudinal velocity along the transmitting tract in hours after pollination. For each trajectory, [extract_velocity.m](../utilities/extract_velocity.m) resamples the x coordinate at 0.02 h intervals by piecewise cubic Hermite interpolation. The plotter computes `gradient(xf,0.02)` before averaging. This signed component depends on both growth speed and heading.

For the hourly series, velocities and the corresponding guidance levels are linearly interpolated onto a 300-point grid from 0 to 6 h without extrapolation. Panel B shows the mean and sample SD up to the last time with at least 15 available trajectories per group. The reference run retains 191 time points through 3.8127 h, with 15 WT and 20 *sth4* trajectories at the last point. The `_0to4h` export limits panel B to 4 h, which also covers the full retained interval in the reference run.

The plotter saves the following files under `outputs/supplementary/data/`.

- `FigureS14A_normalized.csv` contains the panel A means, sample SDs and counts at 1,001 normalized times.
- `FigureS14_curves.csv` contains the panel B velocity summaries (`vx_`) and the guidance levels in hours (`C_`) for comparison.
- `FigureS14_plotted_data.mat` contains the normalized times (`percent`), capture times in hours (`capture_h`), individual panel A levels (`C_normalized`), and the hourly series (`tt`, `C`, `V`, `avail`, `avail_vx`, `cut`).

## Fixed-input steady states

```matlab
run_steady_states;
```

This evaluates a 31 × 41 grid with S from 0 to 1 and A from 0 to 3. At each point, the solver enumerates physical roots, checks receptor-pool bounds and residuals, and evaluates the Jacobian eigenvalues. The results describe local stability of the molecular subsystem under fixed uniform inputs. Outputs are in `outputs/additional/steady_states/`.

[reduced_core_rhs.m](../05_additional_analyses/reduced_core_rhs.m) uses CLTH, CSTH and the **sum** of the two guidance-complex flank levels. Divide the third component by two to obtain the manuscript's mean.

## Reachability scan

```matlab
run_reachability_scan;   % Simulate all 576 points and draw the map
plot_reachability_scan;  % Redraw the completed scan
```

The grid combines 24 logarithmically spaced values of sigma from 82 to 200 μm with 24 values of A_peak from 5 to 20. Image cells, contours and the reference marker use the same logarithmic coordinates. The axes show the original parameter values. The map shows the longitudinal position at capture for one tube per parameter pair. The model omits interactions between tubes and ovule occupancy.

The plotter reads `outputs/additional/reachability/scan_sigma_Apeak.mat`. The scan uses the 24 HAE source time offsets. The marker indicates the WT baseline with a range of 99 μm and a peak amplitude of 10.

## Generated data

The full run writes individual trajectories, local elasticities, global correlations, per-column sample sizes, the steady-state table, a reachability table and a run summary to `outputs/supplementary/data/`. Effective global parameter values and a field timescale check are in `outputs/supplementary/validation/`. The additional grids remain in `outputs/additional/` for direct inspection.
