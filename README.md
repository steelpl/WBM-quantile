# WBM-quantile: water-balance gap filling of 12-hourly SMAP soil moisture

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/WBM-quantile&file=main_rain2sm_12hr.m)

![Overview: SMAP observations, the water balance step and the loss function](docs/overview.png)

*(a) Example pixel (82), 90 days: SMAP soil moisture is observed every 2 to
3 days (dots); the water balance model fills every 12-hour step (line)
from GPM rain (bars). (b) Each step adds rain divided by the soil depth Z
and removes a loss that depends on soil moisture. (c) The loss function is
fitted to losses observed during SMAP dry-downs: segment B by quantile
regression, A and C as linear extensions. Drawn from `reference/` by
`docs/make_overview.py`.*

MATLAB code and a worked example for filling temporal gaps in SMAP soil
moisture with a simplified water balance model (WBM). Precipitation (GPM)
adds water to the top soil layer, and a piecewise soil-moisture loss function
fitted to SMAP dry-downs removes it. Segment B of the loss function is fitted
by quantile regression, hence the name.

This is a reduced version of the method in:

> Zhang, R., Kim, S., Kim, H., Fang, B., Sharma, A., and Lakshmi, V. (2023).
> Temporal gap-filling of 12-hourly SMAP soil moisture over the CONUS using
> water balance budgeting. *Water Resources Research*, 59(12),
> e2023WR034457. https://doi.org/10.1029/2023WR034457

Code by Runze Zhang (August 2024). In the paper, a 9 km pixel with too few
valid dry-down segments borrows the dry-down losses of its SMAP 36 km pixel to
build the loss function. That step is not included here: every pixel uses its
own dry-downs only.

## Method in brief

For each 9 km pixel and a time step dt = 0.5 day:

    SM(t+1) = SM(t) + (P(t)/Z - L(SM(t))) * dt

- `P`: GPM precipitation (mm/day); `Z`: effective soil depth (mm);
  `L`: soil moisture loss ((m3/m3)/day).
- Dry-downs: runs of at least `consec` = 3 SMAP observations with no
  precipitation in between, decreasing SM and gaps of at most 48 h. Small
  changes (below 1 % of the SM range) are first removed as noise
  (McColl et al. 2017; Akbar et al. 2018).
- Loss function (segments as in Akbar et al. 2018), with p1 and p2 the
  minimum and maximum dry-down SM and phi the porosity:
  - A, 0.02 <= SM < p1: linear from 0 to L(p1)
  - B, p1 <= SM < p2: quantile regression line of dry-down losses on SM
    (quantile beta)
  - C, p2 <= SM <= phi: L(p2) + alpha * (SM - p2)
  - D, SM > phi: drains to porosity in one step
- Calibration: `fmincon` finds alpha (0 to 10), Z (0 to 500 mm) and beta
  (0 to 1). SMAP dry-down observations are inserted as anchors, and the
  objective is the RMSE against the remaining (non-dry-down) SMAP
  observations. Six initial beta values are tried and the run with the
  highest R is kept.
- Gap filling: the model runs forward with every SMAP observation inserted.
  Simulated SM is capped at phi and at 0.02 m3/m3.
- A LOWESS loss function (span 0.65, Akbar et al. 2018) is also fitted for
  comparison in Figure 1.

## Quick start

In the browser: click **Open in MATLAB Online** above, sign in with a
MathWorks account, accept the clone of the repository, and run
`main_rain2sm_12hr`. Without a MATLAB licence this uses the free basic
version of MATLAB Online (monthly hour and session limits apply); the
example takes well under a minute.

On a local MATLAB:

    cd WBM-quantile
    main_rain2sm_12hr

The example runs one pixel (`pixel_id = 82`) of the bundled 100-pixel data
set and writes to `outputs/`:

- `f1_drydown_reg.png`: (a) dry-down extraction, (b) dry-down segments,
  (c) dry-down losses with LOWESS and quantile-regression loss functions
- `f2_sm_filled.png`: gap-filled time series for a random 1000-step window
- `data_output_pixel.xlsx`, three sheets:
  - `ts_gapfilled`: utc_time, gpm_mmd, smap, loss, smap_sims, qf
  - `loss_func`: dry-down order, initial SM, SM change, time step (day),
    observed loss, LOWESS loss, quantile loss
  - `paras`: p1, p2, original and extended porosity, Z, alpha and beta
    (quantile), Z and alpha (LOWESS)

`reference/` holds the outputs of the original run (same pixel) for
comparison. Set `pixel_id = []` to choose a random pixel.

Check (MATLAB R2025b, December 2026): with `fmincon` the example
reproduces the reference parameters, loss table and gap-filled series
exactly (maximum difference 0 for `smap_sims` and `loss`, 1.4e-17 for the
loss table; run time about 20 s). Only the flags differ: with the 7-day fix
below, 116 filled steps carry flag 1 instead of 27.

Without the Optimization Toolbox the calibration falls back to a bounded
`fminsearch`. For pixel 82 this gives Z = 300 mm, alpha = 3.0 and
beta = 0.0057 (reference 332 mm, 2.1 and 0.0102); over the gap steps the
filled SM differs from the reference by 0.0055 m3/m3 RMS (R = 0.999).

Quality flags (`qf`): -1 before the first SMAP observation; 0 filled;
1 filled more than 7 days after the last SMAP observation; 2 capped at
porosity; 3 capped at 0.02 m3/m3; 4 SMAP observation.

## Example data (`inputs/`)

MATLAB v7.3 files, 4384 time steps (12-hourly, 2015-04-01 00:00 to
2021-03-31 12:00 UTC) by 100 pixels of the SMAP 9 km grid:

| file | variable | content |
| --- | --- | --- |
| `e1_smap_sm_9km.mat` | `smap_sm` | SMAP L3 9 km soil moisture (m3/m3), NaN where missing (51 %) |
| `e1_gpm_pp_9km.mat` | `gpm_pp` | GPM precipitation (mm/day); `gpm_pp(t)` is the rate from t to t+1 |
| `e1_porosity_9km.mat` | `phi` | soil porosity (m3/m3), 1 x 100 |

## Files

| file | role |
| --- | --- |
| `main_rain2sm_12hr.m` | driver: settings, calibration, gap filling, plots, Excel output |
| `S2_smdd.m` | noise screening and dry-down extraction; LOWESS loss |
| `S3_optparms.m` | `fmincon` calibration of alpha, Z and beta |
| `S4_smfilgaps.m` | forward water balance, loss function, quality flags, metrics |
| `S5_quantreg.m` | quantile regression (A. Grinsted 2008, see its header) |
| `lowess_fit.m` | LOWESS smoother (Cleveland 1979), toolbox-free |
| `S6_drydown_plot.m` | Figure 1 |
| `S7_filledts_plot.m` | Figure 2 |

## Requirements

MATLAB (tested with R2025b). No toolbox is required:

- Optimization Toolbox (`fmincon`) is used when available and reproduces
  the reference results; otherwise `solver = 'auto'` switches to a bounded
  `fminsearch` (see the check above). Set `solver` in
  `main_rain2sm_12hr.m` to force either one.
- `matlab.codetools.requiredFilesAndProducts` also lists the Statistics and
  Machine Learning Toolbox, because `S5_quantreg.m` contains bootstrap
  code. That branch runs only when its second output is requested, which
  this code never does.

## Changes from the original example (August 2024)

- Input and output folders are relative to the script; the output workbook
  path no longer uses a Windows separator, and an old workbook is replaced.
- `pixel_id` selects the pixel (default 82, the pixel of the reference
  outputs); the figure window is seeded with `rng(0)`.
- If several initial beta values tie on R, the first is used (the original
  indexing returned several values).
- `S4_smfilgaps.m`: flag 1 is now applied to every SMAP gap longer than
  7 days, not only the first one, and the 7-day offset follows `deltaT`
  (it was fixed at 14 steps). This changes flags only, not simulated SM.
- Units comment of the loss corrected to (m3/m3)/day.
- Toolbox calls replaced so that the code runs on base MATLAB:
  `smooth(...,'lowess')` by `lowess_fit` (identical results for
  non-uniform x, checked on 200 random cases including ties), `knnsearch`
  by `min(abs(...))`, `nanmean` and `corr` by `mean(...,'omitnan')` and
  `corrcoef`, and `fillgaps` (Figure 1 guide line only) by `fillmissing`.
- `S4_smfilgaps.m` requests one output from `S5_quantreg`, which skips 200
  unused bootstrap refits per call; the coefficients are unchanged and the
  example runs about three times faster.
- `S3_optparms.m`: optional `solver` argument with the `fminsearch`
  fallback.

## Known limitations

- Segment A starts from the quantile loss at p1. If that value is negative
  (it is slightly negative for pixel 82), segment A gives a small negative
  loss, i.e. a gain, below p1.
- The calibration bounds allow beta = 0 or 1, which `S5_quantreg` rejects;
  `fmincon` stays inside the bounds in practice, but this is not enforced.
- Results depend on the porosity extension applied when p2 is within
  0.02 of phi (Koster et al. 2018 style), set in `main_rain2sm_12hr.m`.

## Citation

If you use this code, please cite:

    @article{Zhang2023WRR,
      author  = {Zhang, Runze and Kim, Seokhyeon and Kim, Hyunglok and
                 Fang, Bin and Sharma, Ashish and Lakshmi, Venkataraman},
      title   = {Temporal Gap-Filling of 12-Hourly {SMAP} Soil Moisture Over
                 the {CONUS} Using Water Balance Budgeting},
      journal = {Water Resources Research},
      year    = {2023},
      volume  = {59},
      number  = {12},
      pages   = {e2023WR034457},
      doi     = {10.1029/2023WR034457}
    }

## License

No license has been chosen for this code yet; contact the authors before
reuse beyond citation. `S5_quantreg.m` keeps its own notice (A. Grinsted,
2008).
