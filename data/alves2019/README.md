# Betamethasone experimental release data

These are **digitized experimental means**, not synthetic observations and not
the authors' raw numerical measurements or six individual replicate curves.

## Sources

- Experiment: Alves et al., *Controlled delivery of dexamethasone and
  betamethasone from PLA electrospun fibers: A comparative study*, European
  Polymer Journal 117 (2019), 1–9.
  https://doi.org/10.1016/j.eurpolymj.2019.05.001
  Figure 11, left panel, blue 14% BET series.
- Digitization source: Marriott et al., *Using Compartments to Model Drug
  Delivery from Biodegradable Polymers*, J Pharm Sci 111 (2022), 3096–3107.
  https://doi.org/10.1016/j.xphs.2022.07.008
  Figure 4(b), **black hollow experimental markers**, not the blue fitted line.
- Image: https://ars.els-cdn.com/content/image/1-s2.0-S0022354922003008-gr4_lrg.jpg
  Original size: 2667 by 3171 pixels. Retrieved December 1, 2026.
  The source image is not redistributed in this repository.

## Digitization

`betamethasone_14pct_digitized.csv` contains 15 distinguishable marker centres.
`pixel_x` and `pixel_y` retain the extraction coordinates; `time` is the calibrated horizontal coordinate.
Calibration uses all eight horizontal ticks and five vertical ticks, fitted
with linear least squares. Pixel values are top-left origin.

Both axes are digitized directly, without snapping the times to a presumed
sampling schedule. `nominal_time_reference` is an approximate schedule reference
only and is not used for fitting. The source methods specify half-hour early
sampling but describe a subsequent 34-hour interval, whereas plotted late markers
are approximately 24 hours apart. The reconstructed times are kept rather than
silently resolving that inconsistency. The final point is 168.014 hours from
pixel calibration, so a cutoff of 168.1 hours includes all seven-day data.

The approximately 1.5-hour and 4-hour markers are heavily overlapped by adjacent
markers. They are excluded, not filled in from a model or neighbouring values.
No artificial time-zero observation or extra points from connecting lines are
added. Several early error bars are visible, but full numerical uncertainties
and their meaning are not recovered; fitting is therefore unweighted.

One vertical pixel corresponds to about 0.074 percentage points; one horizontal
pixel corresponds to about 0.079 hours. These are image scales, **not** estimates
of experimental uncertainty. Sub-pixel numerical output does not imply that
the experimental values are known to that precision.

Recreate the CSV and initial configuration from the reviewed coordinates:

```sh
python scripts/prepare_alves_data.py
```

## Physical and modelling assumptions

The selected sample is electrospun PLA loaded with 14% betamethasone
17-valerate. Alves Table 1 gives diameter 2.54 +/- 0.34 micrometres; Marriott
uses radius 1.27 micrometres and radius standard deviation 0.17 micrometres.
Alves Table 2 reports about 0.32 mg drug in this membrane sample. We normalize
drug mass because the measured response is percentage release and the model
is linear in initial mass.

Alves used PBS at pH 7.4 with 5% sodium lauryl sulfate, 37 degrees C, and six
specimens per membrane formulation. These measurements end at 168 hours;
any model curve beyond that is an unvalidated extrapolation.

Marriott's fitted values are D=0.00722 micrometres squared/hour,
v=0.000048 micrometres/hour, and 13.88% initially bound, using N=100.
The proposed comparison fixes the bound fraction at 0.1388 in **both** models,
and imposes k_on = 0.1388 / 0.8612 * k_off. The authors originally optimized
the bound fraction; our fixed-fraction refit is not an exact re-run of their
original regression. Both new fits use our conservative shared solver.

Radii use deterministic normal quantiles, histogram bins, and equal initial
drug mass per fibre, matching the current implementation. The exact original
random sample and bin settings are unavailable. The configuration records
all settings and parameter bounds used for the new fit.

Example fit (time unit is **hours**):

```sh
python compare_models.py --data data/alves2019/betamethasone_14pct_digitized.csv --config data/alves2019/model_config.json --fit-through 168.1 --predict-through 504 --profile-points 5 --profile-min 0.00001 --profile-max 0.1 --out results/alves2019
```

The loss profile is descriptive, not a confidence interval or evidence of
mechanism identification. Reversible binding includes k_off=0 as an exact
nested candidate. A better training fit alone cannot establish reversibility.

For the final 100-compartment refinement, use:

```sh
python scripts/refine_alves_fit.py results/alves2019
```

This uses the first fit to initialize the optimization, then reloads the
unsnapped digitized observations and refits both models with N=100. It saves
`refinement_n100.json`, `predictions_n100.csv`, `residuals_n100.csv`, and
`experimental_comparison.png`. Two positive-rate starting points and the
exact zero-rate candidate are compared. The published fitted curve appears
only if a separately digitized `published_curve_digitized.csv` is available
in the output directory; it is never used as experimental training data.

## Completed fit

See [FIT_RESULTS.md](FIT_RESULTS.md) and `fit_n100.json` for the completed
100-compartment comparison, parameter values, convergence records and limitations.

## Direct-source extraction and model selection

A subsequent analysis digitizes the original Alves Figure 11 independently;
`primary_figure11_digitized.csv` and `primary_digitization.json` retain its
coordinates and calibration. The early points are crowded and some marker
pairs overlap. The new extraction is not additional independent data or raw
replicates. Its fit errors must be compared against models fitted to that same
extraction, rather than directly against the previous 3.35 RMSE.

See [MODEL_SELECTION.md](MODEL_SELECTION.md) for comparisons of fitted initial
binding, reversible kinetics, an onset lag, and a transfer compartment, with
withheld time points, chronological forecasting and extraction sensitivity.
The original and new extractions are retained separately.
