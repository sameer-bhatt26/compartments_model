# Experimental BET/PLA model comparison

Completed December 1, 2026. The fit uses 15 digitized experimental mean
release values from Marriott Figure 4(b), which reproduces the 14% BET/PLA
experiment from Alves Figure 11. These are approximate plotted measurements;
raw replicate data were not obtained. The source figures were cross-checked.

| Model / curve | RMSE (percentage points) |
|---|---:|
| Published curve, independently digitized | 3.233 |
| Our irreversible refit, N=100 | 3.349 |
| Our reversible refit, N=100 | 3.349 |

**The reversible extension does not improve the fit on these observations.**
Its optimum is the zero-unbinding boundary, k_off = 0 per hour.
This is a result conditional on the proposed fixed initial bound fraction;
it does not prove that the physical binding process is irreversible.

## Fitted parameters

| Parameter | Published value | Irreversible refit | Reversible refit |
|---|---:|---:|---:|
| D (micrometres squared/hour) | 0.00722 | 0.007225933 | 0.007225933 |
| v (micrometres/hour) | 0.000048 | 0.0001600083 | 0.0001600083 |
| k_off (1/hour) | 0 | 0 | 0 |
| Initially bound fraction | 0.1388, fitted by authors | 0.1388, fixed | 0.1388, fixed |

The equilibrium constraint is k_on = (0.1388 / 0.8612) * k_off.
Both refits use cylindrical geometry, radius 1.27 micrometres, radius standard
deviation 0.17 micrometres, 100 compartments, 1,000 deterministic normal
quantiles grouped into seven radius bins, and equal initial drug mass per fibre.
All recovered means are fitted with equal weight. Numerical uncertainty values
were unavailable, so no experimental error bars or confidence intervals are invented.
Units and optimization bounds are recorded in fit_summary.json.

## Interpretation and limitations

The largest residuals are at the first three resolved early markers: release
is overpredicted by approximately 6–7 percentage points. The model also
underpredicts the approximately two-day observation. Allowing unbinding does
not resolve those discrepancies while preserving the late plateau near 83%.

The published curve is slightly better on this extracted subset. Marriott
originally optimized the bound fraction as well as D and v, while both new
fits fix that fraction. Our conservative solver also corrects upstream
erosion/discretization issues. This is therefore not an exact reproduction
of the authors' regression. Evaluating their printed parameters in our solver
gives RMSE 3.359 percentage points;
that is distinct from digitizing the actual published fitted line.

Both horizontal and vertical coordinates are digitized without snapping to
an assumed schedule. Two heavily overlapping early markers were excluded,
not interpolated. The final reconstructed time is approximately 168.014 hours,
within image precision of seven days. The pixel coordinates and calibration
are preserved in measurements.csv and digitization.json.

The 20-compartment exploratory multistart/profile fit used nominal time labels
for initialization. Final estimates above come from two positive-rate starts
at N=100 on the unsnapped coordinates, with the exact irreversible solution
included as a candidate. All final attempts and convergence flags are saved.
This remains numerical local optimization, not certification of a global optimum.

At day 21, the selected irreversible and reversible curves predict respectively
87.86% and 87.86% release. These are unvalidated
extrapolations: the recovered experiment ends at day 7. There is no fitted
positive unbinding rate supporting a distinct reversible long-term forecast.

## Numerical verification

- Sparse and dense solver evaluations agreed to approximately 4e-14 percentage points
  in the comparison check.
- The outer-shell volume floor was increased to 1e-6 of its initial volume to
  resolve terminal stiffness at N=100. A tenfold floor change affected release
  by 8e-07 percentage points in an
  erosion-event check; mass-balance error was 2.8e-12 percentage points.
- Increasing radius bins from 7 to 15 changed predictions by at most
  0.027 percentage points.
- Increasing compartments from 100 to 200 at the fitted parameters changed
  predictions by at most 0.016 percentage points.
  RMSE at N=200 was 3.353 percentage points.
- No test files were added. Numerical check settings are saved separately.

## Files

- measurements.csv: digitized experimental means and extraction coordinates.
- fit_summary.json: final configuration, fitted parameters and optimizer attempts.
- residuals.csv: pointwise observed values, predictions and residuals.
- predictions.csv: release curves through day 21 (hours in the time column).
- experimental_comparison.png / .pdf: experimental fit and residual plots.
- data_provenance.md and digitization.json: source and extraction details.
- published_curve_digitized.csv: the published fitted line, never used as training observations.

## Sources

- Marriott et al. (2022), Figure 4(b) and experimental-comparison section:
  https://doi.org/10.1016/j.xphs.2022.07.008
- Alves et al. (2019), Figure 11, Tables 1–2 and release methods:
  https://doi.org/10.1016/j.eurpolymj.2019.05.001
