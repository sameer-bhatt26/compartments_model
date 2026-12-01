# Model selection on the BET/PLA experiment

Repository records: `model_selection.json` contains the analysis results
(saved as `selection.json` by the runner); `screening_solver_validation.json`
contains the numerical checks (saved as `solver_validation.json` by the analysis).

![Full-window and early-time model comparison](best_model_comparison.png)

## Recommendation

Recommended among the tested candidates: **Transfer delay; no erosion**.
Its full-data RMSE at N=100 is **1.210 percentage points**, compared
with **2.368** for the fixed-13.88% baseline on the SAME extraction
(48.9% reduction). The lowest pooled withheld-point error belongs to
Transfer delay; no erosion. Within 0.2 percentage points of the lowest error,
the predeclared rule prefers fewer parameters; this tolerance is approximately
two vertical pixels of the source image, not a statistical significance threshold.

Selected parameters: bound fraction **15.53%**,
D=0.00966252 micrometres squared/hour, v=0 micrometres/hour,
k_off=0/hour, hard lag=0 hours, and transfer time
constant tau=0.5549 hours (33.3 minutes).
Very small fitted rates should be read as a zero boundary, not a precise
measurement of an extremely slow process.

**This is a conditional numerical recommendation, not proof of a transfer
delay.** Moving the early observations left by two source-image pixels nearly
removes the delay model's advantage. The exact early timestamps are therefore
a priority before making a mechanistic claim or treating the fitted delay as
a measured physical constant. The extraction sensitivity table below makes
that limitation explicit.

Both pools start uniformly distributed in cylindrical fibres. Radius mean is
1.27 micrometres and standard deviation 0.17 micrometres; 1,000 deterministic
normal quantiles are represented by seven radius bins with equal initial drug
mass per fibre. The observation is percentage release, so initial mass is
normalized. Radius weighting and equilibrium assumptions are retained from
the existing comparison rather than independently measured here.

## Comparison

| Candidate | Fitted parameters | Full-data RMSE (N=100) | Withheld RMSE (N=60) | Days 5–7 forecast RMSE (N=60) |
|---|---:|---:|---:|---:|
| Transfer delay; no erosion | 3 | 1.210 | 1.483 | 1.177 |
| Transfer delay + reversible binding | 5 | 1.210 | 1.483 | 3.313 |
| Fitted fraction + transfer delay | 4 | 1.210 | 1.483 | 1.177 |
| Fitted fraction + lag | 4 | 1.602 | 1.805 | 1.055 |
| Lag + reversible binding | 5 | 1.602 | 1.808 | 3.623 |
| Fitted fraction; no erosion | 2 | 2.362 | 2.413 | 3.987 |
| Fixed bound fraction | 2 | 2.368 | 2.417 | 4.321 |
| Fitted bound fraction | 3 | 2.348 | 2.425 | 3.862 |
| Reversible binding | 4 | 2.348 | 2.426 | 3.865 |

## What the extra compartment means

Let Q be cumulative release from the polymer and M be cumulative drug that
reaches the measured receptor compartment. The candidate model adds

    dM/dt = (Q - M) / tau,    M(0) = 0.

Q-M is drug in transit; tau is its mean transfer time. This is a serial,
first-order approximation to a measurement/transport delay. It does not
identify the actual cause, model a membrane spatially, or add drug mass.
The original experiment used a Franz cell with a cellulose-acetate membrane;
that motivates investigating transport delay, but does not establish its
cause or independently measure tau. The hard-lag candidate instead shifts
the entire polymer-release clock by a fitted onset time.

Both irreversible and reversible candidates fit the initial bound fraction.
Reversible candidates retain k_on = f/(1-f) * k_off. The additional receiver
compartment does not change that binding relation.

## Data provenance and validation limits

The new primary extraction contains 15 resolved blue marker locations from
Alves Figure 11 (14% BET, left panel), including approximate centres of crowded
early markers. It is an independent extraction of the same experiment, not
new experimental data. Two overlapping marker pairs are not independently
resolved; no extra observations were interpolated. Source coordinates and
axis calibration are in primary_figure11_digitized.csv and primary_digitization.json.
The source image is 2953 by 1160 pixels; two horizontal pixels correspond to
about 0.31 hours and two vertical pixels to about 0.20 percentage points.

Earlier reported RMSE 3.35 used the Marriott reproduction's digitized
coordinates. It must not be used as the baseline when quoting an improvement
on this different extraction. Source-dependent early timing is a meaningful
uncertainty, so the alternative extraction and shifted early times are also
refitted. This does not restore unavailable raw replicates.

Three-fold validation withholds every third ordered observation, fits to the
other ten, and pools prediction errors over all fifteen held-out points.
The separate chronological forecast fits the first twelve observations through
about day 4 and predicts the final three around days 5–7. Folds use generic
initial guesses rather than full-data fitted values. These checks assess
interpolation and a short forecast within one cumulative mean curve, not
generalization to independent specimens. Model selection reuses these checks;
there is no untouched external validation set. Cumulative observations can
have correlated errors. AICc is therefore reported descriptively, not as a
formal hypothesis test.

Screening and validation use N=60. All full-data candidates are refined
at N=100. A separate final-check file records N=200 convergence and the selected
model's N=100 held-out refits. All parameters and optimization bounds are saved
in selection.json. A converged optimizer is not proof of a unique global solution.
See convergence flags before interpreting any individual fold or parameter.

## Binding sensitivity and extrapolation

The receiver model is also refitted at fixed positive k_off values, allowing
D, erosion, bound fraction and tau to adjust. This profile is descriptive,
not a confidence interval. Small positive rates may fit almost as well as zero
and still lead to meaningfully different long-term predictions:

| Fixed k_off (1/hour) | Reoptimized RMSE | Predicted release at day 21 (%) |
|---|---:|---:|
| 0 | 1.210 | 84.47 |
| 1e-05 | 1.211 | 84.53 |
| 0.0001 | 1.214 | 85.02 |
| 0.001 | 1.260 | 89.15 |
| 0.01 | 2.716 | 99.58 |

Day-21 predictions are unvalidated extrapolations. These fits cannot establish
irreversible binding or rule out slow reversible binding. Longer release data,
raw early-time measurements and an independent membrane/transfer control would
help distinguish the mechanisms.

## Final numerical and validation checks

Refitting the selected model's withheld folds at N=100 gave pooled RMSE
1.481 percentage points and late-forecast RMSE
1.177. Increasing the full-data solution from N=100
to N=200 at the same parameters changed predictions by at most
0.0158 percentage points.

## Extraction sensitivity

The selected delay model and the two binding-only alternatives were refitted
to the Marriott reproduction and to +/-2-pixel shifts of the primary early
times. These deterministic perturbations are not confidence intervals.

| Scenario / model | RMSE | Initially bound (%) | Transfer time (hours) | k_off (1/hour) |
|---|---:|---:|---:|---:|
| Marriott_reproduction/free_fraction | 3.290 | 18.40 | 0.000 | 0 |
| Marriott_reproduction/reversible | 3.290 | 18.40 | 0.000 | 7.33e-17 |
| Marriott_reproduction/receiver_diffusion_only | 1.463 | 15.79 | 0.907 | 0 |
| early_times_minus_2px/free_fraction | 1.594 | 14.98 | 0.000 | 0 |
| early_times_minus_2px/reversible | 1.594 | 14.98 | 0.000 | 1.09e-13 |
| early_times_minus_2px/receiver_diffusion_only | 1.568 | 15.52 | 0.272 | 0 |
| early_times_plus_2px/free_fraction | 3.121 | 18.22 | 0.000 | 0 |
| early_times_plus_2px/reversible | 3.121 | 18.22 | 0.000 | 6.8e-19 |
| early_times_plus_2px/receiver_diffusion_only | 1.211 | 15.59 | 0.870 | 0 |


## Reproduction

From the repository root (Numba is optional but makes repeated fitting faster):

```sh
python scripts/prepare_primary_alves_data.py
python scripts/select_release_model.py --out results/model_selection --phase screen
python scripts/select_release_model.py --out results/model_selection --phase validate
python scripts/select_release_model.py --out results/model_selection --phase refine
python scripts/select_release_model.py --out results/model_selection --phase sensitivity
python scripts/profile_receiver_binding.py results/model_selection
python scripts/check_selected_model.py results/model_selection
python scripts/report_model_selection.py results/model_selection
```

No test files were added. The banded LSODA release solver was compared against
the existing BDF mass-balance solver for both irreversible and reversible cases;
the added receiver balance was checked against independent numerical convolution.
Numerical differences and check settings are in solver_validation.json.

## Sources

- Alves et al. (2019), Figure 11 and Section 2.7:
  https://doi.org/10.1016/j.eurpolymj.2019.05.001
- Marriott et al. (2022), Figure 4(b) and experimental comparison:
  https://doi.org/10.1016/j.xphs.2022.07.008
