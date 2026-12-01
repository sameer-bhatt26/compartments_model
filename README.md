# Compartments Model

This is the implementation of compartments drug release model, which 
takes into account the processes of drug diffusion and material surface erosion.
The model makes it possible to fit experimental data on the drug release and determine the drug diffusion coefficient and polymer erosion rate.

## Run the completed workflow

Use Python 3.10 or newer and a fresh environment (do not reuse the upstream
repository's bundled `venv` directory):

```sh
python -m venv .venv
# Windows PowerShell:
.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python internal/model.py
```

Tkinter is supplied with standard Windows Python; Linux distributions may
require their `python3-tk` package. The command-line workflow does not need Tk.

### GUI

1. Select geometry and input/output units, then enter the physical parameters.
2. Enter total loading and initially bound percentage (13.88% is the project
   assumption). Enter `k_off`, or an initial guess for it, in inverse input-time units.
3. To fit data, open a **headerless numeric XLSX**, select its time column and
   exactly one release/flux column. Measurements must already use the selected
   **output units**, including time. Optional uncertainty values must be positive
   standard deviations in the same units as the measurements.
4. For cumulative percentages, check **Release data are percent of total loading**.
   Leave it unchecked for absolute released mass. Flux inputs always use output units.
5. **Fit k_off and compare with irreversible** jointly fits D, v and k_off and
   separately refits D/v with k_off exactly zero. Disable it to fit D/v at the
   entered fixed rate. **Profile k_off** additionally refits D/v at seven rates.
6. For the proposed study, import only the observations through day 7 and set
   the plot endpoint to day 21. The GUI fits every imported observation; the CLI
   below offers an explicit cutoff and keeps later measurements held out.
7. Calculate, view the model and difference plots, then save. Excel includes
   free/bound/released mass, fitted parameters, residuals, the rate profile and
   both prediction curves. The comparison sheet uses released **mass**, even
   when the fitting observations are percentages.

Fitting runs synchronously and can take several minutes, particularly with
size distributions or profiles. The terminal prints progress for each fit.
The GUI reports estimates and RMSE rather than unreliable symmetric standard
errors for a potentially unidentifiable rate at a parameter-space boundary.

### Reproducible command-line comparison

The input CSV or XLSX has named `time`, `release`, and optional `sigma` columns.
Do not normalize release to its seven-day endpoint: percentage must refer to
the same total initial loading used in the model. Replicate times are retained.

Copy `examples/model_config.example.json` and replace the **placeholder**
geometry, loading, units and initial guesses with your system's values.
The three guesses are `[D, v, k_off]`. Length, time and mass must be consistent
throughout the config and observations; the CLI does not convert units.

```sh
python compare_models.py --data measurements.csv --config my_model.json --release-unit percent --fit-through 7 --predict-through 21 --out results/betamethasone
```

Outputs:

- `comparison.png` and `comparison.pdf`: fit window, extrapolation, difference
  and rate-profile panels.
- `fit_summary.json`: input configuration and source path, fitted parameters,
  objectives, convergence, bounds, local Jacobian diagnostics and all starts.
- `predictions.csv`: both predictions, their difference and each converged
  fixed-rate profile's prediction curve.
- `observations_and_residuals.csv`: all measurements, an explicit fit/held-out
  flag, predictions and residuals.
- `rate_profile.csv` and `model_config.json`: reproducible profile results and
  the configuration used.

Optional `count`, `size_sd`, and `size_bins` configure the deterministic radius
population. Slabs represent one slab. The default fit bounds are nonnegative,
with upper limits `[1000 R0^2/T, 100 R0/T, 1000/T]`, where T is the latest fitted
observation time. Set `upper_bounds: [D_max, v_max, k_off_max]` in the JSON to
use scientific bounds appropriate to your system. Guesses must lie inside them.
`--profile-min`, `--profile-max`, `--profile-points` and `--max-nfev` control the
rate grid and optimization budget. The profile grid must lie inside the bounds.
A bound-limited optimum is flagged and should be investigated, not interpreted
as a uniquely measured rate.

### Published BET/PLA experimental data

The `data/alves2019` directory now contains 15 digitized experimental means
from Marriott Figure 4(b), cross-checked against Alves Figure 11, with the
physical radius distribution, source citations and extraction coordinates.
See [data provenance and reproduction instructions](data/alves2019/README.md).
These are approximate plotted values; raw replicates were not obtained.

### Comparing binding and early-time delay hypotheses

The model-selection analysis uses an independent digitization of the original
Alves Figure 11 and retains the earlier Marriott extraction for sensitivity
analysis. It compares a fitted initial bound fraction, reversible binding,
a hard lag, and a serial first-order transfer delay into the measured receptor.
Diffusion-only variants check whether fitting erosion is necessary.

Run `scripts/select_release_model.py` in its `screen`, `validate`, `refine`,
and `sensitivity` phases, then `scripts/profile_receiver_binding.py` and
`scripts/report_model_selection.py`; see `data/alves2019/MODEL_SELECTION.md`
for the completed comparison. The fast screening solver implements the same
cylindrical mass balances with a banded stiff solver. Installing optional
`numba` accelerates repeated fits; it is not required for correctness.
The transfer delay is a candidate measurement/transport model and does not
establish a particular membrane mechanism.

### Synthetic demonstration

```sh
python compare_models.py --demo --profile-points 5 --out results/synthetic-demo
```

This generates synthetic observations, fits them, and produces the full report.
Every figure is labeled **synthetic**, and the summary records that fact.
The demo uses a coarse six-shell model for speed; check spatial convergence
for scientific fits. No paper-derived binding rate is claimed.

The upstream `testfiles/testfile.xlsx` has eight unlabeled observations through
time 36, without documented units or provenance. It is **not verified as the
seven-day betamethasone dataset**. Use the separately documented `data/alves2019` dataset for the
BET/PLA comparison.

## Interpreting model comparison

Both models use the same corrected transport/erosion solver. The irreversible
fit is an explicit candidate in the reversible model, and several positive-rate
starts are tried. The optimization remains local; convergence is not proof of a
global optimum. Failed fits and bound flags are retained in the report.

With sigma, the objective is the sum of squared standardized residuals;
otherwise it is ordinary SSE. Profiles refit D/v while holding k_off fixed.
The pale extrapolation curves include **all converged profile rates**, including
poor fits: they are sensitivity curves, not an uncertainty envelope. Neither
these curves nor the profile are confidence intervals or a significance test.
A lower error alone does not establish reversible binding. Boundary behavior,
parameter tradeoffs, experimental uncertainty and independent validation still
matter. Check compartment/solver convergence and inspect the profile and
residuals before interpreting an estimated rate or a prediction beyond day 7.

## Initial drug amounts (PLA/betamethasone project)

The loading input is now **total initial drug per particle/fibre**, including
both free and bound drug. The second input is **initially bound drug as a
percentage of that total**, defaulting to 13.88% for this project's assumption.
This is editable and is not a universal binding fraction for other systems.

For total loading of 120 in the selected mass unit:

- Initial free drug: 103.344 (86.12%); this initializes the diffusion equations.
- Initial bound drug: 16.656 (13.88%); it can unbind or be released through surface erosion.
- Their sum is 120, not 136.656.

Mass units are converted before splitting the total. Concentrations are uniform
initially; the amount in a shell equals its concentration times its volume.
The same allocation is used for slabs, cylinders, spheres, and size-distribution
calculations. Total loading must be positive and finite, and bound percentage
must be between 0 and 100. Set the percentage to 0 for all-free loading.

**Migration from upstream:** upstream initialized its diffusing pool from the
`mass` input and added `mass_bound` separately. To preserve those numerical
initial amounts, enter `old_mass + old_mass_bound` as the new total and
`100 * old_mass_bound / (old_mass + old_mass_bound)` as the bound percentage.
The former bound-mass input is now a percentage, not a mass.

## Reversible binding kinetics

The interface now accepts `k_off` in inverse **input time units**. For example,
if the input time unit is days, enter a rate in day^-1. The rate is converted
when a different output time unit is selected. The default is zero, preserving
the irreversible-binding limit; enter a positive value to enable exchange.
The interface can estimate the rate from supplied observations, or hold it fixed.
No nonzero rate has been estimated from verified betamethasone data in this repository.

Each shell has free and bound drug. Only free drug diffuses between shells:

```text
dF_i/dt | binding = -k_on * F_i + k_off * B_i
dB_i/dt | binding =  k_on * F_i - k_off * B_i
k_on = [f_bound / (1 - f_bound)] * k_off
```

Both rates are effective first-order rates. At 13.88% initially bound,
`k_on = 0.16117046 * k_off`. The initial concentrations are at binding
equilibrium. The model assumes unsaturated binding; it does not include an
explicit finite population of binding sites. A 100% bound initial state is
allowed when `k_off = 0`, but is incompatible with positive `k_off` and this
finite-rate equilibrium constraint.

The new `internal/reversible_binding.py` solver tracks **mass fractions**
internally, with equal-and-opposite transfers between shells. At the surface,
both free and bound drug leave with erosion, while only free drug contributes
to diffusive release. Shell disappearance transfers any residual drug to the
released pool exactly once. The free/bound/released histories conserve total
loading, including during erosion. Slabs, cylinders and spheres share this
balance; cylinders erode radially with fixed height.

This also corrects upstream cylindrical interface-radius inconsistencies and
integrates up to exact shell erosion times instead of skipping time intervals
between output samples. Consequently, zero `k_off` recovers the irreversible
**physical model**, but is not a promise of bit-for-bit agreement with the
upstream eroding solver. No-erosion concentrations agree with the previous
implementation within numerical tolerance. Release starts at zero at time
zero and is integrated as a state rather than a rectangular flux sum.

The existing tolerance input still caps surface permeability. A separate
relative shell-volume floor of 1e-6 prevents division by zero and unresolved
terminal stiffness at disappearance;
any remaining shell inventory is transferred to released mass at that event.
The stiff ODE solver uses normalized loading, so small physical mass units do
not change its absolute accuracy. Initial loading is defined at time zero;
a later plot start time displays the already-evolved system.

Fitting samples the solver directly at observation times. Size distributions
use a fixed normal-quantile population so repeated evaluations are deterministic;
invalid nonpositive radii are rejected. Their final spatial plot is explicitly
the mean-radius object's profile; aggregate mass histories include every object.

Plots show free and bound final concentrations. Excel export includes a
`Drug mass balance` sheet with free remaining, bound remaining, released drug,
and the binding rates. For a slab the model represents one slab; cylinder and
sphere totals are multiplied by the entered object count.

A headless example, run from the repository root:

```python
import numpy as np
from internal.reversible_binding import simulate_release

result = simulate_release(
    np.linspace(0, 21, 211),
    geometry="cylinder", radius=1.0, height=10.0, compartments=20,
    diffusion=0.03, erosion=0.01, total_mass=120,
    bound_fraction=0.1388, k_off=0.05,
)
# Illustrative parameters only: lengths in one consistent unit, time in days.
released = result["released_mass"]
remaining = result["free_mass"].sum(axis=1) + result["bound_mass"].sum(axis=1)
```
