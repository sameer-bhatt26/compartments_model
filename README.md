# Compartments Model

This is the implementation of compartments drug release model, which 
takes into account the processes of drug diffusion and material surface erosion.
The model makes it possible to fit experimental data on the drug release and determine the drug diffusion coefficient and polymer erosion rate.

To run the calculations you should to:  
1. install python version > 3.0 (_for example, by official site https://www.python.org/downloads/_)
2. in the project folder install libraries with command on the command line:  
   `pip3 install -r requirements.txt`   
3. in the project folder run script with command  
   `python3 ./internal/model.py`  
   

Some help and instructions on how to use the model can be found on the `Manual` tab.  

Test experimental data are in the folder `./testfiles`.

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
No nonzero rate has been estimated from experimental data yet.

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
relative shell-volume floor of 1e-10 prevents division by zero at disappearance;
any remaining shell inventory is transferred to released mass at that event.
The stiff ODE solver uses normalized loading, so small physical mass units do
not change its absolute accuracy. Initial loading is defined at time zero;
a later plot start time displays the already-evolved system.

The existing GUI fitter estimates **D and v with k_off held fixed**. Fitting
k_off or computing its profile likelihood is a later step. Release/flux fits
interpolate model values at observation times. Size distributions use a fixed
normal-quantile population so repeated evaluations are deterministic; invalid
nonpositive radii are rejected. Their final spatial plot is explicitly the
mean-radius object's profile; aggregate mass histories include every object.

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
