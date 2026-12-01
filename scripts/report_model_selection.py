"""Render the completed model-selection analysis without rerunning optimization."""
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from internal.release_screening import release

out=Path(sys.argv[1]);r=json.loads((out/'selection.json').read_text())
t,y=np.array(r['time']),np.array(r['observed'])
names={'fixed_fraction':'Fixed bound fraction','free_fraction':'Fitted bound fraction',
       'fraction_diffusion_only':'Fitted fraction; no erosion',
       'reversible':'Reversible binding','lag':'Fitted fraction + lag',
       'lag_reversible':'Lag + reversible binding','receiver':'Fitted fraction + transfer delay',
       'receiver_reversible':'Transfer delay + reversible binding'}
names['receiver_diffusion_only']='Transfer delay; no erosion'
chosen=r['recommended_model'];best=r['refined'][chosen];p=best['parameters']
rows=[]
for name,f in r['refined'].items():
    v=r['validation'][name]
    rows.append(dict(model=name,label=names[name],parameters=f['parameter_count'],
                     fit_rmse_N100=f['rmse'],cv_rmse_N60=v['pooled_rmse'],
                     late_forecast_rmse_N60=v['forecast']['rmse'],aicc_N100=f['aicc'],
                     all_validation_fits_converged=all(a['fit']['success'] for a in v['folds']) and v['forecast']['fit']['success'],
                     **f['parameters']))
table=pd.DataFrame(rows).sort_values('cv_rmse_N60')
table.to_csv(out/'model_comparison.csv',index=False)
grid=np.unique(np.r_[np.linspace(0,6,121),np.linspace(6,168,163),np.linspace(168,504,169)])
curves=pd.DataFrame({'time_hours':grid})
observations=pd.DataFrame({'time_hours':t,'release_percent':y})
for name,f in r['refined'].items():
    curves[name]=release(grid,**f['parameters'],N=100)
    observations[name]=f['prediction']
curves.to_csv(out/'fitted_curves.csv',index=False)
observations.to_csv(out/'observations_and_predictions.csv',index=False)

fig,axes=plt.subplots(1,2,figsize=(12,4.8),constrained_layout=True)
selected=list(dict.fromkeys(['fixed_fraction','free_fraction',chosen]))
colors=['#526171','#c28726','#00947c']
for ax in axes:
    ax.scatter(t,y,c='black',s=25,zorder=5,label='Digitized Alves experimental points')
    for name,color in zip(selected,colors):
        ax.plot(grid,curves[name],color=color,lw=2,label=names[name])
    ax.set(xlabel='Time (hours)',ylabel='Measured cumulative release (%)');ax.grid(alpha=.2)
axes[0].set(xlim=(0,170),ylim=(0,100),title='Seven-day fit')
axes[1].set(xlim=(0,6),ylim=(0,38),title='Early-time behaviour')
axes[0].legend(fontsize=8,loc='lower right')
fig.suptitle('Comparing initial binding and transfer-delay hypotheses',fontsize=13)
fig.savefig(out/'best_model_comparison.png',dpi=180);fig.savefig(out/'best_model_comparison.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(10,5.5),constrained_layout=True)
ii=np.arange(len(table));ax.barh(ii-.18,table.cv_rmse_N60,height=.35,label='Three-fold withheld time points',color='#00947c')
ax.barh(ii+.18,table.late_forecast_rmse_N60,height=.35,label='Days 5–7 forecast from earlier data',color='#526171')
ax.set_yticks(ii,table.label);ax.invert_yaxis();ax.set(xlabel='RMSE (percentage points)',title='Internal validation on the same experimental mean curve')
ax.legend(fontsize=8);ax.grid(axis='x',alpha=.2);fig.savefig(out/'validation_comparison.png',dpi=180);plt.close(fig)

profile=json.loads((out/'receiver_binding_profile.json').read_text())
fig,ax=plt.subplots(figsize=(8,4.8),constrained_layout=True)
ax.scatter(t/24,y,c='black',s=25,label='Digitized observations')
for rate,color in [(0.,'#00947c'),(.001,'#d86124'),(.01,'#8b8b8b')]:
    a=next(f for f in profile if f['fixed_koff']==rate)
    ax.plot(grid/24,release(grid,**a['parameters'],N=100),color=color,
            label=f"k_off={rate:g}/h; fit RMSE={a['rmse']:.2f}")
ax.axvline(7,color='black',ls=':',lw=1);ax.set(xlim=(0,21),ylim=(0,100),xlabel='Time (days)',ylabel='Measured release (%)',title='Slow unbinding remains uncertain beyond the measured week')
ax.legend(fontsize=8,loc='lower right');ax.grid(alpha=.2);fig.savefig(out/'binding_extrapolation_sensitivity.png',dpi=180);plt.close(fig)

base=r['refined']['fixed_fraction'];relative=100*(1-best['rmse']/base['rmse'])
text=f'''# Model selection on the BET/PLA experiment

![Full-window and early-time model comparison](best_model_comparison.png)

## Recommendation

Recommended among the tested candidates: **{names[chosen]}**.
Its full-data RMSE at N=100 is **{best['rmse']:.3f} percentage points**, compared
with **{base['rmse']:.3f}** for the fixed-13.88% baseline on the SAME extraction
({relative:.1f}% reduction). The lowest pooled withheld-point error belongs to
{names[r['lowest_cv_model']]}. Within 0.2 percentage points of the lowest error,
the predeclared rule prefers fewer parameters; this tolerance is approximately
two vertical pixels of the source image, not a statistical significance threshold.

Selected parameters: bound fraction **{100*p['fraction']:.2f}%**,
D={p['D']:.6g} micrometres squared/hour, v={p['v']:.6g} micrometres/hour,
k_off={p['koff']:.6g}/hour, hard lag={p['lag']:.4g} hours, and transfer time
constant tau={p['tau']:.4g} hours ({60*p['tau']:.1f} minutes).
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
'''
for row in table.itertuples():text+=f'| {row.label} | {row.parameters} | {row.fit_rmse_N100:.3f} | {row.cv_rmse_N60:.3f} | {row.late_forecast_rmse_N60:.3f} |\n'
text+='''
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
'''
for a in profile:text+=f"| {a['fixed_koff']:g} | {a['rmse']:.3f} | {a['day21_release']:.2f} |\n"
text+='''
Day-21 predictions are unvalidated extrapolations. These fits cannot establish
irreversible binding or rule out slow reversible binding. Longer release data,
raw early-time measurements and an independent membrane/transfer control would
help distinguish the mechanisms.

'''
checks=json.loads((out/'selected_model_checks.json').read_text())
text+=f'''## Final numerical and validation checks

Refitting the selected model's withheld folds at N=100 gave pooled RMSE
{checks['pooled_cv_rmse_N100']:.3f} percentage points and late-forecast RMSE
{checks['forecast']['rmse']:.3f}. Increasing the full-data solution from N=100
to N=200 at the same parameters changed predictions by at most
{checks['n100_n200_max_difference_pp']:.4f} percentage points.

## Extraction sensitivity

The selected delay model and the two binding-only alternatives were refitted
to the Marriott reproduction and to +/-2-pixel shifts of the primary early
times. These deterministic perturbations are not confidence intervals.

| Scenario / model | RMSE | Initially bound (%) | Transfer time (hours) | k_off (1/hour) |
|---|---:|---:|---:|---:|
'''
for key,f in r['sensitivity'].items():
    pp=f['parameters']
    text+=f"| {key} | {f['rmse']:.3f} | {100*pp['fraction']:.2f} | {pp['tau']:.3f} | {pp['koff']:.3g} |\n"
text+='''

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
'''
(out/'model_selection_report.md').write_text(text,encoding='utf-8')
print(table[['label','fit_rmse_N100','cv_rmse_N60','late_forecast_rmse_N60']].to_string(index=False))
print('Recommended:',names[chosen])
