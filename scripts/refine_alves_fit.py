"""Refine a completed comparison at the paper's N=100, saving checkpoints.

Usage: python scripts/refine_alves_fit.py path/to/comparison_output
The input directory must contain fit_summary.json from compare_models.py.
"""
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compare_models import predictor
from internal.fitting import fit_parameters

out = Path(sys.argv[1])
seed = json.loads((out/'fit_summary.json').read_text(encoding='utf-8'))
config = json.loads(json.dumps(seed['config']))
config['model']['compartments'] = 100
data = pd.read_csv(Path(__file__).resolve().parents[1]/'data/alves2019/betamethasone_14pct_digitized.csv')
time = data.time.to_numpy()
observed = data.release.to_numpy()
predict = predictor(config, 'percent')
options = dict(radius=config['model']['radius'],upper=config['upper_bounds'],max_nfev=100)
initial = seed['irreversible']
base = fit_parameters(predict,time,observed,[initial['D'],initial['v'],0],fixed_off=0,**options)
result = dict(config=config,time=time.tolist(),observed=observed.tolist(),irreversible=base,attempts=[],note='N=20 nominal-time multistart/profile used for initialization, followed by N=100 refinement on unsnapped digitized times. Bound fraction fixed at 13.88%.')
def save():
    (out/'refinement_n100.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
save()
print('N100 irreversible:',{k:base[k] for k in ['D','v','rmse','success']},flush=True)
if not base['success']:
    raise RuntimeError('N100 irreversible fit did not converge')
candidates = [dict(base,k_off=0.,parameter_count=3,message='Nested zero-rate candidate')]
for rate in [.001,.01]:
    print('N100 reversible start:',rate,flush=True)
    fit = fit_parameters(predict,time,observed,[base['D'],base['v'],rate],**options)
    result['attempts'].append(fit)
    if fit['success']:
        candidates.append(fit)
    save()
    print({k:fit[k] for k in ['D','v','k_off','rmse','success']},flush=True)
best = min(candidates,key=lambda f:f['sse'])
# Numerically indistinguishable positive-rate results are reported as the
# exact nested solution rather than assigned spurious significant digits.
if base['sse'] - best['sse'] < 1e-6:
    best = candidates[0]
result['reversible'] = best
pub = config['published_parameters']
published = predict(time,pub['D'],pub['v'],0)
result['published_parameters_recomputed_rmse'] = float(np.sqrt(np.mean((published-observed)**2)))
result['n20_n100_prediction_max_difference'] = float(np.max(np.abs(
    predictor(seed['config'],'percent')(time,base['D'],base['v'],0)-np.asarray(base['prediction']))))
save()
grid = np.unique(np.r_[np.linspace(0,168,337),np.linspace(168,504,169)])
curves = pd.DataFrame({'time_hours':grid,'published_parameters_recomputed':predict(grid,pub['D'],pub['v'],0)})
residuals = pd.DataFrame({'time_hours':time,'observed_percent':observed})
for label,fit in [('irreversible',base),('reversible',best)]:
    curves[label] = predict(grid,fit['D'],fit['v'],fit['k_off'])
    residuals[label] = predict(time,fit['D'],fit['v'],fit['k_off'])
    residuals[label+'_residual'] = residuals[label]-observed
curves.to_csv(out/'predictions_n100.csv',index=False)
residuals.to_csv(out/'residuals_n100.csv',index=False)
fig,axes = plt.subplots(1,2,figsize=(12,4.7),constrained_layout=True)
ax = axes[0]
ax.scatter(time/24,observed,c='black',s=28,zorder=5,label='Digitized experimental means (15 points)')
source_curve = out/'published_curve_digitized.csv'
if source_curve.exists():
    pc = pd.read_csv(source_curve)
    ax.plot(pc.time/24,pc.release,'--',color='#2761a4',label='Published fit (digitized curve)')
    result['published_digitized_curve_rmse'] = float(np.sqrt(np.mean((np.interp(time,pc.time,pc.release)-observed)**2)))
    save()
ax.plot(grid/24,curves.irreversible,color='#65737e',lw=3,label='Refitted irreversible (N=100)')
ax.plot(grid/24,curves.reversible,color='#c7254e',lw=1.5,ls='--',label='Reversible (N=100)')
ax.set(xlim=(0,7.1),ylim=(0,100),xlabel='Time (days)',ylabel='Drug released (%)',title='Fit to experimental release through day 7')
ax.legend(fontsize=8,loc='lower right')
ax = axes[1]
ax.axhline(0,color='gray',lw=.8)
ax.scatter(time/24,residuals.irreversible_residual,color='#65737e',s=45,label='Irreversible')
ax.scatter(time/24,residuals.reversible_residual,color='#c7254e',marker='x',s=35,label='Reversible')
ax.set(xlabel='Time (days)',ylabel='Prediction minus observation (percentage points)',title='Residuals: remaining model mismatch')
ax.legend(fontsize=9)
for ax in axes:ax.grid(alpha=.2)
fig.suptitle('BET/PLA: Alves 2019 data reproduced in Marriott 2022 Fig. 4(b)',fontsize=12)
fig.savefig(out/'experimental_comparison.png',dpi=180)
fig.savefig(out/'experimental_comparison.pdf')
plt.close(fig)
print('Saved N100 refinement and experimental comparison',flush=True)
