"""Numerical refinement of the selected model and its held-out predictions."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from select_release_model import fit_model
from internal.release_screening import release

out=Path(sys.argv[1]);r=json.loads((out/'selection.json').read_text());name=r['recommended_model']
t,y=np.array(r['time']),np.array(r['observed']);best=r['refined'][name]
p200=release(t,**best['parameters'],N=200)
result=dict(model=name,n100_n200_max_difference_pp=float(np.max(abs(p200-np.array(best['prediction'])))),
            n200_rmse_at_n100_parameters=float(np.sqrt(np.mean((p200-y)**2))),folds=[])
predicted=np.zeros(len(t))
def save():(out/'selected_model_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
save()
for i,old in enumerate(r['validation'][name]['folds']):
    test=np.arange(len(t))%3==i;train=~test
    print('Selected model N100 held-out fold',i,flush=True)
    fit=fit_model(name,t[train],y[train],N=100,starts=[old['fit']['parameters']])
    predicted[test]=release(t[test],**fit['parameters'],N=100)
    result['folds'].append(fit);save()
result['pooled_cv_rmse_N100']=float(np.sqrt(np.mean((predicted-y)**2)))
print('Selected model N100 late forecast',flush=True)
fit=fit_model(name,t[:-3],y[:-3],N=100,starts=[r['validation'][name]['forecast']['fit']['parameters']])
pf=release(t[-3:],**fit['parameters'],N=100)
result['forecast']=dict(fit=fit,predictions=pf.tolist(),rmse=float(np.sqrt(np.mean((pf-y[-3:])**2))))
save()
pd.DataFrame(dict(time_hours=t,observed=y,heldout_prediction=predicted,residual=predicted-y,fold=np.arange(len(t))%3)).to_csv(out/'selected_cv_predictions.csv',index=False)
print('N100 validation:',result['pooled_cv_rmse_N100'],'forecast',result['forecast']['rmse'],flush=True)
