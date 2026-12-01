"""Compare binding fraction, reversible binding and early-delay hypotheses.

Run from repository root:
python scripts/select_release_model.py --out results/model_selection
No synthetic observations or extra interpolated measurements are fitted.
"""
import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from internal.release_screening import release

MODELS={
    'fixed_fraction':['D','v'],
    'free_fraction':['D','v','fraction'],
    'fraction_diffusion_only':['D','fraction'],
    'reversible':['D','v','fraction','koff'],
    'lag':['D','v','fraction','lag'],
    'lag_reversible':['D','v','fraction','lag','koff'],
    'receiver':['D','v','fraction','tau'],
    'receiver_diffusion_only':['D','fraction','tau'],
    'receiver_reversible':['D','v','fraction','tau','koff'],
}
DEFAULT=dict(D=.00722,v=.000048,fraction=.1388,koff=0.,lag=0.,tau=0.)
SCALES=dict(D=.01,v=.0001,fraction=.2,koff=.01,lag=1.,tau=1.)
UPPER=dict(D=.1,v=.001,fraction=.8,koff=1.,lag=3.,tau=10.)


def fit_model(name,time,values,N=60,starts=None,max_nfev=70,fixed=None):
    fixed=dict({'v':0.} if name.endswith('diffusion_only') else {},**({} if fixed is None else fixed))
    keys=[key for key in MODELS[name] if key not in fixed]
    scale=np.array([SCALES[k] for k in keys]); upper=np.array([UPPER[k] for k in keys])/scale
    if starts is None:
        first=dict(DEFAULT,lag=.5 if 'lag' in keys else 0.,tau=1. if 'tau' in keys else 0.)
        starts=[first]
        if 'koff' in keys: starts=[dict(first,koff=r) for r in [.0001,.01]]
    attempts=[]
    for guess in starts:
        def unpack(x):return dict(dict(DEFAULT,**fixed),**dict(zip(keys,x*scale)))
        def residual(x):return (release(time,**unpack(x),N=N)-values)/100
        def jac(x):
            y=residual(x); columns=[]
            for j in range(len(x)):
                step=1e-4*(1+abs(x[j]));step=step if x[j]+step<upper[j] else -step
                z=x.copy();z[j]+=step;columns.append((residual(z)-y)/step)
            return np.column_stack(columns)
        x0=np.array([guess[k] for k in keys])/scale
        x0=np.clip(x0,1e-5,upper*.999)
        opt=least_squares(residual,x0,jac=jac,bounds=(np.zeros(len(keys)),upper),
                          x_scale='jac',max_nfev=max_nfev,ftol=2e-7,xtol=2e-7,gtol=2e-8)
        params=unpack(opt.x);prediction=release(time,**params,N=N)
        sse=float(np.sum((prediction-values)**2));n=len(time);k=len(keys)+1
        attempt=dict(parameters={k:float(v) for k,v in params.items()},sse=sse,
                     rmse=float(np.sqrt(sse/n)),success=bool(opt.success),message=opt.message,
                     evaluations=int(opt.nfev),active_bounds=[keys[i] for i,a in enumerate(opt.active_mask) if a],
                     prediction=prediction.tolist(),residuals=(prediction-values).tolist(),N=N,
                     parameter_count=len(keys),aicc=float(n*np.log(max(sse/n,1e-30))+2*k+2*k*(k+1)/(n-k-1)) if n>k+1 else None)
        attempts.append(attempt)
    valid=[a for a in attempts if a['success']]
    best=min(valid or attempts,key=lambda a:a['sse'])
    return dict(best,attempts=attempts)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('results/model_selection'))
    parser.add_argument('--phase',choices=['screen','validate','refine','sensitivity'],default='screen')
    args=parser.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    root=Path(__file__).resolve().parents[1]
    data=pd.read_csv(root/'data/alves2019/primary_figure11_digitized.csv')
    t,y=data.time.to_numpy(),data.release.to_numpy()
    path=out/'selection.json'
    result=json.loads(path.read_text()) if path.exists() else dict(
        data_source='Alves 2019 Fig. 11, manually digitized; 15 resolved marker locations',
        time=t.tolist(),observed=y.tolist(),screen_N=60,full_fits={},validation={},refined={},sensitivity={},
        selection_rule='Rank by pooled three-fold held-out RMSE. Within 0.2 percentage points of best, prefer fewer parameters. Inspect final-three-time forecast separately. These are time-point checks within one cumulative mean curve, not independent experimental validation.',
        bounds=UPPER,notes=['No raw replicates or uncertainty estimates obtained.',
                           'AICc is descriptive only: cumulative means need not have independent errors.',
                           'Receiver model dM/dt=(Q_polymer-M)/tau is an observation-transfer hypothesis, not a full membrane PDE.'])
    result.setdefault('physical_model',dict(geometry='cylinder',radius_mean_um=1.27,
        radius_sd_um=.17,normal_quantiles=1000,radius_bins=7,equal_mass_per_fibre=True,
        bound_fraction_equilibrium='k_on = fraction/(1-fraction) * k_off',time_unit='hour',release_unit='percent'))
    def save():path.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    if args.phase=='screen':
        for name in MODELS:
            if name in result['full_fits']: continue
            print('Full fit',name,flush=True)
            fit=fit_model(name,t,y)
            # Include nested fits as starting points; extra-rate zero is also
            # a valid exact candidate, so the extension cannot lose by chance.
            parent={'reversible':'free_fraction','lag':'free_fraction','receiver':'free_fraction',
                    'lag_reversible':'lag','receiver_reversible':'receiver'}.get(name)
            if parent:
                old=result['full_fits'][parent]
                if old['sse']<fit['sse']:
                    fit=dict(old,parameter_count=len(MODELS[name]),attempts=fit['attempts'],nested_candidate=True)
                    k=len(MODELS[name])+1;n=len(t)
                    fit['aicc']=float(n*np.log(fit['sse']/n)+2*k+2*k*(k+1)/(n-k-1))
            result['full_fits'][name]=fit;save()
            print(name,fit['rmse'],fit['parameters'],fit['success'],flush=True)
    elif args.phase=='validate':
        for name in MODELS:
            if name in result['validation']:continue
            folds=[];pooled=[]
            for fold in range(3):
                test=np.arange(len(t))%3==fold;train=~test
                print('Held-out fold',name,fold,flush=True)
                fit=fit_model(name,t[train],y[train],max_nfev=70)
                predicted=release(t[test],**fit['parameters'],N=60)
                residual=predicted-y[test];pooled.extend(residual.tolist())
                folds.append(dict(fit=fit,test_indices=np.flatnonzero(test).tolist(),prediction=predicted.tolist(),rmse=float(np.sqrt(np.mean(residual**2)))))
            print('Late forecast',name,flush=True)
            fit=fit_model(name,t[:-3],y[:-3],max_nfev=70)
            predicted=release(t[-3:],**fit['parameters'],N=60)
            result['validation'][name]=dict(folds=folds,pooled_rmse=float(np.sqrt(np.mean(np.array(pooled)**2))),
                forecast=dict(fit=fit,prediction=predicted.tolist(),test_indices=list(range(len(t)-3,len(t))),rmse=float(np.sqrt(np.mean((predicted-y[-3:])**2)))))
            save();print('Validation',name,result['validation'][name]['pooled_rmse'],result['validation'][name]['forecast']['rmse'],flush=True)
    elif args.phase=='refine':
        valid=[name for name,v in result['validation'].items()
               if result['full_fits'][name]['success'] and v['forecast']['fit']['success']
               and all(f['fit']['success'] for f in v['folds'])]
        if not valid:raise RuntimeError('No model has converged in every validation fit')
        ranking=sorted(valid,key=lambda name:result['validation'][name]['pooled_rmse'])
        minimum=result['validation'][ranking[0]]['pooled_rmse']
        eligible=[name for name in ranking if result['validation'][name]['pooled_rmse']<=minimum+.2]
        chosen=min(eligible,key=lambda name:(len(MODELS[name]),result['validation'][name]['pooled_rmse']))
        result['lowest_cv_model']=ranking[0];result['recommended_model']=chosen;save()
        selected=list(MODELS)
        for name in selected:
            if name in result['refined']:continue
            print('N100 refinement',name,flush=True)
            starts=[result['full_fits'][name]['parameters']]
            fit=fit_model(name,t,y,N=100,starts=starts)
            result['refined'][name]=fit;save();print(name,fit['rmse'],fit['parameters'],flush=True)
    else:
        chosen=result['recommended_model']
        other=pd.read_csv(root/'data/alves2019/betamethasone_14pct_digitized.csv')
        scenarios={'Marriott_reproduction':(other.time.to_numpy(),other.release.to_numpy()),
                   'early_times_minus_2px':(np.where(t<6,np.maximum(t-.3102,.01),t),y),
                   'early_times_plus_2px':(np.where(t<6,t+.3102,t),y)}
        names=list(dict.fromkeys(['free_fraction','reversible',chosen]))
        for scenario,(tt,yy) in scenarios.items():
            for name in names:
                key=scenario+'/'+name
                if key in result['sensitivity']:continue
                print('Extraction sensitivity',key,flush=True)
                result['sensitivity'][key]=fit_model(name,tt,yy,starts=[result['full_fits'][name]['parameters']])
                save();print(key,result['sensitivity'][key]['rmse'],flush=True)
    save()


if __name__=='__main__':main()
