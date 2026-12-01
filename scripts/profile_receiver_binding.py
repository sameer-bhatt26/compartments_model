"""Refit D, erosion, initial bound fraction and receiver delay at fixed k_off."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from select_release_model import fit_model
from internal.release_screening import release

out=Path(sys.argv[1]);r=json.loads((out/'selection.json').read_text())
t,y=np.array(r['time']),np.array(r['observed'])
seed=r['full_fits']['receiver']['parameters'];rows=[]
for rate in [0.,1e-5,1e-4,.001,.01]:
    print('Receiver binding profile',rate,flush=True)
    f=fit_model('receiver_reversible',t,y,N=100,starts=[dict(seed,koff=rate)],fixed={'koff':rate})
    f['fixed_koff']=rate
    f['day21_release']=float(release([504],**f['parameters'],N=100)[0])
    rows.append(f)
    (out/'receiver_binding_profile.json').write_text(json.dumps(rows,indent=2))
    print('RMSE',f['rmse'],'day21',f['day21_release'],flush=True)
pd.DataFrame([dict(koff=a['fixed_koff'],rmse=a['rmse'],sse=a['sse'],success=a['success'],
                   fraction=a['parameters']['fraction'],D=a['parameters']['D'],v=a['parameters']['v'],
                   tau=a['parameters']['tau'],day21_release=a['day21_release']) for a in rows]).to_csv(out/'receiver_binding_profile.csv',index=False)
