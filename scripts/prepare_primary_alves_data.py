"""Reviewed blue triangle centres from Alves 2019 Figure 11, left panel.

Original image 2953 x 1160; connecting lines and other formulations excluded.
Early overlapping markers remain approximate; this is not raw replicate data.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parents[1]/'data/alves2019'
xy=np.array([[225.5,857],[229,822],[234,777.5],[238.5,706.5],
             [242.5,678.5],[245.5,647.5],[250,627],[255,610.5],
             [377,349.5],[532,180.5],[687,118],[842,92.5],
             [997,82.5],[1151,82.5],[1306,82.5]])
xc=np.polyfit([223,482,738,997,1255],[0,40,80,120,160],1)
yc=np.polyfit([898,702,508,312,116],[0,20,40,60,80],1)
pd.DataFrame(dict(time=np.polyval(xc,xy[:,0]),release=np.polyval(yc,xy[:,1]),
                  pixel_x=xy[:,0],pixel_y=xy[:,1])).to_csv(out/'primary_figure11_digitized.csv',index=False)
meta=dict(source='Alves et al. 2019 Figure 11, left panel, blue 14% BET series',
          doi='10.1016/j.eurpolymj.2019.05.001',
          image_url='https://ars.els-cdn.com/content/image/1-s2.0-S0014305719302721-gr11_lrg.jpg',
          image_size=[2953,1160],x_calibration=xc.tolist(),y_calibration=yc.tolist(),
          method='Manual bounding-box centres of 15 resolved triangle marker locations, independently calibrated on the original source figure. No line interpolation. Early overlapping locations remain approximate; no additional points imputed.',
          sensitivity_pixel_shift=2,
          caution='Two early marker pairs overlap. Centring a merged shape can introduce horizontal bias. Compare against Marriott reproduction and perturb early times by +/-2 source pixels. These perturbations are extraction sensitivity checks, not statistical confidence intervals.')
(out/'primary_digitization.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
print(pd.read_csv(out/'primary_figure11_digitized.csv').to_string(index=False))
