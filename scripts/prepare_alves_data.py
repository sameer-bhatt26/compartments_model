"""Recreate the manually reviewed digitization of Marriott Fig. 4(b).

Source image: https://ars.els-cdn.com/content/image/1-s2.0-S0022354922003008-gr4_lrg.jpg
Coordinates refer to the original 2667 x 3171 pixel image. No curve samples
are treated as observations. Copyrighted source image is not redistributed.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parents[1] / 'data' / 'alves2019'
out.mkdir(parents=True, exist_ok=True)
xy = np.array([[400.5,2881.5],[408.5,2831.5],[419.5,2773],
               [424,2676.5],[432,2637.5],[439.5,2595],[451,2568],
               [459,2540.5],[699,2180.5],[1005.5,1947.5],[1308,1862],
               [1614,1827.5],[1919.5,1811.5],[2226,1811.5],[2529,1811.5]])
xcoef = np.polyfit([393,710,1028,1346,1664,1982,2300,2618],
                   [0,25,50,75,100,125,150,175], 1)
ycoef = np.polyfit([2931,2664,2393,2125,1854],[0,20,40,60,80],1)
nominal = [.5,1,2,2.5,3,3.5,4.5,5,24,48,72,96,120,144,168]
pd.DataFrame(dict(time=np.polyval(xcoef,xy[:,0]),release=np.polyval(ycoef,xy[:,1]),
                  pixel_x=xy[:,0],pixel_y=xy[:,1],
                  nominal_time_reference=nominal)).to_csv(
    out/'betamethasone_14pct_digitized.csv',index=False,float_format='%.8g')
metadata = dict(source_doi='10.1016/j.xphs.2022.07.008',figure='4(b)',
    experimental_source_doi='10.1016/j.eurpolymj.2019.05.001',
    experimental_figure='11, left panel, 14% BET',
    image_url='https://ars.els-cdn.com/content/image/1-s2.0-S0022354922003008-gr4_lrg.jpg',
    image_dimensions=[2667,3171],x_calibration_polynomial=xcoef.tolist(),
    y_calibration_polynomial=ycoef.tolist(),excluded_overlapping_time_hours=[1.5,4],
    method='15 visually resolved hollow square marker centres. Both time and release are calibrated from pixels, without snapping. Nominal times are an approximate reference only. Two substantially overlapped early markers excluded, not imputed. No raw replicates or numerical measurement uncertainties recovered.')
(out/'digitization.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
config = dict(data_description='Experimental BET/PLA release: Alves 2019, digitized from Marriott 2022 Fig. 4(b)',
    synthetic=False,units=dict(time='hour',length='um',mass='normalized drug mass'),
    model=dict(geometry='cylinder',radius=1.27,height=1,compartments=20,
               total_mass=100,bound_fraction=.1388,rtol=1e-7,atol=1e-10),
    count=1000,size_sd=.17,size_bins=7,initial_guess=[.00722,.000048,.001],
    upper_bounds=[.1,.001,1.0],
    published_parameters=dict(D=.00722,v=.000048,bound_fraction=.1388,compartments=100),
    notes=['Fixed 13.88% initially bound in both fits, as proposed. Marriott originally fitted this fraction.',
           'Equal drug mass per fibre; deterministic discretized normal radii follow the existing implementation.',
           'Bounds: D <= 0.1 um^2/h, v <= 0.001 um/h, k_off <= 1/h.',
           'Digitized experimental means, not raw replicate measurements. Unweighted least squares.'])
(out/'model_config.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
print('Saved digitized observations and model configuration to',out)
