#!/usr/bin/env python3
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
d=json.load(open(HERE.parents[3]/'phase31/pod_s_spectral/w2_envelope/outputs/01_baseline_moments.json'))
L3=math.log(3); out=[]
for z in d['levels']:
    mu=z['mu']; var=z['var']; EC=z['EC']; kap=[0,.000480695426,-.012927569734,.000012313453,0,-.002744899079,0,0,0][z['i']]
    m2=var+mu*mu; m3=kap+3*mu*var+mu**3; Cmin=min(float(k) for k in z['Cdist'].keys()); Ymax=-math.log(Cmin)
    out.append({'i':z['i'],'mu':mu,'var':var,'kappa3':kap,'m2':m2,'m3':m3,'EC':EC,'actual_gap':mu+math.log(EC),'Cmin':Cmin,'Ymax_actual':Ymax,'Ymax_le_ln3':Ymax<=L3+1e-12,'Cdist':z['Cdist']})
json.dump({'L3':L3,'levels':out,'sum_actual_gaps':sum(o['actual_gap'] for o in out),'sum_mu':sum(o['mu'] for o in out)},open(OUT/'01_moments3.json','w'),indent=2)
