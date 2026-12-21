#!/usr/bin/env python3
"""Phase-5: exact n=1 all-KKT scan on rational s in [.555,.600].
Enumerates all 127 supports over Q; for each valid KKT point computes TRMI(1/8) ratio."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import features, OUT
from n1_exact import analyze_exact
ss=[F(111,200),F(56,100),F(113,200),F(57,100),F(29,50),F(117,200),F(59,100),F(119,200),F(3,5)]
out=[]; global_min=None
for s in ss:
    rows=[]
    for m,S,pd in analyze_exact(s):
        pv=np.zeros(7)
        for i,v in pd.items(): pv[i]=float(v)
        f=features(pv,float(s),1); ratio=f['Delta']/f['Iq'] if f['Iq']>1e-15 else None
        rows.append(dict(m=float(m),support_size=len(S),Delta=f['Delta'],Iq=f['Iq'],TRMI_ratio=ratio,holds=bool(f['Delta']>=0.125*f['Iq']-1e-12)))
    rows.sort(key=lambda r:r['TRMI_ratio'])
    rec=dict(s=str(s),s_float=float(s),n_KKT=len(rows),min_ratio=rows[0]['TRMI_ratio'],min_info=rows[0],n_violations=sum(not r['holds'] for r in rows))
    out.append(rec)
    if global_min is None or rec['min_ratio']<global_min['min_ratio']: global_min=rec
    print(s,'KKT',len(rows),'min ratio',round(rec['min_ratio'],8),'viol',rec['n_violations'])
(OUT/'n1_kkt_window_scan.json').write_text(json.dumps(dict(rows=out,global_min=global_min),indent=1)+'\n')
print('wrote',OUT/'n1_kkt_window_scan.json')
