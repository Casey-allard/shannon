#!/usr/bin/env python3
"""Phase-2 all-KKT evidence at n=1: enumerate every KKT point at rational s in window
and compute TRMI ratio; record min. (Strengthening over global minimizers only.)"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import features, OUT
from n1_exact import analyze_exact
out=[]
for s in [F(14,25),F(29,50),F(3,5)]:
    cands=analyze_exact(s); rows=[]
    for m,S,pd in cands:
        pv=np.zeros(7)
        for i,v in pd.items(): pv[i]=float(v)
        f=features(pv,float(s),1); ratio=f['Delta']/(f['Iq'])
        rows.append(dict(m=float(m),support_size=len(S),Delta=f['Delta'],Iq=f['Iq'],ratio=ratio,
                         TRMI_1_8_holds=bool(ratio>=0.125)))
    rows.sort(key=lambda r:r['ratio'])
    out.append(dict(s=str(s),n_KKT=len(rows),min_ratio=rows[0]['ratio'],info_min=rows[0],
                    all_hold=all(r['TRMI_1_8_holds'] for r in rows),
                    count_violations=sum(1 for r in rows if not r['TRMI_1_8_holds'])))
    print(s,'KKT count',len(rows),'min ratio',rows[0]['ratio'],'all_hold',out[-1]['all_hold'])
(OUT/'all_kkt_evidence.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'all_kkt_evidence.json')
