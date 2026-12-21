#!/usr/bin/env python3
"""Phase-4: enumerate all n=1 KKT points at s=.56,.58,.60 and test RENYI(3/2)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import features, tensor_W, OUT
from n1_exact import analyze_exact
out=[]
for s in [F(14,25),F(29,50),F(3,5)]:
    rows=[]
    for m,S,pd in analyze_exact(s):
        pv=np.zeros(7)
        for i,v in pd.items(): pv[i]=float(v)
        f=features(pv,float(s),1); sf=float(s); t=sf**1.5; Et=float(pv@tensor_W(t,1)@pv); mf=float(m)
        D=(math.log(Et)-1.5*math.log(mf))/0.5; nD=f['Delta']
        rows.append(dict(m=mf,support_size=len(S),D32=D,nDelta=nD,ratio=8*nD/D,holds=bool(8*nD>=D-1e-9)))
    rows.sort(key=lambda r:r['ratio'])
    out.append(dict(s=str(s),n_KKT=len(rows),min_ratio=rows[0]['ratio'],info_min=rows[0],all_hold=all(r['holds'] for r in rows),n_violations=sum(1 for r in rows if not r['holds'])))
    print(s,'KKT',len(rows),'min RENYI32 ratio',rows[0]['ratio'],'viol',out[-1]['n_violations'])
(OUT/'all_kkt_n1_renyi.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'all_kkt_n1_renyi.json')
