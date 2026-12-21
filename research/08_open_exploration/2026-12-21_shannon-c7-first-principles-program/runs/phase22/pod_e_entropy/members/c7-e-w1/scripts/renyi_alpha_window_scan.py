#!/usr/bin/env python3
"""Scan RENYI(3/2): 8 n Delta >= D_{3/2} across computed window global candidates
(n=1 exact rational grid, n=2 all minimizers, n=3 grid candidates)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1

def Dalpha(p,s,n,a):
    p=np.asarray(p,float); p=p/p.sum(); m=float(p@tensor_W(s,n)@p); f=features(p,s,n)
    E=float(p@tensor_W(s**a,n)@p)
    return (math.log(E)-a*math.log(m))/(a-1), n*f['Delta'], f
rows=[]
n1=json.loads((OUT/'n1_exact.json').read_text())
for r in n1['rational_grid']:
    p=np.zeros(7)
    for i,(num,den) in r['weights'].items(): p[int(i)]=num/den
    s=r['s']
    for a in [1.5,2.0]:
        Da,nD,f=Dalpha(p,s,1,a)
        rows.append(dict(n=1,s=s,a=a,Dalpha=Da,nDelta=nD,ratio_8nD_over_D=8*nD/Da if Da>1e-12 else None,holds=(8*nD>=Da-1e-9)))
n2=json.loads((OUT/'n2_minimizers.json').read_text())
for o in n2:
    for a in [1.5,2.0]:
        Da,nD,f=Dalpha(o['p'],o['s'],2,a)
        rows.append(dict(n=2,s=o['s'],a=a,Dalpha=Da,nDelta=nD,ratio_8nD_over_D=8*nD/Da if Da>1e-12 else None,holds=(8*nD>=Da-1e-9)))
n3=json.loads((OUT/'n3_minimizers.json').read_text())
for o in n3['grid']:
    for a in [1.5,2.0]:
        Da,nD,f=Dalpha(o['p'],o['s'],3,a)
        rows.append(dict(n=3,s=o['s'],a=a,Dalpha=Da,nDelta=nD,ratio_8nD_over_D=8*nD/Da if Da>1e-12 else None,holds=(8*nD>=Da-1e-9)))
# summarize window
for a in [1.5,2.0]:
    rr=[r for r in rows if r['a']==a and 0.55<=r['s']<=0.6000001]
    bad=[r for r in rr if not r['holds']]
    print('alpha',a,'window rows',len(rr),'violations',len(bad),'min ratio',min(r['ratio_8nD_over_D'] for r in rr if r['ratio_8nD_over_D'] is not None),'min at',min(rr,key=lambda r:r['ratio_8nD_over_D'])['n'],min(rr,key=lambda r:r['ratio_8nD_over_D'])['s'])
(OUT/'renyi_alpha_window_scan.json').write_text(json.dumps(rows,indent=1)+'\n')
print('wrote',OUT/'renyi_alpha_window_scan.json')
