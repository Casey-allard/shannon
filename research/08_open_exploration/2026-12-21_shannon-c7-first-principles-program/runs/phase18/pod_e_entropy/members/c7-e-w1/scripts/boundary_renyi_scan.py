#!/usr/bin/env python3
"""Phase-4: locate RENYI(3/2) 8nDelta>=D_{3/2} boundaries on n=1 exact grid,
n=2 candidates, and n=3 p*-branch continuation; save outputs/boundary_renyi.json."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, pstar_numpy
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

def ren(p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n)
    t=s**1.5; Et=float(p@tensor_W(t,n)@p)
    D=(math.log(Et)-1.5*math.log(m))/0.5
    nD=n*f['Delta']; return dict(D32=D,nDelta=nD,ratio=8*nD/D if D>1e-12 else None,holds=bool(8*nD>=D-1e-9),Et=Et,Iq=f['Iq'])
out={}
# n=1 rational grid (p exact weights)
n1=json.loads((OUT/'n1_exact.json').read_text()); rows=[]
for r in n1['rational_grid']:
    p=np.zeros(7)
    for i,(num,den) in r['weights'].items(): p[int(i)]=num/den
    q=ren(p,r['s'],1); q.update(s=r['s']); rows.append(q)
out['n1_grid']=rows
# n=2 all candidates (p stored)
n2=json.loads((OUT/'n2_minimizers.json').read_text()); rows=[]
for o in n2:
    q=ren(o['p'],o['s'],2); q.update(s=o['s']); rows.append(q)
out['n2_candidates']=rows
# n=3 continuation from p*
p=pstar_numpy(); rows=[]
for s in [0.60,0.6025,0.605,0.6075,0.61,0.6125,0.615,0.6175,0.62]:
    W=tensor_W(s,3); p,_=projected_gradient(W,p,iters=5000); S,pf,m,on,sl,ok,log=polish_kkt(W,p)
    if not ok: continue
    q=ren(pf,s,3); q.update(s=s,m=float(m),support_size=len(S)); rows.append(q); p=pf.copy()
out['n3_continuation']=rows
(OUT/'boundary_renyi.json').write_text(json.dumps(out,indent=1)+'\n')
for key in out:
    rr=out[key]; print(key, [(round(x['s'],4), round(x['ratio'],5), x['holds']) for x in rr])
print('wrote',OUT/'boundary_renyi.json')
