#!/usr/bin/env python3
r"""Exact n=6 mixtures of HxH with QxH / QxQ, Q = hyperplane direction (1,2,4), support up to4459/4753."""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; sys.path.insert(0,str(HERE)); import sparse6_lib as S
coords=list(itertools.product(range(7),repeat=3))
def hyp(v):
    H=[a*49+b*7+c for a,b,c in coords if (v[0]*a+v[1]*b+v[2]*c)%7==0]
    p=np.zeros(343); p[H]=1/49; return p,H
pH,H=hyp((1,2,3)); pQ,Q=hyp((1,2,4)); p0=np.kron(pH,pH); p1=np.kron(pQ,pH)
out={'mixture':'p(t)=(1-t) HxH + t QxH, Q direction (1,2,4)','endpoint':{'Rphi':2*0.15249066295379543,'R2':2*0.08125121108865241}}
for nm,p2,pairs in [('QxH',p1,[(a,b) for a,b in itertools.product(Q,H)]),('QxQ',np.kron(pQ,pQ),[(a,b) for a,b in itertools.product(Q,Q)])]:
    sup=np.union1d(np.array([a*343+b for a in H for b in H]),np.array([a*343+b for a,b in pairs]))
    for t in ([0.1,0.5] if nm=='QxH' else [0.5]):
        p=(1-t)*p0+t*p2; p[p<1e-16]=0; t0=time.time(); r=S.sequential6_sparse(p,support=sup); r['seconds']=round(time.time()-t0,1); r['support']=len(sup)
        out['%s_t%g'%(nm,t)]=r
        print(nm,t,r['seconds'],r['Rphi'],r['R2'],flush=True)
        with open(OUT/'01_hxh_q_mixtures.json','w') as f: json.dump(out,f,indent=2)
