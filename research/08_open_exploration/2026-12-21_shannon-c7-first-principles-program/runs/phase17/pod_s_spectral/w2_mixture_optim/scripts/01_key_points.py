#!/usr/bin/env python3
r"""Exact key n=6 points: HxH baseline via phase16 known, p_outer=uniform on H6=ker(1,2,3,1,2,3),
and mixtures p_t=(1-t)HxH+t p_outer at small t.  Uses exact sparse6 evaluator."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE)); import sparse6_lib as S
POW=np.array([7**5,7**4,7**3,7**2,7,1],dtype=int)
coords3=list(itertools.product(range(7),repeat=3)); H=[a*49+b*7+c for a,b,c in coords3 if (a+2*b+3*c)%7==0]
pH=np.zeros(343); pH[H]=1/49
p0=np.kron(pH,pH); sup0=np.array([a*343+b for a in H for b in H]); p0=p0/p0.sum()
# H6=ker(1,2,3,1,2,3) support
v=[1,2,3,1,2,3]; H6=[]
for idx in range(7**6):
 ds=[(idx//POW[j])%7 for j in range(6)]
 if sum(v[j]*ds[j] for j in range(6))%7==0: H6.append(idx)
H6=np.array(H6,dtype=int); pout=np.zeros(7**6); pout[H6]=1.0/len(H6)
out={'baseline_HxH':{'Rphi':0.30498132590759086,'R2':0.16250242217730482,'c':0.050830220984598475,'c2':0.027083737029550803,'support':2401,'source':'Phase16 exact additive and sparse6 validation'},
     'p_outer':{'support':len(H6),'uniform_weight':1.0/len(H6)}}
def run(p,support,label):
 p=np.asarray(p,float); p[p<1e-16]=0; t0=time.time(); r=S.sequential6_sparse(p,support=support); r['seconds']=round(time.time()-t0,1); out[label]=r
 with open(OUT/'01_key_points.json','w') as f: json.dump(out,f,indent=2)
 print(label,'support',len(support),'time',r['seconds'],'Rphi',r['Rphi'],'R2',r['R2'],'c',r['c'],'c2',r['c2'],'target',r['target'],'Ephi',r['Ephi'],flush=True)
 return r
run(pout,H6,'p_outer')
for t in [0.02,0.05]:
 p=(1-t)*p0+t*pout; sup=np.union1d(sup0,H6)
 run(p,sup,'mixture_t_%g'%t)
print('DONE',flush=True)
