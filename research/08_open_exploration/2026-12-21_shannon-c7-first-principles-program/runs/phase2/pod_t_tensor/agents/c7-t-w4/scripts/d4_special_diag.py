"""Numerical D4-restriction diagnostic for new rank-5/6 escape supports (not proof)."""
import sys; sys.dont_write_bytecode=True
import os,json
import numpy as np
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *
OUT=os.path.join(HERE,'..','outputs')
def resid(x,T):
    A=x[:28].reshape(4,7); B=x[28:56].reshape(4,7); C=x[56:84].reshape(4,7)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    tgt=np.zeros((4,4,4))
    for i in range(4): tgt[i,i,i]=1
    return (R-tgt).ravel()
def run(T,trials=2,seed=1):
    rng=np.random.default_rng(seed); best=1e9
    for _ in range(trials):
        x0=rng.normal(size=84)*0.5
        res=least_squares(resid,x0,args=(T,),method='trf',max_nfev=220,ftol=1e-15,xtol=1e-15,gtol=1e-15)
        best=min(best,float(np.sqrt(np.mean(res.fun**2))))
        if best<1e-11: break
    return best
M=json.load(open(os.path.join(OUT,'escape77_milp.json')))
out={}
cnt=0
for x in M['supports']:
    if x['ranks_tuple']==[7,7,5] and not x['coord_cert'] and not x.get('block_cert_Q_ok'):
        cnt+=1
        T=np.zeros((P,P,P))
        for v in range(P): T[v,v,v]=1
        for t in x['O']: T[tuple(t)]=1
        r=run(T,1,cnt); out[f'rank5_77_{cnt}']=r
        print('rank5_77',cnt,'rms',r,flush=True)
P3=json.load(open(os.path.join(OUT,'escape_search_p3.json')))
cnt=0
for x in P3.get('rank_drop_records',[]):
    if x['ranks_tuple']==[7,6,7] and not x.get('coord_cert_allones') and not x.get('block_cert_Q_ok'):
        cnt+=1
        T=np.zeros((P,P,P))
        for v in range(P): T[v,v,v]=1
        for t in x['O']: T[tuple(t)]=1
        r=run(T,1,cnt+10); out[f'rank6_p3_{cnt}']=r
        print('rank6_p3',cnt,'rms',r,flush=True)
        if cnt>=1: break
with open(os.path.join(OUT,'d4_special_diag.json'),'w') as fh: json.dump(out,fh,indent=1)
