"""Numerical D4-restriction diagnostics for sparse 77/P3 escape tensors.
Reports RMS residual of (A x B x C)T ~= <4>.  Diagnostics only."""
import sys; sys.dont_write_bytecode=True
import os,json
import numpy as np
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
P=7
OUT=os.path.join(HERE,'..','outputs')
def make_T(entries):
    T=np.zeros((P,P,P))
    for v in range(P): T[v,v,v]=1.0
    for t,c in entries: T[tuple(t)]=float(c)
    return T
def resid(x,T):
    A=x[:28].reshape(4,7); B=x[28:56].reshape(4,7); C=x[56:84].reshape(4,7)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    target=np.zeros((4,4,4));
    for i in range(4): target[i,i,i]=1.0
    return (R-target).ravel()
def run(T,trials=3,seed=1):
    rng=np.random.default_rng(seed); best=1e9
    for _ in range(trials):
        x0=rng.normal(size=84)*0.5
        res=least_squares(resid,x0,args=(T,),method='trf',max_nfev=200,ftol=1e-15,xtol=1e-15,gtol=1e-15)
        best=min(best,float(np.sqrt(np.mean(res.fun**2))))
        if best<1e-11: break
    return best
with open(os.path.join(OUT,'hitting77.json')) as fh: H=json.load(fh)
T_O34=make_T([(t,1) for t in H['O_max_degeneration_free']])
res={}
res['O34_allones_F357_rms']=run(T_O34,2,1)
print('O34 allones F357 rms',res['O34_allones_F357_rms'],flush=True)
# lead O20
p=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','phase0','pod_t_tensor','agents','c7-pod-t','outputs','minimal_hitting.json'))
with open(p) as fh: L=json.load(fh)
T_lead=make_T([(t,1) for t in L['O']])
res['lead_O20_allones_rms']=run(T_lead,2,2)
print('lead O20 rms',res['lead_O20_allones_rms'],flush=True)
with open(os.path.join(OUT,'d4_diagnostics.json'),'w') as fh: json.dump(res,fh,indent=1)
