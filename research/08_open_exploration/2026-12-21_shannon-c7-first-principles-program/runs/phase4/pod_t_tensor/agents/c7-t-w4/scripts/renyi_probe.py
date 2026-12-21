"""Check Renyi-entropy flattening candidates on the Phase-2 restriction
counterexample (numerical diagnostic)."""
import sys; sys.dont_write_bytecode=True
import os,json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
fp=json.load(open(os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs','functionals_probe.json')))
ce=fp['flattening_entropy_counterexample']
T=np.array(ce['T']); A=np.array(ce['A']); B=np.array(ce['B']); C=np.array(ce['C'])
X=np.einsum('ai,bj,ck,ijk->abc',A,B,C,T)
def spectrum(M):
    M=np.moveaxis(M,0,0).reshape(M.shape[0],-1)
    s=np.linalg.svd(M,compute_uv=False)**2; return s[s>0]/s.sum()
def renyi(p,alpha):
    if alpha==np.inf: return float(-np.log2(p.max()))
    return float(np.log2((p**alpha).sum())/(1-alpha))
pT=spectrum(T); pX=spectrum(X)
out={"entropy_bits_T":float(-(pT*np.log2(pT)).sum()),"entropy_bits_X":float(-(pX*np.log2(pX)).sum()),"renyi":{}}
for alpha in [2.0,3.0,5.0,np.inf]:
    hT=2**renyi(pT,alpha); hX=2**renyi(pX,alpha)
    out["renyi"][str(alpha)]={"H_T":hT,"H_X":hX,"increases_under_restriction":bool(hX>hT+1e-12)}
    print('alpha',alpha,'T',hT,'X',hX,'fails_M1',hX>hT+1e-12)
with open(os.path.join(HERE,'..','outputs','renyi_probe.json'),'w') as fh: json.dump(out,fh,indent=1)
