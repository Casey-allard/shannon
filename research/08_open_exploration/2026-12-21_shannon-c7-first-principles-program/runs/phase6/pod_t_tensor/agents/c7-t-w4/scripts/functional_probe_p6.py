"""Phase-6 quick functional probes: cut-combination entropy candidates on the
Phase-2 explicit restriction counterexample (numerical diagnostics)."""
import sys; sys.dont_write_bytecode=True
import os,json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
fp=json.load(open(os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs','functionals_probe.json')))
ce=fp['flattening_entropy_counterexample']
T=np.array(ce['T']);A=np.array(ce['A']);B=np.array(ce['B']);C=np.array(ce['C'])
X=np.einsum('ai,bj,ck,ijk->abc',A,B,C,T)
def cut_entropies(M):
    d=M.ndim; out=[]
    for mode in range(d):
        M2=np.moveaxis(M,mode,0).reshape(M.shape[mode],-1)
        s=np.linalg.svd(M2,compute_uv=False); s=s[s>0]; p=s**2/sum(s**2)
        out.append(float(-(p*np.log2(p)).sum()))
    return out
hT=cut_entropies(T); hX=cut_entropies(X)
res={'hT':hT,'hX':hX,'min_H_T':2**min(hT),'min_H_X':2**min(hX),'max_H_T':2**max(hT),'max_H_X':2**max(hX),
     'min_increases':bool(2**min(hX)>2**min(hT)),'max_increases':bool(2**max(hX)>2**max(hT)),
     'sum_H_T':sum(hT),'sum_H_X':sum(hX),'note':'cut-combination entropy candidates fail M1 on same restriction'}
with open(os.path.join(HERE,'..','outputs','functional_probe_p6.json'),'w') as fh: json.dump(res,fh,indent=1)
print(json.dumps(res,indent=1))
