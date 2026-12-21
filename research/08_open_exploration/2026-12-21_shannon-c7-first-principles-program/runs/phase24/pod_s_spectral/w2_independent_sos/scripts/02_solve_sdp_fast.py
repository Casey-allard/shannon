#!/usr/bin/env python3
r"""Solve corrected P2 quadratic-module SOS SDP from saved A,L using SCS (fast tolerance)."""
import json, time, sys
from pathlib import Path
import numpy as np
from scipy.sparse import load_npz
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
A=load_npz(OUT/'A_sos_corrected.npz').tocsr(); L=np.load(OUT/'Lcoeff_corrected.npy')
import cvxpy as cp
blocks=[cp.Variable((25,25),symmetric=True) for _ in range(50)]
entries=[]; offset=0
for G in blocks:
    for a in range(25):
        for c in range(a,25): entries.append(G[a,c]); offset+=1
assert offset==16250
rows=A; cons=[]
t0=time.time()
for r in range(rows.shape[0]):
    s=rows.indptr[r]; e=rows.indptr[r+1]
    if s==e: continue
    expr=sum((rows.data[pos]*entries[rows.indices[pos]] for pos in range(s,e)),0.0)
    cons.append(expr==float(L[r]))
print('constraints',len(cons),'build',round(time.time()-t0,1),flush=True)
prob=cp.Problem(cp.Minimize(0),cons+[G>>0 for G in blocks])
out={'solver':'SCS','eps':1e-4,'max_iters':3000}
t1=time.time()
try:
    val=prob.solve(solver='SCS',eps=1e-4,max_iters=3000,verbose=False)
    rec={'status':str(prob.status),'value':None if val is None else float(val),'seconds':round(time.time()-t1,1),'total_seconds':round(time.time()-t0,1)}
    if prob.status in ('optimal','optimal_inaccurate'):
        eigs=[]; maxgram=0
        for G in blocks:
            Gv=np.asarray(G.value); eigs.append(float(np.linalg.eigvalsh((Gv+Gv.T)/2).min())); maxgram=max(maxgram,float(np.max(np.abs(Gv))))
        rec['min_eig_blocks']=float(min(eigs)); rec['max_abs_gram']=maxgram
        np.savez(OUT/'gram_blocks_SCS.npz',**{f'G{b}':np.asarray(G.value) for b,G in enumerate(blocks)})
    out.update(rec)
except Exception as exc:
    out['error']=repr(exc); out['seconds']=round(time.time()-t1,1)
print(out,flush=True)
with open(OUT/'02_sdp_solver.json','w') as f: json.dump(out,f,indent=2)
