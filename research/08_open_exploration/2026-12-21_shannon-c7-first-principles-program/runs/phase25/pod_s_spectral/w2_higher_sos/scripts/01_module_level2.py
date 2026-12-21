#!/usr/bin/env python3
r"""Phase25: strict quadratic-module extension of Phase24 level1.
L = sigma0 + sum_i p_i sigma_i + sum_{i<j} c_ij p_i p_j, G_i>=0 (25x25), c_ij>=0 (1176).
The p_i p_j terms are new degree-2 nonnegative multipliers (module level2, truncated degree3).
Solve with SCS using vectorized cvxpy (w1 Phase24 style)."""
import itertools,json,math,time,sys
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.sparse import load_npz, csr_matrix, hstack
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P24=HERE.parents[3]/"phase24/pod_s_spectral/w2_independent_sos/outputs"
A=load_npz(P24/'A_sos_corrected.npz').tocsr(); L=np.load(P24/'Lcoeff_corrected.npy')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-2); M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1;M7[i,(i+1)%7]=U1;M7[i,(i-1)%7]=U1
W=np.kron(M7,M7); B=null_space(W); p0=np.ones(49)/49
keys=[()]+[(j,) for j in range(24)]+[(j,k) for j in range(24) for k in range(j,24)]+[(a,b,c) for a in range(24) for b in range(a,24) for c in range(b,24)]
kidx={k:i for i,k in enumerate(keys)}
# build C columns for c_{ij}, i<j (49 choose2=1176)
pairs=[(i,j) for i in range(49) for j in range(i+1,49)]
rows=[];cols=[];data=[]
for col,(i,j) in enumerate(pairs):
    def add(key,val):
        if abs(val)>0: rows.append(kidx[key]); cols.append(col); data.append(val)
    add((),p0[i]*p0[j])
    for k in range(24): add((k,),p0[i]*B[j,k]+p0[j]*B[i,k])
    for k in range(24):
        add((k,k),B[i,k]*B[j,k])
        for l in range(k+1,24): add((k,l),B[i,k]*B[j,l]+B[i,l]*B[j,k])
C=csr_matrix((data,(rows,cols)),shape=(len(keys),len(pairs)))
print('A',A.shape,'C',C.shape,'C nnz',C.nnz,flush=True)
Aaug=hstack([A,C],format='csr'); print('Aaug',Aaug.shape,'nnz',Aaug.nnz,flush=True)
import warnings; warnings.filterwarnings('ignore')
import cvxpy as cp
Gs=[cp.Variable((25,25),symmetric=True) for _ in range(50)]
entries=[]
for G in Gs:
    for a in range(25):
        for c in range(a,25): entries.append(G[a,c])
cs=cp.Variable(len(pairs),nonneg=True)
xvec=cp.hstack(entries+[cs[k] for k in range(len(pairs))])
t0=time.time()
prob=cp.Problem(cp.Minimize(0),[Aaug@xvec==L]+[G>>0 for G in Gs])
print('built cvxpy',round(time.time()-t0,1),flush=True)
out={'ansatz':'L=sigma0+sum_i p_i sigma_i+sum_{i<j} c_ij p_i p_j; G_i PSD25; c_ij>=0','level':'module level2 truncated degree3','p_i_p_j_vars':len(pairs),'gram_blocks':50,'block_size':25,'gram_vars':16250,'total_vars':16250+len(pairs),'poly_constraints':len(L),'A_nnz':int(A.nnz),'C_nnz':int(C.nnz),'Aaug_nnz':int(Aaug.nnz),'L_const':float(L[0]),'L_range':[float(L.min()),float(L.max())]}
for solver,kw in [('SCS',{'eps':1e-7,'max_iters':100000,'verbose':False})]:
    ts=time.time()
    try:
        val=prob.solve(solver=solver,**kw)
        rec={'solver':solver,'status':str(prob.status),'value':None if val is None else float(val),'seconds':round(time.time()-ts,1),'build_plus_solve_seconds':round(time.time()-t0,1)}
        if prob.status in ('optimal','optimal_inaccurate'):
            eigs=[float(np.linalg.eigvalsh((np.asarray(G.value)+np.asarray(G.value).T)/2).min()) for G in Gs]
            rec['min_eig_blocks']=float(min(eigs)); rec['max_abs_gram']=float(max(np.max(np.abs(G.value)) for G in Gs)); rec['c_min']=float(cs.value.min()) if cs.value is not None else None
            np.savez(OUT/'gram_blocks_level2_SCS.npz',**{f'G{b}':np.asarray(G.value) for b,G in enumerate(Gs)}); np.save(OUT/'c_level2_SCS.npy',np.asarray(cs.value))
            # constraint residual from xvec? store max identity residual via Aaug@sol-L
        out['SCS']=rec; print('result',rec,flush=True)
    except Exception as exc:
        out['SCS']={'error':repr(exc),'seconds':round(time.time()-ts,1)}; print('ERR',repr(exc),flush=True)
with open(OUT/'01_module_level2.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
