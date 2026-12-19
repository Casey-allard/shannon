#!/usr/bin/env python3
"""Standalone checks of saved witnesses (no imports from the producing scripts)."""
import itertools,json,math
from pathlib import Path
import numpy as np
CHECKS=Path(__file__).resolve().parent

def graph(q,n):
    pts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int16)
    diff=np.abs(pts[:,None,:]-pts[None,:,:]); dist=np.minimum(diff,q-diff)
    A=(dist<=1).all(2); np.fill_diagonal(A,False); return A

def nonedge(A):
    iu=np.triu_indices(len(A),1); m=(~A)[iu]; return iu[0][m],iu[1][m]

def sign_check(A,V):
    ii,jj=nonedge(A); X=V@V.T
    return float(X[ii,jj].max()),float(np.linalg.eigvalsh(X).min()),int(np.linalg.matrix_rank(X,tol=1e-8)),float(np.max(np.abs(np.diag(X)-1)))

def apply_mixed(p,d,k,q=7):
    A=np.zeros((q,q))
    for i in range(q): A[i,(i+1)%q]=A[i,(i-1)%q]=1
    u=1/(2*math.cos(math.pi/q)); L=np.eye(q)+u*A; Q=np.eye(q)+A
    arr=p.reshape((q,)*d)
    for ax in range(d):
        fac=L if ax<d-k else Q
        ar=np.moveaxis(arr,ax,0); ar=np.tensordot(fac,ar,axes=([1],[0])); arr=np.moveaxis(ar,0,ax)
    return arr.reshape(-1)

ok=True
# C7^2 rank-10 original witness
A=graph(7,2)
with open(CHECKS/'witness_c7sq_signrank_r10_verified.json') as f: w=json.load(f)
V=np.array(w['vectors']); mx,lmin,rk,dd=sign_check(A,V)
print('r10 original',mx,lmin,rk,dd); ok &= (mx<-1e-6 and lmin>-1e-9 and rk==10)
# r10 best reoptimized truncated seed
V=np.load(CHECKS/'signrank_c7sq_r10_truncV.npy'); mx,lmin,rk,dd=sign_check(A,V); print('r10 truncated seed',mx,lmin,rk,dd); ok &= (mx<-1e-6 and lmin>-1e-9)
# C7^3 rank-41 reference witness from stage18
with open(CHECKS/'signrank_c7cube_results.json') as f: n3=json.load(f)
src=CHECKS.parents[3]/'research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r41.json'
with open(src) as f: n3w=json.load(f)
V=np.array(n3w['vectors']); A=graph(7,3); mx,lmin,rk,dd=sign_check(A,V); print('r41 reference',mx,lmin,rk,dd); ok &= (mx<-1e-6 and lmin>-1e-8 and rk==41)
# Track M witness objectives
with open(CHECKS/'trackm_simplex_results.json') as f: tr=json.load(f)
for key,c in tr['cases'].items():
    d=c['d']; k=c['k']; p=np.load(CHECKS/c['witness_file']); f=float(p@apply_mixed(p,d,k)); psi=1/f
    print('trackm',key,'f',f,'psi',psi,'supp',int(np.sum(p>1e-7)),'json f',c['f_best_upper_on_min'])
    ok &= (abs(f-c['f_best_upper_on_min'])<1e-12 and abs(psi-c['psi_lower'])<1e-9 and int(np.sum(p>1e-7))==c['support'] and p.min()>=-1e-15 and abs(p.sum()-1)<1e-12)
print('ALL PASS' if ok else 'FAILED')
