#!/usr/bin/env python3
"""Phase-41 w1: sparse full P6 face LP A p = b, p>=0 with HiGHS.
W1 = W_{u1}; choose first5 rows Wsel (rank5). A = Wsel^{tensor6}
(shape5^6=15625 x7^6=117649), b=theta^-6 ones. A rows span rowspace W^{tensor6};
uniform-face solutions satisfy A p=b; rank A=5^6=15625.
Verify known n6 crystals K*/lead K; solve random-objective LP and inspect vertex."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.sparse import csr_matrix, kron
from scipy.optimize import linprog
from entropy_lib import tensor_W, U1, THETA, OUT
from trie21 import trie_eval
u=U1; theta=THETA; N=7**6; M=5**6

def kperp_p(K,n=6):
    # K d x n; enumerate all y in F7^n with K y=0
    Kmod=np.array(K,dtype=np.int64)%7
    allv=np.array(list(__import__('itertools').product(range(7),repeat=n)),dtype=np.int64)
    mask=np.all((allv@Kmod.T)%7==0,axis=1); idx=np.where(mask)[0]; p=np.zeros(7**n); p[idx]=1/len(idx); return p,idx

def main():
    t0=time.time(); W1=tensor_W(u,1); Wsel=W1[:5,:]
    print('W1 rank full',np.linalg.matrix_rank(W1),'Wsel rank',np.linalg.matrix_rank(Wsel),flush=True)
    A=csr_matrix(Wsel)
    for _ in range(5): A=kron(A,csr_matrix(Wsel),format='csr')
    b=(theta**-6)*np.ones(M)
    print('A shape',A.shape,'nnz',A.nnz,'build wall',round(time.time()-t0,2),flush=True)
    out={'A_shape':list(A.shape),'A_nnz':int(A.nnz),'b_value':float(theta**-6),'Wsel_rank':int(np.linalg.matrix_rank(Wsel)),'theoretical_rank':M}
    # known crystals
    Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; Klead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
    known={}
    for nm,K in [('K*',Kstar),('K',Klead)]:
        p,idx=kperp_p(K,6); res=float(np.max(np.abs(A@p-b))); s=float(p.sum()); tt=time.time(); rr=trie_eval(nm,K,6,check_hit=False)
        known[nm]={'support':int(len(idx)),'sum':s,'A_resid':res,'D_size':rr['D_size'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'HminusL':rr['HminusL']}
        print('KNOWN',nm,known[nm],flush=True)
    out['known']=known
    # save A? no; solve random objective
    rng=np.random.default_rng(4101); c=rng.standard_normal(N)
    print('starting HiGHS...',flush=True); ts=time.time()
    res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'presolve':True})
    print('linprog done',res.status,res.message,'nit',getattr(res,'nit',None),'time',round(time.time()-ts,2),flush=True)
    out['lp']={'status':int(res.status),'message':str(res.message),'success':bool(res.success),'nit':getattr(res,'nit',None),'solve_wall':round(time.time()-ts,2)}
    if res.success:
        p=res.x; supp=p>1e-10; out['lp'].update({'fun':float(res.fun),'support':int(supp.sum()),'sum':float(p.sum()),'minp':float(p.min()),'maxp':float(p.max()),'A_resid_maxabs':float(np.max(np.abs(A@p-b))),'support_indices':[int(i) for i in np.where(supp)[0][:100]]})
        print('VERTEX support',int(supp.sum()),'sum',float(p.sum()),'minp',float(p.min()),'resid',float(np.max(np.abs(A@p-b))),'maxp',float(p.max()),flush=True)
        np.save(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','vertex1.npy'),p)
    out['wall']=round(time.time()-t0,2)
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','p6_lp.json'),'w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
