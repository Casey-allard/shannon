#!/usr/bin/env python3
"""Phase-44 w1: known n6/n9/n12/n15/n18/n21 R2 minimizers; semigroup
verification via arbitrary-K D-trie; exact flattening ranks/SVD/MI/product
residuals for natural splits of uniform Kperp densities."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import OUT
from trie21 import trie_eval

def rpad(v,n): return list(v)+[0]*(n-len(v))
def rank_mod7(rows):
    M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0
    for c in range(C):
        p=next((i for i in range(rr,R) if M[i][c]),None)
        if p is None: continue
        M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
        for i in range(R):
            if i!=rr and M[i][c]:
                f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
        rr+=1
        if rr==R: break
    return rr

def flatten_info(K,n,n1):
    n2=n-n1; k=rank_mod7(K); r1=rank_mod7([row[:n1] for row in K]); r2=rank_mod7([row[n1:] for row in K]); exp=r1+r2-k; r=7**exp
    u=n1-k+r2; w=n2-k+r1; dimH=n-k
    MI=exp*math.log(7); H1=u*math.log(7); H2=w*math.log(7); Hp=dimH*math.log(7)
    sig=7.0**(k-(n+r1+r2)/2.0)  # nonzero singular value = sqrt(|U0||V|)/|H|
    maxprod=0.0 if r==1 else 7.0**(-dimH)-7.0**(-(u+w))
    return dict(n1=n1,n2=n2,k=k,r1=r1,r2=r2,rank=r,log7rank=exp,u=u,w=w,MI=float(MI),H1=float(H1),H2=float(H2),Hp=float(Hp),sigma_nonzero=float(sig),sigma_max=float(sig),product_max_resid=float(maxprod),is_literal_product=bool(r==1))

def main():
    t0=time.time(); out={}
    K9=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
    K6=[[1,0,5,6,4,2],[0,1,6,2,4,0]]  # n6 R2-min RREF key Phase27 w2
    basis12=[[0,2,3,1,1,0,0,0,0,0,0,0],[1,5,3,2,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,3,1,1,0],[0,0,0,0,0,0,1,5,3,2,0,2]]
    order12=[6,9,7,0,8,3,4,5,2,11,10,1]
    K12best=[[row[order12[j]] for j in range(12)] for row in basis12]
    # constructions: natural direct sums
    K12_6a=[rpad(v,12) for v in K6]+[[0]*6+v for v in K6]  # literal n6best^2 block
    K15best=[rpad(v,15) for v in K6]+[rpad([0]*6+v,15) for v in K9]
    K18best=[rpad(v,18) for v in K9]+[rpad([0]*9+v,18) for v in K9]
    K21_A=[rpad(v,21) for v in K12best]+[rpad([0]*12+v,21) for v in K9]  # n12best(12) + n9(9)
    K21_B=[rpad(v,21) for v in K6]+[rpad([0]*6+v,21) for v in K6]+[rpad([0]*12+v,21) for v in K9]  # 6+6+9
    K21_C=[rpad(v,21) for v in K9]+[rpad([0]*9+v,21) for v in K12best]  # n9(9)+n12best(12)
    K21_D=[rpad(v,21) for v in K9]+[rpad([0]*9+v,21) for v in K6]+[rpad([0]*15+v,21) for v in K6] #9+6+6
    points=[('n6bestR2',K6,6),('n9best',K9,9),('n12best',K12best,12),('n12_block_n6best2',K12_6a,12),('n15best',K15best,15),('n18best',K18best,18),('n21_A_n12best+n9',K21_A,21),('n21_B_n6+n6+n9',K21_B,21),('n21_C_n9+n12best',K21_C,21),('n21_D_n9+n6+n6',K21_D,21)]
    evals={}
    for nm,K,n in points:
        tt=time.time(); r=trie_eval(nm,K,n,check_hit=False); r['wall']=round(time.time()-tt,3); evals[nm]=r
        print('EVAL',nm,'D',r['D_size'],'R2',round(r['R2'],12),'Rphi',round(r['R_phi'],12),'RJ',round(r['R_J'],12),'Rfull',round(r['R_full'],12),'HL',round(r['HminusL'],12),flush=True)
    a=evals['n6bestR2']['R2']; b=evals['n9best']['R2']
    out['evals']={nm:{k:evals[nm][k] for k in ['D_size','Ea','target','C_full','R_J','R2','R_phi','R_full','HminusL','wall']} for nm,K,n in points}
    out['a_n6R2min']=a; out['b_n9best']=b; out['semigroup']={'2a':2*a,'a+b':a+b,'2b':2*b,'2a+b':2*a+b}
    out['semigroup_checks']={
      'n12best_minus_2a':evals['n12best']['R2']-2*a,'n12_block_minus_2a':evals['n12_block_n6best2']['R2']-2*a,
      'n15best_minus_a_b':evals['n15best']['R2']-(a+b),'n18best_minus_2b':evals['n18best']['R2']-2*b,
      'n21A_minus_2a_b':evals['n21_A_n12best+n9']['R2']-(2*a+b),'n21B_minus_2a_b':evals['n21_B_n6+n6+n9']['R2']-(2*a+b),
      'n21C_minus_2a_b':evals['n21_C_n9+n12best']['R2']-(2*a+b),'n21D_minus_2a_b':evals['n21_D_n9+n6+n6']['R2']-(2*a+b)}
    # flattening splits
    splits={'n12best':[6],'n12_block_n6best2':[6],'n15best':[6],'n18best':[9,6],'n21_A_n12best+n9':[9,12,6,15],'n21_B_n6+n6+n9':[9,12,6,15],'n21_C_n9+n12best':[9,12,6,15],'n21_D_n9+n6+n6':[9,12,6,15]}
    fl={}
    for nm,K,n in points:
        if nm not in splits: continue
        fl[nm]=[]
        for n1 in splits[nm]:
            info=flatten_info(K,n,n1); info['split']='%d+%d'%(n1,n-n1); fl[nm].append(info)
            print('FLAT',nm,info['split'],'rank',info['rank'],'log7',info['log7rank'],'MI',round(info['MI'],6),'prod',info['is_literal_product'],'maxresid',info['product_max_resid'],'sigma',info['sigma_nonzero'],flush=True)
    out['flattening']=fl
    # materialize n6 split3+3 for SVD validation and product residual
    K6split=3; # build all p for n6best and matrix
    allv=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64)
    idx=np.where(np.all((allv@np.array(K6,dtype=np.int64).T)%7==0,axis=1))[0]
    p=np.zeros(7**6); p[idx]=1/len(idx); M=p.reshape(7**3,7**3); U,s,Vt=np.linalg.svd(M,full_matrices=False); info=flatten_info(K6,6,3)
    tol=1e-12; nz=int((s>tol).sum());
    p1=M.sum(axis=1); p2=M.sum(axis=0); prod=np.outer(p1,p2); resid=float(np.max(np.abs(M-prod)))
    # marginal entropies
    def ent(v):
        v=v[v>0]; return float(-np.sum(v*np.log(v)))
    MI=ent(p1)+ent(p2)-ent(p[p>0])
    out['materialized_n6_split3_3']={'support':int(len(idx)),'matrix_shape':list(M.shape),'numerical_rank':nz,'svd_rank':int(np.sum(s>1e-10)),'singular_values_nonzero':[float(x) for x in s[s>1e-12]],'singular_values_max':float(s[0]),'singular_values_min_nonzero':float(s[nz-1]) if nz else None,'svd_gap_last_to_zero':float(s[nz-1]) if nz<len(s) else None,'MI':float(MI),'product_max_resid_materialized':resid,'formula_rank':info['rank'],'formula_MI':info['MI'],'formula_sigma':info['sigma_nonzero'],'formula_product_max_resid':info['product_max_resid']}
    print('MATERIAL n6 3+3 numerical rank',nz,'formula',info['rank'],'maxresid',resid,'formula',info['product_max_resid'],'MI',MI,info['MI'])
    out['wall']=round(time.time()-t0,2)
    with open(OUT/'tensor_factor_tests.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
