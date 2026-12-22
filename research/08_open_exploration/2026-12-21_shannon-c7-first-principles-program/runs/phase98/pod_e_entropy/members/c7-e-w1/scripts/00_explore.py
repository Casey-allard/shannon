#!/usr/bin/env python3
"""Phase98 w1 exploration: old atom spectra n3/n6; structured coset spectra of new bases."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
P97=HERE.parents[4]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
L94=L.L
OUT=HERE.parent/"outputs"
OUT.mkdir(exist_ok=True)

def small_atom_spectrum(name):
    n=int(name[1:])
    K=L.M.FACTOR_KERNELS[n]
    r=K.shape[0]
    T=L94.ternary(n)
    Tm=L94.ternary_mod(n).astype(np.int32)
    S=(Tm@K.T.astype(np.int32))%7
    code=L94.encode_mod7(S)
    wt=(T!=0).sum(axis=1).astype(np.int16)
    rows=[]
    for c in range(7**r):
        idx=np.flatnonzero(code==c)
        if len(idx)==0:
            rows.append(dict(code=c,size=0,Rphi=None,R2=None,Z=0.0,wt_hist={}))
            continue
        st=L94.stats_D(T[idx],wt[idx],n=n)
        rows.append(dict(code=c,size=int(len(idx)),Rphi=float(st['R_phi']),R2=float(st['R2']),
                         RJ=float(st['R_J']),Rfull=float(st['R_full']),Z=float(st['Z']),
                         wt_hist={str(int(a)):int(b) for a,b in zip(*np.unique(wt[idx],return_counts=True))}))
    return dict(n=n,r=r,K=K.tolist(),cosets=rows)

def coset_coord_marginal(Aname, code, j):
    """weighted (U^wt normalized) probabilities y_j=-1,0,+1 in coset code of atom Aname."""
    n=int(Aname[1:])
    K=L.M.FACTOR_KERNELS[n]
    r=K.shape[0]
    T=L94.ternary(n)
    Tm=L94.ternary_mod(n).astype(np.int32)
    S=(Tm@K.T.astype(np.int32))%7
    cc=L94.encode_mod7(S)
    idx=np.flatnonzero(cc==code)
    wt=(T[idx]!=0).sum(axis=1).astype(np.int16)
    w=L.U**wt.astype(np.float64); Z=float(w.sum())
    yj=T[idx,j].astype(np.int64)
    return dict(code=int(code),size=int(len(idx)),Z=Z,
                p_neg=float(w[yj==-1].sum()/Z),p_zero=float(w[yj==0].sum()/Z),p_pos=float(w[yj==1].sum()/Z),
                wt_mean=float((w*wt).sum()/Z))

def code_of(Aname, vec):
    t=np.asarray(vec,dtype=np.int64)%7
    return int(L94.encode_mod7(t[None,:])[0])

def main():
    t0=time.time()
    res={}
    for name in ('n3','n6'):
        sp=small_atom_spectrum(name)
        res[name]=sp
        R=[c['Rphi'] for c in sp['cosets']]
        print(name,'coset Rphi:',[round(x,9) if x is not None else None for x in R], flush=True)
        print(name,'R0',R[0],'min',min(R),'argmin',int(np.argmin(R)),'delta',R[0]-min(R), flush=True)
        for c in sp['cosets']:
            if c['Rphi'] is not None and c['Rphi']<R[0]-1e-15:
                print('   below:',c)
    # n21 coset marginal distributions for target coords
    tstar=L.TSTAR['n21']; t12=L.TSTAR['n12']
    code_t=code_of('n21',tstar)
    codes_n21={c: code_of('n21',(c*tstar)%7) for c in range(7)}
    marg={}
    for j in (10,8,16,2,5,0):
        marg[str(j)]={str(c):coset_coord_marginal('n21',codes_n21[c],j) for c in (0,1,6,2,3,4,5)}
    res['n21_coord_marginals']=marg
    print('t*=code',code_t, 'codes',codes_n21)
    for j in (10,8,16,2,5,0):
        m0=marg[str(j)]['0']; m1=marg[str(j)]['1']; m6=marg[str(j)]['6']
        print(f'j={j} pnz coset0={m0["p_pos"]+m0["p_neg"]:.12f} coset+={m1["p_pos"]+m1["p_neg"]:.12f} coset-={m6["p_pos"]+m6["p_neg"]:.12f}')
    (OUT/'00_explore.json').write_text(json.dumps(res,indent=1))
    print('elapsed',round(time.time()-t0,2))
if __name__=='__main__': main()
