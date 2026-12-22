#!/usr/bin/env python3
"""p100-w1: exact D_B / Z_B / ranks / weight enumerators for B=n21,n24new,n30new.
W = span_F7(D_B); note W is strictly smaller than ker K_B (PodV audit).
Writes only under member dir."""
import sys, json, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent
RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
U=float(L.U)
OUT=MEM/'outputs'; OUT.mkdir(exist_ok=True)
t0=time.time()
def save_B(tag):
    if tag=='n21':
        B=L.build_B('n21')
    elif tag=='n24new':
        B3=L.build_B('n3')
        B=L.new_B_from_mix('n24new','n21',B3,np.array([1,0,0],dtype=np.int64))
    elif tag=='n30new':
        B=L.build_B('n30new')
    else: raise ValueError(tag)
    return B
rep={}
for tag in ('n21','n24new','n30new'):
    t=time.time(); B=save_B(tag)
    D=B['D'].astype(np.int8); wt=B['wt'].astype(np.int16)
    n=B['n']; Z=float(B['Z'])
    rD,piv=L.rank_rows(D.astype(np.int64)%7)
    # K rows: from factor construction. Reconstruct K_B for each
    K=None
    if tag=='n21': K=L.L.K21_NP
    elif tag=='n24new':
        Umat=np.zeros((7,3),dtype=np.int64); Umat[:,0]=(-L.TSTAR['n21'])%7
        import lib95 as M95
        from lib95 import mix_rows as _mix
        K=_mix(Umat,L.L.K21_NP,M95.K3_NP)
    else:
        from lib95 import build_D30new as _b30
        # K from build_D30new formula
        from lib95 import mix_rows as _mix
        Umat=np.zeros((7,9),dtype=np.int64); Umat[:,5]=(-L.TSTAR['n21'])%7
        # K9_NP is in lib95 namespace
        import lib95 as M95
        K=_mix(Umat,L.L.K21_NP,M95.K9_NP)
    rK,pivK=L.rank_rows(K.astype(np.int64)%7)
    KD=((K.astype(np.int64)@D.astype(np.int64).T)%7)
    orth=bool((KD==0).all())
    w=np.unique(wt,return_counts=True)
    hist={int(a):int(b) for a,b in zip(*w)}
    # W^perp = nullspace of D? W^perp = left nullspace of D (a with D a=0). dimension n-rD.
    # check: rank of [K; D] = n - dim(W^perp cap rowspaceK?) K⊂W^perp since KD=0.
    print(tag,'n',n,'D',len(D),'rankK',rK,'dimW',rD,'n-r-dimW',n-rK-rD,'K_D=0',orth,'Z',repr(Z),'wt',hist,'sec',round(time.time()-t,2),flush=True)
    rep[tag]=dict(n=n,D_size=int(len(D)),rankK=int(rK),dimW=int(rD),codim_kerK_minus_W=int(n-rK-rD),
                  K_D_gram_zero=orth,pivW=[int(x) for x in piv],pivK=[int(x) for x in pivK],
                  Z_float=Z,weight_enumerator=hist,
                  K=K.astype(int).tolist())
    np.save(OUT/f'D_{tag}.npy',D)
    np.save(OUT/f'wt_{tag}.npy',wt)
    np.save(OUT/f'K_{tag}.npy',K.astype(np.int64))
print('total sec',round(time.time()-t0,2))
(OUT/'01_build_B.json').write_text(json.dumps(rep,indent=1))
