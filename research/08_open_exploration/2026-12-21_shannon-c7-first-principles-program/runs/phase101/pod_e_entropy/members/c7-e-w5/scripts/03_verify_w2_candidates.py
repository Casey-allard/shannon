#!/usr/bin/env python3
"""Evaluate every w2 heuristic-search candidate t (greedy-basis coords) exactly
on canonical D_B after transforming to pivot-coordinate functionals."""
import sys,json,glob
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_lib as A
W2=Path(__file__).resolve().parent.parent.parent/'c7-e-w2'
INV7=[0,1,4,5,2,3,6]
def inv_mod7(M):
    n=len(M); aug=np.concatenate([M.astype(np.int64)%7,np.eye(n,dtype=np.int64)],axis=1)%7
    for c in range(n):
        pr=c+int(np.flatnonzero(aug[c:,c])[0]); aug[[c,pr]]=aug[[pr,c]]
        aug[c]=aug[c]*INV7[int(aug[c,c])]%7
        for r in range(n):
            if r!=c and aug[r,c]: aug[r]=(aug[r]-aug[r,c]*aug[c])%7
    return aug[:,n:]%7
def trans(tag,tg):
    # w2's own Phase100 D array row ordering (independent from w1's)
    P100W2=Path(__file__).resolve().parents[5]/'phase100/pod_e_entropy/members/c7-e-w2/outputs'
    Dn=np.load(P100W2/f'D_{tag}.npz')['D'].astype(np.int64)%7
    sd=np.where(Dn>3,Dn-7,Dn)
    G=np.load(W2/'outputs'/f'greedy_{tag}.npz')
    Bmat=sd[G['basis_rows']]%7; piv=G['piv']
    Binv=inv_mod7(Bmat[:,piv])
    return (Binv@np.array(tg,dtype=np.int64))%7
out={}
for f in sorted(glob.glob(str(W2/'outputs/search_*.json'))):
    d=json.loads(Path(f).read_text()); tag=d['inst'].split('_')[-1].replace('.txt','')
    tp=trans(tag,d['t'])%7
    ex=A.distribution(tag,tp,exact=True)
    g21=str(A.exact_gain('n21',ex['p_plus'],ex['p2'],ex['p3'])); g12=str(A.exact_gain('n12',ex['p_plus'],ex['p2'],ex['p3']))
    rec=dict(file=Path(f).name,mode=d['mode'],t_pivot=[int(x) for x in tp],reported_pp=d['pp'],exact_p_plus=ex['p_plus'],exact_p2=ex['p2'],exact_p3=ex['p3'],
             reported_G21=d['G21'],exact_G21=g21,reported_G12=d['G12'],exact_G12=g12,
             diff_pp=abs(float(ex['p_plus'])-d['pp']),diff_G21=abs(float(g21)-d['G21']),
             below_pstar=float(ex['p_plus'])<A.PSTAR)
    out[Path(f).name]=rec
    print(Path(f).name,'pp',ex['p_plus'][:22],'diff',rec['diff_pp'],'G21',g21[:22],'diffG',rec['diff_G21'],'below',rec['below_pstar'])
(Path(__file__).resolve().parent.parent/'outputs'/'03_w2_candidates.json').write_text(json.dumps(out,indent=1))
