#!/usr/bin/env python3
r"""Phase34 setup: block-diagonal K15 = K6 + K9, shear φ. D3L={0,±v}, so only
s_i=φ_i.v (i=1..5) matter; precompute syndrome maps S6,S9 and benchmark eval."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
L=(1,2,3); D3=list(itertools.product([0,1,6],repeat=3)); D3L=[d for d in D3 if sum(L[i]*d[i] for i in range(3))%P==0]
print('D3L',D3L,flush=True)
D6=list(itertools.product([0,1,6],repeat=6)); D9=list(itertools.product([0,1,6],repeat=9))
# basis vectors
v6best1=[0,1,0,1,2,3]; v6best2=[1,2,2,0,5,3]
v6lead1=[1,1,2,4,6,4]; v6lead2=[5,3,2,1,5,6]
n9bestR2=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
n9bestRphi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
K15s={
 'n6bestR2_n9bestR2':([v6best1,v6best2],n9bestR2),
 'n6bestR2_n9bestRphi':([v6best1,v6best2],n9bestRphi),
 'n6lead_n9bestR2':([v6lead1,v6lead2],n9bestR2),
 'n6lead_n9bestRphi':([v6lead1,v6lead2],n9bestRphi),
}
def build_maps(rows6,rows9):
    S6=[[] for _ in range(P*P)]
    for d in D6:
        syn=(sum(rows6[0][i]*d[i] for i in range(6))%P,sum(rows6[1][i]*d[i] for i in range(6))%P)
        S6[syn[0]*P+syn[1]].append(d)
    S9=[[] for _ in range(P**3)]
    for d in D9:
        syn=(sum(rows9[0][i]*d[i] for i in range(9))%P,sum(rows9[1][i]*d[i] for i in range(9))%P,sum(rows9[2][i]*d[i] for i in range(9))%P)
        S9[(syn[0]*P+syn[1])*P+syn[2]].append(d)
    return S6,S9
def getD(S6,S9,s):
    # s length5; components d3=0,+v,−v where v=D3L[1] or find
    v=[d for d in D3L if any(d)][0]
    D=[]
    for d3,sgn in [(tuple([0,0,0]),0),(v,1),(tuple((-x)%P for x in v),-1)]:
        if sgn==0:
            t6=(0,0); t9=(0,0,0)
        else:
            # target = -sgn*s_i
            t6=((-sgn*s[0])%P,(-sgn*s[1])%P); t9=((-sgn*s[2])%P,(-sgn*s[3])%P,(-sgn*s[4])%P)
        A=S6[t6[0]*P+t6[1]]; B=S9[(t9[0]*P+t9[1])*P+t9[2]]
        for a in A:
            for b in B: D.append(tuple(a)+tuple(b)+d3)
    return D
# benchmark φ=0 for key a
for nm,(r6,r9) in K15s.items():
    S6,S9=build_maps(r6,r9); t=time.time(); D=getD(S6,S9,[0,0,0,0,0]); ev=T.eval_D(D)
    print(nm,'D0',len(D),'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'evalsec',round(time.time()-t,3),flush=True)
# random benchmark for key a
nm='n6bestR2_n9bestR2'; S6,S9=build_maps(*K15s[nm]); rng=np.random.default_rng(1); ts=[]
for trial in range(5):
    s=rng.integers(0,P,size=5).tolist(); t=time.time(); D=getD(S6,S9,s); ev=T.eval_D(D); ts.append((len(D),time.time()-t,ev['R2'],ev['R_phi']))
print('random samples (D,sec,R2,Rphi):',ts,flush=True)
