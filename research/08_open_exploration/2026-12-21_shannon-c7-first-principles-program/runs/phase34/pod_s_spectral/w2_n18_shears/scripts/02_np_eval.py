#!/usr/bin/env python3
r"""Vectorized numpy D-trie evaluation for n18 block shears; depends on s_i=phi_i.v only."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phi_c(Cr): return T.phi(Cr)
L=(1,2,3); D3=list(itertools.product([0,1,6],repeat=3)); D3L=[d for d in D3 if sum(L[i]*d[i] for i in range(3))%P==0]
v=np.array([d for d in D3L if any(d)][0],dtype=np.int64)
D6=list(itertools.product([0,1,6],repeat=6)); D9=list(itertools.product([0,1,6],repeat=9))
v6best1=[0,1,0,1,2,3]; v6best2=[1,2,2,0,5,3]; v6lead1=[1,1,2,4,6,4]; v6lead2=[5,3,2,1,5,6]
n9bestR2=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
n9bestRphi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
K15s={'n6bestR2_n9bestR2':([v6best1,v6best2],n9bestR2),'n6bestR2_n9bestRphi':([v6best1,v6best2],n9bestRphi),'n6lead_n9bestR2':([v6lead1,v6lead2],n9bestR2),'n6lead_n9bestRphi':([v6lead1,v6lead2],n9bestRphi)}
def build(rows6,rows9):
    # arrays of digit vectors and weights for each syndrome
    D6a=np.array(D6,dtype=np.int64); D9a=np.array(D9,dtype=np.int64)
    w6=U1**np.sum(D6a!=0,axis=1); w9=U1**np.sum(D9a!=0,axis=1)
    syn6=(D6a@np.array(rows6[0]) )%P*P+(D6a@np.array(rows6[1]))%P
    syn9=((D9a@np.array(rows9[0]))%P*P+(D9a@np.array(rows9[1]))%P)*P+(D9a@np.array(rows9[2]))%P
    S6=[[] for _ in range(49)]; S9=[[] for _ in range(343)]; W6=[0.0]*49; W9=[0.0]*343
    for k in range(49):
        idx=np.flatnonzero(syn6==k); S6[k]=D6a[idx]; W6[k]=float(w6[idx].sum())
    for k in range(343):
        idx=np.flatnonzero(syn9==k); S9[k]=D9a[idx]; W9[k]=float(w9[idx].sum())
    return S6,S9,W6,W9,D6a,D9a,w6,w9
# precompute weights wt and d3 component arrays
d3vals=np.array([[0,0,0],[1,1,6],[6,6,1]],dtype=np.int64); w3=U1**np.sum(d3vals!=0,axis=1)
def make_D_arrays(S6,S9,s):
    t6plus=(s[0],s[1]); t6minus=((-s[0])%P,(-s[1])%P); t9plus=(s[2],s[3],s[4]); t9minus=((-s[2])%P,(-s[3])%P,(-s[4])%P)
    # d3=0 targets0; d3=+v targets -s; d3=-v targets +s
    comps=[(0,0,0),(t6minus[0]*P+t6minus[1], (t9minus[0]*P+t9minus[1])*P+t9minus[2],1),(t6plus[0]*P+t6plus[1], (t9plus[0]*P+t9plus[1])*P+t9plus[2],2)]
    As=[];Bs=[]
    for a,b,c in comps:
        A=S6[a];B=S9[b]
        As.append(A);Bs.append(B)
    counts=[len(A)*len(B) for A,B in zip(As,Bs)]
    if any(c==0 for c in counts): return None
    m=sum(counts); d=np.empty((m,18),dtype=np.int64); i=0
    for (a,b,c),A,B,ct in zip(comps,As,Bs,counts):
        # order: for each a, all b
        AA=np.repeat(A,len(B),axis=0); BB=np.tile(B,(len(A),1)); D3p=np.tile(d3vals[c],(ct,1))
        d[i:i+ct,:6]=AA; d[i:i+ct,6:15]=BB; d[i:i+ct,15:]=D3p; i+=ct
    wt=np.sum(d!=0,axis=1); w=U1**wt
    return d,w,counts
def evald(d,w):
    w=w/w.sum(); m=len(w); code=np.zeros(m,dtype=np.int64); n=18
    EC=[]; Eneg=[]; Ephi=[]; pow7=7
    for i in range(n):
        pref=code; digit=d[:,i]; pair=pref*7+digit
        upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
        upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
        jpair=np.searchsorted(upref,upair//7)
        grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
        Csum=np.bincount(jpair,weights=grp,minlength=len(upref))
        Csum=np.clip(Csum,1.0/7.0,1.0)
        EC.append(float(np.sum(masspref*Csum)))
        Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
        # phi lookup
        ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
        code=pair
    target=float(np.sum(w*np.sum(d!=0,axis=1))*LN)
    eC=np.array(EC); RJ=-float(np.sum(np.log(eC)))-target
    Cfull=float(np.sum(w*w)); Rfull=-math.log(Cfull)-target; Ea=target/LN
    return {'Dsize':m,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':RJ,'R_full':Rfull,'Ea':Ea,'C_full':Cfull,'target':target,'EC':EC,'Eneg':Eneg,'Ephi':Ephi}
if __name__=='__main__':
    for nm,(r6,r9) in K15s.items():
        S6,S9,W6,W9,*_=build(r6,r9); s=[0,0,0,0,0]; d,w,c=make_D_arrays(S6,S9,s); t=time.time(); r=evald(d,w)
        print(nm,'D',len(d),'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'sec',round(time.time()-t,4),flush=True)
    S6,S9,W6,W9,*_=build(*K15s['n6bestR2_n9bestR2']); rng=np.random.default_rng(1)
    ts=[]
    for trial in range(10):
        s=rng.integers(0,P,size=5).tolist(); t=time.time(); d,w,c=make_D_arrays(S6,S9,s); r=evald(d,w); ts.append((len(d),time.time()-t,r['R2'],r['R_phi']))
    print('random np (D,sec,R2,Rphi):',ts,flush=True)
