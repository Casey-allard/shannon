#!/usr/bin/env python3
r"""Phase37 same-K coset-simplex mixture evaluator for n9 crystal K9.
p(y)=q_{coset(y)}/H, H=K^perp, 343 cosets Q=F7^3. Sparse q supported on k cosets:
row conditionals depend on d offsets in k cosets only -> fast exact evaluator."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN; TH=7/(1+2*U1); m=TH**(-9); H=7**6; Ztarget=H*m
# D9 digits weights syndrome
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64); W9=U1**np.sum(D9!=0,axis=1); wt9=np.sum(D9!=0,axis=1)
cos_digits=np.array([[(c//(49))%7,(c//7)%7,c%7] for c in range(343)],dtype=np.int64)
K0=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
K1=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def make_K(rows):
    syn=np.zeros(len(D9),dtype=np.int64); digs=np.zeros((len(D9),3),dtype=np.int64)
    for j,r in enumerate(rows):
        vals=(D9@np.array(r,dtype=np.int64))%P; digs[:,j]=vals
    code=digs[:,0]*49+digs[:,1]*7+digs[:,2]
    return digs,code
def row_stats(d,w):
    # prefix DP over d digits (len9) with raw weights w; return EC,Eneg,Ephi,Cfull,Eadj
    w=w/w.sum(); mlen=len(w); code=np.zeros(mlen,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
    for i in range(9):
        pref=code; digit=d[:,i]; pair=pref*7+digit
        upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
        upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
        jpair=np.searchsorted(upref,upair//7)
        grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
        Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
        EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
        ph=np.array([phic(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
        code=pair
    return {'EC':EC,'Eneg':Eneg,'Ephi':Ephi,'Cfull':float(np.sum(w*w)),'Eadj':float(np.sum(w*wt9[:0]))}
# NOTE Eadj must use selected digits weights; compute in eval function
def evaluate_q(q, syn_digits, Kname='K'):
    # q dict coset index -> weight (sums1); support S
    items=[(a,float(w)) for a,w in q.items() if w>1e-16]; tot=sum(w for a,w in items); items=[(a,w/tot) for a,w in items]
    sumEneg=np.zeros(9); sumEphi=np.zeros(9); sumneglnEC=0.0; sumCfull=0.0; sumEadj=0.0; ECavg=np.zeros(9); Zs=[]
    for a,qa in items:
        ad=cos_digits[a]
        shifted=(syn_digits+ad[None,:])%P
        codes=shifted[:,0]*49+shifted[:,1]*7+shifted[:,2]
        qarr=np.zeros(343); 
        for aa,ww in q.items(): qarr[aa]=ww
        qarr=qarr/qarr.sum()
        w=qarr[codes]*W9; mask=w>0
        if not np.any(mask): return None
        d=D9[mask]; ww=w[mask]; wt=wt9[mask]
        Z=float(ww.sum()); Zs.append(Z)
        ww=ww/Z
        # prefix DP using local ww; also Eadj and Cfull
        code=np.zeros(len(ww),dtype=np.int64); EC=[];Eneg=[];Ephi=[]
        for i in range(9):
            pref=code; digit=d[:,i]; pair=pref*7+digit
            upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=ww)
            upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=ww)
            jpair=np.searchsorted(upref,upair//7)
            grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
            Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
            EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
            ph=np.array([phic(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
            code=pair
        EC=np.array(EC); Eneg=np.array(Eneg); Ephi=np.array(Ephi)
        sumEneg+=qa*Eneg; sumEphi+=qa*Ephi; sumneglnEC+=qa*(-float(np.sum(np.log(EC)))); ECavg+=qa*EC
        sumCfull+=qa*float(np.sum(ww*ww)); sumEadj+=qa*float(np.sum(ww*wt))
    target=sumEadj*LN; R2=float(np.sum(sumEneg)-target); Rphi=float(np.sum(sumEphi)-target); RJ=sumneglnEC-target; Rfull=-math.log(sumCfull)-target; Ea=sumEadj
    return {'support':[a for a,w in items],'weights':[w for a,w in items],'Z':Zs,'Z_expected':Ztarget,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'Ea':Ea,'target':target,'EC':ECavg.tolist(),'C_full':sumCfull}
if __name__=='__main__':
    for nm,Krows,known in [('C0',K0,.006290758767103055),('C1',K1,.26145148765)]:
        digs,code=make_K(Krows); syn=digs
        t=time.time(); r=evaluate_q({0:1.0},syn); print(nm,'delta', {k:r[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full']},'Z',r['Z'],'Zexp',Ztarget,'knownR2',known,'sec',round(time.time()-t,2),flush=True)
        # time 5 coset mixture
        rng=np.random.default_rng(3); sup=rng.choice(343,5,replace=False).tolist(); ws=rng.dirichlet(np.ones(5)); q={int(a):float(w) for a,w in zip(sup,ws)}
        t=time.time(); r=evaluate_q(q,syn); print(nm,'5mix', {k:r[k] for k in ['R2','R_phi','R_J','R_full']},'sec',round(time.time()-t,2),flush=True)
