#!/usr/bin/env python3
r"""Phase36 setup: K18 block-diagonal candidates, shears s∈F7^6 to K21; numpy D-trie."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
L=(1,2,3); L3=[1,2,3]; L9=[0,0,0,0,0,0,1,2,3]; D3=np.array(list(itertools.product([0,1,6],repeat=3)),dtype=np.int64); d3vals=np.array([[0,0,0],[1,1,6],[6,6,1]],dtype=np.int64); w3=U1**np.sum(d3vals!=0,axis=1)
n9bestR2=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
n9bestRphi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
n6best=[ [0,1,0,1,2,3],[1,2,2,0,5,3] ]  # basis rows v6
n6lead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
K9_leadK6plusline=[n6lead[0]+[0,0,0],n6lead[1]+[0,0,0],L9]  # 3x9
L6=[4,2,1,4,3,0]; L6b=[4,3,1,1,0,2]; K9_Kstar=[L6+[0,0,0],L6b+[0,0,0],L9]  # 3x9
def pad_make(blocks):
    # blocks list (rows_b as list length m); flatten into K18 basis rows length18
    rows=[]; off=0
    for bs in blocks:
        for r in bs: rows.append([0]*off+list(r)+[0]*(18-off-len(r)))
        off+=len(bs[0])
    assert off==18 and len(rows)==6
    return rows
# K18 candidates blocks and known baseline data
K18s={
 'n9bestR2_x2':[n9bestR2,n9bestR2],
 'n6bestR2_n9bestRphi_line':[n6best,n9bestRphi,[L3]],
 'n9bestR2_n9bestRphi':[n9bestR2,n9bestRphi],
 'leadK6line_Kst la_placeholder':None,
 'n6bestR2_n9bestR2_line':[n6best,n9bestR2,[L3]],
}
K18s['n9leadK6line_x_n9Kstarline']=[K9_leadK6plusline,K9_Kstar]
del K18s['leadK6line_Kst la_placeholder']
def make_blocks(blocklist):
    # blocklist each is a list of basis rows of a component K; block size=len(row)
    # For K18 blocks: component rows count k may be < block dimension m (e.g. line block has1 row length3)
    blocks=[]
    for bs in blocklist: blocks.append([np.array(r,dtype=np.int64) for r in bs])
    return blocks
def build_K18(blocklist):
    blocks=make_blocks(blocklist); rows=pad_make(blocklist)
    # for each block precompute syndrome maps: syndrome space P^k -> list of ternary arrays length m
    info=[]
    for bs in blocks:
        k=len(bs); m=bs[0].shape[0]
        Dm=np.array(list(itertools.product([0,1,6],repeat=m)),dtype=np.int64)
        # syndrome integer code base7
        syn=np.zeros(len(Dm),dtype=np.int64)
        for j in range(k):
            syn=syn*P+(Dm@bs[j])%P
        nS=P**k; lists=[None]*nS
        for code in range(nS):
            idx=np.flatnonzero(syn==code)
            lists[code]=Dm[idx]
        info.append({'k':k,'m':m,'lists':lists})
    return rows,info
def make_D(rows,info,s):
    # rows basis6x18; s len6; blocks correspond rows slices in order
    comps=[]
    for c in range(3):
        ptr=0; arrs=[]; wts=[]; off=0
        for bi,bl in enumerate(info):
            k=bl['k']; slic=s[ptr:ptr+k]; ptr+=k
            if c==0: targets=[0]*k
            elif c==1: targets=[(-x)%P for x in slic]
            else: targets=[x%P for x in slic]
            code=0
            for t in targets: code=code*P+t
            arr=bl['lists'][code]
            if len(arr)==0: return None
            arrs.append(arr); off+=bl['m']
        # product arrays over blocks
        m_total=sum(bl['m'] for bl in info)
        total=1
        for a in arrs: total*=len(a)
        if total==0: return None
        # build via kron-style
        d=np.zeros((total,m_total+3),dtype=np.int64); cur=0
        # simpler multi-index product using repeat/tile sequential and concatenate columns
        mats=[]; count=1
        for a in arrs:
            mats.append(a)
        # construct rows: index decomposition with first block slowest
        # use meshgrid? loop blocks: tile previous and repeat new
        dpart=None
        for a in arrs:
            n=len(a); prev=1 if dpart is None else len(dpart)
            if dpart is None: dpart=a.copy()
            else:
                # each previous row repeated n times, then tile a prev times
                dpart=np.concatenate([np.tile(dpart,(n,1))[k*prev:(k+1)*prev] if False else np.repeat(dpart,n,axis=0), np.tile(a,(prev,1))],axis=1)
        d[:, :m_total]=dpart
        d[:, m_total:]=np.tile(d3vals[c],(total,1))
        comps.append(d)
    if len(comps)==0: return None
    d=np.concatenate(comps,axis=0); wt=np.sum(d!=0,axis=1); w=U1**wt
    return d,w
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(d,w):
    w=w/w.sum(); m=len(w); code=np.zeros(m,dtype=np.int64); n=21
    EC=[]; Eneg=[]; Ephi=[]
    for i in range(n):
        pref=code; digit=d[:,i]; pair=pref*7+digit
        upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
        upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
        jpair=np.searchsorted(upref,upair//7)
        grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
        Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
        EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
        ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
        code=pair
    target=float(np.sum(w*np.sum(d!=0,axis=1))*LN); eC=np.array(EC)
    RJ=-float(np.sum(np.log(eC)))-target; Cfull=float(np.sum(w*w)); Rfull=-math.log(Cfull)-target; Ea=target/LN
    return {'Dsize':m,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':RJ,'R_full':Rfull,'Ea':Ea,'C_full':Cfull,'target':target,'EC':EC,'Eneg':Eneg,'Ephi':Ephi}
if __name__=='__main__':
    for nm,bl in K18s.items():
        rows,info=build_K18(bl); s=[0]*6; d,w=make_D(rows,info,s); t=time.time(); r=evald(d,w) if d is not None else None
        print(nm,'D0',len(d) if d is not None else None,'R2',r['R2'] if r else None,'Rphi',r['R_phi'] if r else None,'RJ',r['R_J'] if r else None,'sec',round(time.time()-t,3),flush=True)
    # random benchmark first key
    nm='n9bestR2_x2'; rows,info=build_K18(K18s[nm]); rng=np.random.default_rng(1); ts=[]
    for tr in range(5):
        s=rng.integers(0,P,size=6).tolist(); t=time.time(); d,w=make_D(rows,info,s); r=evald(d,w) if d is not None else None; ts.append((len(d) if d is not None else None,round(time.time()-t,3),round(r['R2'],5) if r else None,round(r['R_phi'],5) if r else None))
    print('random',ts)
