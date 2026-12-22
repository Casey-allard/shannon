#!/usr/bin/env python3
r"""Phase46 local moves around Phase45 D171 record R2 .0132830642853."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n=12):
    w=np.asarray(w,float); w=w/w.sum(); mlen=len(w); code=np.zeros(mlen,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
    for i in range(n):
        pref=code; digit=D[:,i]; pair=pref*7+digit
        upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
        upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
        jpair=np.searchsorted(upref,upair//7)
        grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
        Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
        EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
        ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
        code=pair
    target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); eC=np.array(EC)
    return {'Dsize':mlen,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':-float(np.sum(np.log(eC)))-target,'R_full':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'C_full':float(np.sum(w*w))}
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
    K=np.array(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
    for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
    pairs=[]
    for j,c in enumerate(cR.tolist()):
        t=c; ds=[0]*4
        for q in range(3,-1,-1): ds[q]=t%7; t//=7
        need=0
        for q in range(4): need=need*7+((-ds[q])%7)
        if need in by:
            for i in by[need]: pairs.append((i,j))
    D=np.empty((len(pairs),12),dtype=np.int64)
    for q,(i,j) in enumerate(pairs): D[q,:6]=D6arr[i]; D[q,6:]=D6arr[j]
    return D
coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
def hit(K):
    V=(coeff@K)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
w45=json.load(open(root/'phase45/pod_s_spectral/w2_more_shears/outputs/03_final_witnesses.json'))
K=np.array(w45['best_R2']['K12_rows'],dtype=np.int64); D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w); print('start D171 R2',base['R2'],'Rphi',base['R_phi'],'D',len(D),'hit',hit(K),'rank',T.rank_mod(K.tolist(),12),flush=True)
out={'start':{k:base[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target','Dsize']},'start_K':K.tolist()}; bestR2=(base['R2'],K.tolist(),base); bestPhi=(base['R_phi'],K.tolist(),base); evals=0; t0=time.time()
# greedy single swaps from K
cur=K; curr=base
for step in range(6):
    b=(curr['R2'],None,None); bp=(curr['R_phi'],None,None)
    for a in range(12):
        for bb in range(a+1,12):
            p=list(range(12)); p[a],p[bb]=p[bb],p[a]; K2=cur[:,p]; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); evals+=1
            if rr['R2']<b[0]-1e-14: b=(rr['R2'],K2,rr)
            if rr['R_phi']<bp[0]-1e-14: bp=(rr['R_phi'],K2,rr)
            if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],K2.tolist(),rr)
            if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],K2.tolist(),rr)
    if b[1] is None: break
    cur=b[1]; curr=b[2]; print('swap step',step,'R2',curr['R2'],'Rphi',curr['R_phi'],flush=True)
out['swap_steps']=evals; out['best_R2']={'value':bestR2[0],'K':bestR2[1],**{k:bestR2[2][k] for k in ['Dsize','R_phi','R_J','R_full','Ea','target','C_full']}}; out['best_Rphi']={'value':bestPhi[0],'K':bestPhi[1],**{k:bestPhi[2][k] for k in ['Dsize','R2','R_J','R_full']}}
print('after swaps',out['best_R2']['value'],out['best_Rphi']['value'],flush=True)
# single-entry edits on bestR2 K
Kuse=np.array(bestR2[1],dtype=np.int64); ed=[]; hitcnt=0; rankok=0
for i in range(4):
    for j in range(12):
        for val in range(P):
            if val==Kuse[i,j]: continue
            K2=Kuse.copy(); K2[i,j]=val
            if T.rank_mod(K2.tolist(),12)!=4: continue
            rankok+=1; ok,bad=hit(K2)
            if not ok: continue
            hitcnt+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); ed.append({'edit':[i,j,val],'D':len(D2),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full']})
ed.sort(key=lambda z:z['R2']); out['edits']={'rank_ok':rankok,'hitting':hitcnt,'tested':len(ed),'best_R2':ed[0] if ed else None,'top_R2':ed[:8]}; ed.sort(key=lambda z:z['R_phi']); out['edits']['best_Rphi']=ed[0] if ed else None
print('edits', {k:v for k,v in out['edits'].items() if k not in ['top_R2']},flush=True)
# verify best overall
bK=np.array(out['edits']['best_R2'].get('K',[])) if 'K' in out['edits']['best_R2'] else None
out['best_after_edits']={'R2':out['edits']['best_R2']['R2'],'R_phi':out['edits']['best_R2']['R_phi'],'D':out['edits']['best_R2']['D'],'edit':out['edits']['best_R2']['edit'],'on_K':Kuse.tolist()}
out['seconds']=round(time.time()-t0,1)
json.dump(out,open(OUT/'01_D171_local.json','w'),indent=2); print('DONE',flush=True)
