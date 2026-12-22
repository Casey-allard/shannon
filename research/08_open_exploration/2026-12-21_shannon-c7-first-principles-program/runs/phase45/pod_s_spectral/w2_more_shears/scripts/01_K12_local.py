#!/usr/bin/env python3
r"""Phase45: K12 bestgap witness local edits/permutations; validate R2 .04042893361482491."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n):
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
# MITM D12
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
    K=np.array(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P
    cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]
    by={}
    for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
    pairs=[]
    for j,c in enumerate(cR.tolist()):
        ccR=(c//343,(c//49)%7,(c//7)%7,c%7); need=(-ccR[0]%7)*343+(-ccR[1]%7)*49+(-ccR[2]%7)*7+(-ccR[3]%7)
        if need in by:
            for i in by[need]: pairs.append((i,j))
    if not pairs: return np.zeros((0,12),dtype=np.int64)
    D=np.empty((len(pairs),12),dtype=np.int64)
    for q,(i,j) in enumerate(pairs): D[q,:6]=D6arr[i]; D[q,6:]=D6arr[j]
    return D
def hit(K,n):
    co=np.array(list(itertools.product(range(7),repeat=K.shape[0])),dtype=np.int64); V=(co@K)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
K9=np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64); s=[4,2,2]
K=np.zeros((4,12),dtype=np.int64); K[:3,:9]=K9; K[0,9]=s[0];K[1,9]=s[1];K[2,9]=s[2]; K[3,9:]=[1,2,3]
D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w,12); print('WITNESS base D',len(D),'R2',base['R2'],'Rphi',base['R_phi'],flush=True)
out={'witness_K12':K.tolist(),'s':s,'D':len(D),'baseline':{k:base[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target']}}
# coordinate swaps on saved D
bestR2=(base['R2'],list(range(12)),base); bestPhi=(base['R_phi'],list(range(12)),base); ev=1; t0=time.time()
for a in range(12):
    for b in range(a+1,12):
        perm=list(range(12)); perm[a],perm[b]=perm[b],perm[a]; rr=evald(D[:,perm],w,12); ev+=1
        if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],perm,rr)
        if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],perm,rr)
out['perm_swaps']={'evals':ev-1,'seconds':round(time.time()-t0,2),'best_R2':bestR2[0],'best_R2_perm':bestR2[1],'best_R2_Rphi':bestR2[2]['R_phi'],'best_Rphi':bestPhi[0],'best_Rphi_perm':bestPhi[1],'best_Rphi_R2':bestPhi[2]['R2']}
print('perm',out['perm_swaps'],flush=True); json.dump(out,open(OUT/'01_K12_local.json','w'),indent=2)
# single-entry edits K12
t0=time.time(); edits=[]; hitcnt=0; rankok=0; bestE={'R2':(base['R2'],None,None),'R_phi':(base['R_phi'],None,None)}
for i in range(4):
    for j in range(12):
        for val in range(P):
            if val==K[i,j]: continue
            K2=K.copy(); K2[i,j]=val
            if T.rank_mod(K2.tolist(),12)!=4: continue
            rankok+=1; ok,bad=hit(K2,12)
            if not ok: continue
            hitcnt+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,12); rec={'edit':[i,j,val],'D':len(D2),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full']}
            edits.append(rec); 
            if rr['R2']<bestE['R2'][0]-1e-14: bestE['R2']=(rr['R2'],K2.tolist(),rr)
            if rr['R_phi']<bestE['R_phi'][0]-1e-14: bestE['R_phi']=(rr['R_phi'],K2.tolist(),rr)
    if time.time()-t0>50: print('edit budget time at i',i,flush=True); break
out['edits']={'rank_ok':rankok,'hitting':hitcnt,'tested':len(edits),'seconds':round(time.time()-t0,1),'best_R2':bestE['R2'][0],'best_R2_K':bestE['R2'][1],'best_R2_Rphi':bestE['R2'][2]['R_phi'] if bestE['R2'][2] else None,'best_Rphi':bestE['R_phi'][0],'best_Rphi_K':bestE['R_phi'][1],'best_Rphi_R2':bestE['R_phi'][2]['R2'] if bestE['R_phi'][2] else None}
# top 10 edits by R2 and Rphi
edits.sort(key=lambda z:z['R2']); out['edits']['top_R2']=edits[:10]; edits.sort(key=lambda z:z['R_phi']); out['edits']['top_Rphi']=edits[:5]
json.dump(out,open(OUT/'01_K12_local.json','w'),indent=2); print('edits summary', {k:v for k,v in out['edits'].items() if k not in ['top_R2','top_Rphi']},flush=True); print('DONE',flush=True)
