#!/usr/bin/env python3
r"""Phase51: n18 D141 shears/twists: K18 rows=(K12_i|Phi_i)i1..4 +(0|K6 rows); evaluate Rphi."""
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
  jpair=np.searchsorted(upref,upair//7); grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
  Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
  EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
  ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); eC=np.array(EC)
 return {'Dsize':mlen,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':-float(np.sum(np.log(eC)))-target,'R_full':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'C_full':float(np.sum(w*w))}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
K12=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
for r in K12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[oi[bd[c]:bd[c+1]]] for c in range(P**4)]
ker=S[0]; print('K12 kernel size',len(ker),'avg S',len(D12box)/(P**4),flush=True)
K6s={'K6min':[[0,0,0,1,2,3],[3,1,2,0,0,1]],'K6star':[[0,2,3,1,1,0],[1,5,3,2,0,2]],'K6bestR2':[[0,1,0,1,2,3],[1,2,2,0,5,3]]}
out={'K12_rows':K12.tolist(),'D12':len(ker),'baselines':{},'twist_search':{}}
def buildD(Phi,D6):
 # Phi 4x6 array; targets t_i=-Phi_i.d6; code base7
 comps=[]
 for d6 in D6:
  t=(-(Phi@d6))%P; code=0
  for x in t: code=code*P+int(x)
  G=S[code]
  if len(G): comps.append(np.concatenate([G,np.tile(d6,(len(G),1))],axis=1))
 if not comps: return None
 return np.concatenate(comps,axis=0)
for nm,K6 in K6s.items():
 D6=kern(K6,6); Phi=np.zeros((4,6),dtype=np.int64); D=buildD(Phi,D6); w=U1**np.sum(D!=0,axis=1); r=evald(D,w,18); out['baselines'][nm]={'D6':len(D6),'D18':len(D),'Rphi':r['R_phi'],'R2':r['R2'],'expected_additive_Rphi':.5692533082091198+(K6s[nm] is not None)*0,'R_J':r['R_J'],'R_full':r['R_full'],'Ea':r['Ea']}; print('baseline',nm,'D',len(D),'Rphi',r['R_phi'],'R2',r['R2'],flush=True)
# use K6min for twist search
K6=K6s['K6min']; D6=kern(K6,6); rng=np.random.default_rng(20261251)
def evPhi(Phi):
 D=buildD(np.array(Phi,dtype=np.int64),D6); w=U1**np.sum(D!=0,axis=1); r=evald(D,w,18); return D,r
baseD,baseR=evPhi(np.zeros((4,6),dtype=np.int64)); print('twist base Rphi',baseR['R_phi'],'D',len(baseD),flush=True)
best=(baseR['R_phi'],np.zeros((4,6),dtype=np.int64),baseR,len(baseD)); bestR2=(baseR['R2'],np.zeros((4,6),dtype=np.int64),baseR); ev=0; t0=time.time()
# random general Phi and structured rank1 Phi=s w^T
for trial in range(90):
    if trial%2==0:
        Phi=rng.integers(0,P,size=(4,6)); kind='general'
    else:
        wvec=rng.integers(0,P,size=6); svec=rng.integers(0,P,size=4); Phi=(svec[:,None]*wvec[None,:])%P; kind='rank1'
    D,r=evPhi(Phi); ev+=1
    if r['R_phi']<best[0]-1e-14: best=(r['R_phi'],Phi.copy(),r,len(D)); print('new best phi',best[0],'kind',kind,'D',len(D),flush=True)
    if r['R2']<bestR2[0]-1e-14: bestR2=(r['R2'],Phi.copy(),r)
print('random done ev',ev,'bestRphi',best[0],'bestR2',bestR2[0],'sec',round(time.time()-t0,1),flush=True)
# local coordinate descent on best Phi: single-entry changes
Phi=best[1].copy(); cur=best[2]; steps=0
for step in range(4):
    if time.time()-t0>55: break
    b=(cur['R_phi'],None,None,None)
    for i in range(4):
        for j in range(6):
            old=Phi[i,j]
            for v in range(P):
                if v==old: continue
                P2=Phi.copy(); P2[i,j]=v; D,r=evPhi(P2); ev+=1
                if r['R_phi']<b[0]-1e-14: b=(r['R_phi'],P2,r,len(D))
    if b[1] is None: break
    cur=b[2]; Phi=b[1]; steps+=1; best=(b[0],Phi.copy(),cur,b[3]); print('hill step',step,'Rphi',b[0],'D',b[3],flush=True)
# verify best hitting/rank for K18 rows
K18rows=[list(K12[i])+list(map(int,Phi[i])) for i in range(4)]+[[0]*12+list(K6[0]),[0]*12+list(K6[1])]
coeff=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64); V=(coeff@np.array(K18rows,dtype=np.int64))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; hitok=bool(ok.all()); bad=int(np.sum(~ok)); rank=T.rank_mod([list(map(int,r)) for r in K18rows],18)
out['twist_search']={'K6':'K6min','evals':ev,'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'Phi':best[1].tolist(),'D':len(buildD(best[1],D6)),'R2':best[2]['R2'],'R_J':best[2]['R_J'],'R_full':best[2]['R_full'],'Ea':best[2]['Ea']},'best_R2':{'value':bestR2[0],'Phi':bestR2[1].tolist(),'R_phi':bestR2[2]['R_phi']},'best_K18_rows':K18rows,'rank':rank,'hitting':hitok,'hitting_bad':bad,'hill_steps':steps}
print('BEST',out['twist_search']['best_Rphi'],'rank',rank,'hit',hitok,'bad',bad,'DONE',flush=True)
json.dump(out,open(OUT/'01_twists.json','w'),indent=2,default=lambda z:int(z) if isinstance(z,np.integer) else str(z))
