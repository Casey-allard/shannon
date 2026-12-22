#!/usr/bin/env python3
r"""Phase52: D141->n15 all2401 shears; n18 twists other K6s/two-lines; additive baselines."""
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
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([T.phi(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w))}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
K12=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
for r in K12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[oi[bd[c]:bd[c+1]]] for c in range(P**4)]
v=np.array([1,1,6],dtype=np.int64); d3=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]
baseD=np.concatenate([S[0],np.zeros((len(S[0]),3),dtype=np.int64)],axis=1)
out={'K12':K12.tolist(),'D12':len(S[0])}
# all2401 n15 shears
t0=time.time(); bestR=(1e9,None); bestP=(1e9,None); base=None
for idx,s in enumerate(itertools.product(range(P),repeat=4)):
 cn=0;cp=0
 for d in s: cn=cn*P+((-d)%P)
 for d in s: cp=cp*P+d
 A1=S[cn];A2=S[cp]; D=np.concatenate([baseD,np.concatenate([A1,np.tile(d3[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3[2],(len(A2),1))],axis=1)],axis=0)
 w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,15)
 if idx==0: base={'s':list(s),**{k:rr[k] for k in ['D','R2','Rphi','RJ','Rfull','Ea','target','Cfull']}}
 if rr['R2']<bestR[0]: bestR=(rr['R2'],list(s),rr)
 if rr['Rphi']<bestP[0]: bestP=(rr['Rphi'],list(s),rr)
out['n15_D141_shears']={'tested':2401,'seconds':round(time.time()-t0,1),'split':base,'best_R2':{'value':bestR[0],'s':bestR[1],**{k:bestR[2][k] for k in ['D','Rphi','RJ','Rfull','Ea']}},'best_Rphi':{'value':bestP[0],'s':bestP[1],**{k:bestP[2][k] for k in ['D','R2','RJ','Rfull','Ea']}}}
print('N15 DONE',out['n15_D141_shears'],flush=True)
# n18 twists with other K6s
K6s={'K6star':[[0,2,3,1,1,0],[1,5,3,2,0,2]],'K6bestR2':[[0,1,0,1,2,3],[1,2,2,0,5,3]],'two_lines':[[1,2,3,0,0,0],[0,0,0,1,2,3]]}
out['baselines']={}
def buildD(Phi,D6):
 comps=[]
 for d6 in D6:
  t=(-(Phi@d6))%P; code=0
  for x in t: code=code*P+int(x)
  G=S[code]
  if len(G): comps.append(np.concatenate([G,np.tile(d6,(len(G),1))],axis=1))
 return np.concatenate(comps,axis=0) if comps else None
rng=np.random.default_rng(20261252)
for nm,K6 in K6s.items():
 D6=kern(K6,6); Phi=np.zeros((4,6),dtype=np.int64); D=buildD(Phi,D6); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,18)
 out['baselines'][nm]={'D6':len(D6),'D18':len(D),'Phi':Phi.tolist(),**{k:rr[k] for k in ['R2','Rphi','RJ','Rfull','Ea','target','Cfull']}}
 best=(rr['Rphi'],Phi.copy(),rr,len(D)); ev=0
 for tr in range(40):
  if tr%2==0: P2=rng.integers(0,P,size=(4,6))
  else:
   wv=rng.integers(0,P,size=6);sv=rng.integers(0,P,size=4);P2=(sv[:,None]*wv[None,:])%P
  rr2=evald(buildD(P2,D6),U1**np.sum(buildD(P2,D6)!=0,axis=1),18); ev+=1
  if rr2['Rphi']<best[0]-1e-14: best=(rr2['Rphi'],P2.copy(),rr2,None);print('improved',nm,best[0],flush=True)
 out['baselines'][nm]['twist_random']={'evals':ev,'best_Rphi':best[0],'baseline_Rphi':rr['Rphi'],'best_Phi':best[1].tolist(),'R2_at_best':best[2]['R2']}
 print('TWIST',nm,'baseline',rr['Rphi'],'best',best[0],flush=True)
json.dump(out,open(OUT/'01_broad_families.json','w'),indent=2); print('ALL DONE',flush=True)
