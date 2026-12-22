#!/usr/bin/env python3
r"""Phase61 optimize coordinate orders/local edits around D153 n12 Rphi record."""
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
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC,'Ephi':Ephi,'Eneg':Eneg}
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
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
 V=(coeff@(np.asarray(K,dtype=np.int64)%P))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
K=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64)
D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w); print('BASE D',len(D),'Rphi',base['Rphi'],'R2',base['R2'],flush=True)
out={'K_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'counts':{}}
t0=time.time(); BUDGET=58.0; rng=np.random.default_rng(20261261); evals=0; cache={}
def ev(perm):
 global evals
 p=tuple(int(x) for x in perm)
 if p in cache: return cache[p]
 rr=evald(D[:,p],w); cache[p]=rr; evals+=1; return rr
best=(base['Rphi'],tuple(range(12)),base); bestR2=(base['R2'],tuple(range(12)),base); bestRJ=(base['RJ'],tuple(range(12)),base)
def track(rr,p):
 global best,bestR2,bestRJ
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('IMPROVE Rphi',best[0],list(p),'R2',rr['R2'],flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
# sign flip invariance test via flipping K col0 and D direct? K col sign via D coordinates sign flip on first column
Dsign=D.copy(); Dsign[:,0]=(-Dsign[:,0])%P; rsg=evald(Dsign,w); out['sign_flip_col0']={'Rphi':rsg['Rphi'],'R2':rsg['R2'],'Rphi_diff':rsg['Rphi']-base['Rphi'],'R2_diff':rsg['R2']-base['R2']}; print('signflip',out['sign_flip_col0'],flush=True)
# exhaustive66 single swaps from identity
idperm=tuple(range(12)); cur=(base['Rphi'],idperm,base); swaps1=0
for a in range(12):
 for b in range(a+1,12):
  p=list(idperm); p[a],p[b]=p[b],p[a]; rr=ev(p); track(rr,p); swaps1+=1
out['single_swaps_66']={'evals':swaps1,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']}}
print('66 done evals',evals,'bestRphi',best[0],'perm',best[1],'bestR2',bestR2[0],flush=True)
# greedy hillclimb from best, and multi-start random perms
def hill(perm,maxsteps=8,obj='Rphi'):
 perm=list(perm); rr=ev(perm); cur=rr[obj]; steps=0
 for step in range(maxsteps):
  if time.time()-t0>BUDGET: break
  b=(cur,None,None)
  for a in range(12):
   for bb in range(a+1,12):
    p=perm[:]; p[a],p[bb]=p[bb],p[a]; r2=ev(p)
    if r2[obj]<b[0]-1e-14: b=(r2[obj],p,r2)
  if b[1] is None: break
  perm=b[1]; cur=b[0]; rr=b[2]; steps+=1
 return rr,perm,steps
rr,perm,steps=hill(best[1],8,'Rphi'); track(rr,perm); print('greedy from single best steps',steps,'Rphi',rr['Rphi'],'perm',perm,flush=True)
out['greedy_single']={'steps':steps,'Rphi':rr['Rphi'],'R2':rr['R2'],'perm':perm}
# multi-start greedy for Rphi and R2
ms_phi=[]; ms_r2=[]
for rep in range(25):
 if time.time()-t0>BUDGET*0.62: break
 p=rng.permutation(12).tolist(); rr,pp,st=hill(p,5,'Rphi'); track(rr,pp); ms_phi.append(rr['Rphi'])
for rep in range(10):
 if time.time()-t0>BUDGET*0.72: break
 p=rng.permutation(12).tolist(); rr,pp,st=hill(p,5,'R2'); track(rr,pp); ms_r2.append(rr['R2'])
print('multistart done evals',evals,'bestRphi',best[0],'bestR2',bestR2[0],'sec',round(time.time()-t0,1),flush=True)
# annealing/random swaps from best order
perm=list(best[1]); cur=ev(perm)['Rphi']; anneal_ev=0
for st in range(6000):
 if time.time()-t0>BUDGET*0.86: break
 a,b=rng.choice(12,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); anneal_ev+=1
 temp=0.004*(1-st/6000)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 track(rr,p)
print('anneal done evals',evals,'bestRphi',best[0],'perm',best[1],'sec',round(time.time()-t0,1),flush=True)
out['search']={'total_evals':evals,'cache_unique_perms':len(cache),'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2'],'RJ':best[2]['RJ']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'multistart_Rphi_bests':ms_phi,'multistart_R2_bests':ms_r2}
json.dump(out,open(OUT/'01_search_partial.json','w'),indent=2)
# (c) local entry edits around D153: evaluate all hitting edits in current base order (and order-opt top few if improved)
print('starting edit scan',flush=True); edits=[]; hitc=0; rankok=0; time_edit0=time.time()
for i in range(4):
 for j in range(12):
  for val in range(P):
   if val==K[i,j]: continue
   K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),12)!=4: continue
   rankok+=1; ok,bad=hit(K2)
   if not ok: continue
   hitc+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rows':K2.tolist()})
print('edits done',len(edits),'hit',hitc,'rankok',rankok,'sec',round(time.time()-time_edit0,2),flush=True)
edits.sort(key=lambda z:z['Rphi']); out['edits_base_order']={'rank_ok':rankok,'hitting_tested':hitc,'seconds':round(time.time()-time_edit0,2),'best_Rphi_single_edit':edits[0] if edits else None,'top5':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:5]]}
# order-opt top up to 5 single-edit candidates with greedy swaps limited
editopt=[]
for e in edits[:5]:
 if len(editopt)>=3: break
 K2=np.array(e['K_rows'],dtype=np.int64); D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr2=evald(D2,w2); best2=(rr2['Rphi'],list(range(12)),rr2)
 # limited: one pass66 swaps plus greedy up to2
 for a in range(12):
  for b in range(a+1,12):
   p=list(range(12)); p[a],p[b]=p[b],p[a]; r3=evald(D2[:,p],w2)
   if r3['Rphi']<best2[0]-1e-14: best2=(r3['Rphi'],p,r3)
 editopt.append({'edit':e['edit'],'base_Rphi':e['Rphi'],'base_R2':e['R2'],'D':e['D'],'best_swap_Rphi':best2[0],'perm':best2[1],'R2_at_best':best2[2]['R2'],'RJ_at_best':best2[2]['RJ'],'K_rows':K2.tolist()})
out['edit_order_opt_top']=editopt
print('edit order opt',[(z['edit'],z['base_Rphi'],z['best_swap_Rphi']) for z in editopt],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_search.json','w'),indent=2); print('DONE bestRphi',best[0],'perm',best[1],'evals',evals,'sec',out['seconds_total'],flush=True)
