#!/usr/bin/env python3
r"""Phase60 independent random/evolutionary n12 hitting rank4 Rphi search."""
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
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w))}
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
coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:] # 2400 nonzero
def bad_count(K):
 V=(coeff@(np.asarray(K,dtype=np.int64)%P))%P; ok=np.any((V==3)|(V==4),axis=1); return int(np.sum(~ok))
def rank4(K):
 return T.rank_mod([[int(x) for x in r] for r in np.asarray(K)%P],12)==4
def rref(K):
 A=(np.asarray(K,dtype=np.int64)%P).copy(); rows,cols=A.shape; r=0; piv=[]
 for c in range(cols):
  p=None
  for i in range(r,rows):
   if A[i,c]%P!=0: p=i; break
  if p is None: continue
  A[[r,p]]=A[[p,r]]; inv=pow(int(A[r,c]),-1,P); A[r]=(A[r]*inv)%P
  for i in range(rows):
   if i!=r and A[i,c]%P!=0: A[i]=(A[i]-A[i,c]*A[r])%P
  r+=1; piv.append(c)
  if r==rows: break
 return A
# seeds
K_D141=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
K_D149=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K_D171=np.array(json.load(open(root/'phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json'))['n12_seeds']['D171']['best']['Kperm'],dtype=np.int64)
Kstar=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64); Kstar2=np.zeros((4,12),dtype=np.int64); Kstar2[:2,:6]=Kstar; Kstar2[2:,6:]=Kstar
K6r=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64); Kr2=np.zeros((4,12),dtype=np.int64); Kr2[:2,:6]=K6r; Kr2[2:,6:]=K6r
seeds={'D141':K_D141,'D149':K_D149,'D171':K_D171,'Kstar2':Kstar2,'K6r2':Kr2}
# cache and evaluator
seen={}; evals=0; valid=0; perms=0; anneal_steps=0; random_hits=0; rng=np.random.default_rng(20261260)
best=(1e9,None,None,None); bestR2=(1e9,None,None); distinct=set(); t0=time.time(); BUDGET=78.0
def consider(K,source=''):
 global evals,valid,best,bestR2
 K=np.asarray(K,dtype=np.int64)%P
 if not rank4(K): return None
 if bad_count(K)!=0: return None
 Kr=rref(K); key=tuple(map(int,Kr.flatten()))
 if key in seen: return seen[key]
 D=D12_MITM(Kr); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w); rr['K']=Kr.tolist(); rr['source']=source; rr['rank']=4; rr['hitting_bad']=0
 seen[key]=rr; evals+=1; valid+=1; distinct.add(key)
 if rr['Rphi']<best[0]-1e-14:
  best=(rr['Rphi'],Kr.tolist(),rr,D); print('NEW BEST Rphi',best[0],'R2',rr['R2'],'D',len(D),'source',source,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],Kr.tolist(),rr)
 return rr
# evaluate seeds
for nm,K in seeds.items():
 rr=consider(K,'seed_'+nm); print('seed',nm,None if rr is None else (round(rr['Rphi'],6),round(rr['R2'],6),rr['D']),flush=True)
# (a) random coordinate permutations of seeds
for nm,K in seeds.items():
 for _ in range(700):
  if time.time()-t0>BUDGET*0.30: break
  perm=rng.permutation(12); consider(K[:,perm],'perm_'+nm); perms+=1
print('perm phase done evals',evals,'sec',round(time.time()-t0,1),'best',best[0],flush=True)
# (a2) random construction penalty annealing for novel hitting spaces
def rand_hit_anneal(steps=2500):
 global random_hits
 K=rng.integers(0,P,size=(4,12))
 tries=0
 while not rank4(K) and tries<50: K=rng.integers(0,P,size=(4,12)); tries+=1
 if not rank4(K): return None
 b=bad_count(K); T0=2.5
 for st in range(steps):
  if time.time()-t0>BUDGET*0.62: return None
  i=int(rng.integers(0,4)); j=int(rng.integers(0,12)); old=int(K[i,j]); new=int(rng.integers(0,P))
  if new==old: continue
  K2=K.copy(); K2[i,j]=new; nb=bad_count(K2)
  temp=max(0.03,T0*(1-st/steps))
  if nb<=b or rng.random()<math.exp(-(nb-b)/temp): K=K2; b=nb
  if b==0 and rank4(K):
   random_hits+=1; rr=consider(K,'random_anneal'); return rr
 return None
for trial in range(12):
 if time.time()-t0>BUDGET*0.62: break
 rr=rand_hit_anneal(); print('random trial',trial,'hit',None if rr is None else (rr['Rphi'],rr['D']),'sec',round(time.time()-t0,1),flush=True)
print('random phase done random_hits',random_hits,'valid',valid,'sec',round(time.time()-t0,1),'best',best[0],flush=True)
# (b) evolutionary/hillclimb/annealing on hitting spaces from seeds and best
def anneal_hitting(startK,steps=1200,temp0=0.003):
 cur=np.array(startK,dtype=np.int64); cr=consider(cur,'anneal_start')
 if cr is None: return None
 cval=cr['Rphi']; bb=(cval,cur.copy(),cr,cr['D'])
 for st in range(steps):
  if time.time()-t0>BUDGET: break
  # propose one or two entry edits; require hitting (rejection); occasionally column swap/perm
  K2=cur.copy()
  if rng.random()<0.2:
   a,b=rng.choice(12,2,replace=False); K2[:,[a,b]]=K2[:,[b,a]]
  else:
   for _ in range(3):
    i=int(rng.integers(0,4)); j=int(rng.integers(0,12)); old=int(K2[i,j]); new=int(rng.integers(0,P));
    if new!=old: K2[i,j]=new; break
  if not rank4(K2) or bad_count(K2)!=0: continue
  rr=consider(K2,'anneal_mut')
  if rr is None: continue
  temp=temp0*(1-st/steps)+1e-5
  if rr['Rphi']<cval or rng.random()<math.exp(-(rr['Rphi']-cval)/temp):
   cur=np.array(rr['K'],dtype=np.int64); cval=rr['Rphi']
  if rr['Rphi']<bb[0]: bb=(rr['Rphi'],np.array(rr['K'],dtype=np.int64),rr,rr['D'])
 return bb
seedlist=[('D141',K_D141),('Kstar2',Kstar2),('D149',K_D149),('D171',K_D171),('K6r2',Kr2)]
for rep in range(4):
 for nm,K in seedlist:
  if time.time()-t0>BUDGET: break
  bb=anneal_hitting(K,900); print('anneal',rep,nm,'best',None if bb is None else bb[0],'evals',evals,'sec',round(time.time()-t0,1),flush=True)
# final validate best rank/hitting full all2400
Kb=np.array(best[1],dtype=np.int64); badfull=bad_count(Kb); rankok=rank4(Kb); Dfull=D12_MITM(Kb); w=U1**np.sum(Dfull!=0,axis=1); val=evald(Dfull,w)
out={'best_Rphi':{'value':val['Rphi'],'R2':val['R2'],'RJ':val['RJ'],'Rfull':val['Rfull'],'Ea':val['Ea'],'target':val['target'],'Cfull':val['Cfull'],'D':len(Dfull),'K_rows':Kb.tolist(),'rank':rankok,'hitting_bad':badfull,'rank4':rankok,'derivation':best[2]['source'] if best[2] else None},'best_R2':{'value':bestR2[0],'K_rows':bestR2[1],'Rphi':bestR2[2]['Rphi'] if bestR2[2] else None},'counts':{'evals_valid_hitting':evals,'evals_total_including_rejected':None,'distinct_hitting_subspaces':len(distinct),'perms_evaluated':perms,'random_anneal_hitting_hits':random_hits,'seen_cache':len(seen)},'seconds':round(time.time()-t0,1),'budget':BUDGET,'target_Rphi':.569253308208}
json.dump(out,open(OUT/'01_search.json','w'),indent=2); print('FINAL',out['best_Rphi']['value'],'R2',out['best_Rphi']['R2'],'D',len(Dfull),'rank',rankok,'bad',badfull,'evals',evals,'distinct',len(distinct),'sec',round(time.time()-t0,1),flush=True)
