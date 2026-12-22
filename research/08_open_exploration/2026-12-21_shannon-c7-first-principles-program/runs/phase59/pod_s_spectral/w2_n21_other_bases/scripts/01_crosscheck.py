#!/usr/bin/env python3
r"""Phase59 cross-check n21 18+3 shears from D141 n18 bases; sampled + primary support<=2 exhaustive."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n=21):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w))}
def make_lists(rows):
 m=len(rows[0]); D=np.array(list(itertools.product([0,1,6],repeat=m)),dtype=np.int64); syn=np.zeros(len(D),dtype=np.int64)
 for r in rows: syn=syn*P+((D@np.array(r,dtype=np.int64))%P)
 oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**len(rows)+1)); return [D[oi[bd[c]:bd[c+1]]] for c in range(P**len(rows))]
K12=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
K6min=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; K6star=[[0,2,3,1,1,0],[1,5,3,2,0,2]]; K6best=[[0,1,0,1,2,3],[1,2,2,0,5,3]]; two_lines=[[1,2,3,0,0,0],[0,0,0,1,2,3]]; K9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
# cache lists by tuple
Lcache={}
def get_lists(rows):
 key=tuple(tuple(r) for r in rows)
 if key not in Lcache: Lcache[key]=make_lists(rows)
 return Lcache[key]
records={
 'D141_K6min':{'blocks':[K12,K6min],'additive':1.0185913755017753},
 'D141_two_lines':{'blocks':[K12,two_lines],'additive':1.0267252970560818},
 'D141_K6star':{'blocks':[K12,K6star],'additive':1.0499385496136076},
 'D141_K6bestR2':{'blocks':[K12,K6best],'additive':1.0491660213361036},
 'D141_x_n9bestRphi':{'blocks':[K12,K9phi],'additive':.9989360993582488+.152490662954},
}
pcache={}
def prep(nm):
 if nm in pcache: return pcache[nm]
 rec=records[nm]; blocks=[]; Dbase=None
 for Krows in rec['blocks']:
  S=get_lists(Krows); Dk=S[0]; blocks.append({'S':S,'k':len(Krows)}); Dbase=Dk if Dbase is None else np.array([np.concatenate([a,b]) for a in Dbase for b in Dk],dtype=np.int64)
 pcache[nm]=(blocks,Dbase); return pcache[nm]
def buildD(nm,s):
 blocks,Dbase=prep(nm); v=np.array([1,1,6]); dv=[np.zeros(3,dtype=int),v,(-v)%P]
 comps=[np.concatenate([Dbase,np.zeros((len(Dbase),3),dtype=np.int64)],axis=1)]; ptr=0
 for sign in [1,-1]:
  mats=None
  for bl in blocks:
   k=bl['k']; ss=[(sign*x)%P for x in s[ptr:ptr+k]]; ptr+=k; code=0
   for x in ss: code=code*P+int(x)
   A=bl['S'][code]
   if len(A)==0: return None
   mats=A if mats is None else np.array([np.concatenate([a,b]) for a in mats for b in A],dtype=np.int64)
  comps.append(np.concatenate([mats,np.tile(dv[1 if sign==1 else 2],(len(mats),1))],axis=1)); ptr=0
 return np.concatenate(comps,axis=0)
out={'records':{},'target_Rphi':.429682791149,'global_n21_best_reported':.9989360993582488,'notes':'K21=(K18_i|s_i e1)i1..7+(0_18|L3), s∈F7^7; D21 built from block syndrome lists; exact evald n21.'}
tstart=time.time(); BUDGET=110.0
rng=np.random.default_rng(20261259)
def run_record(nm,kind,max_n):
 t0=time.time(); blocks,Dbase=prep(nm); evals=0; best=(1e9,None,None); bestR2=(1e9,None,None); D0=buildD(nm,[0]*7); r0=evald(D0,U1**np.sum(D0!=0,axis=1)); ev0=1
 print('BASE',nm,'D',len(D0),'Rphi',r0['Rphi'],'R2',r0['R2'],'add',records[nm]['additive'],flush=True)
 seen=set(); samples=[]
 def ev(s):
  nonlocal evals,best,bestR2
  s=tuple(int(x)%P for x in s)
  if s in seen: return None
  seen.add(s); D=buildD(nm,list(s)); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w); rr['s']=list(s); evals+=1
  if rr['Rphi']<best[0]: best=(rr['Rphi'],list(s),rr)
  if rr['R2']<bestR2[0]: bestR2=(rr['R2'],list(s),rr)
  if evals%10==0:
   tmp={'evals':evals,'best_Rphi':{'value':best[0],'s':best[1] if best[0]<1e8 else [0]*7},'best_R2':{'value':bestR2[0],'s':bestR2[1] if bestR2[0]<1e8 else [0]*7},'seconds':round(time.time()-t0,1)}
   print('PROG',nm,tmp,flush=True)
  return rr
 if kind=='support2':
  for s in itertools.product(range(P),repeat=7):
   if sum(1 for x in s if x!=0)<=2:
    if time.time()-tstart>65: break
    ev(s)
 elif kind=='random':
  for _ in range(max_n):
   if time.time()-tstart>BUDGET: break
   ev(rng.integers(0,P,size=7).tolist())
 elif kind=='random_sparse':
  for _ in range(max_n):
   if time.time()-tstart>BUDGET: break
   k=int(rng.integers(1,5)); idx=rng.choice(7,k,replace=False); s=[0]*7
   for j in idx: s[int(j)]=int(rng.integers(1,P))
   ev(s)
 rec={'baseline_s0':{'D':len(D0),**{k:r0[k] for k in ['R2','Rphi','RJ','Rfull','Ea','target','Cfull']}},'additive_expected_Rphi':records[nm]['additive'],'evals':evals+ev0,'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'s':best[1],'R2':best[2]['R2'],'RJ':best[2]['RJ'],'Rfull':best[2]['Rfull'],'Ea':best[2]['Ea']} if best[1] is not None else None,'best_R2':{'value':bestR2[0],'s':bestR2[1],'Rphi':bestR2[2]['Rphi']} if bestR2[1] is not None else None}; out['records'][nm]=rec; print('REC',nm,rec,flush=True); json.dump(out,open(OUT/'01_crosscheck.json','w'),indent=2)
# run primary support<=2 (577 candidates), then other random families while budget
run_record('D141_K6min','support2',0)
for nm,k,mx in [('D141_two_lines','random',30),('D141_K6star','random',35),('D141_K6bestR2','random',35),('D141_x_n9bestRphi','random',8)]:
 if time.time()-tstart>BUDGET: break
 run_record(nm,k,mx)
out['seconds_total']=round(time.time()-tstart,1); json.dump(out,open(OUT/'01_crosscheck.json','w'),indent=2); print('DONE total sec',out['seconds_total'],flush=True)
