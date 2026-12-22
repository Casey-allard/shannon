#!/usr/bin/env python3
r"""Phase53 n21 18+3 shears from D141-based and other n18 direct records."""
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
def make_lists(rows): # rows basis k x m; return list indexed target code (len P^k), plus Dbox
 m=len(rows[0]); D=np.array(list(itertools.product([0,1,6],repeat=m)),dtype=np.int64); syn=np.zeros(len(D),dtype=np.int64)
 for r in rows: syn=syn*P+((D@np.array(r,dtype=np.int64))%P)
 oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**len(rows)+1)); return [D[oi[bd[c]:bd[c+1]]] for c in range(P**len(rows))]
K12=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
K6min=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; K6star=[[0,2,3,1,1,0],[1,5,3,2,0,2]]; K6best=[[0,1,0,1,2,3],[1,2,2,0,5,3]]; two_lines=[[1,2,3,0,0,0],[0,0,0,1,2,3]]; K9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
# records: blocks list (Krows for that block), base direct D18; n21 s dimension6 split per blocks len(Krows)
records={
 'D141_K6min':{'blocks':[(K12,0,12),(K6min,0,6)],'expect':.8661007125431222},
 'D141_K6star':{'blocks':[(K12,0,12),(K6star,0,6)],'expect':.8974478866596076},
 'D141_K6bestR2':{'blocks':[(K12,0,12),(K6best,0,6)],'expect':.8966753583821037},
 'D141_two_lines':{'blocks':[(K12,0,12),(two_lines,0,6)],'expect':.8742346341020819},
 'n9phi_squared':{'blocks':[(K9phi,0,9),(K9phi,0,9)],'expect':.8593655822778619},
}
cache={}
def prep(nm):
 if nm in cache: return cache[nm]
 rec=records[nm]; blocks=[]; Dbase=None
 for Krows,_,m in rec['blocks']:
  S=make_lists(Krows); Dk=S[0]; blocks.append({'Krows':Krows,'S':S,'k':len(Krows),'Dk':Dk})
  Dbase=Dk if Dbase is None else np.array([np.concatenate([a,b]) for a in Dbase for b in Dk],dtype=np.int64)
 cache[nm]=(blocks,Dbase); return cache[nm]
def buildD(nm,s):
 blocks,Dbase=prep(nm); v=np.array([1,1,6]); dv=[np.zeros(3,dtype=int),v,(-v)%P]
 comps=[np.concatenate([Dbase,np.zeros((len(Dbase),3),dtype=np.int64)],axis=1)]
 ptr=0
 for sign in [1,-1]: # d3=+v targets -s; d3=-v targets +s
  mats=None; total=1
  for bl in blocks:
   k=bl['k']; ss=[(sign*x)%P for x in s[ptr:ptr+k]]; ptr+=k # sign=1=>-s ; sign=-1=>+s
   code=0
   for x in ss: code=code*P+int(x)
   A=bl['S'][code]
   if len(A)==0: return None
   mats= A if mats is None else np.array([np.concatenate([a,b]) for a in mats for b in A],dtype=np.int64)
  comps.append(np.concatenate([mats,np.tile(dv[1 if sign==1 else 2],(len(mats),1))],axis=1))
  ptr=0
 return np.concatenate(comps,axis=0)
out={'notes':'K21=(K18_i|s_i e1)+(0_18|L3); s∈F7^6; D21 base D18×0 plus block syndrome products for d3=±v. n18 records direct block products.','records':{}}
rng=np.random.default_rng(20261253)
for nm,rec in records.items():
 t0=time.time(); blocks,Dbase=prep(nm); ws=U1**np.sum(Dbase!=0,axis=1); base=evald((np.concatenate([Dbase,np.zeros((len(Dbase),3),dtype=np.int64)],axis=1)),U1**np.sum(np.concatenate([Dbase,np.zeros((len(Dbase),3),dtype=np.int64)],axis=1)!=0,axis=1),21)
 # note base n21 s0 D includes +/-v duplicate components too; recompute via buildD(0)
 D0=buildD(nm,[0]*6); w0=U1**np.sum(D0!=0,axis=1); r0=evald(D0,w0,21); print('BASE',nm,'D',len(D0),'Rphi',r0['Rphi'],'R2',r0['R2'],'expectedadd',rec['expect']+.152490662954,flush=True)
 cache_ev={}; evc=[0]
 def ev(s):
  st=tuple(int(x)%P for x in s)
  if st in cache_ev: return cache_ev[st]
  D=buildD(nm,st); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,21); rr['s']=list(st); cache_ev[st]=rr; evc[0]+=1; return rr
 bp=[r0['Rphi'],list(r0['s']) if 's' in r0 else [0]*6,r0]; br=[r0['R2'],[0]*6,r0]
 def consider(rr):
  if rr['Rphi']<bp[0]-1e-13: bp[:]=[rr['Rphi'],rr['s'],rr]
  if rr['R2']<br[0]-1e-13: br[:]=[rr['R2'],rr['s'],rr]
 # sparse support<=1
 for j in range(6):
  for v in range(1,P):
   s=[0]*6; s[j]=v; consider(ev(s))
 # random general
 nr={'D141_K6min':60,'D141_K6star':30,'D141_K6bestR2':30,'D141_two_lines':30,'n9phi_squared':30}[nm]
 for _ in range(nr): consider(ev(rng.integers(0,P,size=6).tolist()))
 print(' samples done',nm,'evals',evc[0],'bestPhi',bp[0],'s',bp[1],'sec',round(time.time()-t0,1),flush=True)
 # hillclimb Rphi single coordinate for primary only, up to3 steps
 if nm=='D141_K6min':
  s=bp[1][:]; cur=ev(s)['Rphi']
  for step in range(3):
   b=(cur,None,None)
   for j in range(6):
    for v in range(P):
     if v==s[j]: continue
     s2=s[:]; s2[j]=v; rr=ev(s2)
     if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],s2,rr)
   if b[1] is None: break
   cur=b[0]; s=b[1]; consider(b[2]); print(' hill step',step,'Rphi',cur,flush=True)
 # verify witness hit/rank if requested separately (K rows build later)
 rec_out={'baseline_s0':{'s':[0]*6,'D':len(D0),**{k:r0[k] for k in ['R2','Rphi','RJ','Rfull','Ea','target','Cfull']}},'expected_additive_Rphi':rec['expect']+.152490662954,'evals':evc[0],'seconds':round(time.time()-t0,1),'best_Rphi':{'value':bp[0],'s':bp[1],'D':len(buildD(nm,bp[1])),'R2':bp[2]['R2'],'RJ':bp[2]['RJ'],'Rfull':bp[2]['Rfull'],'Ea':bp[2]['Ea'],'target':bp[2]['target'],'Cfull':bp[2]['Cfull']},'best_R2':{'value':br[0],'s':br[1],'Rphi':br[2]['Rphi']}}
 out['records'][nm]=rec_out; print('REC',nm,rec_out['best_Rphi'],flush=True); json.dump(out,open(OUT/'01_n21_families.json','w'),indent=2)
json.dump(out,open(OUT/'01_n21_families.json','w'),indent=2); print('DONE',flush=True)
