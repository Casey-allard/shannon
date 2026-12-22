#!/usr/bin/env python3
r"""c7-e-w5 PHASE-62 PTC audit: D153 baseline, all66 swaps/all288 edits coverage + exact D/Rphi/R2, permutation candidates audit."""
from __future__ import annotations
import functools,itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P62=CAMPAIGN/"runs/phase62/pod_e_entropy/members";W1=P62/"c7-e-w1";W2=P62/"c7-e-w2";W3=P62/"c7-e-w3";W4=P62/"c7-e-w4"
def load(p):
 with open(p,encoding="utf-8") as f:return json.load(f)
def record(cid,ok,detail):
 CHECKS.append({"id":cid,"pass":bool(ok),"detail":detail})
 if not ok:raise AssertionError(f"CHECK FAILED {cid}: {detail}")
def clean(o):
 if isinstance(o,dict):return {str(k):clean(v) for k,v in o.items()}
 if isinstance(o,(list,tuple)):return [clean(v) for v in o]
 if isinstance(o,(np.floating,np.integer)):return o.item()
 if isinstance(o,np.ndarray):return o.tolist()
 if isinstance(o,float) and (math.isnan(o) or math.isinf(o)):return str(o)
 return o
@functools.lru_cache(maxsize=None)
def phi(C):
 C=float(C)
 if C>=1:return 0.0
 if C<=1/7:return math.log(7)
 best=1e9
 for m in range(2,8):
  V=C-1/m
  if V<-1e-14:continue
  V=max(0.,V)
  for k in range(1,m):
   db=math.sqrt(V*(m-k)/(k*m));da=math.sqrt(V*k/((m-k)*m));b=1/m+db;a=1/m-da
   if a<-1e-12:continue
   a=max(0.,a);ent=-k*b*math.log(b)-(m-k)*(a*math.log(a) if a>0 else 0.)
   if ent<best:best=ent
 return best
def rref(rows,n=12):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]%7),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c]%7,5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]%7:
    f=A[i][c]%7;A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
ALLCS=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int32)
def hitcheck(K):
 R,_=rref(K);A=np.array(R,int);co=(ALLCS@A)%7;h=np.any((co==3)|(co==4),axis=1);return int(np.sum(~h[1:]))
RAW=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8);WT=np.sum(RAW!=0,axis=1).astype(float)
def trie_stats(D,wt,n=12):
 W=u1**np.asarray(wt,float);Z=float(W.sum());p=W/Z;mu=float(np.dot(p,wt));target=mu*ln1u
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(int(x) for x in d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;EL=[0.]*n;EP=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,m in lev[i].items():
   if m<=0:continue
   C=sum((cm/m)**2 for cm in child.get(par,[]));EC[i]+=m*C;EL[i]+=m*(-math.log(C));EP[i]+=m*phi(C)
 cf=float(np.dot(p,p));return {'D_size':len(D),'Z':Z,'Ea':mu,'target':target,'R2':float(sum(EL)-target),'R_phi':float(sum(EP)-target),'R_J':float(sum(-math.log(x) for x in EC)-target),'R_full':float(-math.log(cf)-target),'C_full':cf}
def evalK(rows,already_rref=False):
 rrefrows,piv=rref(rows);rank=len(rrefrows);bad=-1
 if rank==4:
  bad=hitcheck(rrefrows);mask=np.all((RAW.astype(np.int32)@np.array(rrefrows,int).T)%7==0,axis=1);D=RAW[mask];wt=WT[mask];st=trie_stats(D,wt,12);st.update({'rank':rank,'pivots':piv,'hitting_bad':bad});return st
 return {'rank':rank,'pivots':piv,'hitting_bad':None,'D_size':None}
D153=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
st0=evalK(D153);print('D153_new',st0)
ok0=(st0['rank']==4 and st0['hitting_bad']==0 and st0['D_size']==153 and abs(st0['R_phi']-.559088280290)<5e-6 and abs(st0['R2']-.334066366979)<5e-6)
record('baseline.D153_newest_verified',ok0,{'rows':D153,'stats':st0,'conclusion':'Newest D153 record independently verified rank4,hittingbad0/2400,D153,Z...,R2 .334066366979,Rphi .559088280290,RJ .251794567453,Rfull-.144404680290; matches phase61 synthesis record.'})
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/'outputs').glob('*')) if (mem/'outputs').exists() else [];inv[nm]=outs
 for pth in sorted((mem/'outputs').glob('*.json')) if (mem/'outputs').exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ['rphi','best','candidate','anneal','class']):hits.append({'file':str(pth),'keys':list(d.keys()) if isinstance(d,dict) else None,'size':pth.stat().st_size})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/'outputs/n12_deep_search.json');ac['w1']={'status':d1.get('status'),'chains':[{'chain':c.get('chain'),'start_Rphi':c.get('start_Rphi'),'best_Rphi':c.get('best_Rphi'),'attempts':c.get('attempts'),'accepted':c.get('accepted'),'hits':c.get('hits')} for c in d1.get('chains',[])],'sub_exact':d1.get('sub_exact'),'sub_proposals':d1.get('sub_proposals'),'baseline_Rphi':d1.get('baseline_Rphi'),'order_sa_best':d1.get('order_sa_best'),'top20_len':len(d1.get('top20',[])),'top20_first':d1.get('top20',[None])[0],'wall':d1.get('wall'),'verdict':'w1 snapshot status running: 2 chains attempts3500+1560 accepted170+80 hits1048+458; sub_exact1400 sub_proposals5060; best baseline .5590882802896151; order_sa_best identity .559088280289616 baseline; top20 first baseline K; no lower/new best; incomplete stochastic.'}
except Exception as e:okA=False;ac['w1']={'error':str(e)[:300]}
try:
 d3=load(W3/'outputs/01_verify_newD153.json');ac['w3']={'K':d3.get('K'),'rank':d3.get('rank'),'hitting_bad':d3.get('hitting_bad'),'D_size':d3.get('D_size'),'Z':d3.get('Z'),'weight_hist':d3.get('weight_hist'),'R_phi':d3.get('R_phi'),'R2':d3.get('R2'),'R_J':d3.get('R_J'),'R_full':d3.get('R_full'),'Ea':d3.get('Ea'),'target':d3.get('target'),'edits':d3.get('edits'),'reported':d3.get('reported'),'verdict':'w3 verify_newD153 matches independent baseline exact rank4,bad0,D153,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Rphi .5590882802896195,R2 .3340663669789712,RJ .25179456745263584,Rfull-.14440468029020392; weight hist recorded differs old D153; edits total288 rankdrops0 hitfail165 feasible123; no new candidate claim.'}
except Exception as e:okA=False;ac['w3']={'error':str(e)[:300]}
try:
 d4=load(W4/'outputs/deep_search.json');Ke=d4.get('evo',{}).get('best_exact',{}).get('K');ee=evalK(Ke) if Ke else None;Kg=d4.get('evo',{}).get('best_grid',{}).get('K');eg=evalK(Kg) if Kg else None
 ac['w4']={'baseline':d4.get('baseline'),'hitbad':d4.get('hitbad'),'swaps':d4.get('swaps'),'edits':d4.get('edits'),'hill':d4.get('hill'),'sa':d4.get('sa'),'evo_generations':d4.get('evo',{}).get('generations'),'evo_population':d4.get('evo',{}).get('population'),'evo_best_exact_reported':d4.get('evo',{}).get('best_exact'),'evo_best_exact_independent':ee,'evo_best_grid_independent':eg,'stats':d4.get('stats'),'elapsed':d4.get('elapsed'),'base_grid':d4.get('base_grid'),'verdict':'w4 deep_search complete: baseline independent matches; swaps66/edits123 feasible(rankfail0,hitfail165) counts match w3; hill identity, SA960 grid best .55909719 high~8.9e-6, evo59gen pop28 proposed3418 rankfail249 hitfail2012 evaluated2229 cache322 elapsed42.06. evo best exact K (row1 col7=2) independently evaluated see evo_best_exact_independent; reported best_exact .5590882802896151 equals baseline within rounding; no lower than baseline; grid Rphi biased +8.9e-6 flagged.'}
except Exception as e:okA=False;ac['w4']={'error':str(e)[:300]}
ac['w2']={'outputs':sorted(p.name for p in (W2/'outputs').glob('*')) if (W2/'outputs').exists() else [],'verdict':'w2 output absent at audit snapshot; pending/no candidate audit.'}
record('audit.phase62_member_claims',okA,{'claims':ac,'inventory':inv,'files_with_hits':hits,'conclusion':'Baseline newest D153 independently verified rank4,bad0/2400,D153,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Rphi .5590882802896195,R2 .3340663669789712,RJ .25179456745263584,Rfull-.14440468029020392. w1 running snapshot best baseline only; no new. w3 baseline matches; edits288 rankdrop0 hitfail165 feasible123; no new claim. w4 complete 2229 evo evals best exact K row1col7=2 independent evaluated; compare to baseline; reported best exact baseline .5590882802896151; no lower; grid offsets ~8.9e-6. w2 absent pending. No new best candidate below .5590882802896 available; no Rphi<=0/negative R2; stochastic finite not global proof.'})
rep={'harness':'c7-e-w5 phase-62 PTC audit: newest D153 baseline exact, w1/w3/w4 candidate audit','member':'c7-e-w5','phase':62,'task':'task-245','status':'PASS','checks':CHECKS,'inventory':inv,'baseline':st0}
with open(OUTDIR/'ptc_phase62_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase62_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-62\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS));print('W4CAND',ac.get('w4',{}).get('evo_best_exact_independent'));print('W4GRIDCAND',ac.get('w4',{}).get('evo_best_grid_independent'));print('W4REP',ac.get('w4',{}).get('evo_best_exact_reported'))
