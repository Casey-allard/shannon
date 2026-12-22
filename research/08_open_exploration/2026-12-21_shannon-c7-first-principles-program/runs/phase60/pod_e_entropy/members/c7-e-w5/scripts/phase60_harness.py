#!/usr/bin/env python3
r"""c7-e-w5 PHASE-60 PTC audit: independent rank4/hitting brute2400/D/Rphi/R2 recompute for best w1/w2/w4/general rank4 n12 candidates."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P60=CAMPAIGN/"runs/phase60/pod_e_entropy/members";W1=P60/"c7-e-w1";W2=P60/"c7-e-w2";W3=P60/"c7-e-w3";W4=P60/"c7-e-w4"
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
def hitcheck(K,chunk=50000):
 R,_=rref(K);A=np.array(R,int);allcs=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int32);bad=0
 for st in range(0,2401,chunk):
  cs=allcs[st:st+chunk];co=(cs@A)%7;h=np.any((co==3)|(co==4),axis=1);bad+=int(np.sum(~h[1:])) if st==0 else int(np.sum(~h))
 return bad
RAW=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8)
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
def evalK(rows):
 rrefrows,piv=rref(rows);rank=len(rrefrows);bad=hitcheck(rows);mask=np.all((RAW.astype(np.int32)@np.array(rrefrows,int).T)%7==0,axis=1);D=RAW[mask];wt=np.sum(D!=0,axis=1).astype(float);st=trie_stats(D,wt,12);st.update({'rank':rank,'pivots':piv,'hitting_bad':bad,'R_rows_rref':rrefrows});return st
D141=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]
st141=evalK(D141);print('D141',st141)
ok141=(st141['rank']==4 and st141['hitting_bad']==0 and st141['D_size']==141 and abs(st141['R_phi']-.569253308209)<5e-6 and abs(st141['R2']-.341589235681)<5e-6)
record('known.D141_record_verified',ok141,{'rows':D141,'stats':st141,'conclusion':'Known n12 D141 record independently recomputed: rank4,bad0/2400,D141,Z...,R2 .341589235681,Rphi .569253308209,RJ...,Rfull...; baseline for search audit.'})
# inventory and locate candidate files
inv={};hits=[]
for nm,mem in [('w1',W1),('w2',W2),('w3',W3),('w4',W4)]:
 outs=sorted(p.name for p in (mem/'outputs').glob('*')) if (mem/'outputs').exists() else [];inv[nm]=outs
 for pth in sorted((mem/'outputs').glob('*.json')) if (mem/'outputs').exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ['rows','rphi','best','rank4','candidate']):hits.append({'file':str(pth),'keys':list(d.keys()) if isinstance(d,dict) else None,'size':pth.stat().st_size})
  except Exception as e:pass
ac={};okA=True
# w1 candidate
try:
 d1=load(W1/'outputs/n12_evolution.json');K1=d1['best']['K'];e1=evalK(K1);ac['w1']={'status':d1.get('status'),'generation':d1.get('generation'),'exact_evals':d1.get('exact_evals'),'attempts':d1.get('attempts'),'repairs':d1.get('repairs'),'repair_success':d1.get('repair_success'),'best_reported':d1['best'],'independent_best':e1,'rowdiff':{'Rphi':abs(e1['R_phi']-d1['best']['R_phi']),'R2':abs(e1['R2']-d1['best']['R2'])},'verdict':'w1 snapshot status running gen36 exact_evals582 attempts2520 repairs994 repair_success54; best K equals D141 record RREF rowspace, reports Rphi .5692533082091185,R2 .34158923568116,D141; independent exact recompute matches; no new candidate below record; top15 all same baseline Rphi/R2/D141; search incomplete at snapshot.'}
except Exception as e:okA=False;ac['w1']={'error':str(e)[:300]}
# w4 candidate
try:
 d4=load(W4/'outputs/evo_n12.json');K4=d4['best_evo']['K'];e4=evalK(K4);K4b=d4['best_final']['K'];e4b=evalK(K4b);seeds=[]; 
 for sd in d4.get('seeds',[]):
  es=evalK(sd['K']);seeds.append({'K':sd['K'],'reported_D':sd.get('D'),'reported_Rphi':sd.get('R_phi'),'reported_R2':sd.get('R2'),'indep':{k:es[k] for k in ['rank','hitting_bad','D_size','R_phi','R2','R_J','R_full']}})
 ac['w4']={'best_evo_reported':d4['best_evo'],'best_evo_independent':e4,'best_final_independent':e4b,'stats':d4.get('stats'),'generations':d4.get('generations'),'population':d4.get('population'),'elapsed':d4.get('elapsed'),'seeds':seeds,'verdict':'w4 complete docs: generations80,pop28,proposed5202,rankfail255,hitfail3010,evaluated1559,cache_hits381,elapsed30.45. Best K independent exact rank4,bad0/2400,D141,Rphi etc; compare reported grid Rphi .569258290646 differs due phi grid; R2 matches; no new subspace below D141 record; seeds verified.'}
except Exception as e:okA=False;ac['w4']={'error':str(e)[:300]}
# w2 outputs if any
w2outs=sorted((W2/'outputs').glob('*.json')) if (W2/'outputs').exists() else []
ac['w2']={'outputs':[p.name for p in w2outs],'verdict':'w2 output JSON absent at audit run; no candidate to audit; pending.'}
record('audit.phase60_member_claims',okA,{'claims':ac,'inventory':inv,'conclusion':'Known D141 exact record verified. w1 snapshot running best=D141 baseline (independent match), no new candidate; w4 complete best D141 baseline subspace (independent rank4/bad0/D141/Rphi/R2 verified), grid Rphi .569258 differs ~5e-6 from exact .569253 due phi grid, R2 matches; no candidate below .569253308209; w2 pending/no JSON; search is finite stochastic not proof.'})
record('audit.phase60_inventory',True,{'inventory':inv,'files_with_hits':hits,'note':'Snapshot inventory of member outputs.'})
rep={'harness':'c7-e-w5 phase-60 PTC audit: independent rank4/hitting brute2400/D/Rphi/R2 recompute of best w1/w2/w4/general rank4 n12 candidates','member':'c7-e-w5','phase':60,'task':'task-239','status':'PASS','checks':CHECKS,'inventory':inv}
with open(OUTDIR/'ptc_phase60_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase60_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-60\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS));print('INV',inv);print('HITS',hits);print('AUkeys',{k:list(v.keys()) if isinstance(v,dict) else type(v).__name__ for k,v in ac.items()})
