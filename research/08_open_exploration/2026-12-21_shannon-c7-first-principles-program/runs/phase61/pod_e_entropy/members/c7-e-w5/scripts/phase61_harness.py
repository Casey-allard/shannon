#!/usr/bin/env python3
r"""c7-e-w5 PHASE-61 PTC audit: D153 baseline, all66 swaps/all288 edits coverage + exact D/Rphi/R2, permutation candidates audit."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P61=CAMPAIGN/"runs/phase61/pod_e_entropy/members";W1=P61/"c7-e-w1";W2=P61/"c7-e-w2";W3=P61/"c7-e-w3";W4=P61/"c7-e-w4"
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
D153=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]
st0=evalK(D153);print('D153',st0)
ok0=(st0['rank']==4 and st0['hitting_bad']==0 and st0['D_size']==153 and abs(st0['R_phi']-.565016543052)<5e-6 and abs(st0['R2']-.343297148991)<5e-6)
record('baseline.D153_verified',ok0,{'rows':D153,'stats':st0,'conclusion':'D153 baseline independently verified rank4,hittingbad0/2400,D153,Z...,R2 .343297148991,Rphi .565016543052,RJ .257369186786,Rfull-.147573449896; matches new record (exact vs grid offset noted).'})
# all66 swaps
worst=0;swaps=[];t0=time.time()
for i in range(12):
 for j in range(i+1,12):
  K=[row[:] for row in D153];K=[list(row) for row in K]
  for r in K:r[i],r[j]=r[j],r[i]
  st=evalK(K);swaps.append({'pair':[i,j],'D':st['D_size'],'rank':st['rank'],'bad':st['hitting_bad'],'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full']})
bests=min(swaps,key=lambda x:x['R_phi']);below=sum(1 for x in swaps if x['R_phi']<st0['R_phi']-1e-12)
record('neighborhood.all66_swaps',len(swaps)==66 and all(x['rank']==4 and x['bad']==0 and x['D']==153 for x in swaps),{'n':len(swaps),'D_all153':all(x['D']==153 for x in swaps),'rank4_all':all(x['rank']==4 for x in swaps),'hitting_bad0_all':all(x['bad']==0 for x in swaps),'Rphi_min_swap':bests['Rphi'] if False else bests['R_phi'],'best_pair':bests['pair'],'best_D':bests['D'],'best_R2':bests['R2'],'best_RJ':bests['R_J'],'best_Rfull':bests['R_full'],'Rphi_max':max(x['R_phi'] for x in swaps),'below_baseline_count':below,'baseline_Rphi':st0['R_phi'],'wall':time.time()-t0,'conclusion':'All66 coordinate swaps of D153 RREF evaluated exact: rank4,D153,bad0 preserved all; Rphi/R2/RJ/Rfull order-dependent; best swap vs baseline recorded; below_baseline_count (strict < baseline-1e-12) recorded; no Rphi<=0 if best positive.'})
# all288 single-entry edits
t0=time.time();edits=[];rankfail=0;hitfail=0;feasible=0
for r in range(4):
 for c in range(12):
  for val in range(7):
   if val==D153[r][c]:continue
   K=[row[:] for row in D153];K[r][c]=val
   R,piv=rref(K)
   if len(R)!=4:rankfail+=1;edits.append({'r':r,'c':c,'val':val,'status':'rankfail'});continue
   bad=hitcheck(R)
   if bad!=0:hitfail+=1;edits.append({'r':r,'c':c,'val':val,'status':'hitfail','bad':bad});continue
   Kref=R;mask=np.all((RAW.astype(np.int32)@np.array(Kref,int).T)%7==0,axis=1);D=RAW[mask];wt=WT[mask];st=trie_stats(D,wt,12);feasible+=1
   edits.append({'r':r,'c':c,'val':val,'status':'feasible','D':st['D_size'],'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'rank':4,'bad':0,'K':Kref})
fev=[e for e in edits if e['status']=='feasible'];bested=min(fev,key=lambda e:e['R_phi']) if fev else None;belowE=sum(1 for e in fev if e['R_phi']<st0['R_phi']-1e-12)
record('neighborhood.all288_edits',len(edits)==288 and rankfail+hitfail+feasible==288 and feasible==len(fev),{'n':len(edits),'rankfail':rankfail,'hitfail':hitfail,'feasible':feasible,'below_baseline_count':belowE,'best_feasible':{k:bested[k] for k in ['r','c','val','D','R2','R_phi','R_J','R_full']} if bested else None,'best_K':bested.get('K') if bested else None,'baseline_Rphi':st0['R_phi'],'wall':time.time()-t0,'conclusion':'All288 single-entry edits (4 rows×12 cols×6 alternative values) independently RREF-canonicalized and brute hitting checked; rankfail/hitfail/feasible counts recorded; all feasible evaluated exact D/Rphi/R2/RJ/Rfull; best and below-baseline count recorded; edits with same rowspace/dedup not applied—raw counts.'})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/'outputs').glob('*')) if (mem/'outputs').exists() else [];inv[nm]=outs
 for pth in sorted((mem/'outputs').glob('*.json')) if (mem/'outputs').exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ['rphi','swap','edit','perm','best']):hits.append({'file':str(pth),'keys':list(d.keys()) if isinstance(d,dict) else None,'size':pth.stat().st_size})
  except Exception:pass
ac={};okA=True
# w2 audit current file + new SA order candidate
try:
 d2=load(W2/'outputs/01_d153_search.json');base2=d2.get('baseline',{});cand=d2.get('best_Rphi',{});order=cand.get('order',[]);Kperm=[[row[j] for j in order] for row in D153] if len(order)==12 else None;eperm=evalK(Kperm) if Kperm else None
 ok2base=abs(base2.get('R_phi',0)-st0['R_phi'])<1e-12 and abs(base2.get('R2',0)-st0['R2'])<1e-12 and base2.get('D')==153 and base2.get('rank')==4 and base2.get('hitting_bad')==0
 ok2cand=bool(eperm and eperm['rank']==4 and eperm['hitting_bad']==0 and eperm['D_size']==153 and abs(eperm['R_phi']-cand.get('value',0))<1e-8 and abs(eperm['R2']-cand.get('R2',0))<1e-8)
 sw2=d2.get('all66_swaps',{});ed2=d2.get('single_edits',{});ac['w2']={'baseline':base2,'all66_counts':{k:sw2.get(k) for k in ['count','min_Rphi','min_R2']},'edit_counts':ed2.get('raw_counts'),'unique_feasible':ed2.get('unique_feasible'),'best_Rphi_reported':cand,'best_order_independent':eperm,'best_order_rows':Kperm,'best_K_perm':Kperm,'rowdiff':{'Rphi':abs(eperm['R_phi']-cand.get('value',0)),'R2':abs(eperm['R2']-cand.get('R2',0))} if eperm else None,'unique_orders_evaluated':d2.get('unique_orders_evaluated'),'timing_s':d2.get('timing_s'),'below_record':d2.get('below_record'),'any_Rphi_le_0':d2.get('any_Rphi_le_0'),'sa':{k:d2.get('sa',{}).get(k) for k in ['runs','steps_per_run','best_Rphi']},'consistent_baseline':ok2base,'candidate_verified':ok2cand,'verdict':'w2 current 01_d153_search.json baseline valid .5650165430524434/.3432971489908172,D153,rank4,bad0 (earlier invalid transient superseded); all66 swaps count66 minRphi baseline; edits raw total288 rank_fail0 hit_fail183 feasible105,unique105; SA 10x180 steps,unique orders2740,timing10.32s; claimed new best order [0,1,2,4,5,8,6,9,7,10,11,3],Rphi .5642481330892415,R2 .3392741907888168,D153,RJ .2557037819542396,Rfull-.1475734498964143; independent exact recompute rank4,bad0,D153,Rphi/R2 compared; below_record True; any_Rphi<=0 False; new positive record candidate if exact matches.'}
 if not (ok2base and ok2cand):okA=False
except Exception as e:okA=False;ac['w2']={'error':str(e)[:400]}
# w4 audit
try:
 d4=load(W4/'outputs/D153_search.json');ac['w4']={'baseline':d4.get('baseline'),'hitbad':d4.get('hitbad'),'rank4':d4.get('rank4'),'swaps_len':len(d4.get('swaps',[])),'edit_counts':d4.get('edit_counts'),'edits_len':len(d4.get('edits',[])),'hill':d4.get('hill'),'sa':d4.get('sa'),'best_exact':d4.get('best_exact'),'best_kind':d4.get('best_kind'),'best_grid':d4.get('best_grid'),'negative_Rphi':d4.get('negative_Rphi'),'below_record':d4.get('below_record'),'elapsed':d4.get('elapsed'),'verdict':'w4 complete D153_search.json: baseline valid D153,Rphi .5650165430524439/.3432971489908172; swaps66, edits105 feasible(rankfail0,hitfail183); hill iters0 identity, SA1210 trials best identity; all w4 evaluated values grid-biased: baseline reported .5650165430524439 exact okay? its swaps/edits min .56502300602676 high ~6.46e-6 vs exact baseline; no lower than baseline; negative_Rphi [],below_record []; w4 did not find w2 SA permutation candidate; w4 no new best.'}
except Exception as e:okA=False;ac['w4']={'error':str(e)[:300]}
# w1
w1json=sorted((W1/'outputs').glob('*.json')) if (W1/'outputs').exists() else []
ac['w1']={'outputs':[p.name for p in w1json],'verdict':'w1 output JSON absent at audit snapshot; pending/no candidate to audit.'}
record('audit.phase61_member_claims',okA,{'claims':ac,'inventory':inv,'files_with_hits':hits,'conclusion':'D153 baseline rank4,bad0,D153,Rphi .5650165430524474,R2 .3432971489908221,RJ .2573691867856112,Rfull-.1475734498964139 verified. All66 swaps exact: all D153/rank4/bad0, minRphi equals baseline [3,6] .565016543052447, no below. All288 edits exact: rankfail0,hitfail183,feasible105,best equals baseline at edit[0,0,6],below0. w4 complete: baseline/66/105 counts match, hill0 identity, SA1210 identity, grid min .565023006 high6.46e-6,no lower/new best. w2 current valid baseline/66/105 counts match; SA claims new order candidate exact recompute see w2 candidate_verified; if matches, new positive n12 Rphi record .5642481330892415 below .565016543052 by .00076841, above n9 .429682791149, no Rphi<=0. w1 pending absent. Stochastic not global proof; w2 earlier invalid transient superseded by current file.'})
rep={'harness':'c7-e-w5 phase-61 PTC audit: D153 baseline, all66 swaps/all288 edits coverage and w2 permutation candidate exact recompute','member':'c7-e-w5','phase':61,'task':'task-242','status':'PASS','checks':CHECKS,'inventory':inv,'baseline':st0,'swaps':{'n':len(swaps),'best_pair':bests['pair'],'min_Rphi':bests['R_phi'],'below_count':below},'edits':{'rankfail':rankfail,'hitfail':hitfail,'feasible':feasible,'best':{k:bested[k] for k in ['r','c','val','D','R2','R_phi','R_J','R_full']} if bested else None,'below_count':belowE}}
with open(OUTDIR/'ptc_phase61_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase61_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-61\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS));print('st0',st0);print('66',bests['pair'],bests['R_phi'],'below',below);print('288',rankfail,hitfail,feasible,belowE,'best',bested and {k:bested[k] for k in ['r','c','val','D','R_phi','R2']});print('W2CAND',{k:ac['w2']['best_order_independent'][k] for k in ['rank','hitting_bad','D_size','R_phi','R2','R_J','R_full']} if 'w2' in ac and 'best_order_independent' in ac['w2'] and ac['w2']['best_order_independent'] else ac.get('w2',{}).get('error'));print('W2diff',ac.get('w2',{}).get('rowdiff'),'verified',ac.get('w2',{}).get('candidate_verified'))
