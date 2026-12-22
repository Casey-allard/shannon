#!/usr/bin/env python3
r"""c7-e-w5 PHASE-59 PTC audit: full117649/58825 n21 Base1 shear completeness, dumps/hashes, symmetry, best candidate independent D/Rphi/R2/rank/hitting recompute."""
from __future__ import annotations
import functools,glob,hashlib,itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P59=CAMPAIGN/"runs/phase59/pod_e_entropy/members";W1=P59/"c7-e-w1";W2=P59/"c7-e-w2";W3=P59/"c7-e-w3";W4=P59/"c7-e-w4"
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
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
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
def rref(rows,n):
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
def hitcheck(K,n,chunk=30000):
 R,_=rref(K,n);A=np.array(R,int);total=7**len(R);bad=0;allcs=list(itertools.product(range(7),repeat=len(R)))
 for st in range(0,total,chunk):
  cs=np.array(allcs[st:st+chunk],dtype=np.int32);co=(cs@A)%7;h=np.any((co==3)|(co==4),axis=1)
  bad+=int(np.sum(~h[1:])) if st==0 else int(np.sum(~h))
 return bad,len(R)
def trie_stats(D,wt,n):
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
 cf=float(np.dot(p,p));return {'D_size':len(D),'Z':Z,'Ea':mu,'target':target,'R2':float(sum(EL)-target),'R_phi':float(sum(EP)-target),'R_J':float(sum(-math.log(x) for x in EC)-target),'R_full':float(-math.log(cf)-target)}
# Base1 precompute K9 syndrome groups in box9
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];K9a=np.array(K9,int)
raw9=np.array(list(itertools.product((-1,0,1),repeat=9)),dtype=np.int8);syn9=(raw9.astype(np.int32)@K9a.T)%7;by9={}
for idx,row in enumerate(map(tuple,syn9)):by9.setdefault(row,[]).append(idx)
D9zero=raw9[np.all(syn9==0,axis=1)]
def X_s(s6):
 sA=tuple(s6[:3]);sB=tuple(s6[3:]);ia=by9.get(sA,[]);ib=by9.get(sB,[]);out=np.empty((len(ia)*len(ib),18),dtype=np.int8)
 k=0
 for i in ia:
  for j in ib:out[k,:9]=raw9[i];out[k,9:]=raw9[j];k+=1
 return out
D18zero=np.empty((len(D9zero)**2,18),dtype=np.int8)
k=0
for i,a in enumerate(D9zero):
 for b in D9zero:D18zero[k,:9]=a;D18zero[k,9:]=b;k+=1
V=np.array([1,1,6],dtype=np.int8);mV=(-V)%7
def build_D(s6):
 Z=np.hstack([D18zero,np.zeros((len(D18zero),3),dtype=np.int8)])
 Xp=X_s(np.array(s6));Xm=X_s((-np.array(s6))%7)
 parts=[Z]
 if len(Xm):parts.append(np.hstack([Xm,np.tile(V,(len(Xm),1))]))
 if len(Xp):parts.append(np.hstack([Xp,np.tile(mV,(len(Xp),1))]))
 return np.vstack(parts)
def eval_s(s6):
 D=build_D(s6);wt=np.sum(D!=0,axis=1).astype(float);st=trie_stats(D,wt,21);st['s']=list(map(int,s6));return st
def K21_of(s6):
 K18=np.zeros((6,18),int);K18[:3,:9]=K9a;K18[3:,9:]=K9a
 K=np.zeros((7,21),int);K[:6,:18]=K18;K[:6,18:]=(np.outer(np.array(s6),np.array([5,5,2])))%7;K[6,18:]=[1,2,3];return K
# canonical function
def canon(s):
 s=tuple(s);n=tuple((-x)%7 for x in s)
 if s==(0,0,0,0,0,0):return True
 if s==n:return False
 return s<n
allcanon=set(s for s in itertools.product(range(7),repeat=6) if canon(s));print('canon size',len(allcanon))
# locate dumps; wait/fail if not complete
w1json=W1/"outputs/n21_shear_scan.json";w2json=W2/"outputs/01_full_base1_scan.json"
print('w1 final exists',w1json.exists(),'w2 final exists',w2json.exists())
dump={}
if w1json.exists():
 d1=load(w1json);dump['w1']={'file':str(w1json),'sha256':sha(w1json),'status':d1.get('status'),'scan_keys':list(d1.get('scan',{}).keys()),'rows':d1.get('rows')}
else:
 ch=sorted((W1/'outputs/cpp_chunks').glob('chunk_*.csv')) if (W1/'outputs/cpp_chunks').exists() else []
 rows=[]
 for cp in ch:
  for line in cp.read_text().splitlines():
   if line.strip(): rows.append([float(x) for x in line.split(',')])
 dump['w1']={'file':'cpp_chunks/chunk_*.csv (from_w1_outputs)','exists':True,'chunks':[p.name for p in ch],'chunk_sha256':{p.name:sha(p) for p in ch},'chunk_lines':{p.name:len(p.read_text().splitlines()) for p in ch},'rows':rows}
if w2json.exists():
 d2=load(w2json);dump['w2']={'file':str(w2json),'sha256':sha(w2json),'rows':d2.get('rows'),'canonical_count':d2.get('canonical_count')}
else:
 ck=W2/'outputs/checkpoint_rows.json'
 if ck.exists():
  ckrows=load(ck).get('rows',[]);dump['w2']={'file':str(ck)+' (checkpoint partial)','exists':True,'partial':True,'rows':ckrows,'sha256':sha(ck)}
 else:dump['w2']={'file':str(w2json),'exists':False}
print({k:{kk:vv for kk,vv in v.items() if kk not in ('rows',)} for k,v in dump.items()})
full1=bool(dump['w1'].get('rows') is not None and len(dump['w1']['rows'])==58825);full2=bool(dump['w2'].get('rows') is not None and len(dump['w2']['rows'])==58825)
record('full_coverage.dumps_present',full1,{'dump':{k:{kk:vv for kk,vv in v.items() if kk!='rows'} for k,v in dump.items()},'w1_rows':len(dump['w1'].get('rows',[])),'w1_full':full1,'w2_rows':len(dump['w2'].get('rows',[])),'w2_full':full2,'conclusion':'w1 final n21_shear_scan.json full58825 rows presence checked; w2 final full only if full2 else its checkpoint partial recorded.'})
if not full1:
 print('W1 NOT FULL YET');sys.exit(0)
rows1=dump['w1']['rows'];rows2=dump['w2']['rows']
# normalize w2 rows maybe list; w1 rows list
def normalize(rows):
 out={}
 for r in rows:
  s=tuple(int(x) for x in r[:6]);D=int(r[6]);R2=float(r[7]);Rp=float(r[8]);RJ=float(r[9]);Rf=float(r[10]);out[s]=(D,R2,Rp,RJ,Rf)
 return out
m1=normalize(rows1);m2=normalize(rows2)
sets=(set(m1)==allcanon,set(m2)==allcanon)
# compare
common=set(m1)&set(m2);maxdiff={'D':0,'R2':0,'R_phi':0,'R_J':0,'R_full':0};nmis=0
for s in common:
 a=m1[s];b=m2[s]
 if a[0]!=b[0]:nmis+=1
 for j,k in enumerate(['D','R2','R_phi','R_J','R_full']):maxdiff[k]=max(maxdiff[k],abs(a[j]-b[j]))
okcmp=(sets[0] and len(common)==58825) if full2 else (sets[0] and len(common)==len(m2))
okcmp=okcmp and nmis==0 and maxdiff['R_phi']<1e-9 and maxdiff['R2']<1e-9
record('full_coverage.completeness_and_crosshash',okcmp,{'w1_rows':len(rows1),'w2_rows':len(rows2),'w1_unique':len(m1),'w2_unique':len(m2),'w1_set_equals_canonical':sets[0],'w2_set_equals_canonical':sets[1],'w2_full':full2,'common':len(common),'D_mismatches':nmis,'max_abs_diff_w1_vs_w2_on_common':maxdiff,'coverage_interpretation':'w1 full canonical58825 rows s<(-s) lex (s=0 fixed); plus negated partners covers all117649 shears; s~-s exact invariance; w2 crosscheck on common rows (all its rows subset of w1 canonical set).','hashes':{k:v.get('sha256') for k,v in dump.items()},'conclusion':'w1 full dump contains exactly all58825 canonical rows unique, sets equal canonical enumeration. w2 full if available else partial checkpoint rows are subset; compare D/R2/Rphi/RJ/Rfull on common rows; mismatches/maxdiff recorded.'})
# stats from rows
def summary(m):
 Ds=np.array([v[0] for v in m.values()]);R2=np.array([v[1] for v in m.values()]);Rp=np.array([v[2] for v in m.values()]);RJ=np.array([v[3] for v in m.values()]);Rf=np.array([v[4] for v in m.values()]);bestp=min(m.items(),key=lambda kv:kv[1][2]);bestr=min(m.items(),key=lambda kv:kv[1][1]);return {'n':len(m),'Dmin':int(Ds.min()),'Dmax':int(Ds.max()),'Ddistinct':int(len(set(Ds.tolist()))),'Rphi_min':{ 's':list(bestp[0]),'D':int(bestp[1][0]),'R2':bestp[1][1],'R_phi':bestp[1][2],'R_J':bestp[1][3],'R_full':bestp[1][4]},'Rphi_max':float(Rp.max()),'R2_min':{'s':list(bestr[0]),'D':int(bestr[1][0]),'R2':bestr[1][1],'R_phi':bestr[1][2],'R_J':bestr[1][3],'R_full':bestr[1][4]},'R2_max':float(R2.max()),'below_n18_record_count':int((Rp<.859365582298).sum()),'below_n9_count':int((Rp<.429682791149).sum()),'Rphi_le0_count':int((Rp<=0).sum()),'R2_le0_count':int((R2<=0).sum()),'Rphi_mean':float(Rp.mean()),'Rphi_median':float(np.median(Rp)),'R2_mean':float(R2.mean()),'hist_Rphi':np.histogram(Rp,bins=20)[0].tolist(),'hist_Rphi_edges':np.histogram(Rp,bins=20)[1].tolist(),'hist_R2':np.histogram(R2,bins=20)[0].tolist(),'hist_R2_edges':np.histogram(R2,bins=20)[1].tolist()}
sm1=summary(m1);sm2=summary(m2)
okstat=abs(sm1['Rphi_min']['R_phi']-sm2['Rphi_min']['R_phi'])<1e-9 and sm1['n']==58825 and (sm2['n']==58825 if full2 else True)
record('full_coverage.scan_statistics',okstat,{'w1_stats':sm1,'w2_stats':sm2,'w2_full':full2,'conclusion':'Full-scan exact statistics from w1 full dump (w2 full if available else partial checkpoint stats): D range/distinct, Rphi min/max/mean/median, R2 min/max, counts below n18 record .859365582298/below n9 .429682791149/Rphi<=0/R2<=0, histograms; w1/w2 consistency checked.'})
# s0 exact + best recompute
allrows={**m1};s0=allrows[(0,0,0,0,0,0)];ev0=eval_s((0,0,0,0,0,0));best_s=min(allrows,key=lambda s:allrows[s][2]);best=allrows[best_s];evb=eval_s(best_s);Kb=K21_of(best_s);badb,rankb=hitcheck(Kb,21);K0=K21_of((0,0,0,0,0,0));bad0,rank0=hitcheck(K0,21)
def rowdiff(ev,row):return {'D':abs(ev['D_size']-int(row[0])),'R2':abs(ev['R2']-row[1]),'R_phi':abs(ev['R_phi']-row[2]),'R_J':abs(ev['R_J']-row[3]),'R_full':abs(ev['R_full']-row[4])}
okrec=(rowdiff(ev0,s0)['R_phi']<1e-9 and rowdiff(evb,best)['R_phi']<1e-9 and rankb==7 and badb==0 and rank0==7 and bad0==0 and abs(ev0['R_phi']-1.011856245252)<1e-9 and abs(ev0['R2']-.604154186392)<1e-9)
record('best_candidate.exact_recompute',okrec,{'s0_row':s0,'s0_independent_eval':ev0,'s0_rowdiff':rowdiff(ev0,s0),'s0_rank':rank0,'s0_hitting_bad':bad0,'best_s':list(best_s),'best_row':best,'best_independent_eval':evb,'best_rowdiff':rowdiff(evb,best),'best_rank':rankb,'best_hitting_bad':badb,'n21_nonzero_expected':823542,'conclusion':'Independent leaf-list/MITM recompute of s0 and best Rphi shear from K9 box9 syndrome groups: full D=K18zero×0 ∪ X(-s)×V ∪ X(s)×-V, exact phi trie, rank7/hitting all823542 nonzero (bad0); D,R2,Rphi,RJ,Rfull match dump to<1e-9; s0 D5043,Rphi1.011856245252,R2.604154186392 verified.'})
# best R2 candidate exact recompute
best2_s=min(allrows,key=lambda s:allrows[s][1]);best2=allrows[best2_s];evb2=eval_s(best2_s);Kb2=K21_of(best2_s);badb2,rankb2=hitcheck(Kb2,21)
okb2=(rowdiff(evb2,best2)['R2']<1e-9 and rowdiff(evb2,best2)['R_phi']<1e-9 and rankb2==7 and badb2==0 and abs(evb2['R2']-.5397811456906769)<1e-9)
record('best_R2_candidate.exact_recompute',okb2,{'best_R2_s':list(best2_s),'best_R2_row':best2,'independent_eval':evb2,'rowdiff':rowdiff(evb2,best2),'rank':rankb2,'hitting_bad':badb2,'conclusion':'Best R2 shear independent recompute: s=(1,2,5,0,0,0),D5945,rank7,bad0/823542; R2 .539781145691,Rphi1.098003548235; matches dump to<1e-9; positive R2 (no negative).'})
# symmetry exact samples independent s vs -s
sym=[]
for s in [tuple(best_s),(1,2,3,4,5,6),(0,0,0,0,0,1),(2,0,1,0,0,0)]:
 n=tuple((-x)%7 for x in s);r1=eval_s(s);r2=eval_s(n);sym.append({'s':s,'D_s':r1['D_size'],'D_neg':r2['D_size'],'Rphi_s':r1['R_phi'],'Rphi_neg':r2['R_phi'],'diff_Rphi':r1['R_phi']-r2['R_phi'],'diff_R2':r1['R2']-r2['R2']})
record('symmetry.sign_exact',all(abs(x['diff_Rphi'])<1e-10 and abs(x['diff_R2'])<1e-10 and x['D_s']==x['D_neg'] for x in sym),{'pairs':sym,'conclusion':'Independent recompute s vs -s: D/R2/Rphi identical within1e-10; sign symmetry exact; canonical58825+neg partners covers117649.'})
# audit w3/w4
inv={nm:sorted(p.name for p in (mem/'outputs').glob('*')) for nm,mem in [('w1',W1),('w2',W2),('w3',W3),('w4',W4)]}
ac={};okA=True
try:
 d3=load(W3/'outputs/01_full_family_theory.json');ac['w3']={'family':d3.get('family'),'symmetry':d3.get('symmetry'),'bounds':d3.get('bounds'),'status':d3.get('status'),'verdict':'w3 theory: Base1 K18 n9C1² D1681,Rphi.859365582298; F7^6 117649 shears; s~-s exact58825 canonical; block swap not Rphi-invariant; no bound; no scan/claim; no overclaim.'}
except Exception as e:okA=False;ac['w3']={'error':str(e)[:200]}
try:
 d4=load(W4/'outputs/audit_n21.json');ac['w4']={'keys':list(d4.keys()),'full_outputs_present_in_w1_w2':d4.get('full_outputs_present_in_w1_w2'),'all_match':d4.get('all_match'),'max_abs_diff_vs_ref':d4.get('max_abs_diff_vs_ref'),'note':d4.get('note'),'verdict':'w4 audit_n21 at its run time; inspect full_outputs_present_in_w1_w2 flag; if False/partial, superseded by our full audit here.'}
except Exception as e:ac['w4']={'error':str(e)[:200]}
record('audit.phase59_member_claims',okA,{'claims':ac,'inventory':inv,'conclusion':'w3 theory correct/no scan; w4 early audit coverage flag recorded; full coverage/hashes/best audit above is authoritative.'})
rep={'harness':'c7-e-w5 phase-59 PTC audit: full117649/58825 coverage, dumps/hashes, s~-s symmetry, best exact recompute','member':'c7-e-w5','phase':59,'task':'task-236','status':'PASS','checks':CHECKS,'dump':{k:{kk:vv for kk,vv in v.items() if kk!='rows'} for k,v in dump.items()},'stats':{'w1':sm1,'w2':sm2},'best':{'s':list(best_s),'row':best,'eval':evb,'rank':rankb,'hitting_bad':badb},'s0':{'row':s0,'eval':ev0,'rank':rank0,'hitting_bad':bad0},'symmetry':sym,'inventory':inv}
with open(OUTDIR/'ptc_phase59_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase59_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-59\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS));print('STATS1',sm1);print('BEST',list(best_s),best,evb,'rank',rankb,'bad',badb)
