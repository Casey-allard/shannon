#!/usr/bin/env python3
r"""c7-e-w5 PHASE-39 PTC harness: independent hitting test, MITM D enumeration and D-trie for general n21 hitting K; baseline and claims audit."""
from __future__ import annotations
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P39=CAMPAIGN/"runs/phase39/pod_e_entropy/members";W1=P39/"c7-e-w1";W2=P39/"c7-e-w2";W3=P39/"c7-e-w3";W4=P39/"c7-e-w4"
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
def load(p):
 with open(p,encoding="utf-8") as f:return json.load(f)
_ph={}
def phi(Cv):
 k=round(float(Cv),13)
 if k in _ph:return _ph[k]
 Cv=float(Cv);best=float('inf')
 for m in range(1,8):
  if abs(Cv-1/m)<1e-11:best=min(best,math.log(m))
  for j in range(1,m):
   d2=(m*Cv-1)/(j*(m-j))
   if d2<-1e-12:continue
   d=math.sqrt(max(0.,d2));a=(1-j*d)/m;b=(1+(m-j)*d)/m
   if a<-1e-11 or b<a-1e-13:continue
   a=max(a,0.);H=0.
   if j>0 and b>0:H+=-j*b*math.log(b)
   if m-j>0 and a>0:H+=-(m-j)*a*math.log(a)
   if abs(j*b+(m-j)*a-1)<=1e-8 and abs(j*b*b+(m-j)*a*a-Cv)<=1e-8:best=min(best,H)
 _ph[k]=best;return best
def rref(rows,n):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]!=0),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c],5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]!=0:
    f=A[i][c];A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
def hitting_check(K):
 K=np.asarray(K,int)%7; dim=K.shape[0]; n=K.shape[1]
 cs=np.array(list(itertools.product(range(7),repeat=dim)),dtype=np.int16)
 # all 7^dim vectors; compute coords=cs@K mod7 in chunks
 hit=np.ones(len(cs),dtype=bool)
 for st in range(0,len(cs),50000):
  coords=(cs[st:st+50000].astype(np.int32)@K)%7
  hit[st:st+50000]=np.any((coords==3)|(coords==4),axis=1)
 bad=int(np.sum(~hit[1:]));return bad==0,bad,len(cs)-1
def mitm_D(K):
 K=np.asarray(K,int)%7; n=K.shape[1];m=K.shape[0];cut=min(10,n)
 def gen(L):
  arr=np.array(list(itertools.product((-1,0,1),repeat=L)),dtype=np.int8)
  wt=np.sum(arr!=0,axis=1);W=u1**wt
  return arr,W
 Lp,Wl=gen(cut);Rp,Wr=gen(n-cut)
 SL=(Lp.astype(np.int32)@K[:,:cut].T)%7; SR=(Rp.astype(np.int32)@K[:,cut:].T)%7
 lmap={}
 for idx,s in enumerate(map(tuple,SL)):lmap.setdefault(s,[]).append(idx)
 D=[];W=[]
 for j,s in enumerate(map(tuple,SR)):
  need=tuple((-v)%7 for v in s)
  if need in lmap:
   for i in lmap[need]:D.append(Lp[i].tolist()+Rp[j].tolist());W.append(float(Wl[i]*Wr[j]))
 return D,np.array(W)
def trie_eval(D,W,K):
 K=np.asarray(K,int)%7;D=list(D);n=len(D[0]);p=W/W.sum();Z=float(W.sum());wt=np.array([sum(v!=0 for v in d) for d in D])
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;Elog=[0.]*n;Ephi=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,mass in lev[i].items():
   if mass<=0:continue
   C=sum((cm/mass)**2 for cm in child.get(par,[]));EC[i]+=mass*C;Elog[i]+=mass*(-math.log(C));Ephi[i]+=mass*phi(C)
 mu=float(np.dot(p,wt));target=mu*ln1u
 return {"n":n,"D_size":len(D),"Z":Z,"m":Z/(7**(n-K.shape[0])),"theta^-n":theta**(-n),"m_err":abs(Z/(7**(n-K.shape[0]))-theta**(-n)),"Ea":mu,"target":target,"EC":EC,"R2":sum(Elog)-target,"R_phi":sum(Ephi)-target,"R_J":sum(-math.log(v) for v in EC)-target}
# baseline n9best via general functions
K9=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
hb,bad,nbad=hitting_check(K9);D9,W9=mitm_D(K9);b=dict(trie_eval(D9,W9,K9));b["hitting"]=hb;b["bad"]=bad
ok=(hb and len(D9)==39 and abs(b["R2"]-.006290758767)<3e-6 and abs(b["R_phi"]-.516431574789)<3e-6 and abs(b["R_J"]+.020822570100)<3e-6 and b["m_err"]<1e-10)
record("general.n9_baseline",ok,{"K9":K9,"eval":b,"conclusion":"Independent hitting check/ MITM D enumeration/D-trie baseline n9best: all342 nonzero hit; D39; R2 .006290758767,Rphi .516431574789,RJ -.020822570100,Rfull?; m=theta^-9; general arbitrary-K evaluator verified."})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for p in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(p);txt=json.dumps(d).lower()
   if any(t in txt for t in ["n21","hitting","columns","basis","r2","r_phi","rphi"]):hits.append({"file":str(p)})
  except Exception:pass
ac={};okA=True
p3=W3/"outputs/01_covering_theory.json"
if p3.exists():
 d=load(p3);ok=(d.get("nonzero_vectors")==823542 and d.get("PG_points")==137257 and d.get("double_hyperplanes")==42 and d.get("hyperplane_size")==117649 and abs(d.get("expected_uncovered",0)-703.0674689274289)<1e-6 and abs(d.get("fixed_vector_covered_prob",0)-.999146288265896)<1e-9 and abs(d.get("q_uncovered",0)-5/7)<1e-12);okA&=ok
 ac["w3_covering_theory"]={"P":d.get("P"),"r":d.get("r"),"n":d.get("n"),"nonzero_vectors":d.get("nonzero_vectors"),"PG_points":d.get("PG_points"),"double_hyperplanes":d.get("double_hyperplanes"),"hyperplane_size":d.get("hyperplane_size"),"total_incidences":d.get("total_incidences"),"avg_multiplicity":d.get("avg_multiplicity"),"q_cover":d.get("q_cover"),"q_uncovered":d.get("q_uncovered"),"expected_uncovered":d.get("expected_uncovered"),"log10_independent_no_uncovered":d.get("log10_independent_no_uncovered"),"m_star_expected_lt1":d.get("m_star_expected_lt1"),"fixed_vector_covered_prob":d.get("fixed_vector_covered_prob"),"theory":{k:str(v)[:500] for k,v in d.get("theory",{}).items()},"consistent":ok,"verdict":"w3 covering theory verified: nonzero823542,PG137257,42 double hyperplanes size117649, incidences4941258, avg mult6.00000729; q_cover2/7,q_uncovered5/7; expected uncovered U=823542*(5/7)^21=703.067469 (NOT brief/lead 233; (5/7)^21=.0008537117*823542=703.07); fixed-vector cover prob .999146288 (not .9997); Poisson-independent log10 P(no uncovered)=-305.338; E<1 needs m*=ln823542/ln(7/5)=40.4829 cols ~2x21. Greedy/repair/block structure noted but no K constructed in w3; no overclaim."}
p4=W4/"outputs/general7d_cover.log";t4=p4.read_text(encoding="utf-8",errors="replace") if p4.exists() else ""
w4j=load(W4/"outputs/general7d_cover.json") if (W4/"outputs/general7d_cover.json").exists() else {}
ok4=(bool(w4j) and w4j.get("status","").lower().find("no general")>=0 and w4j.get("general_covers")==[] and w4j.get("negative_claims")==[]);okA&=ok4
ac["w4_general7d"]={"json_status":w4j.get("status"),"n_points":w4j.get("n_points"),"construction":w4j.get("construction"),"general_covers":w4j.get("general_covers"),"direct_baselines_recorded":w4j.get("direct_baselines_from_Phase36_recorded"),"n9_baseline":w4j.get("n9_baseline"),"negative_claims":w4j.get("negative_claims"),"note":w4j.get("note"),"consistent":bool(ok4),"verdict":"w4 final JSON: status NO GENERAL 7D COVER K evaluated; random21 columns+stochastic single-column repair on uncovered mask; first repair returned None after20 sweeps, stochastic repair killed at deadline; general_covers=[],negative_claims=[]; only records Phase36 n21 baselines .050201623218/1.011856245252 and n9 baseline; no w4 values/drop/counterexample."}
w2scripts=sorted(p.name for p in (W2/"scripts").glob("*")) if (W2/"scripts").exists() else []
ac["w2"]={"outputs":inv.get("w2",[]),"scripts":w2scripts,"verdict":"w2 output dir empty at audit run though scripts 00_test_greedy.py/01_general_n21_search.py present; no general 7D K or values delivered/accepted."}
ac["w1"]={"new_outputs":[x for x in inv.get("w1",[]) if any(t in x.lower() for t in ["n21","general","cover","hitting","phase39"])],"verdict":"No new phase39 general 7D K output in w1 at audit run; only old outputs; no w1 general K values accepted."}
record("audit.phase39_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"w3 covering theory matches corrected probabilities (expected uncovered703.067 not233; fixed-vector .999146 not.9997; m*40.48; PG137257 etc); no K constructed. w4 crashed NoneType.T; w2 empty; w1 no new general K. No general n21 K construction/value delivered to audit; only independent baseline n9best verified and arbitrary hitting/MITM evaluator ready. No drop/counterexample; no all-n proof; no unconditional Theta."})
pos=["Independent general hitting/MITM D-trie functions verified: n9best all342 nonzero hit,D39,R2 .006290758767,Rphi .516431574789,RJ -.020822570100,m theta^-9."]
neg=["No general n21 K construction values audited yet; w1-w4 outputs pending."]
rep={"harness":"c7-e-w5 phase-39 PTC harness: arbitrary hitting/MITM D-trie and general K audit","member":"c7-e-w5","phase":39,"task":"task-185","status":"PASS","python":sys.version.split()[0],"checks":CHECKS,"baseline":b,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase39_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase39_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-39\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5000]}\n\n")
print("PASS",len(CHECKS));print("base",b);print("inv",inv);print("outputs",OUTDIR/"ptc_phase39_report.json")
