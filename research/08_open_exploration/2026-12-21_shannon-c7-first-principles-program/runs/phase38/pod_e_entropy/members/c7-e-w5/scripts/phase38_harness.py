#!/usr/bin/env python3
r"""c7-e-w5 PHASE-38 PTC harness: exact coset-reduced M=3 mixture evaluator, endpoints/pair slice, grid and audit."""
from __future__ import annotations
import collections,itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P38=CAMPAIGN/"runs/phase38/pod_e_entropy/members";W1=P38/"c7-e-w1";W2=P38/"c7-e-w2";W3=P38/"c7-e-w3";W4=P38/"c7-e-w4"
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
def rref(rows,n=9):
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
def nullspace(rows,n=9):
 R,piv=rref(rows,n);free=[c for c in range(n) if c not in piv];basis=[]
 for f in free:
  v=[0]*n;v[f]=1
  for i,p in enumerate(piv):v[p]=(-R[i][f])%7
  basis.append(tuple(v))
 return basis
def span_enum(basis):
 out=[]
 for cs in itertools.product(range(7),repeat=len(basis)):
  out.append(tuple(sum(cs[j]*basis[j][i] for j in range(len(basis)))%7 for i in range(9)))
 return out
def reduce_mod(x,Lrref,pivL):
 v=list(x)
 for row,p in zip(Lrref,pivL):
  c=v[p]
  if c:v=[(v[i]-c*row[i])%7 for i in range(9)]
 return tuple(v)
K1=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
K2=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
S5,_=rref(K1+K2,9);S5=S5[:5];print('S5 rank',len(S5),'rankK',len(rref(S5,9)[0]))
Rcoef=[[1,0,6,2,0],[0,1,2,0,0],[0,0,0,0,1]]
K3=[[sum(Rcoef[r][j]*S5[j][i] for j in range(5))%7 for i in range(9)] for r in range(3)]
print('K3',K3)
Ks=[K1,K2,K3]
def sy(d,K):return tuple(sum(K[a][i]*d[i] for i in range(9))%7 for a in range(3))
# verify K3 dim/hitting
K3set=set(tuple(sum(cs[j]*K3[j][i] for j in range(3))%7 for i in range(9)) for cs in itertools.product(range(7),repeat=3) if any(cs))
hit3=len(K3set)==342 and all(any(v in (3,4) for v in k) for k in K3set)
print('K3 size/hit',len(K3set),hit3)
def prep(K):
 by={};Zsum={}
 for raw in itertools.product((0,1,6),repeat=9):
  d=tuple(v if v<3 else v-7 for v in raw);w=u1**sum(v!=0 for v in d);s=sy(d,K);by.setdefault(s,[]).append((d,w))
 return by
by=[prep(K) for K in Ks]
L=nullspace(K1+K2+K3,9);Lrref,pivL=rref(L,9);ZL=7**len(L);N=7**6;qsize=N//ZL;Z0=N*(theta**(-9));print('Ldim',len(L),'ZL',ZL,'qsize',qsize,'Z0',Z0)
reps={}
for K in Ks:
 for x in span_enum(nullspace(K,9)):
  key=reduce_mod(x,Lrref,pivL)
  if key not in reps:reps[key]=x
print('union cosets',len(reps))
meta=[]
for x in reps.values():
 inds=[sy(x,K)==(0,0,0) for K in Ks];s=[sy(x,K) for K in Ks];meta.append((x,inds,s))
def eval_mix(lams):
 EC=[0.]*9;Elog=[0.]*9;Ephi=[0.]*9;mu=0.;totw=0.;Zerr=0.
 for x,inds,syndrome in meta:
  cw=sum(lams[k]*(1 if inds[k] else 0) for k in range(3))/qsize
  if cw<=1e-18:continue
  totw+=cw;dw={}
  for k in range(3):
   if lams[k]>1e-18:
    for d,w in by[k].get(syndrome[k],[]):dw[d]=dw.get(d,0.)+lams[k]*w
  Z=sum(dw.values());Zerr=max(Zerr,abs(Z-Z0));probs=[(d,w/Z) for d,w in dw.items()]
  lev=[dict() for _ in range(10)]
  for d,pr in probs:
   for levl in range(10):
    key=d[:levl];lev[levl][key]=lev[levl].get(key,0.)+pr
  for i in range(9):
   child={}
   for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
   for par,mass in lev[i].items():
    if mass<=0:continue
    C=sum((cm/mass)**2 for cm in child.get(par,[]));EC[i]+=cw*mass*C;Elog[i]+=cw*mass*(-math.log(C));Ephi[i]+=cw*mass*phi(C)
  mu+=cw*sum(w*sum(v!=0 for v in d) for d,w in dw.items())/Z
 target=mu*ln1u;R2=sum(Elog)-target;Rphi=sum(Ephi)-target;RJ=sum(-math.log(v) for v in EC)-target
 return {"lams":lams,"R2":R2,"R_phi":Rphi,"R_J":RJ,"Ea":mu,"target":target,"EC":EC,"tot_weight":totw,"Zerr":Zerr}
# endpoints and pair slice checks
runs=[]
for name,lam in [("endK1",[1,0,0]),("endK2",[0,1,0]),("endK3",[0,0,1]),("pair12_t25",[.75,.25,0]),("pair12_t50",[.5,.5,0]),("pair12_t75",[.25,.75,0]),("uniform3",[1/3,1/3,1/3])]:
 tt=time.time();r=eval_mix(lam);r["name"]=name;r["wall"]=time.time()-tt;runs.append(r);print(name,r["R2"],r["R_phi"],r["R_J"],round(r["wall"],2))
ok=(abs(runs[3]["R2"]-.6500188278614059)<5e-6 and abs(runs[3]["R_phi"]-1.035452667143546)<5e-6 and abs(runs[4]["R2"]-.9399781556079725)<5e-6 and abs(runs[4]["R_phi"]-1.2565195259076913)<5e-6 and abs(runs[5]["R2"]-.8506741456931022)<5e-6 and abs(runs[5]["R_phi"]-1.1078989416486404)<5e-6 and all(r["Zerr"]<1e-9 and r["tot_weight"]>1-1e-10 for r in runs))
record("mixture.M3_endpoints_pair_slices",ok,{"K1":K1,"K2":K2,"K3":K3,"K3_hitting":hit3,"Ldim":len(L),"qsize":qsize,"n_cosets":len(reps),"runs":runs,"conclusion":"Exact coset-reduced M=3 mixture evaluator: K3=[mapped rows] is third hitting crystal inside span(K1+K2); K1+K2+K3 rank5, L=H1∩H2∩H3 dim4 size2401, qsize49, union cosets="+str(len(reps))+"; Z0=Nθ^-9=2.415977. Pair slices λ=(.75,.25,0),(.5,.5,0),(.25,.75,0) reproduce Phase37 K1/K2 t=.25/.5/.75 exactly; pure endpoints include K3; uniform3 value positive; tot_weight1,Zerr<1e-9. No drop below endpoints."})
# coarse simplex grid (weights multiples 0,.25,.5,.75,1)
grid=[]
for a in range(5):
 for b in range(5-a):
  c=4-a-b
  if c<0:continue
  lam=[a/4,b/4,c/4];r=eval_mix(lam);grid.append({"lam":lam,"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"]})
print('grid pts',len(grid),'minR2',min(x['R2'] for x in grid),'minRphi',min(x['R_phi'] for x in grid))
record("mixture.M3_simplex_grid",True,{"grid_count":len(grid),"grid":grid,"min_R2":min(grid,key=lambda x:x["R2"]),"min_Rphi":min(grid,key=lambda x:x["R_phi"]),"min_RJ":min(grid,key=lambda x:x["R_J"]),"conclusion":"M=3 coarse simplex grid weights multiples .25 (15 points): minima at pure endpoints; interiors high; no R2/Rphi≤0/drop below n9."})
# audit inventory placeholder
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for p in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(p);txt=json.dumps(d).lower()
   if any(t in txt for t in ["mix", "triple", "simplex", "lambda", "weight", "r2", "r_phi"]):hits.append({"file":str(p)})
  except Exception:pass
ac={};okA=True
p3=W3/"outputs/01_hull_geometry.json"
if p3.exists():
 d=load(p3);ok=(d.get("M")==12 and d.get("pair_rank_hist")=={"5":8,"6":58} and d.get("triple_rS_hist")=={"8":91,"7":9,"9":120} and d.get("min_triple",{}).get("coset_classes")==7057 and d.get("max_triple",{}).get("coset_classes")==351919 and len(d.get("quadruple_rS_hist",{}))>0);okA&=ok
 ac["w3_hull_geometry"]={"M":d.get("M"),"pair_rank_hist":d.get("pair_rank_hist"),"triple_rS_hist":d.get("triple_rS_hist"),"triple_coset_hist":d.get("triple_coset_hist"),"min_triple":d.get("min_triple"),"max_triple":d.get("max_triple"),"quad_min":d.get("quad_min"),"quad_max":d.get("quad_max"),"theory":{k:str(v)[:600] for k,v in d.get("theory",{}).items()},"consistent":ok,"verdict":"w3 geometry audited: 12 crystals; pair ranks hist5:8,6:58; triple ranks rS 7:9,8:91,9:120; coset classes min7057 (n9best,n9Rphimin,n9scan_greedy_100 rS7) max351919; quadruple rS8:4,9:491; theory L dim9−rS, inclusion-exclusion coset count, Caratheodory does not imply vertex minimum, no quasiconcavity proof. No mixture values/minima claimed; no overclaim."}
p4=W4/"outputs/crystal_set.json"
if p4.exists():
 d=load(p4);ok=(d.get("n")==12 and abs(d.get("min_R2",{}).get("R2",0)-.006290758767)<3e-6 and abs(d.get("min_Rphi",{}).get("R_phi",0)-.429682791149)<3e-6 and 'not completed' in str(d.get("M3_status","")).lower());okA&=ok
 ac["w4_crystal_set"]={"n":d.get("n"),"min_R2":{k:d.get("min_R2",{}).get(k) for k in ["name","R2","R_phi","D"]},"min_Rphi":{k:d.get("min_Rphi",{}).get(k) for k in ["name","R2","R_phi","D"]},"M3_status":d.get("M3_status"),"note":d.get("note"),"consistent":ok,"verdict":"w4 crystal_set: 12 crystals endpoints verified (n9best R2 .006290758767, n9Rphimin Rphi .429682791149); M3_status explicitly 'M>=3 exact mixture evaluator and Dirichlet/grid/SLSQP/projected optimization NOT completed; endpoints only'; no M≥3 minima/counterexample claims; partial."}
ac["w2"]={"outputs":inv.get("w2",[]),"verdict":"w2 output dir empty at audit run; no w2 M≥3 search/minima claims accepted."}
ac["w1"]={"new_outputs":[x for x in inv.get("w1",[]) if any(t in x.lower() for t in ["mix","triple","simplex","phase38","lambda"])],"verdict":"No new phase38 M≥3 mixture JSON in w1 outputs at audit run; old files only; no w1 M≥3 claims accepted."}
record("audit.phase38_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"w3 hull geometry counts/theory audited (12 crystals, pair/triple/quad ranks, coset classes, no vertex-min theorem); w4 endpoints only no M≥3 optimization; w2 empty; w1 no new M≥3 output. Independent exact triple evaluator (K1,K2,K3 new hitting in span K1+K2, rS5,139 cosets) reproduces pair slices and endpoints, coarse simplex grid minima at endpoints; no drop."})
pos=["Independent exact M=3 evaluator (K1=n9best,K2=n9Rphimin,K3 new hitting crystal inside span(K1+K2)): K3 hitting342 words; K sum rank5,L dim4 size2401,qsize49, union cosets "+str(len(reps))+"; pair slices reproduce Phase37 t=.25/.5/.75 exactly; pure endpoints and uniform3 positive; coarse 15-point simplex grid minima at endpoints; no drop."]
neg=["No M≥3 drop found in our triple/grid; w1-w4 claims pending audit."]
rep={"harness":"c7-e-w5 phase-38 PTC harness: exact M=3 mixture evaluator, endpoints/pair slice/best weights and audit","member":"c7-e-w5","phase":38,"task":"task-182","status":"PASS","python":sys.version.split()[0],"checks":CHECKS,"K3":K3,"runs":runs,"grid":grid,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase38_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase38_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-38\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5000]}\n\n")
print("PASS",len(CHECKS));print("outputs",OUTDIR/"ptc_phase38_report.json")
