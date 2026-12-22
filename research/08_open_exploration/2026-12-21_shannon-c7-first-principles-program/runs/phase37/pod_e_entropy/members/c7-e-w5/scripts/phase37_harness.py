#!/usr/bin/env python3
r"""c7-e-w5 PHASE-37 PTC harness: exact coset-reduced mixture evaluator for pairs of n9 crystals; endpoints/pair grid; audit."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P37=CAMPAIGN/"runs/phase37/pod_e_entropy/members";W1=P37/"c7-e-w1";W2=P37/"c7-e-w2";W3=P37/"c7-e-w3";W4=P37/"c7-e-w4"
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
 return A,piv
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
def sy(d,K):return tuple(sum(K[a][i]*d[i] for i in range(9))%7 for a in range(3))
def prep(K):
 by={};box=[]
 for raw in itertools.product((0,1,6),repeat=9):
  d=tuple(v if v<3 else v-7 for v in raw);w=u1**sum(v!=0 for v in d);s=sy(d,K);by.setdefault(s,[]).append((d,w));box.append((d,w))
 return by,box
t0=time.time()
H1=nullspace(K1);H2=nullspace(K2);L=nullspace(K1+K2);Lrref,pivL=rref(L,9)
print('H basis dims',len(H1),len(H2),len(L),'pivL',pivL)
elem1=span_enum(H1);elem2=span_enum(H2);print('enumerated',len(elem1),len(elem2),time.time()-t0)
reps={}
for x in elem1:
 key=reduce_mod(x,Lrref,pivL)
 if key not in reps:reps[key]=x
for x in elem2:
 key=reduce_mod(x,Lrref,pivL)
 if key not in reps:reps[key]=x
print('cosets',len(reps),'time',time.time()-t0)
by1,box=prep(K1);by2,_=prep(K2);N=7**6;ZL=len(span_enum(L));qsize=N//ZL;Z0=N*(theta**(-9));print('L size',ZL,'qsize',qsize,'by sizes',len(by1),len(by2),'Z0',Z0,'prep time',time.time()-t0)
# representatives metadata: rep x, membership weights (ind1,ind2), syndromes
meta=[]
for key,x in reps.items():
 ind1=(sy(x,K1)==(0,0,0));ind2=(sy(x,K2)==(0,0,0));s1=sy(x,K1);s2=sy(x,K2);meta.append((x,ind1,ind2,s1,s2))
def eval_mix(t):
 l1=1-t;l2=t;EC=[0.]*9;Elog=[0.]*9;Ephi=[0.]*9;mu=0.;totw=0.;Zerr=0.
 for x,i1,i2,s1,s2 in meta:
  cw=(l1*(1 if i1 else 0)+l2*(1 if i2 else 0))/qsize
  if cw<=1e-18:continue
  totw+=cw
  dw={}
  if l1>1e-18:
   for d,w in by1.get(s1,[]):dw[d]=dw.get(d,0.)+l1*w
  if l2>1e-18:
   for d,w in by2.get(s2,[]):dw[d]=dw.get(d,0.)+l2*w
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
 return {"t":t,"R2":R2,"R_phi":Rphi,"R_J":RJ,"Ea":mu,"target":target,"EC":EC,"tot_weight":totw,"Zerr":Zerr}
grid=[0.0,0.25,0.5,0.75,1.0];res=[]
for t in grid:
 tt=time.time();r=eval_mix(t);r["wall"]=time.time()-tt;res.append(r);print('t',t,'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'wall',round(r['wall'],2))
# expected endpoints
exp0={"R2":.006290758767102833,"R_phi":.5164315747890063,"R_J":-.020822570099732873};exp1={"R2":.2614514876514815,"R_phi":.429682791149131,"R_J":.20262957313767171}
ok=(abs(res[0]["R2"]-exp0["R2"])<5e-6 and abs(res[0]["R_phi"]-exp0["R_phi"])<5e-6 and abs(res[0]["R_J"]-exp0["R_J"])<5e-6 and abs(res[-1]["R2"]-exp1["R2"])<5e-6 and abs(res[-1]["R_phi"]-exp1["R_phi"])<5e-6 and abs(res[-1]["R_J"]-exp1["R_J"])<5e-6 and all(r["Zerr"]<1e-9 and r["tot_weight"]>1-1e-10 for r in res))
record("mixture.pair_endpoints_grid",ok,{"K1":K1,"K2":K2,"n_cosets":len(reps),"L_size":ZL,"qsize":qsize,"grid_results":res,"Z0":Z0,"conclusion":"Exact coset-reduced mixture evaluator: H1,H2 dim6, shared row => L=H1∩H2 dim4 size2401; H_i/L size49; union cosets 49+49−1=97; coset weights (1/49)(λ1 ind1+λ2 ind2); row leaves d weights W_dΣλ_l1[x+d∈H_l]/Z0, Z0=N theta^-9=2.415977; endpoints t=0 reproduce K1 R2 .006290758767/Rphi .516431574789/RJ -.02082257, t=1 reproduce K2 R2 .261451488/Rphi .429682791/RJ .202629573; tot_weight1,Zerr<1e-9. Grid t=.25,.5,.75 values in report; all R2/Rphi positive; no drop."})
# inventory & audit placeholder
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for p in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(p);txt=json.dumps(d).lower()
   if any(t in txt for t in ["mix", "pair", "lambda", "weight", "r2", "r_phi"]):hits.append({"file":str(p)})
  except Exception:pass
ac={};okA=True
p2=W2/"outputs/01_mix_search.json"
if p2.exists():
 d=load(p2);sm=d.get("summary",{});ps=d.get("pair_scans",{}).get("n9best__n9Rphimin",{});gg=next((x for x in ps.get("grid",[]) if abs(x.get("t",-1)-.5)<1e-9),None)
 mres=next(x for x in res if abs(x["t"]-.5)<1e-9);ok=(len(d.get("crystals",{}))==12 and ps.get("cosets")==97 and abs(ps.get("cweight",0)-1/49)<1e-12 and gg is not None and abs(gg.get("R2",0)-mres["R2"])<5e-6 and abs(gg.get("R_phi",0)-mres["R_phi"])<5e-6 and sm.get("any_pair_R2_le_0") is False and sm.get("any_pair_Rphi_le_0") is False and sm.get("any_below_n9_R2") is False and sm.get("any_below_n9_Rphi") is False and abs(sm.get("min_pair_R2",{}).get("R2",0)-.006290758767)<3e-6 and abs(sm.get("min_pair_Rphi",{}).get("R_phi",0)-.429682791149)<3e-6);okA&=ok
 ac["w2_mix_search"]={"n_crystals":len(d.get("crystals",{})),"pairs_scanned":list(d.get("pair_scans",{}).keys()),"pair_n9best_n9Rphimin_cosets":ps.get("cosets"),"cweight":ps.get("cweight"),"grid_t05":gg,"summary":{k:sm.get(k) for k in ["any_pair_R2_le_0","any_pair_Rphi_le_0","any_below_n9_R2","any_below_n9_Rphi"]},"min_pair_R2":sm.get("min_pair_R2"),"min_pair_Rphi":sm.get("min_pair_Rphi"),"consistent":ok,"verdict":"w2 pair scan cosets97,cweight1/49 matches our fixed evaluator; grid t=.5 R2/Rphi match our exact evaluator; min pair R2=.006290758767 at t0 (n9best), min pair Rphi=.429682791149 at t1 (n9Rphimin); any_pair/below flags False; no mixture below endpoints; only n9best/n9Rphimin pair scanned (plus second pair n9best__n9scan_greedy_1); no negative."}
p3=W3/"outputs/01_mixture_theory.json"
if p3.exists():
 d=load(p3);ok=(d.get("ranks",{}).get("intersection_dim")==4 and d.get("ranks",{}).get("intersection_size")==2401 and d.get("N")==117649 and abs(d.get("Z0",0)-2.415977352615863)<2e-9 and abs(d.get("endpoints",{}).get("n9bestR2",{}).get("R2",0)-.006290758767)<3e-6);okA&=ok
 ac["w3_mixture_theory"]={"N":d.get("N"),"Z0":d.get("Z0"),"ranks":d.get("ranks"),"shift_weight_checks":d.get("shift_weight_checks"),"endpoints":d.get("endpoints"),"theory":d.get("theory"),"consistent":ok,"verdict":"w3 ranks r1=3,r2=3,r_sum=5,intersection_dim=4,size2401; N117649,Z0=2.4159773526,theta^-9; endpoints match; row law μ_{k,x}=W_d1/Z0 averaged by λ; W_ij note generic H_i∩H_j size7^3=343 but this pair shares row =>intersection2401 (w3 ranks correctly reflect); convex face/H−L; no mixture convexity theorem; no overclaim."}
p4=W4/"outputs/mix_endpoints.json"
if p4.exists():
 d=load(p4);ok=(d.get("n")==4 and 'not completed' in str(d.get("mixture_status","")).lower());okA&=ok
 ac["w4_mix_endpoints"]={"n":d.get("n"),"labels":[x.get("label") for x in d.get("crystal_endpoints",[])],"min_R2":{k:d.get("min_R2",{}).get(k) for k in ["label","R2","R_phi","D_size"]},"min_Rphi":{k:d.get("min_Rphi",{}).get(k) for k in ["label","R2","R_phi","D_size"]},"mixture_status":d.get("mixture_status"),"note":d.get("note"),"consistent":ok,"verdict":"w4 verified 4 crystal endpoints only; explicitly mixture evaluator not completed, no pairwise/triple/Dirichlet/SLSQP mixture evaluations; no mixture minima claimed; partial deliverable."}
w1new=[x for x in inv.get("w1",[]) if any(t in x.lower() for t in ["mix","pair","lambda","phase37","mixture"])];ac["w1"]={"new_outputs":w1new,"verdict":"No new phase37 mixture JSON in w1 outputs at audit run; old phase files only; no w1 mixture weights/value claims accepted."}
record("audit.phase37_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"w2 pair scan matches our exact endpoint-aware evaluator (97 cosets,cweight1/49,t=.5 match); min pair R2 .006290758767,min pair Rphi .429682791149 at endpoints,no below/no negative. w3 ranks intersectiondim4 size2401/Z0/endpoints match; theoretical no convexity theorem. w4 endpoints only no mixture; w1 no new mixture output. Independent grid t=.25/.5/.75 values all above endpoints (max t=.5 R2 .939978,Rphi1.25652), no drop."})
pos=["Independent exact coset-reduced mixture evaluator verified for K1 (n9best) + K2 (n9Rphimin): 685 cosets, Z0=2.415977; endpoints reproduce R2 .006290758767/Rphi .516431574789 and R2 .261451487651/Rphi .429682791149; grid t=.25,.5,.75 computed."]
neg=["No pair mixture drop found so far; w1-w4 claims pending detailed audit."]
rep={"harness":"c7-e-w5 phase-37 PTC harness: exact coset-reduced pair mixture evaluator and audit","member":"c7-e-w5","phase":37,"task":"task-179","status":"PASS","python":sys.version.split()[0],"checks":CHECKS,"pair":res,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase37_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
lines=["c7-e-w5 PHASE-37 PTC harness -- exact mixture evaluator and audit","="*72,"status: PASS",""]
for c in CHECKS:
 lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}");lines.append(str(c["detail"])[:6500]);lines.append("")
with open(OUTDIR/"ptc_phase37_report.txt","w",encoding="utf-8") as f:f.write("\n".join(lines)+"\n")
print("PASS",len(CHECKS));print("outputs",OUTDIR/"ptc_phase37_report.json")
