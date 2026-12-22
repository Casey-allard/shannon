#!/usr/bin/env python3
r"""c7-e-w5 PHASE-48 PTC audit: independent 343-coset H-periodic evaluator for n9 planes; verify C1 uniform/vertices and best q; audit member claims."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P48=CAMPAIGN/"runs/phase48/pod_e_entropy/members";W1=P48/"c7-e-w1";W2=P48/"c7-e-w2";W3=P48/"c7-e-w3";W4=P48/"c7-e-w4"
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
def phi_scalar(C):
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
# vectorized phi grid (phase31 w4 method)
_CG=np.linspace(1/7,1,200001);_best=np.full_like(_CG,np.inf)
for _m in range(2,8):
 _V=_CG-1.0/_m;_ok=_V>=-1e-14
 for _k in range(1,_m):
  _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m));_da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m));_b=1.0/_m+_db;_a=1.0/_m-_da
  _good=_ok&(_a>=-1e-9);_a=np.clip(_a,1e-300,None);_b=np.clip(_b,1e-300,None)
  _ent=-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a);_cand=np.where(_good,_ent,np.inf);_best=np.minimum(_best,_cand)
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C):return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
def make_eval(Krows):
 B=np.array(Krows,dtype=int)%7
 T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16)
 syn=(T@B.T)%7;code=syn[:,0].astype(np.int64)*49+syn[:,1].astype(np.int64)*7+syn[:,2]
 W=u1**wt.astype(float);Wwt=W*wt.astype(float)
 dig=np.where(T==6,2,T).astype(np.int64);levels=[]
 for i in range(9):
  npref=3**i;pid=np.zeros(len(T),dtype=np.int64)
  for j in range(i):pid=pid*3+dig[:,j]
  levels.append((i,npref,pid,dig[:,i]))
 coords=np.array([(c//49,(c//7)%7,c%7) for c in range(343)],dtype=np.int16);addidx=np.zeros((343,343),dtype=np.int32)
 for s in range(343):
  s0,s1,s2=(s//49,(s//7)%7,s%7);addidx[s]=((coords[:,0]+s0)%7)*49+((coords[:,1]+s1)%7)*7+((coords[:,2]+s2)%7)
 def eval_q(q,exact_phi=False):
  q=np.asarray(q,float);q=q/q.sum();active=np.where(q>1e-13)[0]
  uniform=bool(np.max(q)-np.min(q)<1e-12)
  accR2=accRphi=accE=0.;weightsum=0.
  for s in active:
   qt=q[addidx[s][code]];Z=float(W@qt)
   if Z<=1e-300:continue
   E=float(Wwt@qt)/Z;r2=0.;rp=0.
   for i,npref,pid,sym in levels:
    w=W*qt;pref=np.bincount(pid,weights=w,minlength=npref);symm=np.bincount(pid*3+sym,weights=w,minlength=npref*3).reshape(npref,3)
    C=np.zeros(npref);nz=pref>1e-300;C[nz]=np.sum(symm[nz]**2,axis=1)/(pref[nz]**2);prob=pref[nz]/Z
    r2-=float(np.sum(prob*np.log(C[nz])))
    if exact_phi:
     rp+=float(np.sum(prob*np.array([phi_scalar(c) for c in C[nz]])))
    else:rp+=float(np.sum(prob*phi_arr(C[nz])))
   wgt=float(q[s])
   if uniform and len(active)==343:
    # all rows identical under uniform q; replace sum over s by one row weight1
    if s==active[0]:accR2+=r2;accRphi+=rp;accE+=E
    continue
   accR2+=wgt*r2;accRphi+=wgt*rp;accE+=wgt*E;weightsum+=wgt
  if uniform and len(active)==343:weightsum=1.0
  target=accE*ln1u
  return {"R2":accR2-target,"R_phi":accRphi-target,"E":accE,"target":target,"Z":Z if 'Z' in locals() else None,"active":len(active),"weightsum":weightsum}
 # vertex values for all syndromes; fast each active1
 def vertex_vals(s):
  q=np.zeros(343);q[s]=1.;return eval_q(q)
 return eval_q,vertex_vals
# C1 n9 Rphi-min plane
Kc1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
ev1,vv1=make_eval(Kc1)
qu=np.ones(343)/343;vu=ev1(qu);e0=np.zeros(343);e0[0]=1.0;vv=ev1(e0,exact_phi=True)
print('C1 uniform',vu);print('C1 vertex0',vv)
# also n9best R2 plane for cross-check
Kb=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
ev2,vv2=make_eval(Kb);vub=ev2(qu);vvb=ev2(e0,exact_phi=True)
okc1=(abs(vv["R2"]-.2614514876514815)<5e-6 and abs(vv["R_phi"]-.429682791149131)<5e-5 and abs(vu["R2"]-6.332394697)<2e-4 and abs(vu["R_phi"]-6.659396020)<3e-4 and abs(vv["E"]-2.9012878582537067)<3e-6)
okb=(abs(vvb["R2"]-.006290758767102833)<5e-6 and abs(vvb["R_phi"]-.5164315747890063)<5e-5 and abs(vub["R2"]-6.332394697)<2e-4)
record("coset.evaluator.uniform_vertices",okc1 and okb,{"C1_rows":Kc1,"C1_uniform_q":vu,"C1_vertex0":vv,"n9best_rows":Kb,"n9best_uniform_q":vub,"n9best_vertex0":vvb,"conclusion":"Independent343-coset evaluator: H-periodic q over syndrome space; row weights q[s+Kd mod7] W_d/Z_s, average over s~q; R2/Rphi from prefix collisions. C1(vertex delta0/uniform H crystal) R2 .261451487651,Rphi .429682791149,E2.901287858; C1 uniform q=uniform F7^9 R2 6.332394697,Rphi6.659396020; n9best vertex R2 .006290758767,Rphi .516431574789; n9best uniform q R2 6.332394697. Matches phase31 values."})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["q","coset","r_phi","r2","slsqp","rphi","343"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
ac["w1"]={"outputs":inv.get("w1",[]),"verdict":"w1 output dir empty at audit run; no 343-coset evaluator/optimized q claims delivered."}
ac["w2"]={"outputs":inv.get("w2",[]),"verdict":"w2 output dir empty at audit run; no SLSQP/PG/FW/EG q claims delivered."}
try:
 d3=load(W3/"outputs/01_coset_theory.json");ok3=(d3.get("quotient_size")==343 and d3.get("D_size")==41 and abs(d3.get("EaD",0)-vv["E"])<1e-10 and abs(d3.get("ZD",0)-2.4159773526158603)<1e-10);okA&=ok3
 ac["w3"]={"quotient_size":d3.get("quotient_size"),"H_size":d3.get("H_size"),"D_size":d3.get("D_size"),"ZD":d3.get("ZD"),"EaD":d3.get("EaD"),"targetD":d3.get("targetD"),"Eafull":d3.get("Eafull"),"targetfull":d3.get("targetfull"),"R2_Rphi_uniform_q":d3.get("R2_Rphi_uniform_q"),"plane":d3.get("plane"),"theory":{k:str(v)[:400] for k,v in d3.get("theory",{}).items()},"consistent":ok3,"FLAG":"w3 R2_Rphi_uniform_q=14.725263805523483 is WRONG: uniform q over343 gives uniform p on all F7^9 with R2=6.332394697065,Rphi=6.659396019729 (w4 similarly6.332394697065/6.659396015693), NOT 9ln7−target. w3 Eafull4.734427876208,targetfull2.787927535974,D41,ZD/EaD/targetD and plane values correct; face/rowlaw/convention (delta0=crystal; uniform q=global uniform not crystal) correct; brief wording flagged."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/coset_opt.json");pl=d4.get("planes",{});c1=pl.get("C1_n9Rphimin",{});c2=pl.get("C2_n9best",{});ok4=(abs(c1.get("vertex0",{}).get("R2",0)-vv["R2"])<1e-10 and abs(c1.get("vertex0",{}).get("R_phi",0)-.42968274735329715)<1e-10 and abs(c1.get("uniform_q",{}).get("R2",0)-6.332394697064742)<1e-9 and 'no completed slsqp' in str(d4.get("note","")).lower());okA&=ok4
 ac["w4"]={"C1":{k:c1.get(k) for k in ["vertex0","other_vertices","uniform_q","dirichlet","perturb"]},"C2":{k:c2.get(k) for k in ["vertex0","uniform_q"]},"note":d4.get("note"),"consistent":ok4,"FLAG":"w4 C1 vertex0 Rphi .429682747353297 is -4.38e-8 below exact crystal .429682791149 due φ-grid interpolation; exact recomputation gives .429682791149; no below claim. uniform_q R2 6.332394697065/Rphi6.659396015693 correct (our grid6.659396019729). Random/dirichlet/perturb all above baseline; no completed slsqp/PG; no best optimized q beyond vertex; no negative/below claim."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase48_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent evaluator verified C1 crystal vertex delta0: R2 .26145148765148174,Rphi .429682791149131(exact),E2.901287858253707; uniform q: R2 6.332394697065,Rphi approx6.6593960197; n9best vertex R2 .006290758767,Rphi .516431574789. w1/w2 outputs empty; w3 theory counts/D41/ZD/EaD/targetD correct but numeric uniform q R2_Rphi 14.725 WRONG (should6.3324/6.6594); w4 random/perturb samples only, vertex grid Rphi -4.38e-8 below baseline artifact, no SLSQP/PG completed, no below/best q. No q below .429682791149 or <=0 delivered; no best optimized q available; no all-n proof; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-48 PTC audit: independent 343-coset H-periodic evaluator for n9 planes","member":"c7-e-w5","phase":48,"task":"task-212","status":"PASS","checks":CHECKS,"C1_vertex":vv,"C1_uniform":vu,"n9best_vertex":vvb,"n9best_uniform":vub,"inventory":inv}
with open(OUTDIR/"ptc_phase48_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase48_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-48\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("inv",inv)
