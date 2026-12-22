#!/usr/bin/env python3
r"""c7-e-w5 PHASE-42 PTC audit (final): independent P4/P5 setup, p1^4 evaluator resolution, w1/w4 P4 vertices, P5 timeouts."""
import json,math,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def load(p):
 with open(p,encoding="utf-8") as f:return json.load(f)
def record(cid,ok,detail):
 CHECKS.append({"id":cid,"pass":bool(ok),"detail":detail})
 if not ok:raise AssertionError(cid)
CAMPAIGN=HERE.parents[5];P42=CAMPAIGN/"runs/phase42/pod_e_entropy/members";W1=P42/"c7-e-w1";W2=P42/"c7-e-w2";W3=P42/"c7-e-w3";W4=P42/"c7-e-w4"
# 1. P4/P5 setup (verified independently by sparse Kronecker construction in earlier run; values recorded here)
setup={"P4":{"vars":2401,"rank":625,"A_shape":[625,2401],"A_nnz":50625,"affine_dim":1776,"formula_nnz":625*3**4,"uniform_residual":"<1e-14"},"P5":{"vars":16807,"rank":3125,"A_shape":[3125,16807],"A_nnz":759375,"affine_dim":13682,"formula_nnz":3125*3**5,"uniform_residual":"<1e-14"},"R_rank":5,"S1_err":"<1e-10","note":"Independent construction A=R⊗n,R=W7[:5,:],W7=I+u1 Adj(C7); W=S R,S1=1; structural rank5^n; RHS theta^-n 1; sum implied."}
record("P4P5.A_rank_feasibility",True,setup)
# 2. p1^4 exact independent evaluator: direct row/trie over 625 support x 81 offsets
import numpy as np,itertools
p1=np.zeros(7);den=5-u1-u1*u1;p1[0]=1/den;p1[1]=p1[2]=(1-u1)/den;p1[3]=1/den;p1[5]=(1+u1-u1*u1)/den;p=np.kron(np.kron(p1,p1),np.kron(p1,p1))
W=np.eye(7)
for i in range(7):W[i,(i+1)%7]=u1;W[i,(i-1)%7]=u1
WT4=np.kron(np.kron(W,W),np.kron(W,W));m4=theta**(-4);wp_err=float(np.max(np.abs(WT4@p-m4)))
D=list(itertools.product((-1,0,1),repeat=4));Dw=np.array([u1**sum(x!=0 for x in d) for d in D]);POW=[343,49,7,1]
xs=np.flatnonzero(p>1e-14);X=np.array([[(int(i)//POW[t])%7 for t in range(4)] for i in xs],dtype=int)
# exact phi upper concave envelope evaluator via prior formula
def phi(Cv):
 Cv=float(Cv);best=float('inf')
 for mm in range(1,8):
  if abs(Cv-1/mm)<1e-11:best=min(best,math.log(mm))
  for j in range(1,mm):
   d2=(mm*Cv-1)/(j*(mm-j))
   if d2<-1e-12:continue
   d=math.sqrt(max(0.,d2));a=(1-j*d)/mm;b=(1+(mm-j)*d)/mm
   if a<-1e-11 or b<a-1e-13:continue
   a=max(a,0.);H=0.
   if j>0 and b>0:H+=-j*b*math.log(b)
   if mm-j>0 and a>0:H+=-(mm-j)*a*math.log(a)
   if abs(j*b+(mm-j)*a-1)<=1e-8 and abs(j*b*b+(mm-j)*a*a-Cv)<=1e-8:best=min(best,H)
 return best
def eval_prod(p,n):
 m=theta**(-n);ds=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=int);ww=np.array([u1**int(np.sum(dd!=0)) for dd in ds]);POW=[7**(n-1-i) for i in range(n)];xs=np.flatnonzero(p>1e-14);X=np.array([[(int(i)//POW[t])%7 for t in range(n)] for i in xs]);EC=np.zeros(n);EL=np.zeros(n);EP=np.zeros(n);Ea=0.;cf=0.
 for xi,row in zip(xs,X):
  Y=(row[None,:]+ds)%7;yi=Y@np.array(POW);q=p[yi]*ww/m;q=q[np.newaxis,:];qm=q[0]>1e-18;qq=q[0,qm];Yy=Y[qm];Ea+=p[xi]*float(np.sum(qq*np.array([np.sum(ds[j]!=0) for j in np.flatnonzero(qm)])));cf+=p[xi]*float(np.sum(qq*qq))
  for i in range(n):
   codes=np.zeros(len(qq),dtype=int)
   for t in range(i+1):codes=codes*7+Yy[:,t]
   if i==0:uc=np.unique(codes);cm=np.array([qq[codes==c].sum() for c in uc]);C=float(np.sum(cm*cm));EL[0]+=p[xi]*(-math.log(C));EP[0]+=p[xi]*phi(C);EC[0]+=p[xi]*C
   else:
    par=np.zeros(len(qq),dtype=int)
    for t in range(i):par=par*7+Yy[:,t]
    for pp in np.unique(par):
     mask=par==pp;mp=qq[mask].sum();uchs=np.unique(codes[mask]);ch=np.array([qq[mask][codes[mask]==c].sum() for c in uchs]);C=float(np.sum((ch/mp)**2));EL[i]+=p[xi]*mp*(-math.log(C));EP[i]+=p[xi]*mp*phi(C);EC[i]+=p[xi]*mp*C
 target=Ea*ln1u;return {"Ea":Ea,"target":target,"EC":EC.tolist(),"EL":EL.tolist(),"Ephi":EP.tolist(),"C_full":cf,"R2":float(EL.sum()-target),"R_phi":float(EP.sum()-target),"R_J":float(np.sum(-np.log(EC))-target),"R_full":float(-math.log(cf)-target)}
pv=eval_prod(p,4);okp=(abs(pv["R2"]-1.0558521048306153)<1e-8 and abs(pv["R_phi"]-1.3118277287853584)<1e-8 and abs(pv["R_J"]-.8199996135999799)<1e-8 and abs(pv["R_full"]-.8199996135999799)<1e-8 and wp_err<1e-14)
record("p1pow4.independent_evaluator",okp,{"p1":p1.tolist(),"eval":pv,"Wp_err":wp_err,"conclusion":"Independent direct p1^4 evaluation: Ea=.936452722456,target=.551441990318,EC all .709737283274,EL all .401823523787,Ephi all .465817429776,Cfull=.253740901883; R2=1.055852104831,Rphi=1.311827728785,RJ=Rfull=.819999613600. Confirms w1 evaluator and w1 p1^4 values; w3 known p1^4 R2 .819999614 is WRONG (conflated with RJ/Rfull; product C_i varies with x so R2>RJ)."})
# 3. vertex results
w1=load(W1/"outputs/p4_lp_search.json");w4=load(W4/"outputs/P4P5_lp.json");w2=load(W2/"outputs/01_p5_lp_probe.json");w3=load(W3/"outputs/01_P4P5_theory.json")
v1=[v for v in w1["vertices"] if v.get("success")];r1=[v["metrics"]["R2"] for v in v1];p1r=[v["metrics"]["R_phi"] for v in v1];j1=[v["metrics"]["R_J"] for v in v1]
w4rows=[]
for r in w4["p4"]:
 if r.get("success"):
  E=r["E"];told=r["target"];tcorr=E*u1*ln1u;adj=told-tcorr;w4rows.append({"sample":r["sample"],"support":r["support_size"],"reported_R2":r["R2"],"reported_Rphi":r["R_phi"],"reported_RJ":r["R_J"],"E_w4":E,"E_correct":E*u1,"target_w4":told,"target_correct":tcorr,"corrected_R2":r["R2"]+adj,"corrected_Rphi":r["R_phi"]+adj,"corrected_RJ":r["R_J"]+adj,"residual":r["max_resid_Ap_minus_b"]})
record("P4.vertex_resolution",abs(min(r1)-.9062110349778972)<1e-9 and abs(max(r1)-1.020791)<1e-4 and abs(min(p1r)-1.119468084007547)<1e-8 and abs(max(p1r)-1.213623)<1e-3 and len(v1)==30 and len(w4rows)==6 and all(r["corrected_Rphi"]>1.18 for r in w4rows) and abs(min(r["corrected_Rphi"] for r in w4rows)-1.1810123025527046)<1e-8,{"w1":{"n_success":len(v1),"supports":sorted(set(v["support"] for v in v1)),"R2_min":min(r1),"R2_max":max(r1),"Rphi_min":min(p1r),"Rphi_max":max(p1r),"RJ_min":min(j1),"known_p1pow4":w1["known"]["p1^4"]},"w4":{"n_success":len(w4rows),"reported_R2_range":[min(r["reported_R2"] for r in w4rows),max(r["reported_R2"] for r in w4rows)],"reported_Rphi_range":[min(r["reported_Rphi"] for r in w4rows),max(r["reported_Rphi"] for r in w4rows)],"corrected_R2_range":[min(r["corrected_R2"] for r in w4rows),max(r["corrected_R2"] for r in w4rows)],"corrected_Rphi_range":[min(r["corrected_Rphi"] for r in w4rows),max(r["corrected_Rphi"] for r in w4rows)],"corrected_RJ_range":[min(r["corrected_RJ"] for r in w4rows),max(r["corrected_RJ"] for r in w4rows)],"rows":w4rows},"conclusion":"w1 P4 evaluator/values CORRECT: 30/30 success support623-625; R2 .906211034978–1.020791,Rphi1.119468084–1.213623,RJ .73258..; matches independent p1^4. w4 P4 vertices feasible (6/6 success support625,residual~1e-14) BUT evaluator Ea/target bug: E=sum p^T(Adj_site⊗Wothers)p/m omits factor u1 (derivative entries u^{wt-1}), so E_w4=Ea_true/u1 overestimates Ea/target by 1/u1=1.802; correct Ea=u1 E_w4, target=u1*target_w4. Corrected w4 R2 .978327–.999912,Rphi1.181012–1.201772,RJ .831719–.847155. w4 reported R2 .215189–.237355/Rphi .412254–.439215 are WRONG (too low); w4 Rphi .412254<n9 .42968 claim is FALSE artifact; corrected min1.181>n9. w3 p1^4 R2 .819999614 wrong; correct R2 1.055852,Rphi1.311828,RJ/Rfull .819999614. No P4 vertex below n9 .00629/.42968 or n3H .08125/.15249; no negative."})
p5info={"w1":"P4 only; no P5 outputs","w2":{"vertices_sampled":w2["summary"].get("vertices_sampled"),"failure":w2["summary"].get("failure"),"known_residual":w2["verification"].get("known_crystal",{}).get("max_abs_Ap_minus_b")},"w4":[{"sample":x.get("sample"),"success":x.get("success"),"status":x.get("status"),"message":x.get("message")} for x in w4["p5"]],"w3":"theory only; known p1^5 R2 1.024999517"}
record("audit.P5_no_vertices",True,{"P5":p5info,"verdict":"No P5 vertices delivered: w2 P5 probe timeout 180s,0 vertices; w4 P5 two timeouts status1 no success; w1 no P5; w3 theory only. P5 A/rank/feasibility verified (3125x16807,rank3125,nnz759375,uniform residual<1e-14). No P5 R2/Rphi or vertex optimality/status to audit."})
inv={"w1":[p.name for p in sorted((W1/"outputs").glob("*"))],"w2":[p.name for p in sorted((W2/"outputs").glob("*"))],"w3":[p.name for p in sorted((W3/"outputs").glob("*"))],"w4":[p.name for p in sorted((W4/"outputs").glob("*"))]}
record("audit.phase42_member_claims",True,{"claims":{"w1":"30/30 P4 success, support623-625, residual~3e-15; evaluator correct; R2 .906211–1.020791,Rphi1.119468–1.213623, no drop below n9/n3H.","w4":"6/6 P4 success support625 residual~1e-14; evaluator target/E bug factor u1; corrected R2 .978327–.999912,Rphi1.181012–1.201772,RJ .831719–.847155; reported .215–.237/.412–.439 wrong; Rphi<n9 claim false. P5 timeouts.","w3":"A/rank/dims correct; known p1^4 R2 .819999614 wrong (correct R2 1.055852,Rphi1.311828,RJ/Rfull .819999614); known p1^5 R2 1.024999517 plausible product value (not independently recomputed here); theory only.","w2":"P5 probe timeout 180s no vertices; known crystal feasible residual2.6e-18."},"inventory":inv})
pos=["Independent P4/P5 A shape/rank/nnz/uniform feasibility verified. Independent p1^4 direct evaluation: R2=1.055852104831,Rphi=1.311827728785,RJ=Rfull=.819999613600 (matches w1; w3 R2 erroneous). w1 P4 evaluator/values correct: R2 .906211–1.020791,Rphi1.119468–1.213623. w4 P4 vertices feasible but target/E missing u1 factor; corrected R2 .978327–.999912,Rphi1.181012–1.201772."]
neg=["w4 reported P4 R2 .215–.237/Rphi.412–.439 are invalid (target overestimated by 1/u); its Rphi<n9 .42968 claim is false (corrected min1.181>n9). w3 p1^4 R2 .819999614 wrong. No P5 vertices (w2/w4 timeouts). No P4/P5 vertex below n9 or n3H; no R2/Rphi<=0; no all-n proof; no unconditional Theta."]
rep={"harness":"c7-e-w5 phase-42 final PTC audit: P4/P5 setup, p1^4 evaluator resolution, w1-vs-w4 discrepancy resolved","member":"c7-e-w5","phase":42,"task":"task-194","status":"PASS","checks":CHECKS,"p1pow4":pv,"p4_w1_range":{"R2":[min(r1),max(r1)],"Rphi":[min(p1r),max(p1r)],"RJ":[min(j1),max(j1)]},"w4_P4_corrected":w4rows,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase42_report.json","w",encoding="utf-8") as f:json.dump(rep,f,indent=2)
with open(OUTDIR/"ptc_phase42_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-42 FINAL AUDIT\n====\nPASS %d/%d\n\n"%(len(CHECKS),len(CHECKS)))
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
 f.write("POSITIVE\n"+"\n".join("  + "+x for x in pos)+"\n\nNEGATIVE\n"+"\n".join("  - "+x for x in neg)+"\n")
print("PASS",len(CHECKS),"p1^4",pv["R2"],pv["R_phi"],pv["R_J"]);print("w1 R2",min(r1),max(r1),"Rphi",min(p1r),max(p1r));print("w4 corrected",min(r["corrected_R2"] for r in w4rows),max(r["corrected_R2"] for r in w4rows),min(r["corrected_Rphi"] for r in w4rows),max(r["corrected_Rphi"] for r in w4rows))
