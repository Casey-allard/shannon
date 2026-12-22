#!/usr/bin/env python3
r"""c7-e-w5 PHASE-41 PTC harness: independent P6 A/rank/feasibility via sparse reduced Kronecker matrix; audit w1-w4 claims. No vertex LP delivered."""
from __future__ import annotations
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
from scipy import sparse
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);m=theta**(-6);N=7**6;CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P41=CAMPAIGN/"runs/phase41/pod_e_entropy/members";W1=P41/"c7-e-w1";W2=P41/"c7-e-w2";W3=P41/"c7-e-w3";W4=P41/"c7-e-w4"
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
t0=time.time()
# W7=I+u*Adj(C7)
W=np.eye(7)
for i in range(7):W[i,(i+1)%7]=u1;W[i,(i-1)%7]=u1
eig=np.linalg.eigvalsh(W);R=W[:5,:].copy();sv=np.linalg.svd(R,compute_uv=False);rk=int(np.sum(sv>1e-10));S=W@np.linalg.pinv(R)
print('W rk',rk,'eig',eig,'R rowsums',R.sum(axis=1),'S@1',S@np.ones(5))
# sparse A=R^{tensor6}
A=sparse.csr_matrix(R);Rs=sparse.csr_matrix(R)
for _ in range(5):A=sparse.kron(A,Rs,format='csr')
shape=A.shape;nnz=A.nnz;rowsum=np.asarray(A.sum(axis=1)).ravel();b=m*np.ones(shape[0])
# uniform feasible
p0=np.full(N,1.0/N);res0=A@p0-b
# known crystals K* (R2 .030747) and lead K feasibility
def kperp_idx(v1,v2):
 out=[]
 for y in itertools.product(range(7),repeat=6):
  if sum(v1[i]*y[i] for i in range(6))%7==0 and sum(v2[i]*y[i] for i in range(6))%7==0:
   idx=0
   for v in y:idx=idx*7+v
   out.append(idx)
 return np.array(out)
pK=np.zeros(N);idx=kperp_idx((4,2,1,4,3,0),(4,3,1,1,0,2));pK[idx]=1/len(idx);resK=A@pK-b
pL=np.zeros(N);idxL=kperp_idx((1,1,2,4,6,4),(5,3,2,1,5,6));pL[idxL]=1/len(idxL);resL=A@pL-b
ok=(rk==5 and shape==(15625,117649) and nnz==15625*3**6 and np.max(np.abs(res0))<1e-14 and np.max(np.abs(resK))<1e-14 and np.max(np.abs(resL))<1e-14 and len(idx)==2401 and len(idxL)==2401 and np.max(np.abs(rowsum-(7/theta)**6))<1e-8 and np.max(np.abs(S@np.ones(5)-np.ones(7)))<1e-10)
record("P6.A_rank_feasibility",ok,{"W7_rank":rk,"single_W_eigenvalues":eig.tolist(),"W7_rowsum":float(W[0].sum()),"s=1+2u":1+2*u1,"R_shape":[5,7],"R_rank":rk,"R_rowsums":R.sum(axis=1).tolist(),"S_shape":[7,5],"S1_maxerr":float(np.max(np.abs(S@np.ones(5)-np.ones(7)))),"A_shape":list(shape),"A_nnz":int(nnz),"nnz_formula_15625*3^6":15625*3**6,"A_rowsum_unique":float(rowsum[0]),"A_rowsum_s6":(7/theta)**6,"rank_tensor_structural":"rank(R)^{⊗6}=5^6=15625 (full row rank); A=R⊗6 equivalent to W⊗6 since W=S R,S1=1; uniform p=1/N gives A p=m1; RHS=m1; sum p=1 follows from W6 equivalence: 1^T W6 p=s^6 sum p=m N => sum p=1.","uniform_maxerr":float(np.max(np.abs(res0))),"Kstar_support":len(idx),"Kstar_maxerr":float(np.max(np.abs(resK))),"leadK_support":len(idxL),"leadK_maxerr":float(np.max(np.abs(resL))),"theta^-6":m,"tensor_seconds":time.time()-t0,"conclusion":"Independent P6 reduced equality matrix A=R⊗6 shape(15625,117649), nnz11,390,625, full row rank15625 structural (R rank5). Equivalent to W⊗6 via W=S R with S1=1. RHS m=theta^-6 all15625. Uniform p and known crystals K* (v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2),support2401, R2 .030747/Rphi.328195) and lead K (v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6),support2401,R2 .190253/Rphi.328820) all feasible: max residual <1e-14. Brief's full W6 has85,766,121 nnz/rank15625; reduced A has11.4M nnz same solution set. No vertex/LP sampled."})
# audit outputs
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for p in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(p);txt=json.dumps(d).lower()
   if any(t in txt for t in ["p6","vertex","linprog","highs","support","r2","r_phi"]):hits.append({"file":str(p)})
  except Exception:pass
ac={};okA=True
p3=W3/"outputs/01_P6_theory.json"
if p3.exists():
 d=load(p3);kv=d.get("known_values",{});ok=(d.get("variables")==117649 and d.get("rankA")==15625 and d.get("tensor_rank")==15625 and d.get("BFS_support_bound")==15625 and abs(kv.get("Kstar",{}).get("R2",0)-.030747107975)<3e-6 and abs(kv.get("Kstar",{}).get("Rphi",0)-.328194578)<3e-4 and abs(kv.get("leadK",{}).get("R2",0)-.190253473)<3e-6);okA&=ok
 ac["w3_P6_theory"]={"variables":d.get("variables"),"rankA":d.get("rankA"),"affine_dim":d.get("affine_dim"),"single_W_eigenvalues":d.get("single_W_eigenvalues"),"single_W_rank":d.get("single_W_rank"),"tensor_rank":d.get("tensor_rank"),"BFS_support_bound":d.get("BFS_support_bound"),"known_values":d.get("known_values"),"consistent":ok,"verdict":"w3 theory matches: variables117649, rankA15625=5^6, affine dim102024, single W rank5, support bound15625, known K* R2.030747/Rphi.328195, lead .190253/.328820; flags baseline pairing warning (lead .030747/.296847 mixes K* R2 with another orbit Rphi-min); theory only,no vertex samples/minima claims."}
p4=W4/"outputs/P6_setup.json"
if p4.exists():
 d=load(p4);ok=(d.get("vars")==117649 and d.get("W1_nnz_per_row")==3 and d.get("Wtensor_nnz")==85766121 and abs(d.get("sparse_GB",0)-.686128968)<1e-9 and len(d.get("known_crystal_feasibility",[]))==2 and 'NOT run' in str(d.get("lp_status","")));okA&=ok
 ac["w4_P6_setup"]={"vars":d.get("vars"),"W1_nnz_per_row":d.get("W1_nnz_per_row"),"Wtensor_nnz":d.get("Wtensor_nnz"),"sparse_GB":d.get("sparse_GB"),"known_crystal_feasibility":d.get("known_crystal_feasibility"),"lp_status":d.get("lp_status"),"note":d.get("note"),"consistent":ok,"verdict":"w4 setup only: vars117649,W1 nnzrow3,Wtensor nnz85,766,121 (~0.686GB); known lead/K* feasibility residual~6.5e-19; lp_status FULL HiGHS random-objective vertex sampling NOT run, no vertices sampled, no R2/Rphi at vertices; partial/no claim."}
for nm in ["w1","w2"]:
 out=inv.get(nm,[]);ac[nm]={"outputs":out,"verdict":(nm+" output dir empty at audit run; no P6 LP/vertices/R2-Rphi claims accepted." if not out else nm+" files present: "+str(out)+"; no vertex result audited")}
record("audit.phase41_member_claims",okA,{"claims":ac,"inventory":{"w1":inv.get("w1",[]),"w2":inv.get("w2",[]),"w3":inv.get("w3",[]),"w4":inv.get("w4",[])},"files_with_hits":hits,"conclusion":"Only w3 theory and w4 setup (no LP) delivered; w1/w2 outputs empty at audit run. No sampled LP vertex, optimality status, or vertex support/basis delivered by any member; no vertex R2/Rphi recomputation possible; baseline n6 minima remain .030747107975/.296847404346 (mixed-orbit warning) and .021955432225/.296847404346 (min R2/min Rphi). Independent P6 A/rank/feasibility verified with reduced sparse A; no counterexample/drop."})
pos=["Independent P6: W7=I+u Adj(C7) rank5 eigen zeros k=3,4; reduced A=R⊗6 shape(15625,117649), nnz11,390,625, full row rank15625 structural; RHS m=theta^-6; uniform p=1/N feasible residual<1e-14; known K* and lead K support2401 feasible residual<1e-14; sum implied by W6 equivalence."]
neg=["No LP vertices delivered: w1/w2 empty, w4 full HiGHS not run, w3 theory only. No vertex optimality/status or vertex R2/Rphi to audit; no drop/counterexample; no global proof; no unconditional Theta."]
rep={"harness":"c7-e-w5 phase-41 PTC harness: independent P6 reduced Kronecker A/rank/feasibility and audit","member":"c7-e-w5","phase":41,"task":"task-191","status":"PASS","python":sys.version.split()[0],"checks":CHECKS,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase41_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase41_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-41\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5000]}\n\n")
print("PASS",len(CHECKS));print("shape",shape,"nnz",nnz);print("inv",inv);print("outputs",OUTDIR/"ptc_phase41_report.json")
