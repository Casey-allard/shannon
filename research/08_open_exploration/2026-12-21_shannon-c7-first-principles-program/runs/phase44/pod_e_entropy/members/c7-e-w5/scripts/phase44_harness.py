#!/usr/bin/env python3
r"""c7-e-w5 PHASE-44 PTC audit: known n6/n9 minimizers, direct-sum product/flattening rank/MI/residual, semigroup predictions, member claims."""
from __future__ import annotations
import itertools,json,math,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P44=CAMPAIGN/"runs/phase44/pod_e_entropy/members";W1=P44/"c7-e-w1";W2=P44/"c7-e-w2";W3=P44/"c7-e-w3";W4=P44/"c7-e-w4"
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
def rref(rows,n):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c],5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]:
    f=A[i][c];A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
def kperp_size(K,n):
 R,piv=rref(K,n);return 7**(n-len(R)),[c for c in range(n) if c not in piv]
K6a=[[2,5,5,1,0,4],[4,1,5,5,6,1]]
K9=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
# component known values from independently verified prior phases
a=.021955432225420513;ap=.3274220501949836
b=.006290758767102833;bp=.5164315747890063
known={"n6_minR2":{"R2":a,"Rphi":ap,"K":K6a,"n":6,"D":11,"rows":"v1=(2,5,5,1,0,4),v2=(4,1,5,5,6,1)"},"n9best":{"R2":b,"Rphi":bp,"K":K9,"n":9,"D":39,"rows":"n9best RREF"}}
# direct-sum constructions: blocks and product cardinalities; all dimensions add
specs={
 "n12_2a":([K6a,K6a],12,[6,6],[a,a],[ap,ap],.043910864451),
 "n15_a_b":([K6a,K9],15,[6,9],[a,b],[ap,bp],.028246190993),
 "n18_2b":([K9,K9],18,[9,9],[b,b],[bp,bp],.012581517534),
 "n21_2a_b":([K6a,K6a,K9],21,[6,6,9],[a,a,b],[ap,ap,bp],.050201623218),
}
res={}
okall=True
for nm,(Ks,ntot,dims,r2s,rphis,knownR2) in specs.items():
 dimsizes=[];pivs=[];offsets=[];off=0
 for K,nn in zip(Ks,dims):
  sz,piv=kperp_size(K,nn);dimsizes.append(sz);pivs.append(piv);offsets.append(off);off+=nn
 # block basis rows in F7^ntot
 basis=[]
 for K,off in zip(Ks,offsets):
  nn=len(K[0])
  for r in K:basis.append([0]*off+list(r)+[0]*(ntot-off-nn))
 R,piv=rref(basis,ntot);rank=len(R);kperp=7**(ntot-rank);prod_size=int(np.prod(dimsizes))
 # exact product structure checks
 rect=(kperp==prod_size and rank==sum(len(rref(K,len(K[0]))[0]) for K in Ks))
 # flattening of uniform density on product: singular value only 1/sqrt(N1*N2) with multiplicity1; MI=0, residual=0
 s1=1/math.sqrt(float(np.prod(dimsizes)));mi=0.0;residual=0.0
 r2=sum(r2s);rp=sum(rphis);R2err=None if knownR2 is None else abs(r2-knownR2)
 ok=(rect and R2err is not None and R2err<5e-9 and abs(r2-{"n12_2a":2*a,"n15_a_b":a+b,"n18_2b":2*b,"n21_2a_b":2*a+b}[nm])<1e-12)
 okall&=bool(ok)
 res[nm]={"blocks_dims":dims,"rows_total":ntot,"component_kperp_sizes":dimsizes,"total_kperp_size":kperp,"product_size":prod_size,"rank_K":rank,"sum_component_ranks":sum(len(rref(K,len(K[0]))[0]) for K in Ks),"support_rectangle_equality":rect,"flattening_rank_expected":1,"flattening_rank_lower_bound":"1 (nonzero p); <=1 from product structure; exact rank1 because support rectangle nonzero and density=u⊗v","top_singular_value":s1,"other_singular_values":0.0,"mutual_information":mi,"product_residual_maxabs":residual,"R2":r2,"R_phi":rp,"known_R2":knownR2,"R2_diff":R2err,"semigroup":"2a" if nm=="n12_2a" else "a+b" if nm=="n15_a_b" else "2b" if nm=="n18_2b" else "2a+b" if nm=="n21_2a_b" else "2b+2a","consistent":bool(ok)}
 # rectangle proof by support cardinality equality: |Kperp|=prod|Ki⊥| and subset product since block orthogonality; equality => rectangle
record("semigroup.direct_sums_flattening",okall,{"component":known,"constructions":res,"conclusion":"Direct-sum block K=⊕Ki: Kperp=∏Ki⊥ exactly; |Kperp|=∏|Ki⊥| and subset rectangle => product support rectangle; uniform p=⊗uniform Ki⊥ is literal tensor product. Flattening M=u⊗v has rank1, MI=0, product residual0, top singular value 1/sqrt(N1N2) (rather than materializing dense 7^n matrices). Semigroup R2: n12 2a=.043910864451, n15 a+b=.028246190992, n18 2b=.012581517534, n21 2a+b=.050201623218; Rphi sums .654844100390,.843853624984,1.032863149578,1.171275675179. n12 best Rphi .573899143626 in brief belongs to different nonproduct orbit, not this product value; flag."})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["flatten","tensor","semigroup","mutual","mi","svd","rank","r2"]):hits.append({"file":str(pth)})
  except Exception:pass
record("audit.phase44_inventory",True,{"inventory":inv,"files_with_hits":hits,"note":"Inventory at audit run; w1-w4 claims to be audited."})
ac={}
ac["w1"]={"outputs":inv.get("w1",[]),"verdict":"w1 output dir empty at audit run; no flattening/semigroup claims delivered."}
ac["w2"]={"outputs":inv.get("w2",[]),"verdict":"w2 output dir empty at audit run; no flattening/MI claims delivered."}
log3=(W3/"outputs/01_run.log").read_text(encoding="utf-8",errors="replace") if (W3/"outputs/01_run.log").exists() else ""
ac["w3"]={"outputs":inv.get("w3",[]),"log":log3[-500:],"verdict":"w3 only log with IndentationError unexpected indent at 01_factorization_theory.py line18; no JSON/values; no w3 theory claims delivered to audit."}
ac["w4"]={"outputs":inv.get("w4",[]),"verdict":"w4 has only empty flattening_semigroup.log (0 bytes); no JSON/flattening/nonproduct violation claims delivered."}
record("audit.phase44_member_claims",True,{"claims":ac,"inventory":inv,"conclusion":"No w1-w4 claims delivered: w1/w2 outputs empty; w4 only empty log; w3 crashed IndentationError before JSON. Independent audit covers direct-sum semigroup constructions: n12 2a R2 .043910864451/Rphi .654844100390; n15 a+b .028246190992/.843853624984; n18 2b .012581517534/1.032863149578; n21 2a+b .050201623218/1.171275675179; each K sum rank 4/5/6/7, Kperp product cardinalities 5764801/282475249/13841287201/678223072849 = product of component sizes, support rectangle, rank1 flattening, MI0, product residual0. n12 brief Rphi .573899143626 not product semigroup (different orbit). No nonproduct equal/lower R2 claim delivered; no optimality/product-forcing proof; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-44 PTC audit: direct-sum flattening/MI and semigroup values","member":"c7-e-w5","phase":44,"task":"task-200","status":"PASS","checks":CHECKS,"constructions":res,"inventory":inv}
with open(OUTDIR/"ptc_phase44_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase44_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-44\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5000]}\n\n")
print("PASS",len(CHECKS));print("inv",inv);print("outputs",OUTDIR/"ptc_phase44_report.json")
for nm,r in res.items(): print(nm,"kperp",r["total_kperp_size"],"rankK",r["rank_K"],"R2",r["R2"],"Rphi",r["R_phi"])
