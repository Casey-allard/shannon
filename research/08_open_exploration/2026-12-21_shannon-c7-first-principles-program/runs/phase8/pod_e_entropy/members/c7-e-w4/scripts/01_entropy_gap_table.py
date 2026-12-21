#!/usr/bin/env python3
"""Phase-8 task 1: H, L_n, H-(17/16)L_n, H-(2/3)n ln7, q_x vs m^{1/16} and
||p||^2 vs m^{17/16} for all known window candidates.  Also direct check that
p_H is not global for s>u1 (p1⊗p2 energy lower)."""
import json, math, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH5=RUNS/"phase5"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH6=RUNS/"phase6"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln7=math.log(7)
H_thr=(2/3)*ln7; delta0=H_thr-math.log(theta)
rows=[]
def add(label,n,s,H,m,norm=None,qx=None,status=""):
    L=-math.log(m); nrm=norm if norm is not None else (qx*m if qx is not None else float('nan'))
    qv=qx if qx is not None else (nrm/m if norm is not None else float('nan'))
    rows.append({"label":label,"n":n,"s":s,"status":status,"H":H,"L_n":L,"m":m,
        "H_minus_17over16_L":H-(17/16)*L,"H_minus_2over3_nln7":H-H_thr*n,
        "norm_sq":nrm,"m_pow_17over16":m**(17/16),"norm_margin":m**(17/16)-nrm,
        "qx":qv,"m_pow_1over16":m**(1/16),"qx_margin":m**(1/16)-qv,
        "H_ge_17over16_L":bool(H>=(17/16)*L-1e-12),"H_ge_2over3_nln7":bool(H>=H_thr*n-1e-12),
        "norm_le_bound":bool(nrm<=m**(17/16)+1e-12),"qx_le_bound":bool(qv<=m**(1/16)+1e-12)})
# phase6 u1 known products
with open(PH6/"u1_known_products.json") as f: d=json.load(f)
for r in d["rows"]:
    if r["label"] in ("p1","p2","p1xp1","p1xp2","p2xp2"):
        add("u1 "+r["label"],r["n"],"u1",r["H"],r["m"],qx=r["qx"],status="global at u1 (face)")
# phase7 subgroup H and HxH
with open(RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs/structured_subgroups.json") as f: d=json.load(f)
for r in d["subgroups"]:
    if r["n"] in (3,6):
        add("u1 "+("H" if r["n"]==3 else "HxH"),r["n"],"u1",r["H"],r["m"],1/r["K"] if r["n"]==3 else (1/49)**2,r["qx"],"global at u1 (linear K^perp)")
# n1 exact window
with open(PH0/"n1_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        mm=r["minimizers"][0]; norm=sum(w*w for w in mm["weights_float"])
        add("n1 s=%.2f"%r["s_float"],1,r["s_float"],mm["H"],r["m_float"],norm=norm,status="exact global")
# n2 exact window
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        add("n2 s=%.3f"%r["s_float"],2,r["s_float"],r["H"],r["m_float"],qx=r["qx_float"],status="exact global")
# n3 p* exact
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
add("n3 p* s=.60",3,.6,d["H"],d["m_float"],qx=d["qx_float"],status="exact rational KKT candidate (global open)")
# n3 refined .56-.59: reconstruct p by KKT solve on refined_support
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
states3=list(itertools.product(range(7),repeat=3))
def solve_kkt_support(S,s):
    W1=np.eye(7)+s*A; W=np.kron(np.kron(W1,W1),W1)
    k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]
    return p,float(sol[k]),float(np.linalg.norm(p)**2)
with open(PH1/"n3_refine.json") as f: d=json.load(f)
for r in d["rows"]:
    s=r["s"]; p,m,norm=solve_kkt_support(r["refined_support"],s)
    add("n3 refined s=%.2f"%s,3,s,r["refined_H"],m,norm=norm,status="strict-local KKT candidate (global open)")
# S62/S65 local KKT (not global), qx from phase5 exact_kkt_verify
from fractions import Fraction as Fr
with open(PH5/"exact_kkt_verify.json") as f: ek=json.load(f)
qxmap={}
for r in ek.get("n3",[]):
    qxmap[r["label"]]=float(Fr(r["qx"]))
with open(PH0/"kkt_counterexample_eoh.json") as f: d=json.load(f)
for k,v in d.items():
    add("n3 %s s=.60"%k,3,.6,v["H"],v["m_float"],qx=qxmap.get(k),status="exact strict-local KKT (not global)")
# n4 products from n2
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if r["name"]=="n2_s_3over5":
        add("n4 S20xS20 s=.60",4,.6,2*r["H"],r["m_float"]**2,qx=r["qx_float"]**2,status="product of n2 global candidate")
        add("n4 p2xp2 u1",4,"u1",2*2.846534263141329,(theta**-2)**2,qx=(0.6953416059434051)**2,status="global at u1 (face product)")
# H deformation at s=.6 non-global KKT: H=ln49, m=179/6125, qx? compute p uniform norm=1/49 => qx=.020408/m
add("n3 pH s=.60 (non-global KKT)",3,.6,math.log(49),179/6125,norm=1/49,status="boundary KKT+SOSC, NOT global")
with open(OUT/"entropy_gap_table.json","w") as f: f.write(json.dumps({"u1":u1,"theta":theta,"H_threshold":H_thr,"delta0":delta0,"rows":rows},indent=2)+"\n")
print("tightest H-(17/16)L:",min(rows,key=lambda r:r["H_minus_17over16_L"])["label"],min(r["H_minus_17over16_L"] for r in rows))
print("tightest H-(2/3)nln7:",min(rows,key=lambda r:r["H_minus_2over3_nln7"])["label"],min(r["H_minus_2over3_nln7"] for r in rows))
for r in rows: print("%-28s n=%d s=%-4s H=%.6f L=%.6f gap17=%.6f gap23=%.6f qx=%.6f normMargin=%.6f"%(
    r["label"],r["n"],str(r["s"]),r["H"],r["L_n"],r["H_minus_17over16_L"],r["H_minus_2over3_nln7"],r["qx"],r["norm_margin"]))
# direct pH artifact check
with open(PH6/"u1_known_products.json") as f: d=json.load(f)
p1=np.array(d["p1"]); p2=np.array(d["p2"]); prod=np.kron(p1,p2)
ph=np.zeros(343); Hidx=[]
for i,x in enumerate(states3):
    if (x[0]+2*x[1]+3*x[2])%7==0: ph[i]=1/49; Hidx.append(i)
chk=[]
for s in [.5552,.556,.56,.565,.57,.58,.59,.6]:
    W1=np.eye(7)+s*A; W=np.kron(np.kron(W1,W1),W1)
    eph=float(ph@W@ph); eprod=float(prod@W@prod)
    chk.append({"s":s,"energy_pH":eph,"energy_p1xp2_u1":eprod,"pH_minus_product":eph-eprod})
with open(OUT/"ph_artifact_check.json","w") as f: f.write(json.dumps({"rows":chk,"note":"p1⊗p2 (fixed u1 face point) has lower energy than p_H for every s>u1; pH tie in FISTA log was local-only."},indent=2)+"\n")
print("pH artifact check all positive pH>product:",all(x["pH_minus_product"]>0 for x in chk))
