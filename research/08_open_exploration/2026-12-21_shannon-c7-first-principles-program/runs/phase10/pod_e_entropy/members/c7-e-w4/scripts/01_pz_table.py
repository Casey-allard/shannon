#!/usr/bin/env python3
"""Phase-10 task 1: E2=E_q[a^2], D=nE-E2, PZ bound q_x<=1-E^2/E2, two-moment
LP bound q0max, E2max allowed by q_x<=m^{1/16}, deficits for all known window
candidates + outside crystals.  Also H/H2/collision margins."""
import json, math, itertools
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"
P1=RUNS/"phase1/pod_e_entropy/members/c7-e-w4/outputs"
P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
P7=RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs"
P8=RUNS/"phase8/pod_e_entropy/members/c7-e-w4/outputs"
N=7; A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def build(n):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    W1=np.eye(7)+A
    return states,W1,Nn
def Wdense(s,n):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def Acdense(n):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    Ac=np.zeros((Nn,Nn),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    return Ac
Wcache={s:n for s,n in []}
_cache={}
def stats_p(p,n,s):
    key=(n,s)
    if key not in _cache: _cache[key]=(Wdense(s,n),Acdense(n))
    W,Ac=_cache[key]; p=np.asarray(p,float); p/=p.sum(); m=float(p@W@p)
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    qx=float(p@(p))/m; norm=float(p@p)
    E=float(p@(W*Ac)@p)/m; E2=float(p@(W*(Ac.astype(float)**2))@p)/m
    return {"m":m,"H":H,"qx":qx,"norm":norm,"E":E,"E2":E2}
def product_stats(n1,s1,n2,s2,st1,st2):
    # product of two independent distributions p,q (same s for W tensor)
    E=st1["E"]+st2["E"]; E2=st1["E2"]+st2["E2"]+2*st1["E"]*st2["E"]
    H=st1["H"]+st2["H"]; m=st1["m"]*st2["m"]; n=n1+n2
    norm=st1["norm"]*st2["norm"]; qx=norm/m if m>0 else None
    return {"n":n,"m":m,"H":H,"qx":qx,"norm":norm,"E":E,"E2":E2}
def q0max_lp(n,E,E2):
    # maximize q0: vars q_0..q_n; sum=1, sum a q=E, sum a^2 q=E2
    c=np.zeros(n+1); c[0]=-1.0
    Aeq=np.array([[1.0]*(n+1),[float(a) for a in range(n+1)],[float(a*a) for a in range(n+1)]])
    beq=np.array([1.0,E,E2])
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
    if not res.success: return None
    return float(res.x[0])
def e2max_lp(n,E,target,lo,hi=None):
    # largest E2 with q0max(E2)<=target; q0max monotone; if hi passes return hi
    if hi is None: hi=n*E
    if q0max_lp(n,E,hi) is None or q0max_lp(n,E,hi)<=target+1e-12: return hi
    for _ in range(40):
        mid=(lo+hi)/2; v=q0max_lp(n,E,mid)
        if v is not None and v<=target: lo=mid
        else: hi=mid
    return lo
rows=[]
base={}
def add_row(label,n,s,H,m,norm,qx,E,E2,status):
    target=m**(1/16); E2max=E*E/(1-target) if target<1 else float('inf')
    pz=1-E*E/E2 if E2>0 else None; triv=1-E/n
    q0lp=q0max_lp(n,E,E2)
    e2lp=e2max_lp(n,E,target,E2)
    row={"label":label,"n":n,"s":s,"status":status,"H":H,"L_n":-math.log(m),"Delta":(H+math.log(m))/n,
         "m":m,"norm_sq":norm,"qx":qx,"target_m1over16":target,"norm_bound_m17over16":m**(17/16),
         "norm_margin":m**(17/16)-norm,"qx_margin":target-qx,"E":E,"E2":E2,"D_nE_minus_E2":n*E-E2,
         "trivial_nE":n*E,"PZ_qx_bound":pz,"PZ_margin":target-pz if pz is not None else None,
         "trivial_qx_bound":triv,"trivial_margin":target-triv,
         "E2max_PZ":E2max,"E2_deficit_PZ":E2max-E2,
         "q0max_LP":q0lp,"LP_margin":target-q0lp if q0lp is not None else None,
         "E2max_LP":e2lp,"E2_deficit_LP":e2lp-E2,
         "D_ge_zero":bool(n*E-E2>=-1e-10)}
    rows.append(row)
# phase6 u1 known products
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
st_p1=stats_p(p1,1,1/(2*math.cos(math.pi/7))); st_p2=stats_p(p2,2,1/(2*math.cos(math.pi/7)))
u1=1/(2*math.cos(math.pi/7))
for lab,p,n in [("u1 p1",p1,1),("u1 p2",p2,2),("u1 p1xp1",np.kron(p1,p1),2),("u1 p1xp2",np.kron(p1,p2),3),("u1 p2xp2",np.kron(p2,p2),4)]:
    st=stats_p(p,n,u1); add_row(lab,n,"u1",st["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"global at u1 (known products)")
# p1^3, p1^2xp2, p1^4 known products for extra vertex checks
st_p1p1=product_stats(1,u1,1,u1,st_p1,st_p1); st_p1p1p1=product_stats(2,u1,1,u1,st_p1p1,st_p1)
add_row("u1 p1^3",3,"u1",st_p1p1p1["H"],st_p1p1p1["m"],st_p1p1p1["norm"],st_p1p1p1["qx"],st_p1p1p1["E"],st_p1p1p1["E2"],"global at u1 (product)")
st_p1p1p2=product_stats(2,u1,2,u1,st_p1p1,st_p2)
add_row("u1 p1^2xp2",4,"u1",st_p1p1p2["H"],st_p1p1p2["m"],st_p1p1p2["norm"],st_p1p1p2["qx"],st_p1p1p2["E"],st_p1p1p2["E2"],"global at u1 (product)")
# H and HxH from structured subgroups
with open(P7/"structured_subgroups.json") as f: d7=json.load(f)
for r in d7["subgroups"]:
    if r["n"]==3:
        K=r["K"]; m=r["m"]; K2=K*K; E2=0.0
        for a,cnt in r["counts_a"].items():
            aa=int(a); cnt=int(cnt)
            if cnt: qi=(u1**aa)/(K2*m); E2+=cnt*qi*(aa*aa)
        base["H"]={"H":r["H"],"m":r["m"],"norm":1/49,"E":r["E"],"E2":E2,"n":3}
        add_row("u1 H",3,"u1",r["H"],r["m"],1/r["K"],r["qx"],r["E"],E2,"global at u1 (linear K^perp)")
    elif r["n"]==6:
        h=base["H"]; hh=product_stats(3,u1,3,u1,h,h)
        add_row("u1 HxH",6,"u1",r["H"],r["m"],1/r["K"],r["qx"],hh["E"],hh["E2"],"global at u1 (direct sum)")
# HxH product check (overwrite duplicate? add_row HxH already E2 from r? r doesn't have E2; ensure product E2 if needed)
if "H" in base:
    h=base["H"]; hh=product_stats(3,u1,3,u1,h,h)
    # replace last HxH row values if wrong
    for rr in rows:
        if rr["label"]=="u1 HxH":
            rr["E"]=hh["E"]; rr["E2"]=hh["E2"]; rr["D_nE_minus_E2"]=6*hh["E"]-hh["E2"]; rr["PZ_qx_bound"]=1-hh["E"]**2/hh["E2"]; rr["PZ_margin"]=rr["target_m1over16"]-rr["PZ_qx_bound"]
            rr["E2max_PZ"]=hh["E"]**2/(1-rr["target_m1over16"]); rr["E2_deficit_PZ"]=rr["E2max_PZ"]-hh["E2"]; rr["trivial_qx_bound"]=1-hh["E"]/6; rr["trivial_margin"]=rr["target_m1over16"]-rr["trivial_qx_bound"]
# n1 exact window
with open(P0/"n1_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        mm=r["minimizers"][0]; S=mm["support"]; p=np.zeros(7); p[S]=np.array(mm["weights_float"]); st=stats_p(p,1,r["s_float"])
        add_row("n1 s=%.2f"%r["s_float"],1,r["s_float"],st["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"exact global")
# n2 exact window + S20 for product
with open(P0/"n2_exact.json") as f: d=json.load(f)
S20st=None
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        st={"m":r["m_float"],"H":r["H"],"qx":r["qx_float"],"norm":r["qx_float"]*r["m_float"],"E":r["E_float"] if "E_float" in r else float(Fr(r["E"])),"E2":r["E2_float"] if "E2_float" in r else float(Fr(r["E2"]))}
        add_row("n2 s=%.3f"%r["s_float"],2,r["s_float"],st["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"exact global")
        if r["name"]=="n2_s_3over5": S20st=st
# n3 p*, refined, S62/S65, pH
with open(P0/"n3_pstar_exact.json") as f: d=json.load(f)
E=float(Fr(d["E"])); E2=float(Fr(d["E2"]))
add_row("n3 p* s=.60",3,.6,d["H"],d["m_float"],d["qx_float"]*d["m_float"],d["qx_float"],E,E2,"exact rational KKT candidate")
# reconstruct refined .56-.59
states3=list(itertools.product(range(7),repeat=3)); Ac3=Acdense(3)
def solve_kkt_support(S,s):
    W=Wdense(s,3); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]; return p/ p.sum()
with open(P1/"n3_refine.json") as f: d=json.load(f)
for r in d["rows"]:
    if r["s"]<.599999:
        p=solve_kkt_support(r["refined_support"],r["s"]); st=stats_p(p,3,r["s"])
        add_row("n3 refined s=%.2f"%r["s"],3,r["s"],r["refined_H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"strict-local KKT candidate")
# S62/S65 via phase5 supports reconstruct
with open(RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs/exact_kkt_verify.json") as f: d5=json.load(f)
for r in d5["n3"]:
    if r["label"] in ("S62","S65"):
        p=solve_kkt_support(r["support"],.6); st=stats_p(p,3,.6)
        add_row("n3 "+r["label"]+" s=.60",3,.6,st["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"exact strict-local KKT (not global)")
# pH at .6 and u1 H pH (base) already; add pH .60
Hidx=[i for i,x in enumerate(states3) if (x[0]+2*x[1]+3*x[2])%7==0]
pPH=np.zeros(343); pPH[Hidx]=1/49
st=stats_p(pPH,3,.6); add_row("n3 pH s=.60",3,.6,st["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"boundary KKT+SOSC non-global")
# n4 products
if S20st:
    st4=product_stats(2,.6,2,.6,S20st,S20st); add_row("n4 S20xS20 s=.60",4,.6,st4["H"],st4["m"],st4["norm"],st4["qx"],st4["E"],st4["E2"],"product of exact n2 candidate")
# outside crystals n2
with open(P1/"n2_crystal_exact.json") as f: d=json.load(f)
for r in d["results"]:
    p=np.zeros(49); p[r["support"]]=np.array(r["weights_float"]); st=stats_p(p,2,r["s_float"])
    add_row("n2 crystal s=%.2f"%r["s_float"],2,r["s_float"],r["H"],st["m"],st["norm"],st["qx"],st["E"],st["E2"],"certified global OUTSIDE window")
# summary tightest
win=[r for r in rows if "OUTSIDE" not in r["status"]]
minPZ=min(win,key=lambda r:r["PZ_margin"]); minE2deficit=min(win,key=lambda r:r["E2_deficit_PZ"]); minLPdeficit=min(win,key=lambda r:r["E2_deficit_LP"])
res={"rows":rows,"min_PZ_margin_window":minPZ,"min_E2deficitPZ_window":minE2deficit,"min_E2deficitLP_window":minLPdeficit,
     "n_window":len(win),"n_rows":len(rows),
     "PZ_all_window_pass":all(r["PZ_margin"]>=0 for r in win if r["PZ_margin"] is not None),
     "trivial_all_window_pass":all(r["trivial_margin"]>=0 for r in win),
     "LP_all_window_pass":all(r["LP_margin"]>=0 for r in win if r["LP_margin"] is not None)}
with open(OUT/"pz_table.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
print("window",len(win),"PZ pass",res["PZ_all_window_pass"],"trivial pass",res["trivial_all_window_pass"],"LP pass",res["LP_all_window_pass"])
print("min PZ margin",minPZ["label"],minPZ["PZ_margin"]); print("min E2 deficit PZ",minE2deficit["label"],minE2deficit["E2_deficit_PZ"]); print("min E2 deficit LP",minLPdeficit["label"],minLPdeficit["E2_deficit_LP"])
for r in sorted(win,key=lambda r:r["PZ_margin"])[:10]:
    print("%-28s n=%d s=%-4s E=%.6f E2=%.6f D=%.6f PZm=%.6f E2def=%.6f LPdef=%.6f"%(r["label"],r["n"],str(r["s"]),r["E"],r["E2"],r["D_nE_minus_E2"],r["PZ_margin"],r["E2_deficit_PZ"],r["E2_deficit_LP"]))
