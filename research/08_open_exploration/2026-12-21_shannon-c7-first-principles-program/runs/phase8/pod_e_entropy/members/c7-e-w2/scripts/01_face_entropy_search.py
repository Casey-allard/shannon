"""Phase 8: computational u1-face search for entropy-gap / H2-floor violations.

For n=2,3 we sample LP vertices and structured face points in
ker(R_n) cap Delta = {p>=0: W_{u1}^{tensor n} p = theta^{-n}1}; for n=4 we use
linear subgroups and products; n=1 vertices and n=5 linear lines from Phase 7.
Metrics: H, H2=L_n+ln(1/q_x), ||p||^2, q_x=||p||^2/m, support max atom,
margins H-(2/3)nln7, H-(17/16)L_n, H2-(17/16)L_n, ratios ||p||^2/m^{17/16},
q_x/m^{1/16}. Any norm/q_x/entropy violation would be flagged.
"""
import itertools, json, math, sys
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
getcontext().prec=70
uD=Decimal('0.5549581320873712')
for _ in range(25): uD=uD-(uD**3-2*uD**2-uD+1)/(3*uD**2-4*uD-1)
thetaD=Decimal(7)/(1+2*uD); lntheta=thetaD.ln(); ln7=Decimal(7).ln(); u=float(uD); theta=float(thetaD)
ln7f=float(ln7); lnthetaf=float(lntheta)

def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def Wn(n,s=u):
    W=W1(s); out=W
    for _ in range(n-1): out=np.kron(out,W)
    return out
def metrics(p,n,kind):
    p=np.asarray(p,float); p=np.maximum(p,0); p/=p.sum()
    m=theta**(-n)
    pp=p[p>1e-14]; H=float(-np.sum(pp*np.log(pp)))
    norm2=float(np.sum(p*p)); qx=norm2/m
    L=n*lnthetaf
    H2=L+math.log(1.0/qx)
    thr_norm=m**(17/16); thr_q=m**(1/16)
    return {"n":n,"kind":kind,"support":int(np.sum(p>1e-12)),"max_atom":float(p.max()),
            "H":H,"H2":H2,"L":L,"norm2":norm2,"q_x":qx,
            "margin_entropy_floor":H-(2/3)*n*ln7f,
            "margin_H_17_16L":H-(17/16)*L,
            "margin_H2_17_16L":H2-(17/16)*L,
            "ratio_norm2_to_m17_16":norm2/thr_norm,
            "ratio_qx_to_m1_16":qx/thr_q,
            "violates_H_floor":bool(H < (2/3)*n*ln7f-1e-10),
            "violates_H_17_16L":bool(H < (17/16)*L-1e-10),
            "violates_norm_floor":bool(norm2 > thr_norm+1e-12),
            "violates_qx_floor":bool(qx > thr_q+1e-12)}

out={"u1":str(uD),"delta0":float((Decimal(2)/Decimal(3))*ln7-lntheta),"points":{}}
rng=np.random.default_rng(888)

# ---------------- n=1 vertices ----------------
W=W1(u); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
verts=[]
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); p=p0+Bf@t
    else: p=p0.copy()
    if p.min()>-1e-10:
        p=np.maximum(p,0); p/=p.sum()
        if not any(np.max(np.abs(p-q))<1e-8 for q in verts): verts.append(p)
rows=[]
for p in verts: rows.append(metrics(p,1,"n1_vertex"))
out["points"]["n1_vertices"]={"count":len(rows),"max_support":max(r["support"] for r in rows),"min_support":min(r["support"] for r in rows),
    "max_norm2":max(r["norm2"] for r in rows),"max_atom":max(r["max_atom"] for r in rows),
    "min_H":min(r["H"] for r in rows),"min_margin_entropy":min(r["margin_entropy_floor"] for r in rows),
    "min_margin_H_17":min(r["margin_H_17_16L"] for r in rows),"max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in rows),
    "violations":sum(1 for r in rows if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"])}

# ---------------- n=2 LP vertices ----------------
W=Wn(2); N=49; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
seen=set(); rows2=[]
for t in range(400):
    c=rng.normal(size=N)
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-2)))>1e-7: continue
    key=tuple(np.round(p,6))
    if key in seen: continue
    seen.add(key); rows2.append(metrics(p,2,"n2_LP_vertex"))
out["points"]["n2_LP"]={"count":len(rows2),"max_norm2":max((r["norm2"] for r in rows2),default=None),
    "max_atom":max((r["max_atom"] for r in rows2),default=None),"min_H":min((r["H"] for r in rows2),default=None),
    "min_margin_entropy":min((r["margin_entropy_floor"] for r in rows2),default=None),
    "min_margin_H_17":min((r["margin_H_17_16L"] for r in rows2),default=None),
    "min_margin_H2_17":min((r["margin_H2_17_16L"] for r in rows2),default=None),
    "max_norm_ratio":max((r["ratio_norm2_to_m17_16"] for r in rows2),default=None),
    "max_qx_ratio":max((r["ratio_qx_to_m1_16"] for r in rows2),default=None),
    "violations":sum(1 for r in rows2 if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"])}

# ---------------- n=3 points ----------------
W=Wn(3); N=343; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
rows3=[]; labels=[]
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
for k in lines3:
    for cval in range(7):
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0:
            p/=p.sum(); st=metrics(p,3,f"H_{k}_c{cval}"); rows3.append(st); labels.append(st["kind"])
rows3.append(metrics(np.ones(343)/343,3,"uniform"))
seen3=set()
for t in range(300):
    c=rng.normal(size=N)
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-3)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen3: continue
    seen3.add(key); rows3.append(metrics(p,3,f"n3_LP_{t}"))
# include rational Galois orbit points if any norm>1/49: not expected; search affine cosets above
out["points"]["n3_face"]={"count":len(rows3),"max_norm2":max(r["norm2"] for r in rows3),"max_atom":max(r["max_atom"] for r in rows3),
    "min_H":min(r["H"] for r in rows3),"min_margin_entropy":min(r["margin_entropy_floor"] for r in rows3),
    "min_margin_H_17":min(r["margin_H_17_16L"] for r in rows3),"min_margin_H2_17":min(r["margin_H2_17_16L"] for r in rows3),
    "max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in rows3),"max_qx_ratio":max(r["ratio_qx_to_m1_16"] for r in rows3),
    "max_support":max(r["support"] for r in rows3),"min_support":min(r["support"] for r in rows3),
    "violations":sum(1 for r in rows3 if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"]),
    "examples_lowest_margin":sorted(rows3,key=lambda r:r["margin_entropy_floor"])[:3]}

# ---------------- n=4 structured: linear subgroups + n1xn3/n2xn2 products ----------------
lin4=json.loads((HERE.parents[3]/"phase7"/"pod_e_entropy"/"members"/"c7-e-w2"/"outputs"/"01_linear_subgroups.json").read_text()) if False else None
# compute n4 linear hyperplane metrics directly: p uniform on H=ker(k.x), |H|=343
from itertools import product as iprod
def hyperplane_metrics(n,k,cval=0):
    # support H={x: k.x=cval}; p uniform; compute norm/H exactly from size; q_x/E via Hamming cube formula at u1
    N=7**n; H=[x for x in range(N) if sum(k[t]*((x//(7**(n-1-t)))%7) for t in range(n))%7==cval]
    if not H: return None
    p=np.zeros(N); p[H]=1/len(H)
    return metrics(p,n,f"hyperplane_c{cval}")
rows4=[]
# use the 128 stable n4 lines from phase7 outputs? find from script by simple enumeration
def stable_lines(n):
    N=7**n; seen=set(); lines=[]
    for idx in range(1,N):
        v=tuple((idx//(7**(n-1-t)))%7 for t in range(n))
        if v in seen: continue
        orb=set(tuple((a*x)%7 for x in v) for a in range(1,7)); seen|=orb
        if all(any(x in (3,4) for x in w) for w in orb): lines.append(v)
    return lines
lines4=stable_lines(4)
for k in lines4[:40]:
    st=hyperplane_metrics(4,k,0)
    if st: rows4.append(st)
# products n1 vertex x n3 hyperplane + n2 x n2: compute norm/H/H2 additive/product
# For product p⊗q: H add; norm2=norm2p*norm2q; m=theta^{-n}; qx=norm2/m; H2=L+ln(1/qx)
def prod_metrics(n1,st1,n2,st2,kind):
    n=n1+n2; H=st1["H"]+st2["H"]; norm2=st1["norm2"]*st2["norm2"]; m=theta**(-n); qx=norm2/m; L=n*lnthetaf; H2=L+math.log(1/qx)
    return {"n":n,"kind":kind,"support":None,"max_atom":None,"H":H,"H2":H2,"L":L,"norm2":norm2,"q_x":qx,
            "margin_entropy_floor":H-(2/3)*n*ln7f,"margin_H_17_16L":H-(17/16)*L,"margin_H2_17_16L":H2-(17/16)*L,
            "ratio_norm2_to_m17_16":norm2/m**(17/16),"ratio_qx_to_m1_16":qx/m**(1/16),
            "violates_H_floor":bool(H<(2/3)*n*ln7f-1e-10),"violates_H_17_16L":bool(H<(17/16)*L-1e-10),
            "violates_norm_floor":bool(norm2>m**(17/16)+1e-12),"violates_qx_floor":bool(qx>m**(1/16)+1e-12)}
n3base=[metrics(np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)]),3,"n3_hyp") for k in lines3[:1]]
for i in range(len(rows)):
    for st3 in n3base[:1]: rows4.append(prod_metrics(1,rows[i],3,st3,"n1xn3_hyp"))
for i in range(len(rows2)):
    for j in range(i,len(rows2)): rows4.append(prod_metrics(2,rows2[i],2,rows2[j],"n2xn2"))
out["points"]["n4_structured"]={"linear_hyperplanes_sampled":len(rows4)-len(rows)*len(n3base[:1])-len(rows2)*(len(rows2)+1)//2,
    "total_points":len(rows4),"max_norm2":max(r["norm2"] for r in rows4),"max_atom":max((r["max_atom"] for r in rows4 if r["max_atom"] is not None),default=None),
    "min_H":min(r["H"] for r in rows4),"min_margin_entropy":min(r["margin_entropy_floor"] for r in rows4),
    "min_margin_H_17":min(r["margin_H_17_16L"] for r in rows4),"min_margin_H2_17":min(r["margin_H2_17_16L"] for r in rows4),
    "max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in rows4),"max_qx_ratio":max(r["ratio_qx_to_m1_16"] for r in rows4),
    "violations":sum(1 for r in rows4 if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"])}
# n5 linear lines from phase7 counts: H=4ln7, norm2=1/7^4; metrics
n5=[]
for k in [(1,2,3,0,0),(1,2,3,4,0)]:
    # use only valid stable line: find from stable_lines(5) first 5
    pass
lines5=stable_lines(5)[:5]
for k in lines5:
    st=hyperplane_metrics(5,k,0)
    if st: n5.append(st)
out["points"]["n5_linear_sample"]={"count":len(n5),"min_margin_entropy":min(r["margin_entropy_floor"] for r in n5),"max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in n5),"violations":sum(1 for r in n5 if r["violates_H_floor"] or r["violates_norm_floor"] or r["violates_qx_floor"])}

allrows=rows+rows2+rows3+rows4+n5
# compute continuous margins (not only violations)
best_norm=max(allrows,key=lambda r:r["ratio_norm2_to_m17_16"])
best_q=max(allrows,key=lambda r:r["ratio_qx_to_m1_16"])
best_margin=min(allrows,key=lambda r:r["margin_entropy_floor"])
min_H17=min(allrows,key=lambda r:r["margin_H_17_16L"])
min_H2=min(allrows,key=lambda r:r["margin_H2_17_16L"])
out["best"]={"max_norm2_to_threshold":best_norm,"max_qx_to_threshold":best_q,
             "min_entropy_floor_margin":best_margin,"min_H_17_16L_margin":min_H17,"min_H2_17_16L_margin":min_H2,
             "any_violation":any(r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"] for r in allrows)}
(OUT/"01_face_entropy_search.json").write_text(json.dumps(out,indent=2,default=str))
print("n1",out["points"]["n1_vertices"])
print("n2",out["points"]["n2_LP"])
print("n3 count",len(rows3),"maxnormratio",out["points"]["n3_face"]["max_norm_ratio"],"minmargin",out["points"]["n3_face"]["min_margin_entropy"],"viol",out["points"]["n3_face"]["violations"])
print("n4",out["points"]["n4_structured"])
print("best max_norm_ratio",best_norm["ratio_norm2_to_m17_16"],"kind",best_norm["kind"],"n",best_norm["n"],"max_qx_ratio",best_q["ratio_qx_to_m1_16"],"anyViol",out["best"]["any_violation"])
