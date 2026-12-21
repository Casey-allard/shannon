"""Phase 7 (1)/(3): nonlinear/structured face points at s=u1, n=1..4.

Searches products, random LP vertices, convex mixtures and rational hyperplane
cosets for min Delta/H/TRMI ratio.  All points lie in ker(R_n) cap Delta by
construction (Fourier support allowed) or explicit LP equality W_n p=theta^-n 1.
"""
import itertools, json, math, sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
getcontext().prec=70
uD=Decimal('0.5549581320873712')
for _ in range(25): uD=uD-(uD**3-2*uD**2-uD+1)/(3*uD**2-4*uD-1)
thetaD=Decimal(7)/(1+2*uD); lntheta=thetaD.ln(); ln7=Decimal(7).ln(); u=float(uD); theta=float(thetaD)
delta0=(Decimal(2)/Decimal(3))*ln7-lntheta

def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def Wn(n,s=u):
    W=W1(s); out=W
    for _ in range(n-1): out=np.kron(out,W)
    return out
def stats_vec(p,n,m=None):
    p=np.asarray(p,float); p=np.maximum(p,0); p/=p.sum()
    if m is None: m=theta**(-n)
    W=Wn(n); Wp=W@p
    # E = p^T (dW_site) p / m; derivative operator
    W1m=W1(u); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=u; D[i,(i-1)%7]=u
    E=0.0
    for site in range(n):
        mats=[D if j==site else W1m for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        E+=float(p@(M@p))
    E/=m
    pp=p[p>1e-14]; H=float(-np.sum(pp*np.log(pp)))
    Delta=(H+math.log(m))/n
    Lam=E/n; I=n*Lam*math.log(u)-math.log(m)
    ratio=n*Delta/I if I>0 else None
    return {"n":n,"H":H,"Delta":Delta,"Lambda":Lam,"I_q":I,"TRMI_ratio":ratio,
            "support":int(np.sum(p>1e-12)),"m":m,"q_x":float(np.sum(p*p)/m)}

def product_stats(parts):
    """parts list of (n, stats dict). Product of u1 face points."""
    ntot=sum(p[0] for p in parts)
    H=sum(p[1]["H"] for p in parts)
    # Delta additive weighting: Delta=(H - ntot ln theta)/ntot = weighted average of factor Deltas
    Delta=sum(p[0]*p[1]["Delta"] for p in parts)/ntot
    E=sum(p[0]*p[1]["Lambda"] for p in parts)
    Lam=E/ntot; I=sum(p[1]["I_q"] for p in parts)
    ratio=ntot*Delta/I if I>0 else None
    return {"n":ntot,"H":H,"Delta":Delta,"Lambda":Lam,"I_q":I,"TRMI_ratio":ratio,
            "m":theta**(-ntot),"q_x":None,"support":None,"kind":"product"}

out={"u1":str(uD),"delta0":str(delta0),"delta0_float":float(delta0),"points":[]}
rng=np.random.default_rng(426)

# ---------------- n=1 face vertices ----------------
W=W1(u); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Zt=vv[np.sum(ss>1e-12):].T; Bf=null@Zt; fdim=Bf.shape[1]
verts1=[]
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); p=p0+Bf@t
    else: p=p0.copy()
    if p.min()>-1e-10:
        p=np.maximum(p,0); p/=p.sum()
        if not any(np.max(np.abs(p-q))<1e-8 for q in verts1): verts1.append(p)
n1stats=[stats_vec(p,1) for p in verts1]
for s in n1stats: s["kind"]="n1_vertex"
out["n1_vertices"]={"count":len(verts1),"min_H":min(s["H"] for s in n1stats),"max_H":max(s["H"] for s in n1stats),
                    "min_Delta":min(s["Delta"] for s in n1stats),"min_TRMI_ratio":min(s["TRMI_ratio"] for s in n1stats)}
print("n1 vertices",len(verts1),"minH",out["n1_vertices"]["min_H"],"minRatio",out["n1_vertices"]["min_TRMI_ratio"],flush=True)

# ---------------- n=2 LP vertices ----------------
W=Wn(2); N=49; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
pts2=[]; seen=set()
for t in range(60):
    c=rng.normal(size=N)
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-2)))>1e-7: continue
    key=tuple(np.round(p,6))
    if key in seen: continue
    seen.add(key); pts2.append(p)
n2stats=[stats_vec(p,2) for p in pts2]
for s in n2stats: s["kind"]="n2_LP_vertex"
out["n2_LP_vertices"]={"count":len(pts2),"min_H":min(s["H"] for s in n2stats),"min_Delta":min(s["Delta"] for s in n2stats),
                       "min_TRMI_ratio":min(s["TRMI_ratio"] for s in n2stats)}
print("n2 vertices",len(pts2),"minH",out["n2_LP_vertices"]["min_H"],"minRatio",out["n2_LP_vertices"]["min_TRMI_ratio"],flush=True)

# ---------------- n=3 points: hyperplanes/cosets/uniform/random LP vertices ----------------
W=Wn(3); N=343; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
pts3=[]; labels=[]
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
for k in lines3:
    for cval in [0,1,2,3]:
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0:
            p/=p.sum(); pts3.append(p); labels.append(f"H_{k}_c{cval}")
# uniform
pts3.append(np.ones(343)/343); labels.append("uniform")
# random LP vertices
seen3=set()
for t in range(25):
    c=rng.normal(size=N)
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-3)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen3: continue
    seen3.add(key); pts3.append(p); labels.append(f"lp_vertex_{t}")
n3stats=[stats_vec(p,3) for p in pts3]
for s,l in zip(n3stats,labels): s["kind"]="n3_"+l
out["n3_face_points"]={"count":len(pts3),"min_H":min(s["H"] for s in n3stats),"min_Delta":min(s["Delta"] for s in n3stats),
                       "min_TRMI_ratio":min(s["TRMI_ratio"] for s in n3stats),
                       "argmin":[s for s in n3stats if s["TRMI_ratio"]==min(x["TRMI_ratio"] for x in n3stats)][:1]}
print("n3 points",len(pts3),"minH",out["n3_face_points"]["min_H"],"minRatio",out["n3_face_points"]["min_TRMI_ratio"],flush=True)

# ---------------- products ----------------
products=[]
# n1 x n3 (including hyperplanes, uniform, lp vertices)
for i,s1 in enumerate(n1stats):
    for j,s3 in enumerate(n3stats):
        products.append(product_stats([(1,s1),(3,s3)]))
# n2 x n2
for i in range(len(n2stats)):
    for j in range(i,len(n2stats)):
        products.append(product_stats([(2,n2stats[i]),(2,n2stats[j])]))
# n1 x n1 x n2
for i in range(len(n1stats)):
    for j in range(i,len(n1stats)):
        for k in range(len(n2stats)):
            products.append(product_stats([(1,n1stats[i]),(1,n1stats[j]),(2,n2stats[k])]))
# n1^4
for i in range(len(n1stats)):
    products.append(product_stats([(1,n1stats[i])]*4))
out["products"]={"count":len(products),"min_H":min(p["H"] for p in products),"min_Delta":min(p["Delta"] for p in products),
                 "min_TRMI_ratio":min(p["TRMI_ratio"] for p in products),
                 "best":min(products,key=lambda p:p["TRMI_ratio"])}
print("products",len(products),"minH",out["products"]["min_H"],"minDelta",out["products"]["min_Delta"],"minRatio",out["products"]["min_TRMI_ratio"],flush=True)

# ---------------- convex mixtures n=3 ----------------
mix=[]; seenm=set()
base_idx=list(range(len(pts3)))
for t in range(80):
    k=int(rng.integers(2,6)); idx=rng.choice(len(pts3),size=k,replace=False)
    w=rng.dirichlet(np.ones(k)); p=sum(w[j]*pts3[idx[j]] for j in range(k))
    key=tuple(np.round(p,5))
    if key in seenm: continue
    seenm.add(key)
    st=stats_vec(p,3); st["kind"]="n3_convex_mixture"; mix.append(st)
out["n3_mixtures"]={"count":len(mix),"min_H":min(s["H"] for s in mix),"min_Delta":min(s["Delta"] for s in mix),
                    "min_TRMI_ratio":min(s["TRMI_ratio"] for s in mix)}
print("n3 mixtures",len(mix),"minH",out["n3_mixtures"]["min_H"],"minRatio",out["n3_mixtures"]["min_TRMI_ratio"],flush=True)

# best overall and floor comparisons
allpts=out["points"]+n1stats+n2stats+n3stats+products+mix
bestH=min(allpts,key=lambda s:s["H"]); bestD=min(allpts,key=lambda s:s["Delta"]); bestR=min(allpts,key=lambda s:s["TRMI_ratio"])
out["best"]={"min_H":bestH,"min_Delta":bestD,"min_TRMI_ratio":bestR,
             "H_floor_violation":bool(bestH["H"] < (2/3)*bestH["n"]*math.log(7)-1e-12),
             "Delta_below_delta0":bool(bestD["Delta"] < float(delta0)-1e-12),
             "ratio_below_hyperplane":bool(bestR["TRMI_ratio"] < 0.09341109194701235-1e-10)}
out["summary"]={"min_H_ratio_to_floor":bestH["H"]/((2/3)*bestH["n"]*math.log(7)),
                "delta0_float":float(delta0),
                "known_hyperplane_ratio":0.09341109194701235,
                "note":"finite sampled coverage; n=1/2 face vertices sampled, n=3 hyperplanes/cosets/uniform/LP vertices/mixtures, n=4 via products and linear subgroup points in 01_linear_subgroups.json"}
(OUT/"02_face_nonlinear.json").write_text(json.dumps(out,indent=2))
print("BEST H",bestH["H"],"n",bestH["n"],"Delta",bestD["Delta"],"ratio",bestR["TRMI_ratio"],"summary",out["summary"],flush=True)
