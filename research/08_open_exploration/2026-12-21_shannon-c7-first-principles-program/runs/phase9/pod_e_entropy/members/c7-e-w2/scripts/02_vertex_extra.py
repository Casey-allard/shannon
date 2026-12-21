"""Supplementary Phase 9: sparse-objective LP vertices n=3, all n=3 hyperplane
cosets, and known p2 (n=2,u1) support21, merged support/norm/entropy ranges."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
OUT=HERE.parent/"outputs"
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln7=math.log(7); lntheta=math.log(theta)

def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_ops(n):
    W=W1(); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=u; D[i,(i-1)%7]=u
    for _ in range(n-1): W=np.kron(W,W1())
    Msum=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1() for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        Msum+=M
    return W,Msum
def stats(p,n,W,Msum,kind):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=theta**(-n)
    pp=p[p>1e-14]; H=float(-np.sum(pp*np.log(pp))); norm2=float(np.sum(p*p)); qx=norm2/m; L=n*lntheta; H2=L+math.log(1/qx)
    return {"n":n,"kind":kind,"support":int(np.sum(p>1e-11)),"max_atom":float(p.max()),
            "H":H,"H2":H2,"norm2":norm2,"q_x":qx,
            "margin_entropy_floor":H-(2/3)*n*ln7,"margin_H_17_16L":H-(17/16)*L,"margin_H2_17_16L":H2-(17/16)*L,
            "ratio_norm2_to_m17_16":norm2/m**(17/16),"ratio_qx_to_m1_16":qx/m**(1/16),
            "violates_H_floor":bool(H<(2/3)*n*ln7-1e-9),"violates_H_17_16L":bool(H<(17/16)*L-1e-9),
            "violates_norm_floor":bool(norm2>m**(17/16)+1e-12),"violates_qx_floor":bool(qx>m**(1/16)+1e-12),
            "support_below_floor":bool(int(np.sum(p>1e-11)) < 7**(2*n/3)-1e-9)}
out={}
# load phase9 n3 random vertices summary (without full p); we only need extra sets and merged headline
base=json.loads((OUT/"01_vertex_search.json").read_text())
# n=3 sparse LP vertices
n=3; N=343; W,Msum=build_ops(n); Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-n)),[1.0]])
rng=np.random.default_rng(31415); verts={}
def add(p,tag):
    p=np.maximum(p,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-n)))>1e-7: return
    key=tuple(np.round(p,5))
    if key in verts: return
    verts[key]=stats(p,n,W,Msum,tag)
# all hyperplane coset vertices (8 stable lines x 7 c)
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
for k in lines3:
    for cval in range(7):
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0: add(p,f"hyperplane_coset_{k}_{cval}")
# sparse objectives
for k in [1,2,3,5,8,12,20,40]:
    for t in range(8):
        c=np.zeros(N); idx=rng.choice(N,size=k,replace=False); c[idx]=rng.normal(size=k)
        res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        if res.success: add(res.x,f"sparse_obj_k{k}_{t}")
# single-coordinate objectives to push atoms/maximize p_i
for t in range(30):
    i=int(rng.integers(0,N)); c=np.zeros(N); c[i]=-1.0
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if res.success: add(res.x,f"max_atom_i{i}")
rows=list(verts.values())
def agg(rows,key,fn=min):
    v=[r[key] for r in rows]; return fn(v) if v else None
out["n3_extra"]={"n_unique_vertices":len(rows),"support_min":agg(rows,"support"),"support_max":agg(rows,"support",max),
    "support_distribution":{str(k):sum(1 for r in rows if r["support"]==k) for k in sorted(set(r["support"] for r in rows))},
    "max_norm2":agg(rows,"norm2",max),"min_H":agg(rows,"H"),"min_margin_entropy":agg(rows,"margin_entropy_floor"),
    "min_margin_H_17":agg(rows,"margin_H_17_16L"),"min_margin_H2_17":agg(rows,"margin_H2_17_16L"),
    "max_norm_ratio":agg(rows,"ratio_norm2_to_m17_16",max),"max_qx_ratio":agg(rows,"ratio_qx_to_m1_16",max),
    "max_atom":agg(rows,"max_atom",max),"violations":sum(1 for r in rows if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"]),
    "support_below_49":sum(1 for r in rows if r["support"]<49),
    "lowest_support_examples":sorted(rows,key=lambda r:r["support"])[:5],
    "highest_norm_examples":sorted(rows,key=lambda r:-r["ratio_norm2_to_m17_16"])[:5],
    "lowest_H_examples":sorted(rows,key=lambda r:r["H"])[:5]}
print("n3 extra",{k:out["n3_extra"][k] for k in ["n_unique_vertices","support_min","support_max","max_norm_ratio","min_H","min_margin_entropy","min_margin_H_17","violations","support_below_49"]},flush=True)
# known n2 p2 support21 from phase0 w1 output at s~u1
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
cand=min(n2dat,key=lambda e:abs(e["s"]-u)); p2=np.array(cand["p"],float); W2,M2=build_ops(2)
st=stats(p2,2,W2,M2,"known_p2_u1")
out["n2_known_p2"]={"source":"phase0 w1 n2_minimizers first entry (s≈u1), support21 nonuniform","stats":st}
out["n3_merged"]={"random_vertex_summary":{k:base["n3"][k] for k in ["n_unique_vertices","support_min","support_max","max_norm_ratio","min_H","min_margin_entropy","min_margin_H_17","violations"]},
                  "extra_support_min":out["n3_extra"]["support_min"],"extra_support_max":out["n3_extra"]["support_max"],
                  "overall_support_min":min(base["n3"]["support_min"],out["n3_extra"]["support_min"]),
                  "overall_support_max":max(base["n3"]["support_max"],out["n3_extra"]["support_max"]),
                  "overall_max_norm_ratio":max(base["n3"]["max_norm_ratio"],out["n3_extra"]["max_norm_ratio"]),
                  "overall_min_entropy_margin":min(base["n3"]["min_margin_entropy"],out["n3_extra"]["min_margin_entropy"]),
                  "violations":base["n3"]["violations"]+out["n3_extra"]["violations"]}
(OUT/"02_vertex_extra.json").write_text(json.dumps(out,indent=2,default=str))
print("n2 p2 support",st["support"],"norm ratio",st["ratio_norm2_to_m17_16"],"margin",st["margin_H_17_16L"],flush=True)
print("merged n3",{k:out["n3_merged"][k] for k in ["overall_support_min","overall_support_max","overall_max_norm_ratio","overall_min_entropy_margin","violations"]},flush=True)
