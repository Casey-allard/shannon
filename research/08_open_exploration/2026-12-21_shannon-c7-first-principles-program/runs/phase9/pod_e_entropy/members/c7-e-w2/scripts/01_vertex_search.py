"""Phase 9: computational vertex/extreme-point attack on P_n=ker R_n cap Delta.

Samples vertices of {p>=0: W_{u1}^{tensor n} p=theta^{-n}1} by LP random
directions and iterative reweighted-l1 (which biases toward low-support
vertices), plus all linear-subgroup hyperplane cosets for n=4.  Records vertex
support sizes, ||p||^2, H, H2, margins and checks for violations of
||p||^2<=7^{-2n/3} (equiv H2 floor), H<=(17/16)L_n, H floor, support>=7^{2n/3}.
"""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2.0*math.cos(math.pi/7.0)); theta=7.0/(1.0+2.0*u); ln=math.log; ln7=ln(7); lntheta=ln(theta)

def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_ops(n):
    W=W1(); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=u; D[i,(i-1)%7]=u
    for _ in range(n-1): W=np.kron(W,W1())
    # sum_site derivative operators
    Msum=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1() for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        Msum+=M
    return W,Msum
OPS={n:build_ops(n) for n in [1,2,3]}

def metrics(p,n,kind):
    W,Msum=OPS[n]
    p=np.asarray(p,float); p=np.maximum(p,0); p/=p.sum()
    m=theta**(-n)
    pp=p[p>1e-14]; H=float(-np.sum(pp*np.log(pp)))
    norm2=float(np.sum(p*p)); qx=norm2/m; L=n*lntheta; H2=L+math.log(1/qx)
    E=float(p@(Msum@p))/m
    return {"n":n,"kind":kind,"support":int(np.sum(p>1e-11)),"max_atom":float(p.max()),
            "H":H,"H2":H2,"L":L,"norm2":norm2,"q_x":qx,"Lambda":E/n,
            "margin_entropy_floor":H-(2/3)*n*ln7,
            "margin_H_17_16L":H-(17/16)*L,
            "margin_H2_17_16L":H2-(17/16)*L,
            "ratio_norm2_to_m17_16":norm2/m**(17/16),
            "ratio_qx_to_m1_16":qx/m**(1/16),
            "violates_H_floor":bool(H<(2/3)*n*ln7-1e-9),
            "violates_H_17_16L":bool(H<(17/16)*L-1e-9),
            "violates_norm_floor":bool(norm2>m**(17/16)+1e-12),
            "violates_qx_floor":bool(qx>m**(1/16)+1e-12),
            "support_below_7_2n_3":bool(int(np.sum(p>1e-11)) < 7**(2*n/3)-1e-9)}

def search_n(n, n_random, n_reweight_starts, reweight_iters=6, seed=1234):
    W,Msum=OPS[n]; N=7**n; t0=time.time()
    Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-n)),[1.0]])
    rng=np.random.default_rng(seed)
    verts={}; lp_count=0
    def add(p,tag):
        nonlocal lp_count
        p=np.maximum(p,0); p/=p.sum()
        if np.max(np.abs(W@p-theta**(-n)))>1e-7: return
        key=tuple(np.round(p,6))
        if key in verts: return
        st=metrics(p,n,tag)
        # store full p only for small n or selected; here keep compact
        st["p_rounded"]=[round(float(x),8) for x in p] if n<=2 else None
        verts[key]=st; lp_count+=1
    for t in range(n_random):
        c=rng.normal(size=N)
        res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        if res.success: add(res.x,f"random_lp_{t}")
    # reweighted l1 iterations to bias toward sparse vertices
    for s in range(n_reweight_starts):
        res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        if not res.success: continue
        p=np.maximum(res.x,0); add(p,f"rew_start_{s}")
        for it in range(reweight_iters):
            w=1.0/(p+1e-4)
            res=linprog(w,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
            if not res.success: break
            pn=np.maximum(res.x,0); add(pn,f"rew_{s}_{it}")
            if np.max(np.abs(pn-p))<1e-8: break
            p=pn
    rows=list(verts.values())
    def agg(key,fn=min):
        vals=[r[key] for r in rows]
        return fn(vals) if vals else None
    out={"n":n,"n_unique_vertices":len(rows),"time":time.time()-t0,
         "support_min":agg("support"),"support_max":agg("support",max),
         "support_distribution":{str(k):sum(1 for r in rows if r["support"]==k) for k in sorted(set(r["support"] for r in rows))},
         "max_norm2":agg("norm2",max),"min_H":agg("H"),
         "min_margin_entropy":agg("margin_entropy_floor"),
         "min_margin_H_17":agg("margin_H_17_16L"),
         "min_margin_H2_17":agg("margin_H2_17_16L"),
         "max_norm_ratio":agg("ratio_norm2_to_m17_16",max),
         "max_qx_ratio":agg("ratio_qx_to_m1_16",max),
         "max_atom":agg("max_atom",max),
         "violations":sum(1 for r in rows if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"]),
         "support_below_floor":sum(1 for r in rows if r["support_below_7_2n_3"]),
         "lowest_support_examples":sorted(rows,key=lambda r:r["support"])[:5],
         "highest_norm_examples":sorted(rows,key=lambda r:-r["ratio_norm2_to_m17_16"])[:5],
         "lowest_H_examples":sorted(rows,key=lambda r:r["H"])[:5]}
    return out

out={"u1":u,"theta":theta,"ln7":ln7,"lntheta":lntheta,"n1":{},"n2":{},"n3":{},"n4":{}}
# n=1 all vertices (7)
W=np.zeros((7,7))
for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
rows1=[]
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); p=p0+Bf@t
    else: p=p0.copy()
    if p.min()>-1e-10:
        p=np.maximum(p,0); p/=p.sum()
        if not any(np.max(np.abs(p-q))<1e-8 for q in [r["_p"] for r in rows1]):
            st=metrics(p,1,"n1_vertex"); st["_p"]=p; rows1.append(st)
for r in rows1: r.pop("_p",None)
out["n1"]={"count":len(rows1),"support_min":min(r["support"] for r in rows1),"support_max":max(r["support"] for r in rows1),
           "max_norm2":max(r["norm2"] for r in rows1),"min_H":min(r["H"] for r in rows1),
           "min_margin_entropy":min(r["margin_entropy_floor"] for r in rows1),"min_margin_H_17":min(r["margin_H_17_16L"] for r in rows1),
           "max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in rows1),
           "violations":sum(1 for r in rows1 if r["violates_H_floor"] or r["violates_H_17_16L"] or r["violates_norm_floor"] or r["violates_qx_floor"])}
print("n1",out["n1"],flush=True)
for n,nr,nrws in [(2,800,25),(3,450,8)]:
    out[f"n{n}"]=search_n(n,nr,nrws,reweight_iters=6,seed=1000+n)
    o=out[f"n{n}"]
    print("n%d unique=%d support %s..%s maxnormratio %.6f minHmargin %.6f minH17 %.6f violations %d suppBelow %d time %.1f" %
          (n,o["n_unique_vertices"],o["support_min"],o["support_max"],o["max_norm_ratio"],o["min_margin_entropy"],o["min_margin_H_17"],o["violations"],o["support_below_floor"],o["time"]),flush=True)

# n=4 stable linear hyperplane cosets (all lines x all 7 cosets)
def stable_lines(n):
    N=7**n; seen=set(); lines=[]
    for idx in range(1,N):
        v=tuple((idx//(7**(n-1-t)))%7 for t in range(n))
        if v in seen: continue
        orb=set(tuple((a*x)%7 for x in v) for a in range(1,7)); seen|=orb
        if all(any(x in (3,4) for x in w) for w in orb): lines.append(v)
    return lines
lines4=stable_lines(4); W4,Msum4=build_ops(4)
rows4=[]
for k in lines4:
    for cval in range(7):
        H=[x for x in range(2401) if sum(k[t]*((x//(7**(3-t)))%7) for t in range(4))%7==cval]
        if not H: continue
        p=np.zeros(2401); p[H]=1/len(H)
        if np.max(np.abs(W4@p-theta**(-4)))>1e-7: continue
        # stats
        m=theta**(-4); pp=p[H]; Hh=math.log(len(H)); norm2=1.0/len(H); L=4*lntheta; H2=L+math.log(1.0/(norm2/m))
        rows4.append({"n":4,"kind":f"hyperplane_{k}_c{cval}","support":len(H),"norm2":norm2,"H":Hh,"H2":H2,
                      "margin_entropy_floor":Hh-(2/3)*4*ln7,"margin_H_17_16L":Hh-(17/16)*L,"margin_H2_17_16L":H2-(17/16)*L,
                      "ratio_norm2_to_m17_16":norm2/m**(17/16),"ratio_qx_to_m1_16":(norm2/m)/m**(1/16),
                      "max_atom":1.0/len(H)})
out["n4"]={"n_lines":len(lines4),"n_coset_points":len(rows4),"support_values":sorted(set(r["support"] for r in rows4)),
           "norm2_values":sorted(set(round(r["norm2"],12) for r in rows4)),
           "min_margin_entropy":min(r["margin_entropy_floor"] for r in rows4),
           "min_margin_H_17":min(r["margin_H_17_16L"] for r in rows4),
           "max_norm_ratio":max(r["ratio_norm2_to_m17_16"] for r in rows4),
           "violations":0,"note":"all linear hyperplane cosets; no full-face vertex enumeration at n=4"}
print("n4 lines",len(lines4),"points",len(rows4),"minmargin",out["n4"]["min_margin_entropy"],"maxnormratio",out["n4"]["max_norm_ratio"],flush=True)
(OUT/"01_vertex_search.json").write_text(json.dumps(out,indent=2,default=str))
print("wrote",OUT/"01_vertex_search.json")
