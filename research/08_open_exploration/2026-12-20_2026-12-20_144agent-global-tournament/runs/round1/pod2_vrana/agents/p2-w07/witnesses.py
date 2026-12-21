#!/usr/bin/env python3
import sys, math, itertools, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'shared'))
import graphlib as gl
import catalog as C

ALPHA = {"Kbar_2":2,"Kbar_3":3,"Kbar_4":4,"C5":2,"C7":3,"Cbar7":2,"C5_sq":5,"C7_sq":10,"C7_x_Cbar7":7}
G = gl.gate_graphs()

# ---------- enumerate graphs n=2..6 ----------
def graph_from_mask(n, mask, pairs):
    A = np.zeros((n,n), dtype=bool)
    for b,(i,j) in enumerate(pairs):
        if mask>>b & 1:
            A[i,j]=A[j,i]=True
    return A

def regular(A):
    d=A.sum(axis=1)
    return bool(np.all(d==d[0]))

print("building tables...", flush=True)
t0=time.time()
ALL = {}
for n in range(2,7):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    N=1<<len(pairs)
    entries=[]
    for mask in range(N):
        A=graph_from_mask(n,mask,pairs)
        e=np.linalg.eigvalsh(A.astype(float))
        entries.append((mask, regular(A), e))
    ALL[n]=entries
    print("n=",n,"graphs=",N,"elapsed",round(time.time()-t0,2), flush=True)

from graphlib import alpha_exact
ALPHAS={}
for n in range(2,7):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    alpha_cache={}
    for mask,reg,e in ALL[n]:
        # alpha via graphlib
        A=graph_from_mask(n,mask,pairs)
        alpha_cache[mask]=alpha_exact(A)
    ALPHAS[n]=alpha_cache
print("alphas computed", round(time.time()-t0,2), flush=True)

# ---------- validity minimal witnesses ----------
out={}
for name,meta in C.F.items():
    fn=meta["fn"]; ro=meta["regular_only"]
    witness=None; nonreg=None
    for n in range(2,7):
        pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        for mask,reg,e in ALL[n]:
            ec = None
            A=graph_from_mask(n,mask,pairs)
            ec=np.linalg.eigvalsh(gl.complement(A).astype(float))
            val=float(fn(e,ec,n))
            a=ALPHAS[n][mask]
            if val < a-1e-9:
                if reg or not ro:
                    # record smallest n regular (or any for general formulas)
                    if witness is None:
                        witness={"n":n,"edges":int(mask.bit_count()),"alpha":int(a),"phi":val,"deficit":a-val,
                                 "graph6ish":mask,"regular":bool(reg),
                                 "edge_list":[(i,j) for b,(i,j) in enumerate(pairs) if mask>>b&1]}
                else:
                    if nonreg is None:
                        nonreg={"n":n,"edges":int(mask.bit_count()),"alpha":int(a),"phi":val,"deficit":a-val,
                                "edge_list":[(i,j) for b,(i,j) in enumerate(pairs) if mask>>b&1]}
            # early exit once both found for regular-only
            if (not ro) and witness is not None: break
        # NOTE: for regular-only need continue until found regular witness; nonreg can be found earlier
        if (not ro) and witness is not None: break
    out[name]={"validity_witness":witness,"nonregular_counterexample_if_regular_only":nonreg}
    print("validity",name,"reg witness:", None if witness is None else (witness["n"],witness["edges"],witness["alpha"],round(witness["phi"],4)),"nonreg:", None if nonreg is None else (nonreg["n"],nonreg["edges"]), flush=True)

# ---------- submultiplicativity minimal witnesses ----------
# pool: unlabeled connected graphs on <=5 vertices
def canonical(n,A):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    bits=0
    for b,(i,j) in enumerate(pairs):
        if A[i,j]: bits|=1<<b
    best=bits
    for p in itertools.permutations(range(n)):
        B=A[np.ix_(p,p)]
        bb=0
        for b,(i,j) in enumerate(pairs):
            if B[i,j]: bb|=1<<b
        if bb<best: best=bb
    return best

def connected(A):
    n=A.shape[0]
    seen={0}; stack=[0]
    while stack:
        v=stack.pop()
        for w in range(n):
            if A[v,w] and w not in seen:
                seen.add(w); stack.append(w)
    return len(seen)==n

pool=[]
for n in range(1,6):
    if n==1:
        pool.append({"n":1,"name":"K1","adj":np.zeros((1,1),dtype=bool),"ev":np.array([0.0])})
        continue
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen=set()
    for mask in range(1<<len(pairs)):
        A=graph_from_mask(n,mask,pairs)
        if not connected(A): continue
        can=canonical(n,A)
        if can in seen: continue
        seen.add(can)
        pool.append({"n":n,"name":f"g{n}_{can}","adj":A,"ev":np.linalg.eigvalsh(A.astype(float))})
print("pool size",len(pool), flush=True)
for g in pool:
    g["ec"]=np.linalg.eigvalsh(gl.complement(g["adj"]).astype(float)) if g["n"]>1 else g["ev"]
    g["alpha"]=gl.alpha_exact(g["adj"])

subw={}
for name,meta in C.F.items():
    fn=meta["fn"]
    vals={}
    for g in pool:
        vals[g["name"]]=float(fn(g["ev"],g["ec"],g["n"]))
    best=None
    for i in range(len(pool)):
        for j in range(i,len(pool)):
            g,h=pool[i],pool[j]
            ep=C.strong_product_spectrum(g["ev"],h["ev"])
            n=g["n"]*h["n"]
            ecomp=np.sort(-1.0-ep[1:]) if False else None
            # complement spectrum of strong product of regular only; need actual complement matrix for general
            Aprod=gl.strong_product(g["adj"],h["adj"])
            ecprod=np.linalg.eigvalsh(gl.complement(Aprod).astype(float))
            v=float(fn(ep,ecprod,n))
            rhs=vals[g["name"]]*vals[h["name"]]
            if v > rhs + 1e-9:
                key=(n,g["n"]+h["n"],g["name"],h["name"])
                if best is None or key<best[0]:
                    best=(key,{"nproduct":n,"nG":g["n"],"nameG":g["name"],"alphaG":int(g["alpha"]),"phiG":vals[g["name"]],
                               "nH":h["n"],"nameH":h["name"],"alphaH":int(h["alpha"]),"phiH":vals[h["name"]],
                               "phi_product":v,"product_phiG_phiH":rhs,"excess":v-rhs})
    subw[name]=best[1] if best else None
    print("submult",name,"witness:", None if best is None else (best[1]["nameG"],best[1]["nameH"],best[1]["nproduct"],round(best[1]["excess"],4)), flush=True)

res={"validity":out,"submultiplicativity":subw}
Path("witnesses_result.json").write_text(json.dumps(res,indent=2,default=str))
print("done in",round(time.time()-t0,2))
