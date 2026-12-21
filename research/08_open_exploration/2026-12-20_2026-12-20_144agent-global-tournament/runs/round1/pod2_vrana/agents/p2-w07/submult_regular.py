#!/usr/bin/env python3
import sys, time, itertools, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'shared'))
import graphlib as gl
import catalog as C

def graph_from_mask(n, mask, pairs):
    A=np.zeros((n,n),dtype=bool)
    for b,(i,j) in enumerate(pairs):
        if mask>>b&1: A[i,j]=A[j,i]=True
    return A
def canonical(n,A):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    bits=0
    for b,(i,j) in enumerate(pairs):
        if A[i,j]: bits|=1<<b
    best=bits
    for p in itertools.permutations(range(n)):
        B=A[np.ix_(p,p)]; bb=0
        for b,(i,j) in enumerate(pairs):
            if B[i,j]: bb|=1<<b
        if bb<best: best=bb
    return best
def connected(A):
    n=A.shape[0]; seen={0}; st=[0]
    while st:
        v=st.pop()
        for w in range(n):
            if A[v,w] and w not in seen: seen.add(w); st.append(w)
    return len(seen)==n
def regular(A):
    d=A.sum(axis=1); return bool(np.all(d==d[0]))

t0=time.time()
reg_pool=[{"n":1,"name":"K1","adj":np.zeros((1,1),dtype=bool),"ev":np.array([0.0])}]
for n in range(2,7):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen=set(); cnt=0
    for mask in range(1<<len(pairs)):
        A=graph_from_mask(n,mask,pairs)
        if not regular(A) or not connected(A): continue
        can=canonical(n,A)
        if can in seen: continue
        seen.add(can); cnt+=1
        reg_pool.append({"n":n,"name":f"R{n}_{can}","adj":A,"ev":np.linalg.eigvalsh(A.astype(float))})
    print("regular connected n=",n,"count",cnt,"elapsed",round(time.time()-t0,2),flush=True)
print("pool size",len(reg_pool))
for g in reg_pool:
    g["ec"]=np.linalg.eigvalsh(gl.complement(g["adj"]).astype(float)) if g["n"]>1 else g["ev"]
    g["alpha"]=gl.alpha_exact(g["adj"])

# also nonregular pool n<=5 for general formulas
gen_pool=[]
for n in range(1,6):
    if n==1:
        gen_pool.append({"n":1,"name":"K1","adj":np.zeros((1,1),dtype=bool),"ev":np.array([0.0])}); continue
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen=set()
    for mask in range(1<<len(pairs)):
        A=graph_from_mask(n,mask,pairs)
        if not connected(A): continue
        can=canonical(n,A)
        if can in seen: continue
        seen.add(can)
        gen_pool.append({"n":n,"name":f"G{n}_{can}","adj":A,"ev":np.linalg.eigvalsh(A.astype(float))})
for g in gen_pool:
    g["ec"]=np.linalg.eigvalsh(gl.complement(g["adj"]).astype(float)) if g["n"]>1 else g["ev"]
    g["alpha"]=gl.alpha_exact(g["adj"])
print("gen pool size",len(gen_pool))

def search(pool, name, meta, label):
    fn=meta["fn"]
    vals={g["name"]:float(fn(g["ev"],g["ec"],g["n"])) for g in pool}
    best=None
    for i in range(len(pool)):
        for j in range(i,len(pool)):
            g,h=pool[i],pool[j]
            ep=C.strong_product_spectrum(g["ev"],h["ev"]); n=g["n"]*h["n"]
            Aprod=gl.strong_product(g["adj"],h["adj"])
            ecprod=np.linalg.eigvalsh(gl.complement(Aprod).astype(float))
            v=float(fn(ep,ecprod,n)); rhs=vals[g["name"]]*vals[h["name"]]
            if v>rhs+1e-9:
                key=(n,g["n"]+h["n"],g["name"],h["name"])
                if best is None or key<best[0]:
                    best=(key,{"label":label,"nproduct":n,"nG":g["n"],"nameG":g["name"],"alphaG":int(g["alpha"]),"phiG":vals[g["name"]],
                               "nH":h["n"],"nameH":h["name"],"alphaH":int(h["alpha"]),"phiH":vals[h["name"]],
                               "phi_product":v,"product_phiG_phiH":rhs,"excess":v-rhs})
    return best[1] if best else None

res={}
for name,meta in C.F.items():
    pool=reg_pool if meta["regular_only"] else gen_pool
    lab="regular-pool n<=6" if meta["regular_only"] else "general-pool n<=5"
    w=search(pool,name,meta,lab)
    res[name]=w
    print("submult",name,":", None if w is None else (w["nameG"],w["nameH"],w["nproduct"],round(w["excess"],4)), flush=True)
Path("submult_regular_result.json").write_text(json.dumps(res,indent=2))
print("done",round(time.time()-t0,2))
