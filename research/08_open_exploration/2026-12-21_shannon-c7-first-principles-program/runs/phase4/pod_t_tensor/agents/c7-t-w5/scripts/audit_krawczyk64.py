#!/usr/bin/env python3
"""Independent reproduction + binary64 interval audit of w3's Krawczyk64
certificate for E77_9.  Also saves the numeric full-rank point for exact audit."""
import sys, os, json, math, itertools
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
sys.path.insert(0, HERE)
import numpy as np
from lib_exact import cycle_adj, rank_mod_p
A7 = cycle_adj(7)
def adj(u,v): return bool(u==v or A7[u,v])
def mask(t):
    r=0
    if adj(t[0],t[1]): r|=1
    if adj(t[0],t[2]): r|=2
    if adj(t[1],t[2]): r|=4
    return r
# support O from w4 escape77 support index 9
with open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape77_milp.json")) as f:
    e77=json.load(f)
rec=e77["supports"][9]
O=[tuple(t) for t in rec["O"]]
T=np.zeros((7,7,7))
for v in range(7): T[v,v,v]=1.0
for t in O: T[t]=1.0
R={"E77_9": {"size": len(O), "kind":"77 F357 escape", "support": O,
             "escape_F357": True, "ranks": None}}
# verify escape vs F357 hyperedges and rank allones
with open(os.path.join(ROOT,"runs","phase1","pod_t_tensor","agents","c7-t-w4","outputs","enum77_F357.json")) as f:
    en=json.load(f)
he=[frozenset(tuple(t) for t in D if not(t[0]==t[1]==t[2])) for D in en["feasible_D"]]
R["E77_9"]["escape_F357"]=bool(not any(e<=set(O) for e in he))
R["E77_9"]["in_F357"]=bool(all(any((mask(t)&m)==m for m in (3,5,7)) for t in O))
# exact ranks allones via integer rank (use w3 lib? simple modular + rank_Q)
from lib_exact import rank_Q
Ti=np.zeros((7,7,7),dtype=np.int64)
for v in range(7): Ti[v,v,v]=1
for t in O: Ti[t]=1
R["E77_9"]["ranks"]=[rank_Q(np.moveaxis(Ti,m,0).reshape(7,-1)) for m in range(3)]
# use w3p4_lib for find_D4_numeric (read-only import)
W3=os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w3","scripts")
sys.path.insert(0,W3)
import w3p4_lib as L
Tn=np.asarray(L.T_to_numpy(L.get_Fraction_tensor_from_float(T)) if False else np.array(T,dtype=float))
# find_D4_numeric expects T numpy float? inspect by try
rn,x=L.find_D4_numeric(T,restarts=8,seed=31,max_nfev=300)
R["E77_9"]["numeric_residual_w3_seed"]=float(rn)
if x is not None:
    J=L.jacobian_d4(x,Tn)
    sv=np.linalg.svd(J,compute_uv=False)
    R["E77_9"]["numeric_maps_only_rank"]=int(np.sum(sv>1e-7))
    R["E77_9"]["numeric_smallest_sv"]=float(sv[-1])
    json.dump({"support":[list(t) for t in O],"x":[float(v) for v in x],"residual":float(rn),
               "rank":int(np.sum(sv>1e-7)),"smallest_sv":float(sv[-1])},
              open(os.path.join(OUT,"E77_9_w3reseed_xstar.json"),"w"),indent=1)
else:
    R["E77_9"]["numeric_maps_only_rank"]=None
# compare to w3 record
with open(os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w3","outputs","p4_krawczyk_general.json")) as f:
    wk=json.load(f)["E77_9_rank(7, 7, 7)_sz33"]
R["w3_record"]={k:wk[k] for k in ("status","radius","min_margin","zmax","max_maps_only_rank","numeric_residual_best","krawczyk_inclusion_64")}
# independent binary64 interval Krawczyk reimplementation
def iv_add(a,b): return (math.nextafter(a[0]+b[0],-math.inf), math.nextafter(a[1]+b[1],math.inf))
def iv_sub(a,b): return (math.nextafter(a[0]-b[1],-math.inf), math.nextafter(a[1]-b[0],math.inf))
def iv_mul(a,b):
    c=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return (math.nextafter(min(c),-math.inf), math.nextafter(max(c),math.inf))
def iv_matvec(M,v):
    out=[]
    for i in range(len(M)):
        s=(0.0,0.0)
        for j in range(len(v)): s=iv_add(s,iv_mul(M[i][j],v[j]))
        out.append(s)
    return out
def iv_matmul(A,B):
    n=len(A); k=len(A[0]); m=len(B[0]); out=[]
    for i in range(n):
        row=[]
        for j in range(m):
            s=(0.0,0.0)
            for t in range(k): s=iv_add(s,iv_mul(A[i][t],B[t][j]))
            row.append(s)
        out.append(row)
    return out
if x is not None:
    free=wk["free_vars"]; fixed=wk["fixed_vars"]; r=wk["radius"]
    assert len(free)==64 and len(fixed)==20 and sorted(free+fixed)==list(range(84))
    J=L.jacobian_d4(x,Tn)
    Jsel=J[:,free]; B=np.linalg.inv(Jsel)
    # maps at xstar values as point intervals
    def maps_iv(xv, free, fixed, radius, box=False):
        A=[[None]*7 for _ in range(4)]; Bm=[[None]*7 for _ in range(4)]; C=[[None]*7 for _ in range(4)]
        for m,arr in enumerate((A,Bm,C)):
            for i in range(4):
                for u in range(7):
                    k=m*28+i*7+u; c=float(xv[k])
                    if box and k in set(free):
                        arr[i][u]=(math.nextafter(c-radius,-math.inf), math.nextafter(c+radius,math.inf))
                    else:
                        arr[i][u]=(c,c)
        return A,Bm,C
    # Phi interval at point x
    Aiv,Biv,Civ=maps_iv(x,free,fixed,r,False)
    Fiv=[]
    for i in range(4):
        for j in range(4):
            for k in range(4):
                s=(0.0,0.0)
                for a in range(7):
                    for b in range(7):
                        for c in range(7):
                            v=float(T[a,b,c])
                            if v==0: continue
                            s=iv_add(s,iv_mul(iv_mul(iv_mul(Aiv[i][a],Biv[j][b]),Civ[k][c]),(v,v)))
                tgt=(1.0,1.0) if i==j==k else (0.0,0.0)
                Fiv.append(iv_sub(s,tgt))
    # interval maps box
    Aiv,Biv,Civ=maps_iv(x,free,fixed,r,True)
    Jiv=[[None]*64 for _ in range(64)]
    for t,c in enumerate(free):
        m=c//28; rem=c%28; i=rem//7; u=rem%7
        col=[]
        for o0 in range(4):
            for o1 in range(4):
                for o2 in range(4):
                    if (m==0 and o0!=i) or (m==1 and o1!=i) or (m==2 and o2!=i):
                        col.append((0.0,0.0)); continue
                    s=(0.0,0.0)
                    for a in range(7):
                        for b in range(7):
                            if m==0:
                                tt=float(T[u,a,b]); prod=iv_mul(iv_mul(Biv[o1][a],Civ[o2][b]),(tt,tt)) if tt!=0 else (0.0,0.0)
                            elif m==1:
                                tt=float(T[a,u,b]); prod=iv_mul(iv_mul(Aiv[o0][a],Civ[o2][b]),(tt,tt)) if tt!=0 else (0.0,0.0)
                            else:
                                tt=float(T[a,b,u]); prod=iv_mul(iv_mul(Aiv[o0][a],Biv[o1][b]),(tt,tt)) if tt!=0 else (0.0,0.0)
                            s=iv_add(s,prod)
                    col.append(s)
        for row in range(64): Jiv[row][t]=col[row]
    Bivm=[[(float(B[i][j]),float(B[i][j])) for j in range(64)] for i in range(64)]
    ziv=iv_matvec(Bivm,Fiv)
    YJ=iv_matmul(Bivm,Jiv)
    Iiv=[[(1.0,1.0) if i==j else (0.0,0.0) for j in range(64)] for i in range(64)]
    Mmat=[[iv_sub(Iiv[i][j],YJ[i][j]) for j in range(64)] for i in range(64)]
    dx=[(-r,r) for _ in range(64)]
    Mdx=iv_matvec(Mmat,dx)
    cen=[(float(x[free[t]]),)*2 for t in range(64)]
    Xsel=[(math.nextafter(cen[t][0]-r,-math.inf),math.nextafter(cen[t][0]+r,math.inf)) for t in range(64)]
    K=[iv_add(iv_sub(cen[t],ziv[t]),Mdx[t]) for t in range(64)]
    included=all(K[t][0]>Xsel[t][0] and K[t][1]<Xsel[t][1] for t in range(64))
    margin=min(min(K[t][0]-Xsel[t][0],Xsel[t][1]-K[t][1]) for t in range(64))
    R["independent_binary64_krawczyk"]={"included":bool(included),"min_margin":float(margin),"radius":r,
                                        "all64_equations":True,"num_fixed":20,"num_free":64}
with open(os.path.join(OUT,"audit_krawczyk64_E77_9.json"),"w") as f:
    json.dump(R,f,indent=1)
print(json.dumps(R,indent=1)[:3000])
