import itertools, time, json
import numpy as np
from fractions import Fraction as F
from probe_exact import q_exact_support, strong
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def all_unlabeled_orbit(n):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    E=len(pairs); idx={e:k for k,e in enumerate(pairs)}
    perms=list(itertools.permutations(range(n)))
    maps=[]
    for p in perms:
        mp=[]
        for (i,j) in pairs:
            a,b=sorted((p[i],p[j])); mp.append(idx[(a,b)])
        maps.append(mp)
    visited=bytearray(1<<E); reps=[]
    for mask in range(1<<E):
        if visited[mask]: continue
        reps.append(mask); visited[mask]=1
        for mp in maps:
            m=mask; m2=0
            while m:
                lsb=m&-m; e=lsb.bit_length()-1; m2|=1<<mp[e]; m-=lsb
            visited[m2]=1
    graphs=[]
    for mask in reps:
        A=[[False]*n for _ in range(n)]
        for e,(i,j) in enumerate(pairs):
            if (mask>>e)&1: A[i][j]=A[j][i]=True
        graphs.append(A)
    return graphs

def alpha_bruteforce(A):
    n=len(A); best=0
    # simple recursive/loop 2^n
    for m in range(1<<n):
        ok=True
        mm=m
        while mm:
            lsb=mm&-mm; i=lsb.bit_length()-1; mm-=lsb
            # check neighbors in m with higher index
            for j in range(i+1,n):
                if (m>>j)&1 and A[i][j]: ok=False; break
            if not ok: break
        if ok: best=max(best,bin(m).count("1"))
    return best

def alpha_milp(A):
    n=len(A)
    edges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i][j]]
    # maximize sum x_i  == minimize -sum x_i
    c=-np.ones(n)
    rows=len(edges)
    if rows:
        M=lil_matrix((rows,n))
        for r,(i,j) in enumerate(edges):
            M[r,i]=1; M[r,j]=1
        cons=LinearConstraint(M.tocsr(), -np.inf, np.ones(rows))
    else:
        cons=None
    res=milp(c=c, integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons, options={"time_limit":20})
    if not res.success:
        return None
    return int(round(-res.fun))

if __name__=="__main__":
    t=time.time(); gs=all_unlabeled_orbit(6); print("n=6 unlabeled",len(gs),"time",round(time.time()-t,2),flush=True)
    data=[]
    t=time.time()
    for gi,A in enumerate(gs):
        q,x,S,sing=q_exact_support(A)
        al=alpha_bruteforce(A)
        tight=(q==F(1,al))
        data.append({"gi":gi,"A":A,"q":q,"alpha":al,"tight":tight,"support":S,"singular":sing})
    print("exact q done time",round(time.time()-t,2),"singular total",sum(d["singular"] for d in data),flush=True)
    tight=[d for d in data if d["tight"]]
    print("tight count",len(tight))
    print([(d["gi"],d["alpha"],str(d["q"])) for d in tight])
    # check self products alpha
    print("self-product alpha checks for tight graphs:",flush=True)
    for d in tight:
        P=strong(d["A"],d["A"]); N=len(P)
        t=time.time(); ap=alpha_milp(P)
        print("gi",d["gi"],"n=6 alpha",d["alpha"],"alpha(G^2)",ap,"super?",ap>d["alpha"]**2,"time",round(time.time()-t,2),flush=True)
    # save tight graphs data as json-ish? pickle via repr omitted
