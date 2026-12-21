"""Pair-partition block systems at m=2: partition Z7^2 into separated pairs (+ one singleton).
Compute weighted theta (basis SDP) and exact max weighted independent set at N=1,2."""
import sys, random, time, json
import numpy as np
sys.path.insert(0,'scripts')
from weighted_theta import weighted_theta_basis
V=[(a,b) for a in range(7) for b in range(7)]
def rel(x,y): return all((a-b)%7 in (0,1,6) for a,b in zip(x,y))
M=[[rel(V[i],V[j]) for j in range(49)] for i in range(49)]

def find_pair_partition(seed=0):
    rng=random.Random(seed)
    # recursive matching in complement graph (pairs must be non-related)
    pts=list(range(49)); rng.shuffle(pts)
    def rec(rem):
        if len(rem)<=1: return [ [rem[0]] ] if rem else []
        # choose first, try partners
        a=rem[0]
        cands=[b for b in rem[1:] if not M[a][b]]
        rng.shuffle(cands)
        for b in cands:
            rest=[x for x in rem if x not in (a,b)]
            r=rec(rest)
            if r is not None: return [[a,b]]+r
        return None
    return rec(pts)

def block_system_graph(blocks):
    s=len(blocks); sep=[[False]*s for _ in range(s)]
    for i in range(s):
        for j in range(i+1,s):
            sep[i][j]=sep[j][i]=not any(M[x][y] for x in blocks[i] for y in blocks[j])
    edges=[(i,j) for i in range(s) for j in range(i+1,s) if not sep[i][j]]
    return edges, sep

def max_weight_indep_milp(s, edges, w, N=1, time_limit=120):
    # vertices [s]^N, weight prod, edge iff conflict in every coordinate
    import itertools
    if N==1:
        verts=[(i,) for i in range(s)]; vw=[w[i] for i in range(s)]
        vadj_conf=[[False]*s for _ in range(s)]
        for (a,b) in edges: vadj_conf[a][b]=vadj_conf[b][a]=True
    else:
        verts=list(itertools.product(range(s), repeat=N))
        vw=[int(np.prod([w[i] for i in t])) for t in verts]
    n=len(verts)
    # conflict adjacency on words
    def conflict(x,y):
        if x==y: return False
        for a,b in zip(x,y):
            if a!=b:
                # need edge/conflict between a,b in every coordinate
                if not ((min(a,b),max(a,b)) in edge_set): return False
        return True
    edge_set=set(edges)
    # build constraints only if n small enough
    from scipy.optimize import milp, LinearConstraint, Bounds
    import scipy.sparse as sp
    rows=[]; cols=[]; data=[]; rhs=[]; r=0
    # greedy clique cover to reduce? skip
    for i in range(n):
        for j in range(i+1,n):
            if conflict(verts[i],verts[j]):
                rows += [r,r]; cols += [i,j]; data += [1.0,1.0]; rhs.append(1.0); r+=1
    A=sp.csr_matrix((data,(rows,cols)),shape=(r,n))
    res=milp(c=-np.array(vw,dtype=float), integrality=np.ones(n), bounds=Bounds(0,1),
             constraints=LinearConstraint(A,-np.inf,np.array(rhs)), options={"time_limit":time_limit})
    return {"status":int(res.status),"message":res.message,"value":None if res.fun is None else -float(res.fun),"n":n,"nedges":r}

if __name__=="__main__":
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 0
    blocks=find_pair_partition(seed)
    print("blocks",len(blocks),"sizes",[len(b) for b in blocks])
    edges,sep=block_system_graph(blocks)
    w=[len(b) for b in blocks]
    print("num conflict edges",len(edges),"degree avg",2*len(edges)/len(blocks))
    t=time.time(); r=weighted_theta_basis(len(blocks),edges,w); print("theta_w",r['value'],"theta^2",3.3176672073940954**2,"diff",r['value']-3.3176672073940954**2,"dt",round(time.time()-t,2))
    r1=max_weight_indep_milp(len(blocks),edges,w,N=1,time_limit=60); print("N1 weighted MIS",r1)
    t=time.time(); r2=max_weight_indep_milp(len(blocks),edges,w,N=2,time_limit=180); print("N2 weighted MIS",r2,"dt",round(time.time()-t,2))
    out={"seed":seed,"blocks":[[V[p] for p in b] for b in blocks],"edges":edges,"w":w,"theta_w":r['value'],"N1":r1,"N2":r2}
    with open(f"outputs/pair_partition_seed{seed}.json","w") as f: json.dump(out,f)
