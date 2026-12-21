import sys, time, math
sys.path.insert(0, '../../shared')
import graphlib as G
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import cvxpy as cp

def alpha(A):
    n=A.shape[0]; rows=[]
    for i,j in G.edge_list(A):
        r=np.zeros(n); r[i]=1; r[j]=1; rows.append(r)
    if rows:
        cons=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows)))
        res=milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons, options={'presolve':True})
    else:
        res=milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1))
    return int(round(-res.fun))

def omega(A): return alpha(G.complement(A))

def chibar_f(A):
    if A.shape[0]==0: return 0.0
    cl=G.maximal_cliques(A)
    n=A.shape[0]
    M=np.zeros((n,len(cl)))
    for k,C in enumerate(cl):
        for v in C: M[v,k]=1.0
    res=linprog(np.ones(len(cl)), A_ub=-M, b_ub=-np.ones(n), bounds=(0,None), method='highs')
    return float(res.fun)

def theta(A):
    n=A.shape[0]
    X=cp.Variable((n,n), symmetric=True)
    edges=G.edge_list(A)
    cons=[X>>0, cp.trace(X)==1]
    if edges:
        r=np.array([i for i,_ in edges]); c=np.array([j for _,j in edges])
        cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    p.solve(solver=cp.CLARABEL, verbose=False)
    if p.status not in ('optimal','optimal_inaccurate'): raise RuntimeError(p.status)
    return float(p.value)

def petersen():
    return G.petersen()

def minimal_graphs():
    return {
        'K2': G.clique_graph(2),
        'P6': G.path(6),
        'C5': G.cycle(5),
        'C7': G.cycle(7),
        'Cbar7': G.complement(G.cycle(7)),
        'C9': G.cycle(9),
        'Pet': G.petersen(),
    }

def has_hom(A, B):
    """exists graph homomorphism A -> B (adjacent map to adjacent), backtracking."""
    n=A.shape[0]; m=B.shape[0]
    if m==0: return n==0
    adjA=[list(np.where(A[i])[0]) for i in range(n)]
    adjB=[set(np.where(B[j])[0]) for j in range(m)]
    # order vertices by degree
    order=sorted(range(n), key=lambda v:-len(adjA[v]))
    pos={v:i for i,v in enumerate(order)}
    # candidate sets
    cand=[set(range(m)) for _ in range(n)]
    assign={}
    def rec(k):
        if k==n: return True
        v=order[k]
        for val in list(cand[v]):
            # check consistency with assigned neighbours
            ok=True
            for u in adjA[v]:
                if u in assign and assign[u] not in adjB[val]:
                    ok=False; break
            if not ok: continue
            assign[v]=val
            # forward check: for each unassigned neighbor u, restrict cand[u]
            saved=[]
            fail=False
            for u in adjA[v]:
                if u not in assign:
                    newcand=cand[u] & adjB[val]
                    if not newcand:
                        fail=True
                    saved.append((u,cand[u]))
                    cand[u]=newcand
            if not fail and rec(k+1):
                return True
            for u,old in saved: cand[u]=old
            del assign[v]
        return False
    return rec(0)

if __name__=='__main__':
    MG=minimal_graphs()
    print("=== minimal poset graphs invariants ===")
    for name,A in MG.items():
        th=theta(A); al=float(alpha(A)); om=float(omega(A)); cb=chibar_f(A)
        Ac=G.complement(A)
        thc=theta(Ac); alc=float(alpha(Ac)); omc=float(omega(Ac)); cbc=chibar_f(Ac)
        print(f"{name:6s} n={A.shape[0]:2d} | th={th:.6f} alpha={al:g} omega={om:g} chibarf={cb:.4f} | thbar={thc:.6f} alphabar={alc:g} omegabar={omc:g} chibarfbar={cbc:.4f}")
    print("=== co-hom relations: hom(comp(H) -> comp(G)) means F(H)<=F(G) ===")
    names=list(MG)
    rels=[]
    for H in names:
        for Gg in names:
            if H==Gg: continue
            if has_hom(G.complement(MG[H]), G.complement(MG[Gg])):
                rels.append((H,Gg))
    for H,Gg in rels:
        print(f"  {H} <= {Gg}")
