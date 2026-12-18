#!/usr/bin/env python3
# RT2: block costs Lambda_B for the TRUE uniform 33-code and fractional-cover LP minimum.
import json, math, itertools
import numpy as np, cvxpy as cp
from scipy.optimize import linprog

ORB='/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
OUT='/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_2_blocks_out.json'

def tensor_adj(n):
    d = np.arange(7**n)
    digs = np.stack([(d // 7**k) % 7 for k in range(n)], axis=1)
    M = np.zeros((7**n, 7**n), dtype=bool)
    for i in range(7**n):
        diff = (digs[i][None, :] - digs) % 7
        M[i] = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
    return M

def decode_orbit0():
    rows=[l for l in open(ORB).read().splitlines() if l.strip() and not l.startswith('#')]
    f=rows[0].split(); masks=[int(h,16) for h in f[3:10]]
    pts=[(s,b//7,b%7) for s,mk in enumerate(masks) for b in range(49) if (mk>>b)&1]
    return np.array(pts,dtype=int)

def block_marginal(pts, B):
    q = np.zeros(7**len(B)); coeff = np.array([7**(len(B)-1-i) for i in range(len(B))])
    inds = (pts[:, B] * coeff).sum(axis=1)
    np.add.at(q, inds, 1.0/len(pts))
    return q

def lambdas(q, n, solver='CLARABEL'):
    N=7**n; Adj=tensor_adj(n)
    Y=cp.Variable((N+1,N+1),symmetric=True); x=cp.diag(Y)[1:]
    iu,ju=np.triu_indices(N,1)
    em=Adj[iu,ju]
    cons=[Y>>0, Y[0,0]==1, Y[0,1:]==x]
    if em.any(): cons.append(Y[iu[em]+1,ju[em]+1]==0)
    pos=q>0
    prob=cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos], cp.log(x[pos])))),cons)
    prob.solve(solver=solver, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    H=float(-(q[pos]*np.log(q[pos])).sum())
    return H+float(prob.value), H, prob.status, float(prob.value)

def main():
    pts=decode_orbit0(); n=3
    blocks=[(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
    qs={B:block_marginal(pts,B) for B in blocks}
    costs={}
    for B in blocks:
        v,H,st,pv=lambdas(qs[B], len(B))
        costs[B]=dict(Lam=v,H=H,status=st,val=pv,nnz=int((qs[B]>0).sum()))
        print(B, costs[B])
    # fractional-cover LP: min sum alpha_B cost_B, coverage constraints for each coord =1
    Aeq=np.zeros((3,len(blocks)))
    for k,B in enumerate(blocks):
        for i in B: Aeq[i,k]=1
    c=np.array([costs[B]['Lam'] for B in blocks])
    r=linprog(c, A_eq=Aeq, b_eq=np.ones(3), bounds=[(0,None)]*len(blocks), method='highs')
    res=dict(costs={str(B):costs[B] for B in blocks}, min_lp=float(r.fun), lp_success=bool(r.success),
             alpha={str(blocks[i]):float(r.x[i]) for i in range(len(blocks)) if r.x[i]>1e-9},
             log33=math.log(33), margin=float(r.fun)-math.log(33))
    print(json.dumps(res,indent=2,default=float))
    json.dump(res,open(OUT,'w'),indent=2,default=float)

if __name__=='__main__': main()
