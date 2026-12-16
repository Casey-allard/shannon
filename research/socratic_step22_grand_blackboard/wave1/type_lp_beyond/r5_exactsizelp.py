#!/usr/bin/env python3
"""r5_exactsizelp: exact-size LP vertices at d=2 and the LP-sharpened scalar-profile bound on them.

P_0^{M} = {a in P0 : sum a = M}; enumerate vertices for M=11 (floor theta^2) and M=10 (alpha).
Report min_q D_eff(q) max_{a in P_0^M} <K(q),a>.
"""
import numpy as np, json, math, os, sys, itertools
from scipy.optimize import linprog, minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r5_oa_ceiling import load, TH2, THETA

D=load(); G=D['G']; phi=D['phi']; em=D['em']; i0=D['i0']; n=10
free=[i for i in range(n) if i!=i0 and not em[i]]
Drows=[m for m in range(n) if m!=i0]

def vertices_exact(M):
    # variables x in R^7 (a[free]); base a[i0]=1.
    # equalities: sum x = M-1 ; inequalities: x>=0 (7), phi_m a>=0 (9)
    # enumerate tight sets including the equality: dim = 7-1=6
    rows=[]; rhs=[]
    for j in range(len(free)):
        r=np.zeros(len(free)); r[j]=1; rows.append(r); rhs.append(0.0)
    for m in Drows:
        rows.append(phi[m,free].copy()); rhs.append(-float(phi[m,i0]))
    A=np.array(rows); c=np.array(rhs)
    # equality: 1.x = M-1
    # parametrize affine subspace via nullspace of [1...1]
    e=np.ones(len(free)); xp=np.linalg.solve(e@e.T*0+np.eye(len(free)) , np.zeros(len(free))) # nothing
    # simpler: enumerate subsets of 6 inequalities; solve 7x7 system with sum row
    verts=[]; seen=set()
    for comb in itertools.combinations(range(len(rows)), 6):
        As=np.vstack([A[list(comb)], np.ones(len(free))])
        bs=np.concatenate([c[list(comb)], [M-1.0]])
        try: x=np.linalg.solve(As,bs)
        except np.linalg.LinAlgError: continue
        if np.min(A@x-c) < -1e-8: continue
        if abs(x.sum()-(M-1))>1e-7: continue
        if x.min() < -1e-9: continue
        a=np.zeros(n); a[i0]=1.0; a[free]=x
        key=tuple(np.round(a,8))
        if key in seen: continue
        seen.add(key); verts.append(a)
    return np.array(verts)

def Bmin(V):
    As=np.stack([G@np.diag(a)@G.T for a in V])
    def f(z):
        q=np.exp(z-z.max()); q/=q.sum()
        return float(max(q@As[i]@q for i in range(len(V)))/((q*q/D['D']).sum()))
    rng=np.random.default_rng(0)
    best=1e9; bq=None
    for st in [np.zeros(10)]+[np.log(rng.dirichlet(np.ones(10))+1e-12) for _ in range(20)]:
        r=minimize(f,st,method='Nelder-Mead',options={'maxiter':1500,'xatol':1e-9,'fatol':1e-12})
        if r.fun<best: best=r.fun; bq=r.x
    return best,bq,len(V)

if __name__=='__main__':
    out={}
    for M in [11,10]:
        V=vertices_exact(M)
        print('M',M,'vertices',len(V),'sums',np.round(V.sum(axis=1),4)[:5], 'maxsum',V.sum(axis=1).max(), flush=True)
        if len(V):
            b,bq,nv=Bmin(V)
            print('  min_q B =',b,'ratio th2',b/TH2,'ratio M',b/M,'q',np.round(np.exp(bq-bq.max())/np.exp(bq-bq.max()).sum(),3), flush=True)
            out[str(M)]={'n_vertices':int(len(V)),'minB':float(b),'V':V.tolist()}
    json.dump(out,open(os.path.join(HERE,'results','r5_exactsizelp.json'),'w'),indent=1)
