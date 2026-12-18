#!/usr/bin/env python3
"""r5_oa_ceiling_opt: enumerate vertices of the d=2 OA(1) type-LP polytope and minimize
B_sharp^{OA(1)}(q)=max_v q^T G diag(a_v) G^T q / (q^T Dinv q)  over q>=0.

If min < theta^2 -> OA-strength makes the LP-sharpened scalar moving-subspace bound beat LP.
"""
import numpy as np, json, math, os, sys, itertools
from scipy.optimize import linprog, minimize
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE)
from r5_oa_ceiling import load, TH2, THETA

def build_P1(D):
    n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']
    free=[i for i in range(n) if i!=i0 and not em[i]]  # 7 entries
    # full a = base + sum_j x_j e_free_j, base[i0]=1
    base=np.zeros(n); base[i0]=1.0
    # equalities: X_6=X_7=X_8=0  (wt==1)
    oa=[m for m in range(n) if m!=i0 and wt[m]<=1]
    Aeq=np.array([phi[m,free] for m in oa])      # 3 x 7
    beq=np.array([-sum(phi[m,i0]*base[i0] for m in oa)])*np.ones(len(oa))
    # note base only i0 nonzero: phi[m,i0] is column i0 of phi row m
    beq=-np.array([phi[m,i0] for m in oa])
    # choose pivot columns to solve equalities: pick 3 cols (assume full row rank)
    U,s,Vt=np.linalg.svd(Aeq); rank=int((s>1e-10).sum())
    print('OA equalities rank', rank, 'of',len(oa), flush=True)
    # particular solution and nullspace of Aeq
    xp=np.linalg.lstsq(Aeq,beq,rcond=None)[0]
    Z=Vt[rank:].T   # 7 x (7-rank)
    print('null dim',Z.shape[1], flush=True)
    return free, base, oa, Aeq, beq, xp, Z

def enumerate_vertices(D, free, base, Aeq, beq, xp, Z):
    n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']
    # inequalities on a: a_j>=0 for free j (7) ; phi_m a >=0 for m in Drows (9)
    Drows=[m for m in range(n) if m!=i0]
    # express a = base + E x, x = xp + Z w, w in R^dim
    dim=Z.shape[1]
    # constraints in w: C w >= d
    rows=[]; rhs=[]
    for j,t in enumerate(free):
        # x_j = xp[j] + Z[j] @ w >= 0
        rows.append(Z[j]); rhs.append(-xp[j])
    for m in Drows:
        # phi[m] . (base + E x) = phi[m,i0] + sum_j phi[m,free_j] x_j >=0
        c=phi[m,free] @ Z          # coeff on w
        val=phi[m,i0] + phi[m,free] @ xp
        rows.append(c); rhs.append(-val)
    C=np.array(rows); d=np.array(rhs)
    nun=len(rows); verts=[]; seen=set()
    for comb in itertools.combinations(range(nun), dim):
        Cs=C[list(comb)]; ds=d[list(comb)]
        try: w=np.linalg.solve(Cs,ds)
        except np.linalg.LinAlgError: continue
        if np.min(C@w-d) < -1e-8: continue
        x=xp+Z@w
        a=base.copy(); a[free]=x
        if a.min()<-1e-9: continue
        key=tuple(np.round(a,8))
        if key in seen: continue
        seen.add(key); verts.append(a)
    return np.array(verts)

if __name__=='__main__':
    D=load()
    free,base,oa,Aeq,beq,xp,Z=build_P1(D)
    V1=enumerate_vertices(D,free,base,Aeq,beq,xp,Z)
    print('P1 vertices:',V1.shape, flush=True)
    # sanity: LP max over P1 = max sum over vertices
    print('max sum a over P1 vertices', V1.sum(axis=1).max(),'TH2',TH2, flush=True)
    # also check via linprog
    from r5_oa_ceiling import solve_oa
    q=np.ones(10); L,_=solve_oa(D,q,1); print('LP max sum (T=1) linprog',L, flush=True)
    # check vertex set matches LP on random q
    rng=np.random.default_rng(1)
    for _ in range(5):
        q=rng.dirichlet(np.ones(10))
        Kt=(q@D['G'])**2
        vv=(V1@Kt).max(); ll=solve_oa(D,q,1)[0]
        print(' q check vertex',vv,'lp',ll,'diff',vv-ll, flush=True)
    np.save(os.path.join(HERE,'results','r5_oa1_vertices.npy'),V1)

    # B_sharp function via vertices
    Dinv=1.0/D['D']
    def B(q):
        Kt=(q@D['G'])**2
        return float((V1@Kt).max()/((q*q/D['D']).sum()))
    # sample
    vals=np.array([B(rng.dirichlet(np.full(10,0.5))) for _ in range(2000)])
    print('random 2000 min',vals.min(),'ratio',vals.min()/TH2, flush=True)
    # optimize over q>=0 (q normalized sum=1): parameterize q=softmax(z) or q=x^2
    def fw(z):
        q=np.exp(z-z.max()); q/=q.sum()
        return B(q)
    best=(None,1e9,None)
    starts=[np.zeros(10)] + [np.log(rng.dirichlet(np.ones(10))+1e-12) for _ in range(30)]
    for st in starts:
        r=minimize(fw, st, method='Nelder-Mead', options={'maxiter':2000,'xatol':1e-9,'fatol':1e-12})
        if r.fun<best[1]: best=(None,r.fun,r.x)
    print('NM best',best[1],'ratio',best[1]/TH2, flush=True)
    qbest=np.exp(best[2]-best[2].max()); qbest/=qbest.sum()
    print('qbest',np.round(qbest,4), flush=True)
    print('om',D['om'])
    # differential evolution
    from scipy.optimize import differential_evolution
    res=differential_evolution(lambda z: fw(z), [(-8,8)]*10, tol=1e-10, maxiter=500, seed=2, polish=False)
    print('DE best',res.fun,'ratio',res.fun/TH2, flush=True)
    qde=np.exp(res.x-res.x.max()); qde/=qde.sum()
    print('qde',np.round(qde,4), flush=True)
    out=dict(n_vertices=int(len(V1)), maxsum=float(V1.sum(axis=1).max()), random_min=float(vals.min()),
             nm_min=float(best[1]), nm_q=[float(x) for x in qbest], de_min=float(res.fun), de_q=[float(x) for x in qde])
    json.dump(out,open(os.path.join(HERE,'results','r5_oa_ceiling_opt.json'),'w'),indent=1)
