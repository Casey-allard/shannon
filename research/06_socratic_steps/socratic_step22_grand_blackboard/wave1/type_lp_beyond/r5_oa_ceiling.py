#!/usr/bin/env python3
"""r5_oa_ceiling: LP-sharpened moving-subspace (theta-ceiling) bound on the Q-psi OA(1) polytope at d=2.

B_sharp^{OA,T}(q) = D_eff(q) * max_{a in P_T} <K(q),a>,  D_eff=1/Delta,
K_t(q)=(q@G)_t^2, Delta(q)=sum_omega q_omega^2/D_omega.
This is a valid bound for OA(T) codes (moving-subspace derivation + a in P_T).
We minimize over q>=0 for T=0 (known theta^2) and T=1 (the other feasible Q-psi cell at d=2).
"""
import numpy as np, json, math, os, sys
from scipy.optimize import linprog, minimize
HERE=os.path.dirname(os.path.abspath(__file__))
CH='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
TH2=THETA**2

def load():
    dd=json.load(open(CH+'/n2_graph_results.json'))['triv']
    D=np.array(dd['D'],float); om=list(dd['om'])
    G=np.load(CH+'/r4_G_matrix.npy')
    V=np.load(CH+'/r4_lp_vertices.npy'); meta=json.load(open(CH+'/r4_lp_vertices.json'))
    free=meta['free']; i0=meta['i0']; edges=meta['edges']; n=10
    ex=build_K(2,exact=True)
    ty=ex['types']; N=ex['N']; ka=ex['K_alg']; al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]
    em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    return dict(D=D,om=om,G=G,V=V,free=free,i0=i0,edges=edges,n=n,ty=ty,phi=phi,em=em,wt=wt,N=N)

def full_a(x,free,i0,n):
    a=np.zeros(n); a[i0]=1.0
    for j,t in enumerate(free): a[t]=x[j]
    return a

def solve_oa(D, q, T):
    n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']
    Kt=(q@D['G'])**2
    Drows=np.array([m for m in range(n) if m!=i0])
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T])
    E=[np.eye(n)[i0][None,:]]
    if len(Orows): E.append(phi[Orows])
    E=np.vstack(E); beq=np.zeros(E.shape[0]); beq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-Kt, A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=E, b_eq=beq, bounds=bounds, method='highs')
    if res.status!=0: return None,None
    return float(-res.fun), res.x

def Bsharp(D,q,T):
    L,a=solve_oa(D,q,T)
    if L is None: return None
    Delta=float((q*q/D['D']).sum())
    return L/Delta, L, Delta

if __name__=='__main__':
    D=load()
    # sanity: T=0 min at the 3 profiles = theta^2; check vertices reproduce LP
    # random sampling for T=0/T=1
    rng=np.random.default_rng(0)
    out={}
    for T in [0,1]:
        vals=[]; arg=[]
        for _ in range(400):
            q=rng.dirichlet(np.full(10,0.5))
            b=Bsharp(D,q,T)
            if b is not None: vals.append(b[0]); arg.append(q)
        imin=int(np.argmin(vals))
        print('T',T,'random min',vals[imin],'ratio',vals[imin]/TH2, flush=True)
        # single-type profiles
        sing=[]
        for i in range(10):
            q=np.zeros(10); q[i]=1.0
            BB=Bsharp(D,q,T)[0]; sing.append(BB)
            print('  e%d %s B=%0.6f ratio=%0.6f'%(i,D['om'][i],BB,BB/TH2), flush=True)
        out[T]=dict(random_min=float(vals[imin]),arg=[float(x) for x in arg[imin]],singles=[float(x) for x in sing])
        json.dump(out,open(os.path.join(HERE,'results','r5_oa_ceiling_probe.json'),'w'),indent=1)
