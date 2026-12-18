#!/usr/bin/env python3
"""nt_pc_delsarte.py -- the cyclotomic phase-count (PC) Delsarte relaxation, n=1 exact + n=2 SA.

PC-Delsarte(7,n): choose for every projective class [xi] of nonzero characters a count vector
 n(xi)=(n_a)_{a in Z_7} in Z_{>=0}^7 with sum M; put z(xi)=sum_a n_a zeta^a (Galois-covariant:
 z(k xi)=sigma_k(z(xi))), Nhat(0)=M^2, Nhat(xi)=|z(xi)|^2, and
  a(d) = (7^n M)^{-1} sum_xi Nhat(xi) zeta^{-xi.d}.
Require a(0)=1, a(d)=0 for d in D={-1,0,1}^n\{0}, a(d)>=0.  Maximise M.

Every code gives a PC point (n_a(xi)=#{x in C: xi.x=a}); alpha <= D_pc <= theta^n.

executed:  n=1 q=7: M=3 feasible, M=4 INFEASIBLE (exact enum)  -> D_pc(7,1)=3=alpha
           n=1 q=5: M=2 feasible, M=3 INFEASIBLE (calibration)  -> D_pc(5,1)=2=alpha
           n=2 q=7: M=10 feasible (the 10-code); M=11 SA 6x200k: best cost 0.2024 (no zero)
"""
import itertools, math, time
import numpy as np

def comps(M,q):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,q,[])

def pc_n1(q,M,tol=1e-8):
    zeta=np.exp(2j*np.pi/q); D={1,q-1}
    for cnt in comps(M,q):
        Nh=[abs(sum(cnt[a]*zeta**(k*a) for a in range(q)))**2 for k in range(q)]; Nh[0]=M*M
        a=np.array([sum(Nh[k]*zeta**(-k*d) for k in range(q)).real for d in range(q)])/(q*M)
        if abs(a[0]-1)<tol and all(abs(a[d])<tol for d in D) and a.min()>-tol: return cnt
    return None

if __name__=='__main__':
    print('n=1 exact enumeration:')
    for q,M in [(7,3),(7,4),(5,2),(5,3)]:
        r=pc_n1(q,M); print('  q=%d M=%d -> %s %s' % (q,M,'FEASIBLE' if r else 'INFEASIBLE', r or ''))

    # ---- n=2 SA ----
    n=2; V=list(itertools.product(range(7),repeat=n)); zeta=np.exp(2j*np.pi/7)
    D=[tuple(x%7 for x in d) for d in itertools.product([-1,0,1],repeat=n) if d!=(0,0)]
    Dmask=np.array([d in D for d in V])
    seen=set(); reps=[]
    for xi in V:
        if xi==(0,0) or xi in seen: continue
        orb={tuple((k*a)%7 for a in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
    assert len(reps)==8
    byclass=[[] for _ in range(8)]
    for xi_i,xi in enumerate(V):
        if xi==(0,0): continue
        for i,r in enumerate(reps):
            ks=[k for k in range(1,7) if tuple((k*a)%7 for a in r)==xi]
            if ks: byclass[i].append((xi_i,ks[0])); break
    E=np.array([zeta**(k*a) for k in range(7) for a in range(7)]).reshape(7,7)
    Fmat=np.zeros((49,49),dtype=complex)
    for j,d in enumerate(V):
        for i,xi in enumerate(V): Fmat[j,i]=zeta**(-(xi[0]*d[0]+xi[1]*d[1]))

    def Nhat_from_counts(NC,M):
        Nh=np.zeros(49,complex); Nh[0]=M*M
        for i in range(8):
            for xi_i,k in byclass[i]: Nh[xi_i]=abs(np.dot(NC[i],E[k]))**2
        return Nh
    def cost(NC,M):
        a=(Fmat@Nhat_from_counts(NC,M)).real/(49*M)
        return 100*(a[0]-1)**2 + 100*np.sum(a[Dmask]**2) + 100*np.sum(np.minimum(a,0)**2) + 100*np.sum(np.maximum(a-1,0)**2)

    C10=[(0,1),(1,3),(1,5),(2,1),(3,3),(3,5),(4,0),(5,2),(6,4),(6,6)]
    NC10=np.zeros((8,7),dtype=int)
    for i,r in enumerate(reps):
        for x in C10: NC10[i][sum(r[j]*x[j] for j in range(2))%7]+=1
    print('n=2 M=10 count-profile from the 10-code: cost =', cost(NC10,10))

    def sa(M,iters,seed,init,T0=0.2):
        rng=np.random.default_rng(seed); NC=init.copy(); c=cost(NC,M); best=c; bestNC=NC.copy()
        for t in range(iters):
            T=T0*(1e-5**(t/iters)); i=int(rng.integers(8)); aa=int(rng.integers(7))
            if NC[i][aa]==0: continue
            bb=int(rng.integers(6)); bb=bb if bb<aa else bb+1
            NC[i][aa]-=1; NC[i][bb]+=1; c2=cost(NC,M)
            if c2<c or rng.random()<math.exp(-(c2-c)/max(T,1e-12)):
                c=c2
                if c<best: best=c; bestNC=NC.copy()
            else: NC[i][aa]+=1; NC[i][bb]-=1
        return best,bestNC

    rng=np.random.default_rng(5)
    for seed in range(6):
        init=NC10.copy(); i=int(rng.integers(8)); a=int(rng.integers(7)); init[i][a]+=1
        t0=time.time(); best,bestNC=sa(11,200000,seed,init)
        print('n=2 M=11 SA seed=%d best_cost=%.4f (sum a_D^2=%.6f) time=%.1fs' % (seed,best,best/100,time.time()-t0))
