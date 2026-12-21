#!/usr/bin/env python3
"""Parrilo level-1 (K1) copositive SDP for n=2: certified numeric lower bounds
on m_2(s), symmetry-reduced by translations x B2.

Certificate condition (S30 report): exists S PSD (49x49, invariant under B2,
symmetric) such that the cubic polynomial
   sum_{a,b,c} (W(a,b) - m - S_{a-c,b-c}) p_a p_b p_c
has nonnegative coefficients on every monomial of degree 3
(p_a^3, p_a^2 p_b, p_a p_b p_c).
Variables: 181 S-orbit values + m.  Constraints: 73 monomial-orbit inequalities.
For fixed PSD-projected S we compute m_cert = min over ALL monomial orbits of
(sum_perms (W_ab - S_{a-c,b-c})) / (#perms).
This gives an upper bound on 1/m_2(s) (lower bound on m_2(s)); it is a
certified numeric bound in the same protocol as Stage 30 (PSD projection, all
monomial orbits checked), not an exact rational certificate.
"""
import json, math, itertools, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
import cvxpy as cp
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; V=[(i,j) for i in range(7) for j in range(7)]; idx={v:i for i,v in enumerate(V)}; NV=49
# B2 automorphisms of Z7^2 fixing 0
def B2acts():
    acts=[]
    for s0 in (1,-1):
      for s1 in (1,-1):
        for sw in (0,1):
          def g(v,s0=s0,s1=s1,sw=sw):
            a=(s0*v[0])%N; b=(s1*v[1])%N
            return (b,a) if sw else (a,b)
          acts.append(g)
    return acts
B=B2acts()
def f_diff(d,s):
    # W_s^{otimes 2}(0,d)
    a=0
    for u in d:
        u%=N
        if u in (1,6): a+=1
        elif u==0: pass
        else: return 0.0
    return s**a
# ---- S orbits: orbits of ordered pairs (d,e) under B2 and swap ----
def orbit_matrix(x,s):
    pass
pair_orbit={}; pair_orbits=[]
for d in range(NV):
    for e in range(NV):
        if (d,e) in pair_orbit: continue
        # generate orbit under B2 and swap
        orb=set()
        for g in B:
            gd=idx[g(V[d])]; ge=idx[g(V[e])]
            orb.add((gd,ge)); orb.add((ge,gd))
        oid=len(pair_orbits); pair_orbits.append(sorted(orb))
        for pr in orb: pair_orbit[pr]=oid
print("S orbits (ordered pairs under B2+swap):",len(pair_orbits))
# ---- monomial orbits: multisets (a,b,c) under translations and B2 ----
trans=[(i,j) for i in range(7) for j in range(7)]
def canon_multiset(mult):
    best=None
    for t in trans:
        shifted=[((v[0]+t[0])%N,(v[1]+t[1])%N) for v in mult]
        for g in B:
            gg=[g(v) for v in shifted]
            key=tuple(sorted(idx[v] for v in gg))
            if best is None or key<best: best=key
    return best
mono_reps={}
for a,b,c in itertools.combinations_with_replacement(range(NV),3):
    key=canon_multiset([V[a],V[b],V[c]])
    if key not in mono_reps: mono_reps[key]=(a,b,c)
print("monomial orbits deg3:",len(mono_reps))
mono_list=list(mono_reps.values())
def distinct_perms(trip):
    return sorted(set(itertools.permutations(trip)))
# precompute per monomial: list of (const F_ab, orbit id of (a-c,b-c))
def mono_terms(trip,s):
    terms=[]
    for perm in distinct_perms(trip):
        a,b,c=perm
        F=f_diff((V[a][0]-V[b][0],V[a][1]-V[b][1]),s)
        dd=idx[((V[a][0]-V[c][0])%N,(V[a][1]-V[c][1])%N)]
        ee=idx[((V[b][0]-V[c][0])%N,(V[b][1]-V[c][1])%N)]
        terms.append((F,pair_orbit[(dd,ee)]))
    return terms
# precompute orbit indicator matrices as sparse-ish linear operators: S = sum x_o B_o
def build_S_expr(x):
    S=0
    for o,orb in enumerate(pair_orbits):
        # matrix with 1 at orbit entries
        M=np.zeros((NV,NV))
        for (d,e) in orb: M[d,e]=1.0
        # note if orbit is not symmetric? it is closed under swap
        S = S + x[o]*M
    return S
def solve_K1(s, solver='CLARABEL'):
    x=cp.Variable(len(pair_orbits)); m=cp.Variable()
    S=build_S_expr(x)
    cons=[S >> 0]
    # monomial coefficient constraints for 73 reps
    for trip in mono_list:
        terms=mono_terms(trip,s); k=len(terms)
        # sum F - k*m - sum S entries >= 0
        expr=sum(t[0] for t in terms) - k*m - sum(x[t[1]] for t in terms)
        cons.append(expr >= 0)
    prob=cp.Problem(cp.Maximize(m),cons)
    t0=time.time(); val=prob.solve(solver=solver); dt=time.time()-t0
    xv=np.array(x.value); mv=float(m.value); Sval=S.value
    # PSD projection
    Ssym=0.5*(Sval+Sval.T); ev=np.linalg.eigvalsh(Ssym); lmin=float(ev.min())
    shift=max(0.0,-lmin)+1e-10
    Spsd=Ssym+shift*np.eye(NV)
    # For PSD Spsd compute m_cert over ALL monomials (not just reps)
    # m <= sum_perms(F - Spsd[a-c,b-c]) / k for every monomial
    worst=float('inf'); worst_trip=None
    # precompute Spsd lookups by pair orbit? Spsd is symmetric B2 invariant by construction (approx)
    for a,b,c in itertools.combinations_with_replacement(range(NV),3):
        terms=mono_terms((a,b,c),s); k=len(terms)
        # recompute S entry directly from Spsd at (d,e)
        num=0.0
        for perm in distinct_perms((a,b,c)):
            aa,bb,cc=perm
            F=f_diff((V[aa][0]-V[bb][0],V[aa][1]-V[bb][1]),s)
            dd=idx[((V[aa][0]-V[cc][0])%N,(V[aa][1]-V[cc][1])%N)]
            ee=idx[((V[bb][0]-V[cc][0])%N,(V[bb][1]-V[cc][1])%N)]
            num += F - Spsd[dd,ee]
        valm=num/k
        if valm<worst: worst=valm; worst_trip=(a,b,c)
    return {"s":s,"status":prob.status,"sdp_m":mv,"time_s":dt,"lambda_min_S":lmin,
            "psd_shift":shift,"m_cert":worst,"inv_m_cert":(1/worst if worst>0 else None),
            "worst_monomial":worst_trip}
if __name__=="__main__":
    rows=[]
    for s in [0.56,0.58,0.60,0.61,0.62,0.65,0.67,0.70,0.75,0.80]:
        r=solve_K1(s); rows.append(r)
        print("s=%.2f status=%s m_sdp=%.9f m_cert=%.9f 1/m_cert=%.6f lambda_min=%.2e t=%.1fs"%(
            s,r["status"],r["sdp_m"],r["m_cert"],r["inv_m_cert"],r["lambda_min_S"],r["time_s"]))
    with open(OUT/"k1_n2_sdp.json","w") as f: f.write(json.dumps({"rows":rows,
        "protocol":"CLARABEL, S PSD-projected by shift, m_cert=min over all 20825 monomials"},indent=2)+"\n")
